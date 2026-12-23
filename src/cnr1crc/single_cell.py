"""Single-cell analysis: where CNR1 and CNR2 are expressed in colorectal tumours and normal
mucosa, scored against the pre-specified criteria S1 to S5 in config.yaml (single_cell).

Readers reduce each dataset to what the criteria need, so no full matrix is held in memory:
a per-cell table (patient, tissue, labels, CNR1 and CNR2 counts) and the per-gene count sums
of normal epithelial cells (for S1).
"""

from __future__ import annotations

import gzip
import tempfile
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

GENES = ("CNR1", "CNR2")
SHUFFLE = 2  # HDF5 filter id


def _tissue(labels: pd.Series, tumour: list[str], normal: list[str]) -> pd.Series:
    mapping = {**{k: "tumour" for k in tumour}, **{k: "normal" for k in normal}}
    return labels.map(mapping).fillna("other")


# ---------------------------------------------------------------- Lee 2020 text matrices


def read_lee(counts: Path, annotation: Path, spec: dict, sc: dict):
    """Read a Lee 2020 dataset: a gzipped tab-separated UMI matrix (genes as rows, cells as
    columns) and its cell annotation. Returns (cells, epi_normal_umi)."""
    ann = pd.read_csv(annotation, sep="\t").set_index("Index")
    with gzip.open(counts, "rt") as fh:
        barcodes = fh.readline().rstrip("\n").split("\t")[1:]
        ann = ann.loc[barcodes]  # fails loudly on any barcode without an annotation
        tissue = _tissue(ann["Class"], spec["tumour"], spec["normal"]).to_numpy()
        epi_normal = (ann["Cell_type"].to_numpy() == sc["epithelial_type"]) & (tissue == "normal")
        genes, sums, kept = [], [], {}
        for line in fh:
            gene, _, rest = line.partition("\t")
            values = np.array(rest.split("\t"), dtype=float)
            genes.append(gene)
            sums.append(values[epi_normal].sum())
            if gene in GENES:
                kept[gene] = values
    missing = [g for g in GENES if g not in kept]
    if missing:
        raise ValueError(f"{counts.name}: genes not found: {missing}")
    cells = pd.DataFrame(
        {
            "patient": ann["Patient"].to_numpy(),
            "tissue": tissue,
            "epithelial": ann["Cell_type"].to_numpy() == sc["epithelial_type"],
            "carrying": ann["Cell_subtype"].isin(sc["cnr1_carrying_subtypes"]).to_numpy(),
            "b_cell": ann["Cell_type"].to_numpy() == sc["b_cell_type"],
            "processing": "unsorted",
            **{g: kept[g] for g in GENES},
        },
        index=barcodes,
    )
    epi_umi = pd.Series(sums, index=genes, dtype=float).groupby(level=0).sum()
    return cells, epi_umi


# ------------------------------------------------- HDF5 blocks stored shuffled and gzipped


class ShuffledChunkArray:
    """A 1-D HDF5 dataset stored as a few huge shuffle+deflate chunks, read without holding
    a whole decompressed chunk in memory.

    Each chunk is decompressed as a stream into a file, then memory-mapped. The shuffle
    filter stores byte k of every element together (plane k), so element i of a chunk is
    rebuilt from byte i of each plane. Edge chunks are stored padded to the full chunk size.
    """

    def __init__(self, dataset, workdir: Path):
        self.dtype = dataset.dtype
        self.size = dataset.shape[0]
        self.parts = []
        chunk_len = dataset.chunks[0]
        item = self.dtype.itemsize
        for ci in range(dataset.id.get_num_chunks()):
            info = dataset.id.get_chunk_info(ci)
            start = int(info.chunk_offset[0])
            n = min(chunk_len, self.size - start)
            _, raw = dataset.id.read_direct_chunk(info.chunk_offset)
            path = workdir / f"{dataset.name.strip('/').replace('/', '_')}_{ci}.bin"
            written = _inflate_to_file(raw, path)
            del raw
            if written != chunk_len * item:
                raise ValueError(
                    f"{dataset.name} chunk {ci}: {written} bytes, expected {chunk_len * item}"
                )
            planes = np.memmap(path, dtype=np.uint8, mode="r").reshape(item, chunk_len)
            self.parts.append((planes, start, n))

    def __getitem__(self, sl: slice) -> np.ndarray:
        a, b = sl.start, sl.stop
        out = []
        for planes, start, n in self.parts:
            lo, hi = max(a, start), min(b, start + n)
            if lo < hi:
                out.append(
                    np.ascontiguousarray(planes[:, lo - start : hi - start].T)
                    .view(self.dtype)
                    .ravel()
                )
        return np.concatenate(out) if out else np.empty(0, self.dtype)


def _inflate_to_file(raw: bytes, path: Path, out_step: int = 32 << 20) -> int:
    """Decompress a zlib stream into a file, never holding more than `out_step` bytes of
    output at once (a zero-padded chunk expands by orders of magnitude)."""
    z = zlib.decompressobj()
    written = 0
    view = memoryview(raw)
    with open(path, "wb") as fh:
        for p in range(0, len(view), 1 << 20):
            data = view[p : p + (1 << 20)]
            while data:
                b = z.decompress(data, out_step)
                fh.write(b)
                written += len(b)
                data = z.unconsumed_tail
        while b := z.decompress(z.unconsumed_tail, out_step):
            fh.write(b)
            written += len(b)
        b = z.flush()
        fh.write(b)
        written += len(b)
    return written


def _filters(dataset) -> list[int]:
    dcpl = dataset.id.get_create_plist()
    return [dcpl.get_filter(i)[0] for i in range(dcpl.get_nfilters())]


def read_10x_h5(path: Path, sum_mask_fn, step: int = 5000):
    """Stream a 10x-style CSC matrix (genes x cells) from HDF5. Returns (barcodes, genes,
    counts of GENES per cell, per-gene sums over the cells selected by sum_mask_fn).

    sum_mask_fn(barcodes) -> boolean array of cells to sum over. Datasets stored as
    shuffled gzip chunks are read through ShuffledChunkArray; others directly.
    """
    import h5py

    with h5py.File(path, "r") as f, tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        g = f["matrix"]
        barcodes = g["barcodes"][:].astype(str)
        genes = g["features"]["name"][:].astype(str)
        indptr = g["indptr"][:].astype(np.int64)
        arrays = {}
        for k in ("data", "indices"):
            ds = g[k]
            arrays[k] = ShuffledChunkArray(ds, Path(tmp)) if SHUFFLE in _filters(ds) else ds
        sel = sum_mask_fn(barcodes)
        gidx = {gname: i for i, gname in enumerate(genes)}
        targets = [gidx[gname] for gname in GENES]
        n = len(barcodes)
        sums = np.zeros(len(genes))
        kept = np.zeros((len(GENES), n), dtype=np.float32)
        for s in range(0, n, step):
            e = min(s + step, n)
            a0, a1 = indptr[s], indptr[e]
            dat = np.asarray(arrays["data"][a0:a1], dtype=float)
            idx = np.asarray(arrays["indices"][a0:a1])
            cell = np.repeat(np.arange(s, e), np.diff(indptr[s : e + 1]))
            for j, t in enumerate(targets):
                m = idx == t
                kept[j, cell[m]] = dat[m]
            m = sel[cell]
            if m.any():
                sums += np.bincount(idx[m], weights=dat[m], minlength=len(genes))
        del arrays
    epi_umi = pd.Series(sums, index=genes).groupby(level=0).sum()
    return barcodes, dict(zip(GENES, kept, strict=True)), epi_umi


def read_pelka(counts: Path, clusters: Path, metadata: Path, spec: dict):
    """Read the Pelka 2021 atlas (GSE178341) with the label mapping from config.yaml."""
    (ek, ev), (ck, cv), (bk, bv) = (
        next(iter(spec[k].items())) for k in ("epithelial", "cnr1_carrying", "b_cells")
    )
    cl = pd.read_csv(clusters, usecols=sorted({ek, ck, bk}))
    meta = pd.read_csv(metadata, usecols=["cellID", "SPECIMEN_TYPE", "PROCESSING_TYPE", "PID"])
    if len(cl) != len(meta):
        raise ValueError("cluster and metadata tables differ in length")
    ann = pd.concat([cl, meta], axis=1).set_index("cellID")

    def epi_normal(barcodes):
        a = ann.loc[barcodes]
        t = _tissue(a["SPECIMEN_TYPE"], spec["tumour"], spec["normal"])
        return (a[ek].isin(ev) & (t == "normal")).to_numpy()

    barcodes, kept, epi_umi = read_10x_h5(counts, epi_normal)
    a = ann.loc[barcodes]
    cells = pd.DataFrame(
        {
            "patient": a["PID"].to_numpy(),
            "tissue": _tissue(a["SPECIMEN_TYPE"], spec["tumour"], spec["normal"]).to_numpy(),
            "epithelial": a[ek].isin(ev).to_numpy(),
            "carrying": a[ck].isin(cv).to_numpy(),
            "b_cell": a[bk].isin(bv).to_numpy(),
            "processing": a["PROCESSING_TYPE"].to_numpy(),
            **kept,
        },
        index=barcodes,
    )
    return cells, epi_umi


# ------------------------------------------------------------------------ the criteria


def percentile_among_matched(epi_umi: pd.Series, bulk_level: pd.Series, gene: str, tol: float):
    """S1: percentile of `gene`'s counts per million (in the summed cells) among genes whose
    bulk level is within `tol` of the gene's. Returns (percentile 0-100, n matched genes)."""
    cpm = epi_umi / epi_umi.sum() * 1e6
    level = bulk_level[gene]
    common = bulk_level.index.intersection(cpm.index)
    matched = [g for g in common if g != gene and abs(bulk_level[g] - level) <= tol]
    if not matched:
        raise ValueError("no bulk-matched genes")
    return float((cpm.loc[matched] < cpm[gene]).mean() * 100), len(matched)


def paired_shares(cells: pd.DataFrame, column: str, mask: pd.Series | None = None) -> pd.DataFrame:
    """Per patient, the mean of boolean `column` in tumour and in normal cells (patients
    with both only). `mask` restricts the cells first."""
    df = cells if mask is None else cells[mask]
    df = df[df["tissue"].isin(["tumour", "normal"])]
    return df.groupby(["patient", "tissue"])[column].mean().unstack().dropna()[["normal", "tumour"]]


def paired_lower_test(shares: pd.DataFrame) -> dict:
    """One-sided paired Wilcoxon signed-rank test that tumour is lower than normal."""
    res = wilcoxon(shares["tumour"], shares["normal"], alternative="less")
    return {
        "n_patients": len(shares),
        "n_lower": int((shares["tumour"] < shares["normal"]).sum()),
        "p": float(res.pvalue),
        "median_normal": float(shares["normal"].median()),
        "median_tumour": float(shares["tumour"].median()),
    }


def evaluate(
    cells: pd.DataFrame,
    epi_umi: pd.Series,
    bulk_level: pd.Series,
    crit: dict,
    tol: float,
    s4_processing,
):
    """Score one dataset. `cells` needs columns tissue, patient, epithelial, carrying,
    b_cell, processing, CNR1 and CNR2. Returns (metrics, S4 per-patient shares); S4's
    test runs across datasets in s4_test."""
    pos = cells["CNR1"] > 0
    nrm, tum = cells["tissue"] == "normal", cells["tissue"] == "tumour"
    epi = cells["epithelial"]
    out = {}
    out["s1_percentile"], out["s1_n_matched"] = percentile_among_matched(
        epi_umi, bulk_level, "CNR1", tol
    )
    out["s2_pos_tumour"] = int((pos & epi & tum).sum())
    out["s2_pos_normal"] = int((pos & epi & nrm).sum())
    out["s2_testable"] = (
        min(out["s2_pos_tumour"], out["s2_pos_normal"]) >= crit["s2_min_positive_cells"]
    )
    if out["s2_testable"]:
        # Not pre-specified: the criteria fixed when S2 runs, not which test. This is the
        # same per-patient paired test as S4, applied to epithelial detection.
        t = paired_lower_test(paired_shares(cells.assign(pos=pos), "pos", epi))
        out.update({f"s2_{k}": v for k, v in t.items()})
    out["s3_carry_frac"] = float(pos[cells["carrying"] & nrm].mean())
    out["s3_epi_frac"] = float(pos[epi & nrm].mean())
    out["s3_ratio"] = (
        out["s3_carry_frac"] / out["s3_epi_frac"] if out["s3_epi_frac"] > 0 else float("inf")
    )
    shares = paired_shares(cells, "carrying", cells["processing"].isin(s4_processing))
    out["s4_n_patients"] = len(shares)
    out["s4_n_lower"] = int((shares["tumour"] < shares["normal"]).sum())
    out["s5_b_share"] = float(cells.loc[cells["b_cell"], "CNR2"].sum() / cells["CNR2"].sum())
    return out, shares


def s4_test(shares: list[pd.DataFrame], per_dataset: list[dict], crit: dict) -> dict:
    """S4 across the datasets of one analysis: one paired test over all their patients,
    and lower in tumour in more than half of each dataset's patients."""
    t = paired_lower_test(pd.concat(shares))
    t["met"] = t["p"] < crit["s4_alpha"] and all(
        d["s4_n_lower"] > d["s4_n_patients"] / 2 for d in per_dataset
    )
    return t


def verdict(per_dataset: list[dict], s4: dict, crit: dict) -> dict:
    """Each criterion must hold in every dataset of the analysis."""
    return {
        "S1": all(r["s1_percentile"] < crit["s1_max_percentile"] for r in per_dataset),
        "S2": all(r["s2_testable"] for r in per_dataset),
        "S3": all(r["s3_ratio"] >= crit["s3_min_ratio"] for r in per_dataset),
        "S4": s4["met"],
        "S5": all(r["s5_b_share"] >= crit["s5_min_b_share"] for r in per_dataset),
    }
