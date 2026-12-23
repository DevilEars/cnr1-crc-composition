"""Known-answer tests for the single-cell analysis, on simulated data."""

import gzip

import h5py
import numpy as np
import pandas as pd
import pytest

from cnr1crc import single_cell as sc

CRIT = {
    "s1_max_percentile": 10,
    "s2_min_positive_cells": 20,
    "s3_min_ratio": 5,
    "s4_alpha": 0.05,
    "s5_min_b_share": 0.5,
}


# ------------------------------------------------------------------------- readers


def test_read_lee_text_matrix(tmp_path):
    barcodes = ["P1-T_a", "P1-N_b", "P1-N_c", "P1-T_d"]
    ann = pd.DataFrame(
        {
            "Index": barcodes,
            "Patient": ["P1"] * 4,
            "Class": ["Tumor", "Normal", "Normal", "Tumor"],
            "Sample": ["P1-T", "P1-N", "P1-N", "P1-T"],
            "Cell_type": ["Epithelial cells", "Epithelial cells", "Stromal cells", "B cells"],
            "Cell_subtype": ["CMS2", "Mature", "Pericytes", "IgA+ Plasma"],
        }
    ).sample(frac=1, random_state=0)  # annotation order differs from the matrix
    ann_path = tmp_path / "ann.txt.gz"
    ann.to_csv(ann_path, sep="\t", index=False, compression="gzip")
    rows = {"CNR1": [1, 2, 0, 0], "CNR2": [0, 0, 0, 5], "GAPDH": [9, 4, 1, 1], "ACTB": [3, 6, 2, 2]}
    counts = tmp_path / "counts.txt.gz"
    with gzip.open(counts, "wt") as fh:
        fh.write("Index\t" + "\t".join(barcodes) + "\n")
        for g, v in rows.items():
            fh.write(g + "\t" + "\t".join(map(str, v)) + "\n")
    spec = {"tumour": ["Tumor"], "normal": ["Normal"]}
    conf = {
        "epithelial_type": "Epithelial cells",
        "cnr1_carrying_subtypes": ["Pericytes"],
        "b_cell_type": "B cells",
    }
    cells, epi = sc.read_lee(counts, ann_path, spec, conf)
    assert list(cells.index) == barcodes
    assert cells["tissue"].tolist() == ["tumour", "normal", "normal", "tumour"]
    assert cells["epithelial"].tolist() == [True, True, False, False]
    assert cells["carrying"].tolist() == [False, False, True, False]
    assert cells["b_cell"].tolist() == [False, False, False, True]
    assert cells["CNR1"].tolist() == [1, 2, 0, 0]
    assert cells["total"].tolist() == [13, 12, 3, 8]
    # Sums over normal epithelial cells only: the second cell
    assert epi.to_dict() == {"ACTB": 6, "CNR1": 2, "CNR2": 0, "GAPDH": 4}


def _write_10x(path, mat, barcodes, genes, chunk, shuffle):
    """Write a genes x cells matrix as a 10x CSC HDF5 file, data and indices in chunks."""
    csc_data, csc_idx, indptr = [], [], [0]
    for j in range(mat.shape[1]):
        nz = np.nonzero(mat[:, j])[0]
        csc_idx.extend(nz)
        csc_data.extend(mat[nz, j])
        indptr.append(len(csc_idx))
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        kw = {"chunks": (chunk,), "compression": "gzip", "shuffle": shuffle}
        g.create_dataset("data", data=np.array(csc_data, dtype=np.float64), **kw)
        g.create_dataset("indices", data=np.array(csc_idx, dtype=np.int32), **kw)
        g.create_dataset("indptr", data=np.array(indptr, dtype=np.int64))
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
        g.create_group("features").create_dataset("name", data=np.array(genes, dtype="S"))


@pytest.mark.parametrize("shuffle", [True, False])
def test_read_10x_h5_matches_dense(tmp_path, shuffle):
    rng = np.random.default_rng(1)
    genes = ["CNR1", "CNR2", "G3", "G4", "G5", "G6"]
    n = 300
    mat = rng.poisson(0.4, size=(len(genes), n)).astype(float)
    barcodes = [f"c{i}" for i in range(n)]
    path = tmp_path / "m.h5"
    # A chunk length that does not divide the number of stored values: the last chunk
    # is padded, as in the Pelka file
    _write_10x(path, mat, barcodes, genes, chunk=97, shuffle=shuffle)
    sel = np.arange(n) % 3 == 0
    got_bc, kept, sums = sc.read_10x_h5(path, lambda bc: sel, step=41)
    assert list(got_bc) == barcodes
    np.testing.assert_array_equal(kept["CNR1"], mat[0])
    np.testing.assert_array_equal(kept["CNR2"], mat[1])
    np.testing.assert_array_equal(kept["total"], mat.sum(axis=0))
    np.testing.assert_allclose(sums.loc[genes].to_numpy(), mat[:, sel].sum(axis=1))


# -------------------------------------------------------------------- the criteria


def test_percentile_among_matched():
    bulk = pd.Series({"CNR1": 2.0, **{f"M{i}": 2.0 + i / 100 for i in range(10)}, "FAR": 9.0})
    # CNR1 counts per million sit above exactly 3 of the 10 matched genes
    epi = pd.Series({"CNR1": 3.5, **{f"M{i}": float(i) for i in range(10)}, "FAR": 1000.0})
    pct, n = sc.percentile_among_matched(epi, bulk, "CNR1", tol=0.25)
    assert n == 10
    assert pct == pytest.approx(40.0)  # M0..M3 have 0, 1, 2, 3 < 3.5


def simulate(n_patients, carry_normal, carry_tumour, epi_pos_normal, epi_pos_tumour, seed=0):
    """Cells per patient and tissue with set shares of CNR1-carrying cells and of
    CNR1-positive epithelial cells; B cells carry 80% of CNR2."""
    rng = np.random.default_rng(seed)
    frames = []
    for p in range(n_patients):
        for tissue, carry, epos in (
            ("normal", carry_normal, epi_pos_normal),
            ("tumour", carry_tumour, epi_pos_tumour),
        ):
            n = 2000
            kind = rng.choice(
                ["epi", "carry", "b", "other"], size=n, p=[0.5, carry, 0.1, 0.4 - carry]
            )
            cnr1 = np.where(
                kind == "epi",
                rng.random(n) < epos,
                rng.random(n) < np.where(kind == "carry", 0.3, 0),
            )
            cnr2 = np.where(kind == "b", 4, 0) + np.where(kind == "other", rng.random(n) < 0.25, 0)
            frames.append(
                pd.DataFrame(
                    {
                        "patient": f"P{p}",
                        "tissue": tissue,
                        "epithelial": kind == "epi",
                        "carrying": kind == "carry",
                        "b_cell": kind == "b",
                        "processing": "unsorted",
                        "CNR1": cnr1.astype(float),
                        "CNR2": cnr2.astype(float),
                    }
                )
            )
    return pd.concat(frames, ignore_index=True)


def test_evaluate_detects_set_effects():
    cells = simulate(
        12, carry_normal=0.08, carry_tumour=0.02, epi_pos_normal=0.02, epi_pos_tumour=0.002
    )
    epi = pd.Series({"CNR1": 1.0, **{f"M{i}": float(i + 2) for i in range(20)}})
    bulk = pd.Series({"CNR1": 2.0, **{f"M{i}": 2.0 for i in range(20)}})
    out, shares = sc.evaluate(cells, epi, bulk, CRIT, 0.25, ["unsorted"])
    assert out["s1_percentile"] == 0
    assert out["s2_testable"] and out["s2_n_lower"] == 12 and out["s2_p"] < 0.001
    assert out["s3_ratio"] == pytest.approx(0.3 / 0.02, rel=0.25)
    assert out["s4_n_lower"] == 12 and len(shares) == 12
    assert out["s5_b_share"] == pytest.approx(0.8, abs=0.03)
    s4 = sc.s4_test([shares], [out], CRIT)
    assert s4["met"] and s4["p"] == pytest.approx(0.5**12)
    v = sc.verdict([out], s4, CRIT)
    assert v == {"S1": True, "S2": True, "S3": True, "S4": True, "S5": True}


def test_evaluate_reports_null_and_untestable():
    # No difference in carrying share; too few positive epithelial cells to test
    cells = simulate(
        10,
        carry_normal=0.05,
        carry_tumour=0.05,
        epi_pos_normal=0.0005,
        epi_pos_tumour=0.0005,
        seed=3,
    )
    epi = pd.Series({"CNR1": 1.0, "M0": 1.0})
    bulk = pd.Series({"CNR1": 2.0, "M0": 2.0})
    out, shares = sc.evaluate(cells, epi, bulk, CRIT, 0.25, ["unsorted"])
    assert not out["s2_testable"] and "s2_p" not in out
    s4 = sc.s4_test([shares], [out], CRIT)
    assert not s4["met"] and s4["p"] > 0.05


def test_s4_needs_majority_in_each_dataset():
    # Pooled p is small, but the second dataset is lower in only 1 of 3 patients
    a = pd.DataFrame(
        {"normal": [0.1] * 12, "tumour": [0.05] * 12}, index=[f"A{i}" for i in range(12)]
    )
    b = pd.DataFrame(
        {"normal": [0.1, 0.1, 0.1], "tumour": [0.05, 0.2, 0.3]}, index=["B0", "B1", "B2"]
    )
    per = [{"s4_n_lower": 12, "s4_n_patients": 12}, {"s4_n_lower": 1, "s4_n_patients": 3}]
    s4 = sc.s4_test([a, b], per, CRIT)
    assert s4["n_patients"] == 15 and s4["n_lower"] == 13 and s4["p"] < 0.05
    assert not s4["met"]


def test_processing_filter_restricts_s4():
    cells = simulate(
        6, carry_normal=0.08, carry_tumour=0.02, epi_pos_normal=0.02, epi_pos_tumour=0.002
    )
    cells.loc[cells["patient"].isin(["P0", "P1"]), "processing"] = "CD45sort"
    epi = pd.Series({"CNR1": 1.0, "M0": 1.0})
    bulk = pd.Series({"CNR1": 2.0, "M0": 2.0})
    out, shares = sc.evaluate(cells, epi, bulk, CRIT, 0.25, ["unsorted"])
    assert set(shares.index) == {"P2", "P3", "P4", "P5"}


def test_inflate_bounds_memory_on_padding(tmp_path):
    import zlib

    payload = np.arange(1000, dtype=np.float64).tobytes() + bytes(50 << 20)  # mostly zeros
    raw = zlib.compress(payload)
    n = sc._inflate_to_file(raw, tmp_path / "x.bin", out_step=1 << 20)
    assert n == len(payload)
    assert (tmp_path / "x.bin").read_bytes() == payload


def _summary(n_patients, shares, levels, totals):
    """A group summary of identical patients with set group shares and per-cell levels."""
    rows = []
    for p in range(n_patients):
        for tissue in ("normal", "tumour"):
            for g in ("epithelial", "carrying", "other"):
                n = 1000 * shares[tissue][g]
                rows.append((f"P{p}", tissue, g, n, n * levels[tissue][g], n * totals[tissue][g]))
    df = pd.DataFrame(rows, columns=["patient", "tissue", "group", "n", "CNR1", "total"])
    return df.set_index(["patient", "tissue", "group"]).unstack("group")


def test_decompose_known_split():
    shares = {
        "normal": {"epithelial": 0.5, "carrying": 0.1, "other": 0.4},
        "tumour": {"epithelial": 0.7, "carrying": 0.03, "other": 0.27},
    }
    levels = {
        "normal": {"epithelial": 0.02, "carrying": 0.3, "other": 0.0},
        "tumour": {"epithelial": 0.002, "carrying": 0.3, "other": 0.0},
    }
    totals = {t: dict.fromkeys(("epithelial", "carrying", "other"), 1000.0) for t in shares}
    out = sc.decompose_boot(_summary(8, shares, levels, totals), n_boot=50, seed=1)
    base = 0.5 * 0.02 + 0.1 * 0.3
    assert out["full_log2"] == pytest.approx(np.log2((0.7 * 0.002 + 0.03 * 0.3) / base))
    assert out["composition_log2"] == pytest.approx(np.log2((0.7 * 0.02 + 0.03 * 0.3) / base))
    assert out["epithelial_log2"] == pytest.approx(np.log2((0.5 * 0.002 + 0.1 * 0.3) / base))
    # Only epithelial levels change, so the non-epithelial scenario is zero
    assert out["nonepithelial_log2"] == pytest.approx(0.0)
    assert out["full_log2"] == pytest.approx(
        out["composition_log2"] + out["epithelial_log2"] + out["interaction_log2"]
    )
    # Identical patients: every bootstrap draw gives the estimate
    assert out["full_log2_lo"] == pytest.approx(out["full_log2"])
    assert out["n_patients"] == 8


def test_decompose_library_size_enters():
    # Same CNR1 per cell, but tumour epithelial cells have twice the total count: the
    # epithelial-only scenario lowers CNR1 per total count
    shares = {t: {"epithelial": 0.5, "carrying": 0.1, "other": 0.4} for t in ("normal", "tumour")}
    levels = {t: {"epithelial": 0.02, "carrying": 0.3, "other": 0.0} for t in shares}
    totals = {
        "normal": dict.fromkeys(("epithelial", "carrying", "other"), 1000.0),
        "tumour": {"epithelial": 2000.0, "carrying": 1000.0, "other": 1000.0},
    }
    out = sc.decompose(_summary(3, shares, levels, totals))
    assert out["composition_log2"] == pytest.approx(0.0)
    assert out["epithelial_log2"] == pytest.approx(np.log2(1000 / 1500))


def test_decompose_nonepithelial_levels():
    # Shares and epithelium unchanged; CNR1 per carrying cell falls tenfold in tumour
    shares = {t: {"epithelial": 0.5, "carrying": 0.1, "other": 0.4} for t in ("normal", "tumour")}
    levels = {
        "normal": {"epithelial": 0.02, "carrying": 0.3, "other": 0.0},
        "tumour": {"epithelial": 0.02, "carrying": 0.03, "other": 0.0},
    }
    totals = {t: dict.fromkeys(("epithelial", "carrying", "other"), 1000.0) for t in shares}
    out = sc.decompose(_summary(3, shares, levels, totals))
    expected = np.log2((0.5 * 0.02 + 0.1 * 0.03) / (0.5 * 0.02 + 0.1 * 0.3))
    assert out["nonepithelial_log2"] == pytest.approx(expected)
    assert out["full_log2"] == pytest.approx(expected)
    assert out["composition_log2"] == pytest.approx(0.0)
    assert out["epithelial_log2"] == pytest.approx(0.0)
    assert out["interaction_log2"] == pytest.approx(0.0, abs=1e-12)
