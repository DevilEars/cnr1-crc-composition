"""Download public data into data/raw/, recording provenance in MANIFEST.json.

Sources: cBioPortal REST API (TCGA PanCancer Atlas) and NCBI GEO (SOFT family files and
series supplementary files).
Requests are paced and retried; a file already on disk that matches its manifest hash
is not fetched again.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import requests

from cnr1crc import DATA_RAW, manifest

CBIOPORTAL = "https://www.cbioportal.org/api"
GEO_SOFT = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}nnn/{acc}/soft/{acc}_family.soft.gz"
GEO_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}nnn/{acc}/suppl/{file}"
USER_AGENT = "cnr1-crc-composition (github.com/DevilEars/cnr1-crc-composition)"
PACE_S = 0.6
_last_call = 0.0


def _get(url: str, params: dict | None = None, stream: bool = False) -> requests.Response:
    global _last_call
    for attempt in range(4):
        wait = PACE_S - (time.monotonic() - _last_call)
        if wait > 0:
            time.sleep(wait)
        _last_call = time.monotonic()
        try:
            r = requests.get(
                url,
                params=params,
                stream=stream,
                timeout=120,
                headers={"User-Agent": USER_AGENT, "Accept": "application/json, */*"},
            )
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(2**attempt)
            continue
        if r.status_code in (429, 500, 502, 503, 504) and attempt < 3:
            time.sleep(2**attempt)
            continue
        r.raise_for_status()
        return r
    raise RuntimeError(f"unreachable: {url}")


def _save_json(path: Path, url: str, params: dict | None = None) -> Path:
    if manifest.is_current(path):
        return path
    data = _get(url, params).json()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, sort_keys=True), encoding="utf-8")
    source = url + ("?" + "&".join(f"{k}={v}" for k, v in sorted(params.items())) if params else "")
    manifest.record(path, source)
    return path


def cbioportal_gene_ids(genes: list[str]) -> dict[str, int]:
    """Map HUGO symbols to Entrez IDs via cBioPortal; cached in data/raw/cbioportal/genes/."""
    out = {}
    for g in genes:
        p = _save_json(DATA_RAW / "cbioportal" / "genes" / f"{g}.json", f"{CBIOPORTAL}/genes/{g}")
        out[g] = json.loads(p.read_text())["entrezGeneId"]
    return out


def cbioportal_expression(profile: str, sample_list: str, entrez: dict[str, int]) -> list[Path]:
    paths = []
    for g, eid in entrez.items():
        p = DATA_RAW / "cbioportal" / "expression" / profile / f"{g}.json"
        url = f"{CBIOPORTAL}/molecular-profiles/{profile}/molecular-data"
        paths.append(_save_json(p, url, {"sampleListId": sample_list, "entrezGeneId": eid}))
    return paths


def cbioportal_clinical(study: str) -> list[Path]:
    paths = []
    for kind in ("PATIENT", "SAMPLE"):
        p = DATA_RAW / "cbioportal" / "clinical" / study / f"{kind.lower()}.json"
        url = f"{CBIOPORTAL}/studies/{study}/clinical-data"
        params = {"clinicalDataType": kind, "projection": "SUMMARY", "pageSize": 10_000_000}
        paths.append(_save_json(p, url, params))
    return paths


def geo_soft(accession: str) -> Path:
    """Download a GEO series' SOFT family file (all samples plus the platform table)."""
    url = GEO_SOFT.format(stub=accession[:-3], acc=accession)
    return _download(url, DATA_RAW / "geo" / f"{accession}_family.soft.gz")


def geo_supplementary(accession: str, filename: str) -> Path:
    """Download one of a GEO series' supplementary files (e.g. an RNA-seq gene table)."""
    url = GEO_SUPPL.format(stub=accession[:-3], acc=accession, file=filename)
    return _download(url, DATA_RAW / "geo" / filename)


def _download(url: str, path: Path) -> Path:
    """Stream `url` to `path` and record it in the manifest; skipped when already current."""
    if manifest.is_current(path):
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    with _get(url, stream=True) as r, open(tmp, "wb") as f:
        for chunk in r.iter_content(1 << 20):
            f.write(chunk)
    tmp.replace(path)
    manifest.record(path, url)
    return path
