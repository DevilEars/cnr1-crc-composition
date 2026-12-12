"""Provenance record for downloaded files: source, retrieval time, size and SHA-256."""

from __future__ import annotations

import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

from cnr1crc import DATA_RAW

MANIFEST = DATA_RAW / "MANIFEST.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read(manifest: Path = MANIFEST) -> dict[str, dict]:
    if manifest.exists():
        return json.loads(manifest.read_text(encoding="utf-8"))
    return {}


def record(path: Path, source: str, manifest: Path = MANIFEST) -> dict:
    """Add or update the entry for `path` (keyed by its path relative to the manifest)."""
    entries = read(manifest)
    key = str(path.relative_to(manifest.parent))
    entry = {
        "source": source,
        "retrieved_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
    }
    entries[key] = entry
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps(entries, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return entry


def is_current(path: Path, manifest: Path = MANIFEST) -> bool:
    """True when `path` exists and matches its recorded hash, so a fetch can be skipped."""
    if not path.exists():
        return False
    entry = read(manifest).get(str(path.relative_to(manifest.parent)))
    return bool(entry) and entry["sha256"] == sha256(path)
