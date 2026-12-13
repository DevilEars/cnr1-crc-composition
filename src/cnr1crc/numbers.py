"""results/numbers.json: every number the manuscript quotes, and rendering it into text."""

from __future__ import annotations

import json
import re
from pathlib import Path

PLACEHOLDER = re.compile(r"\{\{\s*([a-zA-Z0-9_.]+)(?::([^}]+))?\s*\}\}")


def write(numbers: dict, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = {k: (v.item() if hasattr(v, "item") else v) for k, v in numbers.items()}
    path.write_text(json.dumps(clean, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def render(template: str, numbers: dict) -> str:
    """Replace {{key}} or {{key:.2f}} with values from `numbers`; unknown keys raise KeyError."""

    def sub(m: re.Match) -> str:
        key, fmt = m.group(1), m.group(2)
        if key not in numbers:
            raise KeyError(f"manuscript uses {key!r}, which numbers.json does not define")
        val = numbers[key]
        text = format(val, fmt) if fmt else str(val)
        # Typeset a negative number with a true minus sign (U+2212), not a hyphen
        if isinstance(val, (int, float)) and not isinstance(val, bool) and text.startswith("-"):
            text = "\u2212" + text[1:]
        return text

    return PLACEHOLDER.sub(sub, template)
