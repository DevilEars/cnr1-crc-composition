"""Every committed figure is the width the PDF places it at.

`paper/pdf-template.typ` sets `image(width: 100%)`, so the PDF scales each figure to
the text block. A figure authored at any other width is silently enlarged or shrunk,
and its text renders larger or smaller than every other figure's. Authoring them all
at `plots.FIG_WIDTH_IN` makes that scale factor exactly 1; this test fails if a figure
departs from it, which is the only thing standing between a new figure and the same
defect.
"""

from pathlib import Path

import pytest
from PIL import Image

from cnr1crc.plots import FIG_WIDTH_IN

FIGURES = sorted(Path("results/figures").glob("*.png"))


def test_some_figures_exist():
    """Guard against the parametrised test passing because it found nothing."""
    assert FIGURES, "no figures in results/figures; run `make figures`"


@pytest.mark.parametrize("path", FIGURES, ids=lambda p: p.name)
def test_figure_is_the_page_width(path: Path):
    with Image.open(path) as im:
        width_px, _ = im.size
        dpi = im.info.get("dpi", (None,))[0]
    assert dpi, f"{path.name} has no DPI; matplotlib should write it"
    inches = width_px / dpi
    assert inches == pytest.approx(FIG_WIDTH_IN, abs=0.01), (
        f"{path.name} is {inches:.3f} in wide, not {FIG_WIDTH_IN} in. The PDF scales "
        f"every figure to the text block, so this one's text would render "
        f"{FIG_WIDTH_IN / inches:.2f}x the size of the others. Author it with "
        f"figsize=(FIG_WIDTH_IN, ...) in src/cnr1crc/plots.py and rerun `make figures`."
    )
