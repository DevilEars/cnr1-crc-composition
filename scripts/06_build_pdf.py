"""Step 6: build paper/manuscript.pdf from the rendered paper/manuscript.md.

Pandoc (bundled in pypandoc-binary) converts the Markdown to Typst, and the Typst compiler
(bundled in the typst package) typesets it, so `uv sync --group paper` is all it needs.
"""

import pypandoc
import typst

from cnr1crc import ROOT

PAPER = ROOT / "paper"
AUTHOR = "De Villiers Neethling"


def main() -> None:
    md = PAPER / "manuscript.md"
    typ = PAPER / "manuscript.typ"
    body = pypandoc.convert_file(
        str(md),
        "typst",
        format="gfm+tex_math_dollars",
        extra_args=["--wrap=none"],
    )
    # Figure paths in the Markdown are relative to paper/; Typst resolves them from the
    # project root given below, so rewrite them as root-relative paths.
    body = body.replace('"../results/figures/', '"/results/figures/')
    # PDF metadata from the manuscript's own title line; no date, so that the same
    # manuscript always builds to the same bytes
    title = next(
        line[2:].replace("*", "")
        for line in md.read_text(encoding="utf-8").splitlines()
        if line.startswith("# ")
    )
    meta = f'#set document(title: "{title}", author: "{AUTHOR}", date: none)\n'
    template = (PAPER / "pdf-template.typ").read_text(encoding="utf-8")
    typ.write_text(template + meta + "\n" + body, encoding="utf-8")
    out = PAPER / "manuscript.pdf"
    typst.compile(str(typ), output=str(out), root=str(ROOT))
    typ.unlink()
    print(f"built {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
