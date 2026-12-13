// Page and type settings for paper/manuscript.pdf (used by scripts/06_build_pdf.py).
// Document metadata (title, author, no date for byte-reproducible builds) is set by the build script.
#set page(paper: "a4", margin: (x: 2.2cm, y: 2.4cm), numbering: "1")
#set text(size: 10.5pt, lang: "en")
#set par(justify: true, leading: 0.6em)
#set heading(numbering: none)
#show heading.where(level: 1): set text(size: 16pt)
#show heading.where(level: 2): set text(size: 12.5pt)
#show heading.where(level: 3): set text(size: 11pt)
#show link: set text(fill: rgb("#1f4e9e"))
#set image(width: 100%)
