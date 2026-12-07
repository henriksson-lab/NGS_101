#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import direct_seq as P
from multimodal_page import render
OUT=H.parent/"direct-seq.html"
if __name__ == "__main__":
    page = render(P)
    heading = "<h2>Gene-expression library</h2>"
    page = page.replace(heading, '<h2 id="host-expression-readout">Gene-expression library</h2>', 1)
    page = page.replace('<h2>Reaction workflow</h2>',
                        '<p><a href="#host-expression-readout">Host gene-expression readout</a></p>'
                        '<h2>Reaction workflow</h2>', 1)
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
