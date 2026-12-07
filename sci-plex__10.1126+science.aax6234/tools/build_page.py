#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import sci_plex as P
from batch_page import render
OUT=H.parent/"sci-plex.html"
if __name__ == "__main__":
    page = render(
        P, compact_first_view=True, link_readout=True,
        first_view=(("library", "stored_pilot_pellet"),),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
