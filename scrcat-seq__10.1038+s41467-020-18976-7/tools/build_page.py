#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from multimodal_page import render
OUT=H.parent/"scrcat-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True,
                          first_view=(("size_selected_library", "end_capture_input"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
