#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import invadeseq as M
from multimodal_page import render

OUT = HERE.parent / "invadeseq.html"


def render_page() -> str:
    return render(
        M, compact_first_view=True, readout_first=True,
        first_view=(("gex_final_cleanup_clean", "host_aliquot"),),
    )


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
