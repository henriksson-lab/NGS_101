from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from batch_page import render
OUT=H.parent/"prox-seq.html"


if __name__ == "__main__":
    page = render(
        chem, compact_first_view=True, link_readout=True,
        first_view=(
            ('indexed_cleanup_out', 'hybrid'),
        ),
    )
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}")
