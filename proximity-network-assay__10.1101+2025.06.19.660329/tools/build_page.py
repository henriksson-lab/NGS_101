#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import pna
from batch_page import render
from chemdraw import duplex_rows, panel

OUT = HERE.parent / "pna.html"

if __name__ == "__main__":
    title, amplicon, description = pna.PAPER_V1_REFERENCE
    references = (
        f'<details><summary>{title}</summary>',
        panel(duplex_rows(amplicon), caption=description),
        '</details>',
        *(f'<details><summary>{title}</summary>{markup}</details>'
          for title, markup in pna.LINK_TOPOLOGY_PANELS),
    )
    OUT.write_text(render(pna, compact_first_view=True, link_readout=True,
                          collapse_precursors=True, first_view=(("library", "stabilized"),),
                          supporting_sections=references), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
