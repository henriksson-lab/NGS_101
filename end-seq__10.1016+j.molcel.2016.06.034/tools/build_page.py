#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import end_seq as M
from batch_page import render
OUT=H.parent/"end-seq.html"
if __name__ == "__main__":
    folds = "".join((
        '<details><summary>USER hairpin base-by-base references</summary>',
        M.A1_TOPOLOGY.folded_panel(
            "Adaptor 1 base by base: a 31-bp stem, an eight-base U-bearing loop and "
            "one terminal 3′ T ligation overhang. The two biotin-dT positions lie "
            "in the loop and appear as their underlying T bases."),
        M.A2_TOPOLOGY.folded_panel(
            "Adaptor 2 base by base: a 19-bp stem, a nine-base poly(dU) loop and one "
            "terminal 3′ T ligation overhang."),
        '</details>',
    ))
    OUT.write_text(render(M, compact_first_view=True, supporting_sections=(folds,),
                          link_readout=True, collapse_precursors=True,
                          first_view=(("library", "captured"),)),
                   encoding="utf-8")
    print(f"wrote {OUT}")
