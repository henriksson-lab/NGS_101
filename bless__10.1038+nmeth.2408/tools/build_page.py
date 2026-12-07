#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
from chemdraw import panel
OUT = HERE.parent / "bless.html"
folds = "".join((
    '<details><summary>Hairpin and initial linker-primer references</summary>',
    chem.PROXIMAL_TOPOLOGY.folded_panel(
        "Published L1 proximal adaptor: a 42-bp stem surrounding the seven-base loop. "
        "The internal biotin-dT lies in that loop and is retained in the selectable adaptor."),
    chem.DISTAL_TOPOLOGY.folded_panel(
        "Published L3 distal adaptor: the same 42-bp stem and seven-base loop with its "
        "distinct terminal barcode. Both drawings retain the complete ordered sequence."),
))
pcr_detail = panel(chem.released_pcr_geometry().rows(),
                   caption="P1 and P3 on the paired region retained after I-SceI release.")
page = render(chem, compact_first_view=True, link_readout=True,
              first_view=(("library_library", "proximal_labelled"),),
              supporting_sections=(folds + pcr_detail + '</details>',))
OUT.write_text(page, encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
