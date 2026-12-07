#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render
from chemdraw import panel

OUT = HERE.parent / "chec-seq.html"
adapter_reference = panel(
    chem.orsi_adapter_scene().rows(),
    caption="Orsi et al. Basic Protocol 3 supplies this adapter reference. The ChEC-seq study's adapter stock remains unassigned.",
)
OUT.write_text(render(
    chem, compact_first_view=True, link_readout=True, collapse_precursors=True,
    first_view=(("native_library", "recovered_chec"),),
    supporting_sections=(
        "<details><summary>Orsi adapter reference</summary>", adapter_reference, "</details>",
    ),
), encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
