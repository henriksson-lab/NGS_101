#!/usr/bin/env python3
# Molecular topology, source coverage and sequencing readiness are construction invariants.
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import pna
from build_page import render
from checks import Check, Source, have
from presentation_audit import sequencing_end_problems, split_graph_flows
from storage import sources_root

check = Check()
graph = pna.protocol_graph()
check("The sequenced library retains the purified PCR molecule after QC and dilution",
      graph.materials["library"].state is graph.materials["cleaned_library"].state, True)
manual = Source(sources_root() / HERE.parent.name /
                "um002-user-manual-pixelgen-proxiome-kit-v2-cell-surface-v1.00.pdf.txt",
                "Pixelgen UM002 v1.00 Table A6")
if have(check, manual):
    table = " ".join(manual.path.read_text().split("Table A6. List", 1)[1].split())
    check("The displayed Primer 1 windows match the documented order",
          ("Primer 1 " + " ".join(pna.PRIMER1_INDEX_WINDOWS)) in table, True)
page = render()
check("The finished-library cleanup and handling precede the readout",
      page.index("Dilute the retained library for sequencing") < page.index('id="sequencing-readout"'), True)
check("The production route is connected",
      split_graph_flows(page), [])
check("The inferred vendor ends satisfy the library-end gate",
      sequencing_end_problems(page), [])
check("The inferred standard dual-index ends sum to 269 bp, not the manual's 271",
      len(pna.FINAL_LIBRARY.top()), 269)
check.report()
