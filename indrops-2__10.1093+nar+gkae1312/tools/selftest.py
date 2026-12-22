#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from checks import Check

c = Check()
graph = chem.protocol_graph()
for terminal, expected_r2 in (("ivt_loaded", "Random RT hexamer"),
                              ("ts_loading_prep", "Antisense transcript fragment")):
    plan = graph.sequencing[terminal]
    library = plan.library
    c(f"{terminal} has both fixed flow-cell termini",
      (library.top().startswith(chem.il.P5), library.top().endswith(chem.il.P7_RC)),
      (True, True))
    c(f"{terminal} read 1, i7 and read 2 entry intervals",
      tuple(chem.sp.locate(library, primer).reads_from for primer in plan.primers),
      ("Cell barcode 1", "Sample index", expected_r2))
c("Both published IVT handles recreate the complete Read 1 arm",
  tuple(chem.IVT_INDEX_FWD + handle.partition(chem.IVT_PE1_CORE)[2] for handle in
        (chem.IVT_HANDLE, chem.IVT_PROTOCOL_HANDLE)),
  (chem.TS_INDEX_FWD, chem.TS_INDEX_FWD))
c("IVT and TS first indexing copies use different physical substrates",
  tuple(binding.contacts[0].strand for binding in
        (graph.steps["ivt_pcr"].geometry, graph.steps["ts_pcr"].geometry)),
  ("barcode-bearing cDNA", "joined"))
c("The reported TS bead linker remains in the selected sequencing duplex",
  next(s.top for s in graph.sequencing["ts_loading_prep"].library if s.name == "Barcode linker"),
  "CATG")
c.report()
