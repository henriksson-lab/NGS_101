#!/usr/bin/env python3
import runpy
from pathlib import Path
HERE=Path(__file__).resolve().parent
runpy.run_path(str(HERE.parents[1]/"split-seq__10.1126+science.aam8999"/"tools"/"selftest.py"),run_name="__main__")

import microsplit_graph as M
import seqprimers as sp
from checks import Check

check = Check()
graph = M.protocol_graph()
plan = graph.sequencing["selected_library"]
identifier_cycles = [
    (span.feature.id, span.cycle_start, span.cycle_end)
    for span in sp.feature_spans(plan.library, plan.primers, {"Read 2": 86})
]
check("Reference Read 2 includes the barcode linkers between identifier windows",
      identifier_cycles, [("umi", 1, 10), ("cell_barcode_round3", 11, 18),
                          ("cell_barcode_round2", 49, 56), ("cell_barcode_round1", 79, 86)])
fragment = graph.materials["fragmented_cdna"].state
amplified = graph.materials["amplified_cdna"].state
check("The selected fragment retains the sequenced barcode and UMI regions",
      [part.feature for part in fragment.strands["top"].segs if part.feature],
      [part.feature for part in amplified if part.feature])
check.report()
