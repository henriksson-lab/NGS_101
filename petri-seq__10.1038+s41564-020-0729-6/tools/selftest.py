#!/usr/bin/env python3
"""Import-time validation for the PETRI-seq construction model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import petri_seq
import seqprimers as sp
from checks import Check

check = Check()
plan = petri_seq.protocol_graph().sequencing["library"]
read1_identifiers = [
    (span.segment, span.cycle_start, span.cycle_end)
    for span in sp.feature_spans(plan.library, plan.primers, plan.read_lengths)
    if span.read == "Read 1"
]
check("Read 1 contains the UMI and all three cell barcode regions",
      read1_identifiers, [("UMI", 1, 7), ("barcode 3", 8, 14),
                          ("barcode 2", 30, 36), ("barcode 1", 51, 57)])
check.report()
