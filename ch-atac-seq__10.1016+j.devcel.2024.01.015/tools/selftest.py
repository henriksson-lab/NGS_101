#!/usr/bin/env python3
"""Checks only the external sequence boundaries used by the CH-ATAC model."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import ch_atac as C
from build_page import render
from checks import Check
from presentation_audit import placeholder_outputs, sequencing_end_problems

c = Check()
c.section("CH-ATAC source boundaries")
c("CH-ATAC HY barcode 1", C.HY_BARCODE, "TTCTCGCATG")
c("CH-ATAC Tn5 barcode 1", C.TN5_BARCODE, "TCCTACCAGT")
c("CH-ATAC MGI P7 index 1", C.I7_OLIGO_INDEX, "TAGGTCCGAT")
c("MGI P5", C.MGI_P5, "GAACGACATGGCTACGATCCGACTT")
c("MGI P7", C.MGI_P7, "TGTGAGCCAAGGAGTTGTTGTCTTC")
graph = C.protocol_graph()
linear = graph.materials["cleaned_linear_library"].state
circle = graph.materials["mgi_circle"].state
repeat = graph.materials["dnb_library"].state.strands["DNB copy"]
c("circle joins the tracked P7-derived end to the phosphorylated P5 side",
  (circle.linear, circle.closure_left, circle.closure_right),
  (linear, linear.segments[-1].name, linear.segments[0].name))
one_unit = tuple(segment.top for segment in repeat.segs[1:-2])
expected = tuple(segment.top for segment in C.complement_segments(linear.segments))
c("the interior DNB interval is one full complementary traversal", one_unit, expected)
c("the following repeat starts with the complement of the circle's final segment",
  repeat.segs[-2].top, C.revcomp(linear.segments[-1].top))
c("the DNB window does not assert molecule termini",
  (repeat.segs[0].is_role_token(), repeat.segs[-1].is_role_token()), (True, True))
c("the phosphorylated source P5 arm reaches circularization through the measured library pool",
  (graph.materials["mgi_p5_primer"].state.strands["p5_primer"].mod5,
   graph.steps["circularize_mgi"].inputs[0].material,
   graph.materials["linear_library_for_mgi"].state is linear),
  ("P", "linear_library_for_mgi", True))
c("the constructed repeat continues into the loaded DNBSEQ-T7 template",
  graph.materials["loaded_dnb_library"].state is graph.materials["dnb_library"].state, True)
plan = graph.sequencing["loaded_dnb_library"]
c("the reported acquisition retains both reads without substituting Nextera contacts",
  (plan.acquired_roles, dict(plan.read_lengths), plan.primers),
  (("Read 1", "Read 2"), {"Read 1": 100, "Read 2": 100}, ()))
c("The 2021 MGI standard R1 would enter 33 bases before HY and R2 has no exact site",
  C.compare_standard_mgi(circle), (C.nx.READ1_PRIMER, False))
c("The conditional read schedule preserves both dark windows and the acquired extent",
  [interval for interval, _ in C.read1_layout()],
  ["1–10", "11–33", "34–43", "44–62", "63–100"])
markup = render()
c("The retained tagged end and capture window survive the open handoffs",
  (graph.materials["hy_well_a"].state is graph.materials["tagged_a"].state,
   graph.materials["pcr_well_a"].state is graph.materials["hy_captured_a"].state,
   placeholder_outputs(markup)), (True, True, []))
c("The mouse benchmark annotation limits the scoped processed evidence",
  all(text in markup for text in (C.MOUSE_BENCHMARK_DATA, "processed mouse 3T3 fragment intervals",
                                  "96 Tn5, 384 HY and 32 PCR")), True)
c("The visible candidate cycle map keeps the internal-read boundary hold",
  sequencing_end_problems(markup),
  ["INFERRED — complementary repeat interval crossing the proposed P5-strand circle closure: "
   "the repeat template needs source-supported read boundaries within the repeat"])
c.report()
