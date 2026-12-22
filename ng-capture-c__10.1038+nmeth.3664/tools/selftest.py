#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check
import chem as M
c=Check()
c.section("NG Capture-C published workbook transcription")
c("Hba-1 probe, workbook oligo sheet row94",M.HBA_PROBE,"GATCCATGGTAGCACAGGGCAGCTAAGATGCAAGTCTGAAGGAGGAGTCTGGCGAGCTGCTCCTGCAGTTCCCTGGACCCAGAAGGATGAGCTAGCAGATTCACTTGAGCCAAAGGATTC")
graph = M.protocol_graph()
plan = graph.sequencing["sequencing_library"]
c("Initial indexing and both capture PCRs retain the same fixed ends",
  tuple((graph.materials[key].state.top().startswith(M.P5[:-4]),
         graph.materials[key].state.top().endswith(M.revcomp(M.P7)))
        for key in ("indexed_library", "capture_round1_amplified",
                    "capture_round2_amplified", "sequencing_library")),
  ((True, True), (True, True), (True, True), (True, True)))
sites = tuple(M.sp.locate(plan.library, primer) for primer in plan.primers)
c("Both sequencing contacts face inward from opposite ends",
  tuple((site.strand, site.free5) if site else None for site in sites),
  (("bottom", 0), ("top", 0)))
c("Only the two reported biological read roles are assigned",
  plan.acquired_roles, ("Read 1", "Read 2"))
c.report()
