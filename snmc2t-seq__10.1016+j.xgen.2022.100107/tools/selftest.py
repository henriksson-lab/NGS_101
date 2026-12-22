#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import snmc2t_seq as P
from checks import Check
c=Check();c.section("Published2022 modified oligo transcription")
c("dT30VN_4 DNA deoxyuridines",P.DT30VN,"AAGCAGUGGUAUCAACGCAGAGUACUTTTTTUTTTTTUTTTTTUTTTTTUTTTTTVN")
c("N6_2",P.N6,"AAGCAGUGGUAUCAACGCAGAGUACNNNNNN")
c("TSO_3 RNA/LNA tail",P.TSO,"AAGCAGUGGUAUCAACGCAGAGUGAAUrGrG+G")
c("ISPCR23_2 deoxyuridines",P.ISPCR23,"AAGCAGUGGUAUCAACGCAGAGU")
graph = P.protocol_graph()
plan = graph.sequencing["library"]
pcr_pool = graph.materials["library_amp"].state
c("Selected recorded RP-H is introduced with the column eluate",
  (graph.steps["recover_bs"].inputs[-1].material, plan.library.get("AD001 inline barcode").top),
  ("random_primer", "ATCACG"))
for strand in ("Genomic DNA-derived library", "RNA-derived library"):
    parts = pcr_pool.strands[strand].segs
    c(strand + " has the inherited fixed outer termini",
      (parts[0].top, parts[-1].top),
      ("AATGATACGGCGACCACCGAGATCTACAC", "ATCTCGTATGCCGTCTTCTGCTTG"))
site = P.sp.locate(plan.library, plan.primers[0])
c("A complete inherited Read 1 site reaches the selected inline barcode",
  (site.free5, site.reads_from), (0, "AD001 inline barcode"))
c("Both inherited index primer families retain the two known variable widths",
  tuple(tuple(len(order.segments[1]) for order in graph.materials[key].chemical_state)
        for key in ("pcr_forward", "pcr_reverse")), ((8, 10), (8, 10)))
c("Read 2 is declared with an open primer site",
  tuple(read.read for read in plan.unplaced_reads), ("Read 2",))
c.report()
