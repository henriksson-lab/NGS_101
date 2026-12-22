#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H.parents[1]/"lib")]
from checks import Check
import nextera as nx
from chemdraw import revcomp
from chem import (BAG_DNA_CAPTURE_WRITTEN, BAG_RNA_CAPTURE_WRITTEN,
                  HYBRID_TSO_WRITTEN, CUSTOM_READ1_PRIMER,
                  P5_ADAPTER3, N701_PRIMER, protocol_graph)
c=Check(); c.section("hybrid BAG source transcription")
c("DNA capture oligo", BAG_DNA_CAPTURE_WRITTEN,
  "/5ACryd//iSp18/TGTGTTGGGTGTGTTTGG NBBBB KKKKKKKGKKKKKKKKNN")
c("RNA capture oligo", BAG_RNA_CAPTURE_WRITTEN,
  "/5ACryd//iSp18/TGTGTTGGGTGTGTTTGG DDDDDNNN T(30)")
c("hybrid template-switch oligo", HYBRID_TSO_WRITTEN,
  "AAGGCTCTTGACATGAAGGATAGrGrGrG")
c("Read1-Adapter3 custom sequencing primer", CUSTOM_READ1_PRIMER,
  "CGCTGTCCAAGGCTCTTGACACGAAGGATAG")
c("P5-Adapter3 final PCR primer", P5_ADAPTER3,
  "AATGATACGGCGACCACCGAGATCTACACCGCTGTCCAAGGCTCTTGACACGAAGGATAG")
c("N701 illustrative final PCR primer", N701_PRIMER,
  "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG")
graph = protocol_graph()
final_pool = graph.steps["pool_clean_eluates"]
column_groups = []
for eluate in final_pool.inputs:
    cleanup = graph.producer_of(eluate.material)
    tube_pool = graph.producer_of(cleanup.inputs[0].material)
    column_groups.append({port.material for port in tube_pool.inputs})
c("both final eluates trace to disjoint six-column tube pools",
  ([len(group) for group in column_groups], len(set.union(*column_groups))),
  ([6, 6], 12))
tagged = graph.materials["tagmented"].state
c("selected terminal fragment leaves the expected stagger beside the short partner",
  tagged.strands["Short mosaic-end partner"].col - tagged.strands["Tag-bearing strand"].end(),
  nx.TAGMENTATION_GAP)
c("round-three duplex sequence is retained through the tagmentation input",
  graph.materials["tagment_input"].state, graph.materials["amplified"].state)
library = graph.materials["library"].state
c("one finished strand starts with the printed P5-Adapter3 primer",
  library.top().startswith(P5_ADAPTER3), True)
c("the indexed library carries the opposite printed N701 arm and the transferred mosaic end",
  library.top().endswith(nx.ME_RC + revcomp(N701_PRIMER)), True)
c.report(exit_on_fail=True)
