#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import ntt_seq as P
from checks import Check
c=Check();c.section("NTT-seq source transcription")
c("MEDSA_1",P.MEDSA1,"TCGTCGGCAGCGTCGGATTGCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG")
c("MEDSB",P.MEDSB,"GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG")
c("custom primers",(P.CUSTOM_R1,P.CUSTOM_I5),("GCGATCGAGGACGGCAGATGTGTATAAGAGACAG","CTGTCTCTTATACACATCTGCCGTCCTCGATCGC"))
graph=P.protocol_graph()
c("Sample indexing consumes the SPRI-retained chromatin material",
  graph.steps["library_pcr"].inputs[0].material, "spri_cleanup_retained")
c("Chromatin DNA passes through GEM recovery, SILANE and SPRIselect in order",
  [graph.steps[key].inputs[0].material for key in ("recover_gems", "silane_cleanup", "spri_cleanup")],
  ["cell_barcoded", "recover_gems_retained", "silane_cleanup_retained"])
c.report()
