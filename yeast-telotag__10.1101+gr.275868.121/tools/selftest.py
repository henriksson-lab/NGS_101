#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telotag as M
from checks import Check,run_common
c=Check(); c.section("TeloTag source transcription"); c("published TeloTag core",M.TELOTAG_CORE,"CAGTCTACACATATTCTCTG"); c("five published primer variants",tuple(p[-3:] for p in M.TELOTAG_PRIMERS),("TTT","CAC","ACA","CCA","ACC")); c("printed oligo(dT) lengths",tuple(len(p)-len(M.TELOTAG_CORE)-(0 if i==0 else 3) for i,p in enumerate(M.TELOTAG_PRIMERS)),(35,36,36,36,36))
c.section("Native barcode and loading handoff")
graph = M.protocol_graph()
c("TeloTag anneals after the reported heat treatment to the retained tailed DNA",
  (graph.steps["heat_treat_tailed_dna"].inputs[0].material, graph.steps["anneal_telotag"].inputs[0].material,
   graph.materials["heated_polya_tailed"].state is graph.materials["polya_tailed"].state),
  ("polya_tailed", "heated_polya_tailed", True))
c("The primer anneals with its original order before the separate fill-in state",
  ("".join(seg.top for seg in graph.materials["tag_annealed"].state.strands["annealed tag"].segs),
   graph.steps["fill_telotag"].inputs[0].material), (M.TELOTAG_PRIMERS[0], "tag_annealed"))
c("XS precipitation retains the same tagged DNA in the long-enriched pellet",
  graph.materials["sre_pellet"].state is graph.materials["tag_cleaned"].state, True)
c("XS elution carries the retained pellet sequence to kit end preparation",
  graph.materials["size_selected"].state is graph.materials["sre_pellet"].state, True)
barcode = graph.materials["native_barcodes"].state
c("RevV barcode donor has the source-facing 3′ dT",
  barcode.strands["adapter"].segs[-1].top, "T")
retained = graph.materials["sequencing_library"].state
top = retained.strands["native-barcoded gDNA"].segs
c("TeloTag core survives both end ligations",
  M.revcomp(M.TELOTAG_CORE) in [seg.top for seg in top], True)
c("Both barcode contact bases remain in the loaded duplex",
  tuple(seg.top for seg in top if seg.name in ("left paired barcode 3′ dT", "top 3-prime dA")),
  ("T", "A"))
c("The graph presents the same molecules at the loaded sequencer",
  graph.materials["loaded_gridion"].state is retained, True)
c("The read plan is assigned to the loaded GridION material",
  tuple(graph.sequencing), ("loaded_gridion",))
run_common(c)
c.report()
