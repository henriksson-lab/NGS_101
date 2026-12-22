#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import tail_seq as M
from build_page import render
from checks import Check, Source, have
from storage import data_root
from chemdraw import revcomp
from presentation_audit import Presentation, sequencing_end_problems
from readout_order import early_output_views
c=Check();c("tail-facing read is long",M.READ_LENGTHS["Read 2"],251)
geo=Source(data_root()/"sources"/H.parent.name/"geo_GSM1242324_self_full.txt",
           "GEO GSM1242324 SOFT text: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1242324&targ=self&form=text&view=full")
if have(c,geo,label="GEO protocol transcription"):
    t=geo.path.read_text(encoding="utf-8",errors="replace")
    lib={s.name:s for s in M.FINAL_LIBRARY}
    c("GEO prints read-2 delimiter GTCAG","delimiter sequence (‘GTCAG’ as in the direction of read 2)" in t,True)
    c("modelled delimiter is GTCAG in read-2 direction",revcomp(lib["3′-adapter delimiter"].top),"GTCAG")
    c("GEO: degenerate 3′-adapter bases at read-2 cycles 1-15","1st to 15th cycle in read 2 (degenerate bases in 3′ adapter)" in t,True)
    c("modelled degenerate window is 15 nt",len(lib["3′-adapter degenerate bases"].top),15)
    c("GEO read 1 is 51 nt","full read 1 sequences which are 51 nt long" in t,True)
    c("modelled read 1 is 51 nt",M.READ_LENGTHS["Read 1"],51)
    c("GEO order: Ribo-zero, 3′ adapter, RNase T1, streptavidin, PNK, 500-1000 nt gel, 5′ adapter, RT, PCR",
      "depleted of rRNA by using Ribo-zero kit (Epicentre, MRZH11124), ligated to 3′ adapter and partially digested by RNase T1" in t and "gel purified in the range of 500 – 1000 nucleotides. The purified RNAs were ligated to 5′ adapter" in t,True)
graph = M.protocol_graph()
tagged = graph.materials["tagged"].state.strands["rna"]
terminal = graph.materials["captured"].state.strands["rna"]
dual = graph.materials["dual_adapter"].state.strands["rna"]
c("terminal selection leaves the original downstream RNA–adapter connection",
  terminal.segs, tagged.segs[1:])
c("5′ ligation retains the captured native terminus and its blocked adapter",
  (dual.segs[1:], dual.mod3), (terminal.segs, "ddC"))
c("sequencing draws the control stocks outside the sample duplex",
  [key if kind == "strand" else kind for kind, key in graph.materials["library"].state.order],
  ["top", "bottom", "blank", "phix_library", "blank", "poly_a_controls"])
page = render()
presentation = Presentation()
presentation.feed(page)
presentation.close()
c("Open production ends at the retained sample and control pool",
  [(diagram["sequencing_endpoint"], diagram["groups"][-1]["label"])
   for _, diagram in presentation.open_workflows()],
  [("true", "Combine the sample library with the prepared PhiX and poly(A) controls")])
c("The open route supports both sample readout ends", sequencing_end_problems(page), [])
c("The readout follows the open production route", early_output_views(page), ())
c.report()
