#!/usr/bin/env python3
from pathlib import Path
import re,sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from checks import Check,Source,have
from storage import sources_root
import native_barcoding as M
c=Check()
s=Source(sources_root()/HERE.parent.name/"chemistry-technical-document.html.txt","ONT CHTD_500 v1 revAV; ref/MANIFEST.md")
if have(c,s):
 text="".join(s.path.read_text().split())
 c("source identity","CHTD_500_v1_revAV_24July2026" in text,True)
 c("source transcription LA_TOP", M.LA_TOP in text, True)
 c("source transcription NATIVE_ADAPTER_BOTTOM", M.NATIVE_ADAPTER_BOTTOM in text, True)
 for orientation, (left, right) in (("Forward", M.NB_FLANK_FORWARD),
                                     ("Reverse", M.NB_FLANK_REVERSE)):
  context = f"{orientation}sequence:5'-{left}-barcode-{right}-3'"
  c(f"source {orientation.lower()} native-barcode analysis context", context in text, True)
 for name,seq in M.NATIVE_BARCODES.items():
  c("source barcode row "+name, name+seq+M.revcomp(seq) in text, True)
graph = M.protocol_graph()
for step in ("barcode", "native_adapter_ligation"):
    c(f"{step} has a compatible selected cohesive contact",
      graph.steps[step].geometry.cohesive_end_compatibility(), True)
barcode = graph.materials["barcode_adapter"].state
c("The forward barcode arm ends in a single dT",
  barcode.strands["forward barcode"].segs[-1].top, "T")
c("The reverse barcode arm ends in the complementary six-base hook",
  barcode.strands["reverse barcode"].segs[-1].top, M.revcomp(M.LA_TOP[-6:]))
loaded = graph.materials["loaded_library"].state
sequenced = graph.sequencing["loaded_library"].library
c("Both published Native Adapter DNA termini are carried to loading",
  (sequenced.top().startswith(M.LA_TOP), sequenced.top().endswith(M.NATIVE_ADAPTER_BOTTOM)),
  (True, True))
c("Both orientations of the same barcode survive around the genomic insert",
  tuple(part.top for part in sequenced if part.feature == M.BARCODE_FEATURE),
  (M.NB01, M.revcomp(M.NB01)))
c("The library loaded through SpotON is the recovered ligation product",
  loaded is graph.materials["library"].state, True)
c("The loading dilution receives the post-Qubit aliquot and Elution Buffer",
  tuple(port.material for port in graph.steps["adjust_loading_volume"].inputs),
  ("loading_aliquot", "loading_elution_buffer"))
c.report()
