#!/usr/bin/env python3
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from build_page import render
from checks import Check, Source, have
from pcr import PrimerExtension
from presentation_audit import placeholder_outputs, sequencing_end_problems
from storage import sources_root
import chem as M

c = Check()
graph = M.protocol_graph()
root = sources_root()
source = Source(root / HERE.parent.name / "s41467-019-11049-4_PMC6635368.xml.txt",
                "Published RAGE Methods, targeted capture and demultiplexing")
if have(c, source):
    text = "".join(source.path.read_text().split())
    c("Source R1 and TSO primer transcriptions", [p in text for p in (M.R1_PRIMER, M.TSO_PRIMER)],
      [True, True])

vendor = Source(root / HERE.parent.name / "scg_CG000108_AssayConfiguration_SC3v2.pdf.txt",
                "Original 10x CG000108 Rev A Figure 4")
if have(c, vendor):
    figure = vendor.path.read_text().split("Protocol 3.5 – Sample Index PCR")[1].split("Fig. 4.")[0]
    oligos = ["".join(order.split("-")) for order in re.findall(r"5’-(.*?)-3’", figure)]
    c("Chromium v2 SI-PCR transcribes both legacy primer orders",
      oligos[:2], [M.SI_FORWARD.top(), M.SI_REVERSE.top()])
    c("Chromium v2 expression ending agrees with original complete structure",
      oligos[2].replace("cDNA_Insert", "X" * 24), M.SHORT_LIBRARY.top().upper())

mid_recovered = graph.materials["mid_capture_cleanup_kept"]
final_recovered = graph.materials["post_capture_cleanup_kept"]
c("The second capture takes the purified first-round PCR output",
  (graph.steps["capture2"].inputs[0].material,
   mid_recovered.state is graph.materials["post_capture1_pcr_product"].state),
  (mid_recovered.id, True))
c("ONT end preparation takes the purified second-round PCR output",
  (graph.steps["lsk108_end_prepare"].inputs[0].material,
   final_recovered.state is graph.materials["post_capture2_pcr_product"].state),
  (final_recovered.id, True))

adapter, receiver = graph.steps["ligate_motor"].geometry.scenes
end = adapter.ligation_ends[0]
tail = adapter.strands[end.strand].segs[-1]
c("Matched historical kit supports one inferred 3′ dT donor end",
  (end.polarity, tail.top, tail.inferred), ("3-prime", "T", True))
c("AMX receives purified dA-tailed material",
  (graph.steps["ligate_motor"].inputs[0].material, len(receiver.ligation_ends)),
  ("lsk108_end_cleanup_kept", 2))
joined = graph.materials["lsk108_ligated"].state
far_end = joined.strands["top"].span("opposite cDNA dA")[0]
c("The opposite 3′ dA pairs with the second adapter dT",
  joined.strands["bottom"].cells().get(far_end, ("",))[0], "T")
c("The known compatible entry joins the inferred adapter dT and recipient dA",
  joined.strands["top"].span("inferred adapter-derived dT")[0],
  joined.strands["bottom"].span("recipient dA")[0])

loading_mix = graph.materials["lsk108_loading_mix"]
c("The matching kit loading mix carries the same recovered AMX1D library to the flow cell",
  (tuple(port.material for port in graph.steps["load_nanopore"].inputs),
   tuple(port.material for port in graph.steps["complete_lsk108_priming"].inputs),
   loading_mix.state is graph.materials["long_library_kept"].state,
   graph.materials["long_loaded"].state is loading_mix.state),
  ((loading_mix.id, "lsk108_primed"), ("lsk108_first_primed", "lsk108_second_flush"), True, True))

_, reverse = graph.steps["expression_index_pcr"].geometry.bindings()
first = reverse.product()
second = PrimerExtension(first, M.SI_FORWARD, 13, statement="Reciprocal v2 copy").product()
c("Actual ligated expression template generates both final arms after reciprocal copying",
  PrimerExtension.matches_reference(second, M.SHORT_LIBRARY), True)
c("Expression cleanup and loading retain the same indexed library",
  [graph.materials[key].state.top() for key in ("expression_indexed", "expression_library", "expression_loaded")],
  [M.SHORT_LIBRARY.top()] * 3)
rendered = render()
c("All retained visible outputs carry known sequence", placeholder_outputs(rendered), [])
c("The drawn long-read interval has known ends; only the undisclosed motors stay placeholder rows",
  (sequencing_end_problems(rendered), [s for s in graph.materials["long_loaded"].state.strands
                                       if s in ("motor body", "distal motor")]),
  ([], ["motor body", "distal motor"]))
c("The sequenced interval begins at the inferred AATGT start and read-supported AMX arm and ends at the cDNA dA",
  tuple(seg.top for seg in (*M.LONG_LIBRARY.segments[:3], M.LONG_LIBRARY.segments[-1])),
  ("AATGT", M.AMX_ARM, "T", "A"))
c.report()
