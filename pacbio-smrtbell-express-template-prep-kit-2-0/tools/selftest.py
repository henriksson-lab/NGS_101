#!/usr/bin/env python3
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import smrtbell2 as M
from checks import Check, Source, have
from build_page import render
from presentation_audit import sequencing_end_problems
from readout_order import early_output_views
from storage import sources_root
c=Check(); c.section("SMRTbell Express 2.0 source transcription")
c("overhang removal", M.OVERHANG_REMOVAL, (37, 15))
c("damage repair", M.DAMAGE_REPAIR, (37, 30))
c("end prep", M.END_PREP_PROGRAM, ((20, 10), (65, 30)))
c("adapter ligation", M.LIGATION, (20, 60))
base = sources_root() / H.parent.name
sds = Source(base / "SDS-SMRTbell-Express-Template-Prep-Kit-2.0.pdf.txt", "PacBio 101-692-200 Rev01")
if have(c, sds, label="2018 original Express 2.0 stock table"):
    text = sds.path.read_text()
    for reagent, stock in (("Overhang Adapter v3", M.ADAPTER_STOCK), ("Sequencing Primer v4", M.PRIMER_STOCK)):
        match = re.search(reagent + r"\s+(\d{3}-\d{3}-\d{3})", text)
        c(reagent + " exact stock", match[1] if match else None, stock)
training = Source(base / "SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf.txt",
                  "PacBio 101-742-600 Version 04, slide 14")
if have(c, training, label="original comparison showing Sequencing Primer v4"):
    words = re.sub(r"\s+", "", training.path.read_text())
    c("named comparison primer is printed in the original sequence drawing", M.PRIMER_V4.top in words, True)
graph = M.protocol_graph()
c("The transcribed barcoded loop has 27 bases with a unique Primer v4 contact",
  (len(M.BARCODED_REFERENCE_LOOP), M.BARCODED_REFERENCE_LOOP.count(M.PRIMER_SITE.top)),
  (27, 1))
c("The same sample-specific calculated conditions feed primer annealing and polymerase binding",
  (graph.steps["calculate_sample_setup"].outputs,
   tuple(graph.steps[step].inputs[-1].material for step in ("anneal_primer", "bind_polymerase"))),
  (("calculated_sample_setup",), ("calculated_sample_setup", "calculated_sample_setup")))
c("input QC measures a separate dilution and leaves the concentrated DNA for end preparation",
  [(item.material, item.role.value) for item in graph.steps["remove_overhangs"].inputs
   if item.material in {"concentrated_dna", "input_qc_measurement"}],
  [("concentrated_dna", "template"), ("input_qc_measurement", "condition")])
ligation = graph.steps["ligate"].geometry
c("The v3 adapter matches both explicitly assigned 3′ insert ends",
  (len(ligation.contact_pairs), ligation.cohesive_end_compatibility()), (2, True))
c("the actual acquired template retains both paired contact bases in one circuit",
  graph.sequencing["sequencing_complex"].library.top(),
  "T" + M.INSERT.top() + "A" + M.HAIRPIN + "T" + M.revcomp(M.INSERT.top()) + "A" + M.HAIRPIN)
page = render()
c("the visible workflow includes loading before the readout",
  ("Present the bound SMRTbell library for diffusion loading"
   in page.partition('<details><summary>Full preparation')[0], early_output_views(page)),
  (True, ()))
c("the closed readout passes the sequencing-ends gate with inferred standard hairpins",
  sequencing_end_problems(page), [])
c("the drawn hairpin loop is the 27-base loop printed in PacBio's barcoded designs",
  M.HAIRPIN[M.STEM:-M.STEM], M.BARCODED_REFERENCE_LOOP)
c.report()
