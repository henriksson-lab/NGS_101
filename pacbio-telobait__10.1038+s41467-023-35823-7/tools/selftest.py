#!/usr/bin/env python3
from pathlib import Path
import sys
from xml.etree import ElementTree
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telobait as M
from checks import Check,Source,have,run_common
from build_page import render
from presentation_audit import measure, sequencing_end_problems
from storage import sources_root
c = Check()
c.section("TeloBait source choices")
c("six terminal phases", M.R_PHASES, ("CCCTAA", "ACCCTA", "AACCCT", "TAACCC", "CTAACC", "CCTAAC"))
c("F01 contains EcoRI", "GAATTC" in M.F01, True)
c("capture/release workflow", M.CAPTURE.steps(),
  ("bind 3′ biotin-tagged molecules", "wash away untagged DNA", "release with EcoRI"))
g = M.protocol_graph()
library = g.materials["library"]
c("Telomere tagging receives the retained quantified genomic DNA aliquot",
  (g.steps["measure_input_qc"].inputs[0].material,
   tuple(port.material for port in g.steps["select_telobait_input"].inputs),
   g.steps["ligate_telobait"].inputs[0].material),
  ("genomic_dna_qc_sample", ("genomic_dna_stock", "genomic_dna_concentration"), "telobait_input_dna"))
c("The bound closed template persists through the recorded sequencing handoff",
  (g.steps["load_smrt_template"].inputs[0].material,
   library.chemical_state is g.materials["bound_library"].chemical_state), ("bound_library", True))
c("EcoRI release has a 5′ overhang on the R strand",
  M.RELEASED.strands["bottom"].segs[0].top, "AATT")
c("Figure 1a AATT comes from the released EcoRI strand",
  M.INSERT.top(), M.RELEASED_INSERT.top() + M.revcomp(M.ECORI.overhang))
paired = g.materials["paired_ecori_end"].state
top = paired.strands["top"]
bottom = paired.strands["bottom"]
c("The inferred F-strand fill pairs in register with the retained R-strand extension",
  (top.segs[-1].top, bottom.segs[0].top, top.span(M.ECORI_FILL.name)),
  ("AATT", M.ECORI.overhang, bottom.span(M.ECORI_FILL.name + "'")))
c("EcoRI acts on the washed gap-filled beads",
  (g.steps["wash_gap_fill"].inputs[0].material, g.steps["release"].inputs[0].material),
  ("gap_filled", "washed_gap_fill"))
c("The on-bead fill uses washed captured DNA and a separate dNTP input",
  [(port.material, port.role.value) for port in g.steps["gap_fill"].inputs],
  [("equilibrated_capture", "template"), ("fill_polymerase", "catalyst"),
   ("fill_dntp", "nucleotide supply"), ("fill_condition", "condition")])
c("Figure S3 consensus tail agrees with the representative insert",
  M.INSERT.top()[-len(M.FIGURE_S3_TAIL):], M.FIGURE_S3_TAIL)
c("The complete illustrative telomere repeat window survives release",
  M._TELOMERE.top, M.END.duplex + M.END.overhang)
c("The sequencing plan tracks the production circuit",
  g.sequencing["library"].library.top(), library.chemical_state.pass_sequence)
primer_view = M.v4_primer_reference()
c("Vendor V4 primer is shown in its printed order",
  primer_view.strands["candidate primer"].segs[0].top, "AACGGAGGAGGAGGA")
c("The Sequel V4 candidate pairs to a calculated window",
  primer_view.strands["candidate hairpin window"].segs[0].top, "TCCTCCTCCTCCGTT")
c("Analytical orientation ends with the illustrated capture arm after the repeats",
  [segment.name for segment in M.telomap_orientation().strands["oriented insert"].segs],
  ["subtelomere", "telomere", "telobait prefix", "8-nt telobait barcode",
   "telobait arm to EcoRI cut"])
preview = render()
c("The published consensus is scoped separately from the physical WI38 library",
  (M.SUPPLEMENT_URL in preview, "<strong>AATT</strong>" in preview,
   "the example’s sample and run unassigned" in preview), (True, True, True))
c("The run summary is distinct from the archive label and the inferred V4 primer",
  ("8,008,939 sequencing ZMWs" in preview, "them Sequel" in preview,
   "the model draws V4 because both WI38 runs are archived as Sequel" in preview), (True, True, True))
for index, (experiment, accession, _, expected_spots) in enumerate(M.WI38_EXPERIMENTS, start=1):
    package = Source(sources_root() / HERE.parent.name / f"ncbi_{experiment}_{accession}.xml",
                     f"NCBI native WI38 replicate {index}")
    if have(c, package):
        run = ElementTree.parse(package.path).find(f".//RUN[@accession='{accession}']")
        originals = [entry.get("filename") for entry in run.findall("SRAFiles/SRAFile")
                     if entry.get("supertype") == "Original"]
        c(f"WI38 replicate {index} spot count and original BAM agree with the matched package",
          (int(run.find("Statistics").get("nspots")), originals),
          (expected_spots, [f"m54164Ue_210707_030925_WI38_1_{index}.bam"]))
c("Every visible production output contains real DNA", measure(preview)["visible_placeholder_outputs"], [])
c("Inferred standard hairpins resolve both closed-template junctions",
  sequencing_end_problems(preview), [])
run_common(c)
c.report()
