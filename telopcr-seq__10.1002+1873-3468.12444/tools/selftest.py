#!/usr/bin/env python3
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from build_page import render
from checks import Check, Source, have, run_common
from presentation_audit import measure, placeholder_outputs, sequencing_end_problems, split_graph_flows
from storage import sources_root
import telopcr as M

check = Check()
check.section("TeloPCR-seq source transcription")
check("S. pombe repeat", M.END.repeat, "GGTTACA")
check("published terminal anchor", M.ANCHOR, "AGGGTTAATAAGCGGCCGCGTCG")
check("published anchor PCR primer", M.ANCHOR_PCR_PRIMER, "CGACGCGGCCGCTTATTAACCCT")
supplement = Source(sources_root() / HERE.parent.name / "NIHMS869265-supplement-Supplemental_Materials.pdf.txt",
                    "Final Bennett et al. Supplemental Document 1, p. 3")
pham = Source(sources_root() / HERE.parent.name / "pham-2016-s00438-016-1167-2-vor.pdf.txt",
              "Pham et al., published p. 1495")
if have(check, pham, label="period T-overhang comparator"):
    check("The complete comparator 5′-phosphorylated order agrees with Pham et al.",
          "p" + M.PERIOD_OVERHANG_CAP.sequence in re.sub(r"\s+", "", pham.path.read_text()), True)
reference = M.period_overhang_reference()
check("Only the expected C2 site is paired on the historical overhang cap",
      (reference.strands["primer"].segs[0].top, M.PERIOD_OVERHANG_CAP.overhang_3),
      (M.C2_CONTACT, "T"))
if have(check, supplement, label="final cloned subtelomere reference"):
    lines = supplement.path.read_text().split("Centromere !", 1)[1].split("-3’", 1)[0]
    reference = "".join(re.findall(r"[ACGT]+", lines))
    start1 = reference.find(M.SUBTELOMERIC_PRIMER_1)
    start2 = reference.find(M.SUBTELOMERIC_PRIMER_2)
    check("the printed 3′ end of primer 1 abuts the repeat boundary",
          reference.endswith(M.SUBTELOMERIC_PRIMER_1), True)
    check("the two printed primer 3′ ends are separated by 140 bases",
          start1 + len(M.SUBTELOMERIC_PRIMER_1) - start2 - len(M.SUBTELOMERIC_PRIMER_2), 140)
graph = M.protocol_graph()
for cleanup, downstream in (("recover_end_repair", "a_tail"),
                            ("recover_a_tailed", "ligate_hairpins"),
                            ("recover_circles", "sample_library_qc")):
    check(f"{downstream} receives the recovered bead eluate",
          (graph.steps[cleanup].inputs[-1].material, graph.steps[downstream].inputs[0].material),
          (f"{cleanup}_elution_buffer", f"{cleanup}_eluate"))
geometry = graph.steps["telomere_pcr"].geometry
check("both primer contacts are assigned on the selected reference strands",
      [(contact.strand, contact.anneal_nt) for contact in geometry.contacts],
      [("G-rich strand", len(M.ANCHOR)), ("C-rich strand", len(M.SUBTELOMERIC_PRIMER_1))])
check("the reference primer and polymerase handoffs connect to native acquisition",
      ([port.material for port in graph.steps["bind_rs_polymerase"].inputs],
       graph.steps["submit_pacbio_rs"].inputs[0].material),
      (["primed_library", "pacbio_rs_polymerase", "rs_binding_conditions"], "bound_library"))
check("Only the reserved material goes to library quality control",
      (graph.steps["measure_library_qc"].inputs[0].material,
       graph.steps["anneal_rs_primer"].inputs[0].material),
      ("recovered_circle_qc", "recovered_circle_stock"))
check("The conditional calculator carries the QC information into annealing",
      (graph.steps["calculate_rs_binding_setup"].inputs[0].material,
       graph.steps["anneal_rs_primer"].inputs[-1].material),
      ("rs_library_measurements", "rs_binding_conditions"))
produced = graph.materials["library"]
submitted = graph.materials["submitted_library"]
circle = submitted.chemical_state
check("both conditional A/T seam pairs remain through the closed readout",
      (tuple(part.top for part in (circle.insert.segments[0], circle.insert.segments[-1])),
       produced.state, graph.sequencing["submitted_library"].library.top()),
      (("T", "A"), submitted.state, circle.pass_sequence))
archive = Source(sources_root() / HERE.parent.name / "ncbi_SRX611331_experiment.xml",
                 "Exact NCBI SRA SRX611331 experiment package")
if have(check, archive):
    package = ElementTree.parse(archive.path)
    run = package.find(f".//RUN[@accession='{M.ARCHIVE_SAMPLE}']")
    statistics = run.find("./Statistics/Read")
    check("the archive records day-1 Taq with one variable-length stored field",
          (package.findtext(".//LIBRARY_NAME"), run.get("alias"), int(statistics.get("count")),
           float(statistics.get("average")), float(statistics.get("stdev"))),
          ("WT01_Taq", "WT01_Taq.fastq", M.ARCHIVE_SPOTS, M.ARCHIVE_MEAN_LENGTH, 56.32))
page = render()
check("the visible production sequence and continuity gates pass",
      (placeholder_outputs(page), split_graph_flows(page)), ([], []))
check("the open workflow reaches the PacBio RS acquisition handoff",
      measure(page)["visible_workflow_routes"][-1]["end"], "submitted_library")
check("the closed readout passes the sequencing-ends gate with the inferred standard hairpins",
      sequencing_end_problems(page), [])
run_common(check)
check.report()
