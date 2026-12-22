#!/usr/bin/env python3
"""Source-transcription checks for scCAT-seq."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
import smartseq2 as ss2
from build_page import render
from checks import Check
from presentation_audit import Presentation
c=Check()
# Liu et al. 2019 Methods print the RNA-branch oligos verbatim, so the ACAT linker the
# shared SMART-seq2 model supplies is this paper's own published form, not an inheritance
# from either Picelli paper.  SMART-seq2 publishes two linkers (AC for the chosen rGrG+G
# oligo in Picelli 2013 Supplementary Table 2, ACAT in the Nature Protocols form); these
# checks pin the shared constants to what scCAT-seq itself printed.
c("published template-switching oligo",ss2.TSO,"AAGCAGTGGTATCAACGCAGAGTACATrGrG+G")
c("published cDNA PCR primer",ss2.ISPCR,"AAGCAGTGGTATCAACGCAGAGT")
c("published modified oligo-dT primer",ss2.OLIGO_DT,
  "AAGCAGTGGTATCAACGCAGAGTAC"+"T"*30+"VN")
graph = chem.protocol_graph()
c("ERCC enters reverse transcription alongside the RNA-containing supernatant",
  tuple(port.material for port in graph.steps["reverse_transcribe"].inputs
        if port.role in (chem.InputRole.TEMPLATE, chem.InputRole.SPIKE_IN)),
  ("cytoplasm", "ercc_spike_in"))
rna_aliquot = graph.materials["rna_tagment_input"]
c("RNA tagmentation uses only the source-directed 2-ng aliquot of the recovered cDNA",
  (graph.steps["allocate_rna_tagmentation"].inputs[0].material,
   graph.steps["tagment_rna"].inputs[0].material,
   rna_aliquot.state is graph.materials["cleaned_cdna"].state),
  ("cleaned_cdna", rna_aliquot.id, True))
founding = graph.steps["first_ispcr_copy"]
preamp = graph.steps["preamp"]
c("cDNA preamplification reuses one ISPCR species across the first copy and cycling",
  (founding.inputs[0].material, preamp.inputs[0].material,
   [port.material for port in preamp.inputs if port.role is chem.InputRole.STRUCTURAL],
   preamp.inputs[1:] == founding.inputs[1:], preamp.geometry.symmetric_species),
  ("switched", founding.outputs[0], ["ispcr"], True, True))
hold = graph.steps["atac_initial_hold"]
pcr = graph.steps["atac_preamp"]
cleanup = graph.steps["cleanup_atac_preamp"]
c("ATAC cycling starts on the filled target in the same mix",
  (pcr.inputs[0].material, pcr.inputs[1:]), (hold.outputs[0], hold.inputs[1:]))
c("ATAC universal/barcode PCR starts on the recovered preamplification material",
  (cleanup.inputs[0].material, graph.steps["atac_final_pcr"].inputs[0].material),
  (pcr.outputs[0], cleanup.outputs[0]))
for prefix, run in (("atac", "CNR0027082"), ("rna", "CNR0027800")):
    circle = graph.materials[prefix + "_circle"]
    retained = graph.materials[prefix + "_retained_circle"]
    c(f"{prefix} retains the circle through benchmark cleanup before rolling-circle synthesis",
      (retained.state is circle.state, graph.steps[prefix + "_allocate_circle_qc"].inputs[0].material),
      (True, retained.id))
    c(f"{prefix} measures purified circles separately and carries the measured RCA allocation forward",
      (graph.steps[prefix + "_measure_circle_qc"].inputs[0].material,
       tuple(port.material for port in graph.steps[prefix + "_allocate_rca_input"].inputs),
       graph.steps[prefix + "_dnb"].inputs[0].material,
       graph.materials[prefix + "_rca_aliquot"].state is circle.state),
      (prefix + "_circle_qc_sample", (prefix + "_circle_stock", prefix + "_circle_qc_result"),
       prefix + "_rca_aliquot", True))
    c(f"{prefix} stops the circle digest before recovering the retained molecule",
      (graph.steps[prefix + "_digest_circle_mix"].inputs[0].material,
       graph.steps[prefix + "_quench_circle_digest"].inputs[0].material,
       graph.steps[prefix + "_recover_circle"].inputs[0].material),
      (prefix + "_circle", prefix + "_circle_digest", prefix + "_stopped_circle_digest"))
    dnb = graph.materials[prefix + "_library"].state
    loaded = graph.materials[prefix + "_loaded_library"].state
    c(f"{prefix} retains its nanoball template upon patterned-array loading", loaded is dnb, True)
    c(f"{prefix} supplies the comparator RCA primer without an assigned binding site",
      graph.steps[prefix + "_dnb"].inputs[1].material, prefix + "_dnb_primer")
    c(f"{prefix} reserves the concentration sample and carries stopped nanoballs into loading",
      (graph.steps[prefix + "_stop_dnb"].inputs[0].material,
       graph.steps[prefix + "_allocate_dnb_qc"].inputs[0].material,
       graph.steps[prefix + "_measure_dnb_qc"].inputs[0].material,
       graph.steps[prefix + "_load_library"].inputs[0].material),
      (prefix + "_library", prefix + "_stopped_dnb", prefix + "_dnb_qc_sample", prefix + "_dnb_stock"))
    c(f"{prefix} array loading depends on the benchmark DNB concentration check",
      (graph.steps[prefix + "_measure_dnb_qc"].outputs[-1],
       graph.steps[prefix + "_load_library"].inputs[2].material),
      (prefix + "_dnb_loading_gate", prefix + "_dnb_loading_gate"))
    repeat = loaded.strands["DNB copy"]
    c(f"{prefix} readout contains one internal repeat", repeat.repeat_template, True)
    c(f"{prefix} retains unresolved seam arms", [repeat.segs[i].placeholder for i in (0, -1)],
      [True, True])
    layout, = graph.sequencing[prefix + "_loaded_library"].deposited_reads
    c(f"{prefix} associates only its selected CNGB run and deposited mates",
      (layout.accession, layout.reads), (run, (("Read 1", 50), ("Read 2", 50))))
for branch, first, last in (("atac", "CTT", "GTC"), ("rna", "T", "")):
    strand = graph.materials[branch + "_linear"].state.strands["top"]
    c(f"{branch} preserves the oriented proximal windows before closure",
      tuple(part.top for part in strand.segs if "read-through window" in part.name),
      (first, last) if last else (first,))
candidate = chem.patent_atac_indexing().top()
half = len(chem.PLATELET_SPLINT) // 2
c("Comparator splint spans both known terminal segments",
  chem.PLATELET_SPLINT, chem.revcomp(candidate[:half]) + chem.revcomp(candidate[-half:]))
c("Ad153 Read 1 matches across the H9 comparator seam in product orientation",
  candidate[-7:] + candidate[:len(chem.H9_BGI_FORWARD)], chem.AD153_READ1)
c("Ad153 Read 2 has no full match in either orientation of the H9 comparator repeat",
  (chem.AD153_READ2 in candidate * 2, chem.revcomp(chem.AD153_READ2) in candidate * 2),
  (False, False))
markup = render()
presentation = Presentation()
presentation.feed(markup)
presentation.close()
rna_route = next(diagram for _, diagram in presentation.open_workflows()
                 if diagram["start"] == "cytoplasm")
steps = [group["label"] for group in rna_route["groups"]]
allocation = steps.index(graph.steps["allocate_rna_tagmentation"].label)
c("The open RNA workflow shows the cDNA aliquot immediately before tagmentation",
  steps[allocation + 1], graph.steps["tagment_rna"].label)
c("The readout links both original public experiment records",
  all(f'{chem.HCT116_EXPERIMENT_ENDPOINT}{identifier}"' in markup
      for identifier in chem.HCT116_EXPERIMENTS.values()), True)
c.report()
