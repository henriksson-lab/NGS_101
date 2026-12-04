#!/usr/bin/env python3
"""Source-transcription checks for scCAT-seq."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
import smartseq2 as ss2
from checks import Check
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
c.report()
