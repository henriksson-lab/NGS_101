#!/usr/bin/env python3
"""Source transcription of the six-base index reagent inventory."""
from pathlib import Path
import re
import sys
from xml.etree import ElementTree
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import eccdna_circle as M
from checks import Check,Source,have
from build_page import render_page
from readout_order import early_output_views
from storage import data_root
c=Check()
source=Source(data_root()/"sources"/H.parent.name/"pnas.1508825112_PMC4475933.html.txt", "defining PNAS article Methods Sequencing")
if have(c,source,label="Apollo index-oligo length source"):
    match=re.search(r"barcode index labels \((\d+)-base oligos\)",source.path.read_text())
    inventory=M.apollo_reagent_inventory().strands["barcodes"].segs
    c("source barcode oligo length; no placement inferred",sum(len(s) for s in inventory),int(match.group(1)) if match else None)
graph = M.protocol_graph()
c("Exonuclease digestion follows the post-NotI heat treatment",
  (graph.steps["heat_treat_noti_digest"].inputs[0].material, graph.steps["digest_linear"].inputs[0].material),
  (graph.steps["cut_linear"].outputs[0], graph.steps["heat_treat_noti_digest"].outputs[0]))
heat = graph.steps["inactivate_dnase"]
c("the REPLI-g withdrawal uses the heat-treated stock",
  (heat.inputs[0].material, graph.steps["take_rca_aliquot"].inputs[0].material),
  (graph.steps["digest_linear"].outputs[0], heat.outputs[0]))
fragments = graph.materials["fragments"]
apollo_input = graph.materials["apollo_input_dna"]
library = graph.materials["sequencing_library"]
c("The Apollo input carries the sonicated fragment state through concentration and aliquoting",
  apollo_input.state is fragments.state, True)
c("The final duplex carries the sheared insert into the observed technical interval",
  M.FRAGMENT in library.state.strands["top"].segs and M.FRAGMENT in M.FINAL_LIBRARY.segments, True)
c("Observed Z4 index lies between the read-through arm and complete P7",
  M.FINAL_LIBRARY.top().endswith(M.revcomp(M.il.TRUSEQ_READ2) + M.OBSERVED_INDEX + M.il.P7_RC), True)
c("The upstream end is the inferred universal P5/Read 1 arm",
  (M.FINAL_LIBRARY.segments[0].top, M.FINAL_LIBRARY.segments[0].inferred), (M.il.TRUSEQ_P5_FULL, True))
loaded = graph.materials["submitted_library"]
c("The acquisition handoff carries the actual partial library state", loaded.state is library.state, True)
plan = graph.sequencing[loaded.id]
c("The run declares only Read 1 on the inferred universal arm and leaves cycles open",
  (plan.acquired_roles, tuple(p.role for p in plan.primers), plan.read_lengths, M.READ_SPEC.cycles),
  (("Read 1",), ("Read 1",), {}, "Unassigned"))
archive = Source(data_root()/"sources"/H.parent.name/"ncbi_ERX490673_ERR525438.xml",
                 "Original NCBI experiment package for ERR525438")
if have(c, archive, label="Z4 archive metadata"):
    run = ElementTree.parse(archive.path).find(f".//RUN[@accession='{M.RUN_ACCESSION}']")
    deposited, = plan.deposited_reads
    c("The original run has one deposited 225-base read per spot with zero length variance",
      (run.find("Statistics").get("nreads"), run.find("Statistics/Read").get("stdev"), deposited.reads),
      ("1", "0", (("Read 1", int(run.find("Statistics/Read").get("average"))),)))
    c("The named submitted FASTQ is the only original file entry",
      [entry.get("filename") for entry in run.findall("SRAFiles/SRAFile") if entry.get("supertype") == "Original"],
      [M.ARCHIVE_FILE])
page = render_page()
c("All reaction views precede the sequencing readout", early_output_views(page), ())
c("The selected readout describes the submitted lane label and leaves the physical lane open",
  all(value in page for value in (M.ARCHIVE_FILE, M.RUN_XML_URL, "physical lane remains unassigned")), True)
c.report()
