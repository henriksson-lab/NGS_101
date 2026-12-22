#!/usr/bin/env python3
"""Construct the local source-qualified graph and check original transcriptions."""
from pathlib import Path
import sys
from xml.etree import ElementTree
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import CircleClosureVisual, revcomp
from illumina import P7_RC
from presentation_audit import Presentation, placeholder_outputs, sequencing_end_problems
from readout_order import early_output_views
from build_page import render
from checks import Check, Source, have
from storage import sources_root
graph = chem.protocol_graph()
check = Check()
check("Linker ligation directly receives the RNA repaired by PNK with RNase inhibitor",
      (graph.steps["repair"].inputs[-1].material, graph.steps["ligate"].inputs[0].material),
      ("repair_rnase_inhibitor", graph.steps["repair"].outputs[0]))
rt = graph.steps["rt"]
template = graph.materials[rt.inputs[0].material].state
rt_output = graph.materials[rt.outputs[0]].state
check("RT retains the input RNA–DNA-linker strands alongside cDNA",
      [(rt_output.strands[name].segs, rt_output.strands[name].mod3)
       for name in template.strands],
      [(strand.segs, strand.mod3) for strand in template.strands.values()])
selection = graph.steps["cdna_size"]
selected = graph.materials[selection.outputs[0]].state
check("The cDNA gel band keeps only the new stop cDNA", tuple(selected.strands), ("cdna",))
check("The gel fraction excluded from recovery retains the original blocked linker",
      graph.materials[selection.outputs[1]].state.strands["tagged RNA"].mod3, "ddC (blocked)")
pcr = graph.steps["library_pcr"]
circle = graph.materials[pcr.inputs[0].material].state
library = graph.materials[pcr.outputs[0]].state
stop_insert = selected.strands["cdna"].segs[-1]
check("The PCR duplex carries the circular substrate's stop-derived insert",
      (stop_insert in circle.linear.segments, stop_insert in library.strands["top"].segs),
      (True, True))
pcr_geometry = pcr.geometry
check('unassigned PCR geometry renders the actual closed substrate',
      any(isinstance(visual, CircleClosureVisual)
          for row in pcr_geometry.rows() if isinstance(row.visual, tuple)
          for visual in row.visual), True)
source = Source(sources_root() / HERE.parent.name / "nature12894_PMC3966492.xml.txt",
                "DMS-seq defining original PMC3966492 Library Generation")
if have(check, source):
    raw = "/5rApp/" + chem.DMS_LINKER.top + "/3ddC/"
    check("exact modified linker in the defining Methods", raw in source.path.read_text())
predecessor = Source(sources_root() / HERE.parent.name / "nprot.2012.086_PMC3535016.xml.txt",
                     "Ingolia et al. 2012 Reagents, printed RT order")
if have(check, predecessor):
    check("Predecessor comparison uses the printed terminal RT block",
          chem.INGOLIA_RT_TERMINAL_BLOCK in predecessor.path.read_text(), True)
    check("Predecessor RT terminal block supports the same linker contact",
          revcomp(chem.INGOLIA_RT_TERMINAL_BLOCK).startswith(chem.DMS_LINKER.top), True)
check("The observed P7-matching interval has a different predecessor continuation",
      (chem.P7_READ_THROUGH == P7_RC[-21:],
       chem.INGOLIA_POST_LINKER_COMPARATOR[:21] == chem.P7_READ_THROUGH),
      (True, False))
check("The selected cDNA and PCR daughter carry the same 17-base linker interval",
      (selected.strands["cdna"].segs[-2] in library.strands["top"].segs,
       len(chem.DMS_LINKER.top)), (True, 17))
check("The ligation stock includes the extra dideoxy C outside the carried interval",
      (chem.LINKER_STOCK_BASES, chem.DMS_BLOCK.top), (18, "C"))
check("Only the selected-band-compatible 8-base read-through remains next to the linker",
      (library.strands["top"].segs[1].top, library.strands["top"].segs[2],
       sum(chem.POST_LINKER_COUNTS)),
      (revcomp(chem.P7_READ_THROUGH[:8]), selected.strands["cdna"].segs[-2], 37))
check("Long read-through observations and the specified cDNA gel band differ in length",
      (chem.MAX_PREFIX_BEFORE_OBSERVED_LINKER, chem.SELECTED_CDNA_MIN), (12, 25))
plan = graph.sequencing["library_submitted"]
check("Stored read length remains separate from instrument cycles",
      (tuple(plan.read_lengths), plan.deposited_reads[0].reads),
      ((), (("Read 1", 50),)))
archive = Source(sources_root() / HERE.parent.name / "sra-SRR815612-full.xml",
                 "Exact SRA experiment package for GSM1115749 and SRR815612")
if have(check, archive):
    run = ElementTree.parse(archive.path).find(f".//RUN[@accession='{chem.RUN_ACCESSION}']")
    check("The matched archive identifies the exact filename as an original FASTQ",
          [entry.get("filename") for entry in run.findall("./SRAFiles/SRAFile")
           if entry.get("supertype") == "Original" and entry.get("semantic_name") == "fastq"],
          [chem.ORIGINAL_RUN_FILENAME])
replicate_2 = Source(sources_root() / HERE.parent.name / "ncbi-SRR815613-experiment-package.xml",
                     "Exact SRA experiment package for GSM1115750 and SRR815613")
if have(check, replicate_2):
    run = ElementTree.parse(replicate_2.path).find(".//RUN[@accession='SRR815613']")
    second_original = run.find("./SRAFiles/SRAFile[@supertype='Original']")
    check("The two independent original filenames carry the same prefix",
          (second_original.get("filename"), second_original.get("filename")[:6]),
          (chem.REPLICATE_2_FILENAME, chem.ORIGINAL_RUN_FILENAME[:6]))
page = render()
presentation = Presentation()
presentation.feed(page)
presentation.close()
check("The open production route reaches the HiSeq library handoff",
      [(diagram["sequencing_endpoint"], diagram["groups"][-1]["label"])
       for _, diagram in presentation.open_workflows()],
      [("true", graph.steps["submit_library"].label)])
check("All open outputs show a concrete source-supported interval", placeholder_outputs(page), [])
check("The open library panel shows inferred Illumina P7 and P5-side termini",
      sequencing_end_problems(page), [])
readout_start = page.index('id="sequencing-readout"')
readout = page[readout_start:page.index('<details>', readout_start)]
check("The readout shows the stop-side direction and scopes the original archive filename",
      all(phrase in readout
          for phrase in ("Read 1 from the stop toward the linker", chem.ORIGINAL_RUN_FILENAME,
                         chem.REPLICATE_2_FILENAME, "uses the same prefix")), True)
check("The sequencing readout keeps the GEO alignment window and reference order visible",
      "first 25 stored bases to ribosomal RNA first and sends the remaining reads to genome alignment"
      in readout, True)
check("Both the folded precursor and open production route precede readout",
      early_output_views(page), ())
check.report()
