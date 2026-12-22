#!/usr/bin/env python3
"""Check the endogenous CCNA2 lineage against its versioned reference."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from build_page import render_page
from checks import Check, Source, have
from chemdraw import revcomp
from presentation_audit import Presentation
from readout_order import early_output_views
from storage import sources_root

c = Check()
graph = chem.protocol_graph()
converted = graph.materials["recoded_rna"].state.strands["new"]
c("The representative recoded RNA contains converted C93 with the RNA U flank",
  converted.segs[1].top, "CCU")
c("First-strand synthesis uses the retained converted RNA fraction",
  (graph.materials["purified_converted_rna"].state is graph.materials["recoded_rna"].state,
   graph.steps["reverse_transcribe"].inputs[0].material), (True, "purified_converted_rna"))
cdna = graph.materials["cdna"].state
c("First-strand cDNA carries G opposite C93",
  next(part.top for part in cdna.strands["CCNA2 cDNA"].segs
       if part.name == "CCNA2 DNA window at positions 92–94'"), "AGG")
for material_id in ("amplicons", "purified_amplicons", "amplicon_pool", "submitted_hiseq_library"):
    state = graph.materials[material_id].state.strands["top"]
    shown = {part.name: part.top for part in state.segs}
    c(f"{material_id} retains the inferred CCNA2 conversion and reference edges",
      (shown["CCNA2 DNA window at positions 92–94"], shown["CCNA2 reference positions 21–32"],
       shown["CCNA2 reference positions 427–438"]),
      ("CCT", chem.FORWARD_REFERENCE_EDGE, chem.REVERSE_REFERENCE_EDGE))
library = graph.sequencing["submitted_hiseq_library"].library
c("Inferred TruSeq-type adapter arms flank the amplicon; only the provider index is open",
  ([library.segments[i].inferred for i in (0, 1, -3, -1)],
   [library.segments[i].is_role_token() for i in (1, -3, -2)]),
  ([True, True, True, True], [False, False, True]))
c("The CCNA2 primer binds the actual first-strand input",
  graph.steps["amplicon_pcr"].geometry.template is cdna, True)
page = render_page()
c("The physical service handoff remains visible before HiSeq",
  page.index(graph.steps["library_preparation"].label) <
  page.index('id="sequencing-readout"'), True)
readout = page[page.index('id="sequencing-readout"'):page.index('<details><summary>Gene-specific primer cores')]
c("Open readout gives the amplicon-end filter and minimum base quality with the conversion call",
  all(phrase in readout for phrase in ("T-to-C change", "146 bases of either amplicon end", "Q30", ">Unassigned</td>")),
  True)
presentation = Presentation()
presentation.feed(page)
presentation.close()
(_, route), = presentation.open_workflows()
labels = [group["label"] for group in route["groups"]]
handoff_names = ("purify_converted_rna", "recover_amplicons", "submit_hiseq_library")
c("The open route includes purified RNA, gel extraction and the HiSeq handoff",
  tuple(label for label in labels if label in {graph.steps[name].label for name in handoff_names}),
  tuple(graph.steps[name].label for name in handoff_names))
c("Both production views precede sequencing readout", early_output_views(page), ())
bundle = sources_root() / HERE.parent.name
reference = Source(bundle / "NM_001237.5.fasta", "Versioned NCBI RefSeq CCNA2 transcript")
if have(c, reference):
    lines = reference.path.read_text().splitlines()
    c("Exact reference accession", lines[0].split()[0], ">NM_001237.5")
    sequence = "".join(lines[1:])
    left = sequence.index(chem.TARGET_FORWARD)
    right = sequence.index(revcomp(chem.TARGET_REVERSE)) + len(chem.TARGET_REVERSE)
    target = sequence[left:right]
    c("Both printed cores occur once inward on RefSeq",
      (sequence.count(chem.TARGET_FORWARD), sequence.count(revcomp(chem.TARGET_REVERSE))),
      (1, 1))
    c("Site positions and 458-base reference interval agree",
      (left + 1, right, len(target), target[chem.TARGET_POSITION - 2:chem.TARGET_POSITION + 1]),
      (1072, 1529, chem.TARGET_LENGTH, chem.REFERENCE_WINDOW))
    c("Shown internal edges match the versioned CCNA2 interval",
      (target[20:32], target[426:438]), (chem.FORWARD_REFERENCE_EDGE, chem.REVERSE_REFERENCE_EDGE))
c.report()
