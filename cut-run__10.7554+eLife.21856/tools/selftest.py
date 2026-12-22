#!/usr/bin/env python3
"""Source readout and optional pellet-fate regressions."""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import cut_run as M
from checks import Check, Source, have
from protocol_graph import Disposition
from readout_order import early_output_views
from build_page import render
c=Check()
root=data_root()/"sources"/H.parent.name
source=Source(root/"eLife.21856_v3.xml.txt","tools/get_sources.py --slugs "+H.parent.name)
if have(c,source,label="original eLife v3 methods and appendices"):
    text=source.path.read_text()
    paragraph=text.split("Sequencing libraries were prepared from DNA fragments",1)[1].split("\n",1)[0]
    cycles=int(re.search(r"sequenced for (\d+) cycles in paired-end",paragraph)[1])
    c("both declared acquired reads preserve source paired-cycle count",M.READ_LENGTHS,{"Read 1":cycles,"Read 2":cycles})
    c("source minimum PCR is preserved",M.LIBRARY_MIN_PCR_CYCLES,{"eight":8}[re.search(r"amplifying for (\w+) or more cycles",paragraph)[1]])
    c("pellet QC remains source-positive", "Extract pellet fraction for gel analysis (optional)" in text)
    graph=M.protocol_graph()
    c("optional pellet DNA reaches QC, rather than physical discard",graph.terminals["pellet_qc"].disposition,Disposition.QC)
    c("unassigned source index acquisition is not replaced by a generic eight-cycle run",set(M.READ_LENGTHS),{"Read 1","Read 2"})
oligo_reference = Source(root/"source_pdf_0e2cac27971822d1f0f0.pdf.txt",
                        "Illumina Adapter Sequences 1000000002694 v00 pp. 30–31")
if have(c, oligo_reference, label="legacy PE and TruSeq multiplexing oligo reference"):
    text = oligo_reference.path.read_text()
    legacy = re.search(r"PE Read 2 Sequencing Primer\n5' ([ACGT]+)", text)[1]
    multiplex = re.search(r"Multiplexing Read 2 Sequencing Primer\n5' ([ACGT]+)", text)[1]
    c("the two different source primers share the modeled distal suffix",
      (legacy.endswith(M.READ2_COMMON_SUFFIX), multiplex.endswith(M.READ2_COMMON_SUFFIX),
       legacy[-len(M.READ2_COMMON_SUFFIX)-1] != multiplex[-len(M.READ2_COMMON_SUFFIX)-1]),
      (True, True, True))
    universal = re.search(r"TruSeq Universal Adapter\n5’ ([ACGT]+)", text)[1]
    pe_left = re.search(r"PE PCR Primer 1.0\n5' ([ACGT]+)", text)[1]
    pe_right = re.search(r"PE PCR Primer 2.0\n5' ([ACGT]+)", text)[1]
    indexed = re.search(r"TruSeq Adapter, Index 1\n5’ ([ACGT]+)", text)[1]
    c("both cited families supply the same exact left terminal interval",
      (universal, pe_left), (M.TRUSEQ_P5_FULL, M.TRUSEQ_P5_FULL))
    c("both cited families supply the same exact P7 complement",
      (indexed[-len(M.P7_RC):], M.revcomp(pe_right).endswith(M.P7_RC)), (M.P7_RC, True))
graph = M.protocol_graph()
ligation = graph.materials["adapter_ligated_dna"].state
c("both inferred ligation seals place dT directly before the retained insert",
  tuple(tuple(part.name for part in ligation.strands[strand].segs[1:3])
        for strand in ("top", "bottom")),
  (("left adapter dT", M.FRAGMENT.name), ("right adapter dT", M.FRAGMENT.name + "'")))
plan = graph.sequencing["submitted_cut_run_library"]
c("reference boundaries survive PCR and cleanup",
  (plan.library.top()[:len(M.TRUSEQ_P5_FULL)], plan.library.top()[-len(M.P7_RC):]),
  (M.TRUSEQ_P5_FULL, M.P7_RC))
c("the Read 1 footprint ends at the retained fragment",
  M.sp.locate(plan.library, plan.primers[0]).reads_from, M.FRAGMENT.name)
c("the shared 13-base suffix cannot place the full Read 2 primer independently",
  len(M.sp.locate_all(plan.library, M.sp.custom("Read 2", "Shared suffix", M.READ2_COMMON_SUFFIX,
                                                "Illumina Adapter Sequences v00"))), 2)
page = render()
c("The open route reaches library submission and the readout follows production",
  ("Submit the recovered library for paired-end sequencing" in page.split("<details>", 1)[0],
   early_output_views(page)), (True, ()))
c.report()
