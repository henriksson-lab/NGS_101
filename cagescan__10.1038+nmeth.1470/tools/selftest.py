#!/usr/bin/env python3
"""Original CAGEscan table transcription and source-branch regressions."""
import re
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
from checks import Check, Source, have
from protocol_graph import Disposition, StepKind
import chem
import seqprimers as sp

check = Check()
bundle = data_root() / "sources" / HERE.parent.name
table = Source(bundle / "nmeth.1470_41592_2010_BFnmeth1470_MOESM315_ESM.pdf.txt", "Original Supplementary Table8, PDFp26")
if have(check, table, label="Original CAGEscan oligo table"):
    text = table.path.read_text().split("CAGEscan TS primer", 1)[1]
    values = re.findall(r"\n([ACGT]{10,}(?:XnrGrGrG|N6)?)\n", text)
    check("all eight displayed oligos agree with original Table8, including RNA rG notation",
          len(values) == 8 and all(value in shown for value, shown in zip(values, chem.CAGE_OLIGOS)))
    check("source RT/semi-reverse difference is preserved rather than silently normalized",
          values[1].startswith("TAGTCGAACGAAG") and "TAGTCGAACTGAAG" in values[3])
methods = Source(bundle / "nmeth.1470_supp_NIHMS207200-supplement-supplement_1.pdf.txt", "Original OnlineMethods CAGEscan section66–118")
if have(check, methods, label="Original CAGEscan Methods"):
    text = methods.path.read_text().split("CAGEscan reverse-transcription", 1)[1].split("Hep G2 total RNA", 1)[0]
    graph = chem.protocol_graph()
    check("both source pilot/production PCR pairs survive graph assembly",
          sum(s.kind is StepKind.PCR for s in graph.steps.values()), 2 * len(re.findall("quantitative PCR", text)))
    check("source RNAClean and both AMPure cleanups are retained",
          sum(s.kind is StepKind.CLEANUP for s in graph.steps.values()), text.count("RNAClean XP") + text.count("AMPure XP"))
    check("first-strand remainder receives an unresolved rather than invented physical fate",
          graph.terminals["remainder1"].disposition, Disposition.UNRESOLVED)
    notice = next(a for a in graph.annotations if a.title == "Publisher correction to CAGEscan primer concentrations")
    check("display distinguishes initial and corrected primer concentrations",
          all(value in notice.claims[0].claim for value in ("100 mM", "200 mM")) and
          "100 nM" in notice.claims[1].claim and "200 nM" in notice.claims[1].claim, True)

graph = chem.protocol_graph()
plan = graph.sequencing["ga2_ready_library"]
r1, r2 = (sp.locate(plan.library, primer) for primer in plan.primers)
check("Table 8 primers completely pair to opposite strands of the conditional product",
      [(r1.strand, r1.free5), (r2.strand, r2.free5)], [("bottom", 0), ("top", 0)])
check("conditional reads start in the barcode and N6 region respectively",
      ("inline barcode" in r1.reads_from, "random N6" in r2.reads_from), (True, True))
check("adapter PCR adds both complete printed outer arms",
      (plan.library.top().startswith(chem.FINAL_FORWARD),
       plan.library.top().endswith(chem.revcomp(chem.FINAL_REVERSE))), (True, True))
check("the observed cleanups and pooling carry the selected library",
      all(graph.materials[material].state is plan.library for material in
          ("adapter_pcr_product", "ampure_final_kept", "library", "ga2_ready_library")), True)
check("the inferred production geometry follows opposing 15- and 18-base contacts",
      (graph.steps["adapter_pcr"].geometry.forward.anneal_nt,
       graph.steps["adapter_pcr"].geometry.reverse.anneal_nt), (15, 18))

archive = Source(bundle / "sra-DRX000214-full.xml", "I75 experiment DRX000214 and run DRR000409")
if have(check, archive, label="Matched CAGEscan archive experiment"):
    record = ET.parse(archive.path)
    check("I75 library name and inline barcode agree with the reported archive split",
          (record.findtext(".//LIBRARY_NAME"), record.findtext(".//EXPECTED_BASECALL_TABLE/BASECALL")),
          ("I75", "TTT"))
    check("archive separates the barcode and adapter before the two application reads",
          [read.get("average") for read in record.findall(".//Statistics/Read")],
          ["3", "3", "30", "36"])
check.report()
