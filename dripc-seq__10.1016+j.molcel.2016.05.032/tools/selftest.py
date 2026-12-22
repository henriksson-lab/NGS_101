#!/usr/bin/env python3
"""Source transcription for the separately labelled 2019 comparator inventory."""
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from checks import Check, Source, have
from storage import sources_root

c = Check()
source = Source(sources_root() / HERE.parent.name / "PMC6615061_PMC6615061.xml.txt",
                "2019 comparator, reagent section: PCR primers 1.0 P5 and 2.0 P7")
if have(c, source, label="2019 comparator primer inventory"):
    text = source.path.read_text()
    for name, sequence in (("1.0 P5", chem.PCR_PRIMER_P5), ("2.0 P7", chem.PCR_PRIMER_P7)):
        match = re.search(r"PCR primer " + re.escape(name) + r"\s*\(5[’′']\s*([ACGT\s]+)3[’′']", text)
        c("2019 comparator " + name + " source transcription",
          sequence, re.sub(r"\s+", "", match.group(1)) if match else "")
graph = chem.protocol_graph()
plan = graph.sequencing["loaded_library"]
c("DRIPc read-through fragment and observed replicate 1 index survive amplification",
  plan.library.top().endswith("A" + chem.INDEXED_ARM + "ATCACG" + chem.P7_RC), True)
c("Replicate 1 reference retains exact common P5 boundary",
  plan.library.top().startswith(chem.TRUSEQ_P5_FULL), True)
c("Candidate Read 1 footprint enters the retained first-cDNA insert",
  chem.sp.locate(plan.library, plan.primers[0]).reads_from, chem.INSERT.name)
c("Both archived experiments retain the reported 50-base deposited span",
  tuple(item.reads for item in plan.deposited_reads), ((("Read 1", 50),), (("Read 1", 50),)))
c("2016 captures, washes, and elutes from the source Protein A/G bead fraction",
  (graph.materials["capture_support"].label, graph.steps["elute"].inputs[0].material),
  ("Protein A/G agarose beads", "washed_capture"))
c.report()
