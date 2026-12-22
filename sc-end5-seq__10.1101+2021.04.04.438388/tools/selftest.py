#!/usr/bin/env python3
from pathlib import Path
import re
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
import chem
import illumina as il
import seqprimers as sp
from checks import Check, Source, have

c = Check()
paper = Source(data_root() / 'sources/sc-end5-seq__10.1101+2021.04.04.438388'
               / "2021.04.04.438388_v2.full.pdf.txt",
               "bioRxiv doi:10.1101/2021.04.04.438388 v2, Methods pp. 31–32")
if have(c, paper, label="source transcription of sc-end5 RT primers"):
    methods = paper.path.read_text(encoding="utf-8")
    c("random RT primer appears in original Methods", chem.RANDOM_RT_PRIMER in methods)
    printed_dt = re.search(
        r"oligo\(dT\) primer \(([ACGT]+)–\s*(?:350\s*)?T\((\d+)\)–(VN)\)",
        methods,
    )
    expanded_dt = (printed_dt[1] + "T" * int(printed_dt[2]) + printed_dt[3]) if printed_dt else None
    c("expanded oligo(dT) order agrees with the original Methods", chem.DT_RT_PRIMER, expanded_dt)
    c("13-nt TS-oligo analysis sequence appears in original Methods",
      "(" + chem.TS_OLIGO_ANALYSIS_3PRIME + ")" in methods)
graph = chem.protocol_graph()
for prefix in ("dt", "random"):
    plan = graph.sequencing[prefix + "_library"]
    c(prefix + " final duplex keeps both ends carried through the indexed product",
      (plan.library is graph.materials[prefix + "_indexed"].state,
       plan.library.top().startswith(il.P5), plan.library.top().endswith(il.P7_RC)),
      (True, True, True))
    c(prefix + " retained pre-PCR fragment carries cell barcode, UMI, TSO and ligated R2",
      tuple(part.name for part in graph.materials[prefix + "_gex_ligated"].chemical_state),
      (chem.BEAD_HANDLE.name, chem.CELL.name, chem.UMI.name, chem.TS_COPY_EXAMPLE.name,
       "RNA-derived transcript sequence", "top 3-prime dA", chem.R2_ADAPTER.name))
    c(prefix + " source paired mates and candidate i7 occupy the intended regions",
      (tuple(sp.locate(plan.library, primer).reads_from for primer in plan.primers),
       plan.acquired_roles, dict(plan.read_lengths), plan.unassigned_roles),
      (("Cell barcode", "RNA-derived transcript sequence", "Reference i7'"),
       ("Read 1", "Read 2"), {"Read 1": 75, "Read 2": 75}, ("Index 1 (i7)",)))
c.report()
