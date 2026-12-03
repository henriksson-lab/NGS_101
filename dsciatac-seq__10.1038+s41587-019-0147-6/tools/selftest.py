#!/usr/bin/env python3
import runpy
from pathlib import Path
HERE=Path(__file__).resolve().parent
runpy.run_path(str(HERE.parents[1]/"dscatac-seq__10.1038+s41587-019-0147-6"/"tools"/"selftest.py"),run_name="__main__")


from checks import Check, Source, have
from dsciatac_graph import ME_COMPLEMENT_WRITTEN, protocol_graph
from storage import sources_root

check = Check()
table = Source(sources_root() / HERE.parent.name / "s41587-019-0147-6_41587_2019_147_MOESM8_ESM.xlsx.txt",
               "Published Supplementary Table 6, dsciATAC-seq worksheet")
if have(check, table, label="complete modified ME-complement ordering"):
    check("source prints the full ME-complement ordering with terminal ddC",
          ME_COMPLEMENT_WRITTEN in table.path.read_text(), True)

graph = protocol_graph()
annealed = graph.materials["annealed_adaptors"].state
for name in ("indexed Read 1", "Read 2"):
    complement = annealed.strands[name + " complement"]
    check(name + " complement has a physical terminal ddC",
          (complement.segs[-1].top, complement.mod3), ("C", "ddC"))
    check(name + " complement covers the distal 15-base ME",
          annealed.strands[name].span("paired distal ME"),
          (complement.span("terminal ddC")[0], complement.span("complementary 14-base DNA tract")[1]))
check.report()
