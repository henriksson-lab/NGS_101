#!/usr/bin/env python3
"""Check source-defined second-round primer assemblies."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from checks import Check, Source, have
from storage import sources_root

checks = Check()
table = Source(sources_root() / HERE.parent.name / "s41587-021-00900-z_41587_2021_900_MOESM3_ESM.xlsx.txt",
               "Cohen et al. Supplementary Tables 5 and 7")
if have(checks, table, label="SaferSeqS primer worksheets"):
    rows = table.path.read_text().splitlines()
    target = next(row.split("\t")[3] for row in rows if row.startswith("TP53_342\t"))
    graph = chem.protocol_graph()
    for branch in ("watson", "crick"):
        for direction, title in (("forward", "GSP2 primer"), ("reverse", "GSP2 anchor/indexing primer")):
            key = f"{branch.title()} {title}\t"
            written = next(row.split("\t")[1] for row in rows if row.startswith(key))
            expected = written.replace("[GSP2]", target).replace("XXXXXXXX", "NNNNNNNN").replace("*", "")
            primer = graph.materials[f"{branch}_{direction}"].state
            checks(f"{branch} {direction} equals its source-defined order",
                   "".join(segment.top for segment in primer), expected)
checks.report()
