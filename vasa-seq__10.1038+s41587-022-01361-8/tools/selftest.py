#!/usr/bin/env python3
"""Source-transcription boundary for VASA-seq's external supplement."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from checks import Check, Source, have
from storage import sources_root
from vasa import INDEX_LEN, P5, P7, RA3, RTP, drop_i5_primer, drop_i7_primer

check = Check()
table = Source(
    sources_root() / HERE.parent.name / "s41587-022-01361-8_41587_2022_1361_MOESM13_ESM.xlsx.txt",
    "Defining publication Supplementary Table 12",
)
if have(check, table):
    orders = {}
    for line in table.path.read_text().splitlines():
        columns = line.split("\t")
        if len(columns) >= 2:
            orders[columns[0]] = columns[1]
    check("VASA-drop RA3 including end modifications",
          orders["RA3 oligonucleotide for VASA-drop"], f"5rApp/{RA3}/3SpC3")
    check("VASA-drop complete RTP", orders["RTP oligonucleotide for VASA-drop"], RTP)
    for label, platform, constructor in (("i5", P5, drop_i5_primer), ("i7", P7, drop_i7_primer)):
        prefix = f"VD_ILMN8_{label}_"
        printed = [order for name, order in orders.items() if name.startswith(prefix)]
        check(f"Number of published {label} primer orders", len(printed), 46)
        rebuilt = [constructor(order[len(platform):len(platform) + INDEX_LEN]).top()
                   for order in printed]
        check(f"Whole {label} primer orders match Supplementary Table 12", rebuilt, printed)
check.report()
