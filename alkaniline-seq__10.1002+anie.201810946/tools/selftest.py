#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from checks import Check, Source, have
from storage import sources_root

chem.protocol_graph()
check = Check()
manual = Source(
    sources_root() / HERE.parent.name / "manuale7300_e7330_e7560_e7580.pdf.txt",
    "NEBNext Small RNA v9.0 reference order table",
)
if have(check, manual):
    text = manual.path.read_text()
    check("Complete NEB 3′ adapter body matches original including both end modifications",
          f"rApp{chem.ADAPTER_3.top}-NH2" in text, True)
    check("Complete NEB RT primer matches original",
          f"5´-{chem.RT_PRIMER.top}-3´" in text, True)
check.report()
