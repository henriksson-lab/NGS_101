#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from checks import Check
graph = chem.protocol_graph()
checks = Check()
checks("Both DSN product classes proceed to the same quench",
       tuple(spec.material for spec in graph.steps["quench_dsn"].inputs[:2]),
       ("dsn_treated", "dsn_digested"))
checks("Enrichment PCR template is drawn from the recovered post-DSN stock",
       (graph.steps["purify_after_dsn"].inputs[0].material,
        graph.steps["enrichment_pcr_template_allocate"].inputs[0].material,
        graph.steps["enrichment_pcr"].inputs[0].material),
       ("quenched_dsn", "recovered_dsn", "enrichment_pcr_template"))
checks.report()
