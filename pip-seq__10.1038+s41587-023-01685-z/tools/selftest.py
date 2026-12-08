#!/usr/bin/env python3
"""Focused checks for the PIP-seq library handoff and source primer."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import pip_seq
from checks import Check, Source, have
from chemistry_validation import Status, check_graph
from storage import sources_root

check = Check()
graph = pip_seq.protocol_graph()
check("Nextera XT tagmentation uses filtered and cleaned cDNA",
      graph.steps["tagmentation"].inputs[0].material, "purified_wta")
check("Library PCR local contact uses the retained tagmented cDNA precursor",
      graph.steps["library_pcr"].geometry.template is graph.materials["tagged_cdna"].state, True)
check("WTA product retains the bead-derived features between the SMART sites",
      [claim.status for claim in check_graph(graph)
       if claim.target == "wta_pcr"
       and claim.question == pip_seq.MolecularRelation.PCR_PRODUCT.value],
      [Status.CONDITIONAL])
table = Source(sources_root() / HERE.parent.name / "s41587-023-01685-z_41587_2023_1685_MOESM2_ESM.xlsx.txt",
               "Published Supplementary Table 1")
if have(check, table, label="Published custom PCR primer"):
    body = pip_seq.p5_library_primer().top()
    check("Custom P5 primer matches the original with both terminal bonds",
          "PIPs_P5library\t" + body[:-2] + "*A*C" in table.path.read_text(), True)
check.report()
