#!/usr/bin/env python3
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import splitseq  # noqa:F401,E402
from checks import Check  # noqa:E402
check = Check()
graph = splitseq.protocol_graph()
first = graph.steps["bc0108_first"].geometry
second = graph.steps["bc0062_copy"].geometry
check("BC_0108 lands first on the template-switch product",
      (first.template.name, first.anneal_nt),
      ("template-switched SPLiT-seq native single strand", len(splitseq.BC_0108)))
check("BC_0062 lands on the BC_0108 copy",
      (second.template.name, second.anneal_nt),
      ("first BC_0108-derived copy", len(splitseq.BC_0062)))
for round_number, previous in ((2, "round1_cdna"), (3, "round2_cdna")):
    ligation = graph.steps[f"ligate_round{round_number}"]
    selected = graph.materials[ligation.inputs[0].material]
    pool = graph.steps[f"pool_round{round_number - 1}"]
    check(f"Round {round_number} takes the retained cDNA through pooling and redistribution",
          (selected.id, selected.state is graph.materials[previous].state,
           [port.material for port in pool.inputs]),
          (f"round{round_number}_selected_well", True,
           [previous, f"other_round{round_number - 1}_products"]))
check.report()
