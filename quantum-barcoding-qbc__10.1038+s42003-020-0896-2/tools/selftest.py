#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import qbc as M
from checks import Check
c=Check(); c.section("supplementary oligo transcription")
c("QBC anchor",M.ANCHOR,"GCTCCCTGTCTGACG")
c("four subcodes plus UMI",(4*7,10),(28,10))
c("antibody core length",len(M.indexed_core(True).top()),133)
graph = M.protocol_graph()
rna_stages = [graph.materials["reporters"].state[0]]
rna_stages.extend(graph.materials[f"joined_round_{n}"].state[0] for n in range(1, 5))
c("Target cDNA acquires only its completed split-pool subcodes",
  tuple(tuple(part.feature.id for part in stage if part.feature) for stage in rna_stages),
  ((), ("qbc_cell_bc_1",), ("qbc_cell_bc_2", "qbc_cell_bc_1"),
   ("qbc_cell_bc_3", "qbc_cell_bc_2", "qbc_cell_bc_1"),
   ("qbc_umi", "qbc_cell_bc_4", "qbc_cell_bc_3", "qbc_cell_bc_2", "qbc_cell_bc_1")))
c("SC3 installs the partial Read 1 arm before the UMI",
  rna_stages[-1].top().startswith(M.LEFT_PARTIAL_R1 + "N" * 10), True)
c("Protein-only PCR receives barcoded cells directly",
  graph.steps["protein_pcr"].inputs[0].material, "protein_template")
c("Targeted-RNA second-strand reaction receives the treated lysate",
  graph.steps["rna_second_strand"].inputs[0].material, "rna_released")
c.report()
