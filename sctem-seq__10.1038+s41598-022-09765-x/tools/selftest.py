#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from build_page import render
from checks import Check, Source, have
from chemdraw import revcomp
import chem as M
from pcr import PrimerExtension
from presentation_audit import placeholder_outputs, sequencing_end_problems
import seqprimers as sp
from storage import sources_root

checks = Check()
graph = M.protocol_graph()
dna, rna = (graph.sequencing[key].library for key in ("dna_sequencing_pool", "rna_sequencing_pool"))
pool = graph.materials["pooled_amplicons"].state
right = PrimerExtension(pool, M.DNA_P7, len(M.ALU_RIGHT_ARM), "Outer P7 family first copy")
left = PrimerExtension(right.product(), M.DNA_P5, len(M.ALU_LEFT_ARM), "Outer P5 reciprocal copy")
checks("the actual A1 precursor yields the visible outer ends by reciprocal copying",
       PrimerExtension.matches_reference(left.product(), dna), True)
checks("read mates encounter the two exact A1 internal well indexes",
       [sp.locate(dna, sp.TRUSEQ[key], n=8).reads.upper() for key in ("R1", "R2")],
       [M.ALU_I501, M.ALU_I701])
checks("the genomic outer ends are the complete compatible NEBNext primer orders",
       (dna.top()[:len(M.DNA_P5)], dna.top()[-len(M.DNA_P7):].upper()),
       (M.DNA_P5.top(), revcomp(M.DNA_P7.top())))
checks("the matched RT uses the bead-bound capture primer from separation",
       [port.material for port in graph.steps["rna_reverse_transcription"].inputs[:2]],
       ["rna_branch", "rna_branch"])
rt_binding, = graph.steps["rna_preparation"].geometry.bindings()
checks("ISPCR lands on the copied G&T switch body",
       rt_binding.anneal_nt, len(M.ISPCR))
_, rna_p7 = graph.steps["rna_xt_index"].geometry.bindings()
rna_p5 = PrimerExtension(rna_p7.product(), M.RNA_P5, len(M.nx.S5),
                         "Nextera XT reciprocal index copy")
checks("the actual gap-filled RNA fragment yields both drawn Nextera XT terminal arms",
       PrimerExtension.matches_reference(rna_p5.product(), rna), True)
checks("matched RNA has both source-compatible insert-entry contacts",
       [bool(sp.locate(rna, sp.NEXTERA[key])) for key in ("R1", "R2")], [True, True])
checks("MiSeq and NextSeq retain their independent DNA and RNA molecular stocks",
       tuple(graph.sequencing), ("dna_sequencing_pool", "rna_sequencing_pool"))

source = Source(sources_root() / HERE.parent.name / "s41598-022-09765-x_supp_41598_2022_9765_MOESM2_ESM.xlsx.txt",
                "Exact published scTEM Supplementary Tables S1/S2, A1 example")
if have(checks, source):
    workbook = source.path.read_text()
    checks("both A1 indexed primer orders are printed in the original panel",
           [primer in workbook for primer in (M.ALU_A1_FORWARD, M.ALU_A1_REVERSE)], [True, True])
markup = render()
checks("each visible retained reaction output has known sequence", placeholder_outputs(markup), [])
checks("both readout ends match their visible production paths", sequencing_end_problems(markup), [])
checks.report()
