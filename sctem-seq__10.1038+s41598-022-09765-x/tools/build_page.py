#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sctem-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = []
    workflows = []
    for terminal, title, stop, content in (
        ("dna_sequencing_pool", "Targeted genomic DNA · MiSeq", "bisulfite_conversion",
         "Alu CpG interval and internal well-index sequence"),
        ("rna_sequencing_pool", "Matched transcriptome · NextSeq", "rna_cdna_cleanup",
         "Transcript-derived cDNA"),
    ):
        plan = graph.sequencing[terminal]
        reads = tuple(sp.read_spec(role, plan.read_lengths.get(role), content,
                                   plan.read_uses[role]) for role in plan.acquired_roles)
        readouts.extend((f"<h3>{title}</h3>", sp.read_spec_table(reads, plan.limitation)))
        workflows.extend((
            f"<h3>{title}</h3>",
            workflow_panel(workflow_from_protocol_graph(
                graph, terminal, stop_steps={stop}), cls="long"),
        ))
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, '<h2>Sequencing readout</h2>', *readouts,
        AnnotationSlot.SEQUENCING, f'<div class="caveat">{chem.CAVEAT}</div>',
        AnnotationSlot.BEFORE_WORKFLOW, '<h2>Library preparation</h2>',
        info("The DNA view starts with the retained bisulfite-converted template. The RNA "
             "view starts with the cleaned, amplified Smart-seq2 cDNA from the same cell."),
        *workflows, AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Full preparation and material outcomes</summary>',
        protocol_graph_panels(graph), '</details>',
        '<details><summary>Key oligo orders</summary><seq>', *oligo_rows(chem.oligos()),
        '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
