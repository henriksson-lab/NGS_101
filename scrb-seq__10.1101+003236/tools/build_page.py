#!/usr/bin/env python3
"""Build SCRB-seq library finishing from the retained barcoded cDNA."""
from pathlib import Path

import scrb
from page_parts import oligos, preamble, protocol_graph
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head

OUT = Path(__file__).resolve().parents[1] / "scrb-seq.html"


def render() -> str:
    graph = protocol_graph(scrb.SCRB)
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return "\n".join((
        head("SCRB-seq library chemistry"), preamble(scrb.SCRB, complete=True),
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        '<p>Read 1 continues one base into poly(T) after the identifiers. '
        'Read 2 reports cDNA in the mRNA sense.</p>',
        '<h2>Library preparation</h2>',
        '<p>The view starts with purified full-length cDNA retained after quantification. '
        'The earlier per-well oligo(dT) reverse transcription installed the six-base well '
        'barcode and ten-base UMI before pooling. The enrichment PCR adds the sample index.</p>',
        protocol_graph_panels(graph, first_view=((terminal, "quantified_cdna"),)),
        '<details><summary>Full oligo orders and primer placement</summary>',
        oligos(scrb.SCRB),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
