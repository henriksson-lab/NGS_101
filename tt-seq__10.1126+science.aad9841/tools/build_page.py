#!/usr/bin/env python3
"""Build the TT-seq chemistry page and its conditional read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tt_seq as S
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "tt-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan, = graph.sequencing.values()
    reads = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"], "Captured RNA, converted to cDNA", "include"),
        sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"], "Sample barcode", "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite end of the cDNA fragment", "include"),
    )
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        '<p>A five-minute 4-thiouridine pulse marks newly made RNA. Fragmentation '
        'precedes capture of labelled RNA and conversion to a sequencing library.</p>',
        '<p class="caveat">The source names the NuGEN Ovation Human Blood RNA-seq kit. '
        'The workflow follows the recovered cDNA and its adaptor-bearing product '
        'classes. Exact kit oligos, PCR contacts and loaded sequencing primers '
        'remain unassigned.</p>',
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(reads),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph),
        '<details><summary>Conditional Illumina geometry and preparation sources</summary>',
        info(S.CAPTURE_SOURCE), info(S.KIT_SOURCE), info(S.KIT_WORKFLOW),
        panel(duplex_rows(S.FINAL_LIBRARY, label="Illumina reference"),
              caption=S.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, heading="Conditional sequencing primer sites",
                   required_roles=plan.required_roles, show_read_content=False),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
