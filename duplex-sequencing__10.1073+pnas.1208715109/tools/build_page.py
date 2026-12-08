#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import duplex_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "duplex-sequencing.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>The original human mitochondrial DNA assay uses complementary end tags '
        'to link the two strand consensuses from a single duplex.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        '<p>In the corrected HiSeq 2000 procedure, both mates start with 12 tag '
        'bases followed by <code>CAGTA</code>. Processing extracts the tags and '
        'trims the spacer plus four adjacent genomic bases. Mate lengths and '
        'the executed index cycles remain unassigned.</p>',
        panel(duplex_rows(plan.library, label="Amplified duplex library"), cls="long",
              caption="Read 1 and Read 2 enter from opposite ends. The pair of tags α and β in "
                      "reciprocal order identifies complementary strand families."),
        '<h2>How the original duplex acquires complementary tags</h2>',
        '<p>The corrected 2013 supplement puts dT on the insert and dA on the '
        'adapter. Ligation joins the duplex tags to the two fragment ends. '
        'PCR copies the Y arms before the strand families are read.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("t_tailed", "selected"),
            ("tagged", "tail_cleanup_kept"),
            ("library", "pcr_template"),
        )),
        '<details><summary>Corrected oligo orders, daughter-strand reference and primer positions</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, plan.primers,
                   required_roles=plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                   read_uses=plan.read_uses, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
