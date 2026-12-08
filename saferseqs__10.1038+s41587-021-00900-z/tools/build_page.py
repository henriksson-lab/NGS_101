#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "saferseqs.html"


def readout(graph, terminal, title, caption):
    plan = graph.sequencing[terminal]
    return (
        f'<h3>{title}</h3>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unplaced_reads=plan.unplaced_reads),
        panel(duplex_rows(plan.library, label=title), cls="long", caption=caption),
    )


def render():
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>SaferSeqS uses a shared identifier to reconnect the two strands of '
        'native human DNA. The diagrams use the published TP53_342 primer set.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The study pools the products for paired-end sequencing with eight-base '
        'dual indexes. Mate lengths are unassigned. The names below follow '
        'Supplementary Table 7. The main Methods swap the strand names for the '
        'second PCR and the UID-bearing reads.</p>',
        *readout(graph, "crick_library", "Table 7 Crick primer set",
                 "Read 1 starts at the copied 14-base UID. Custom Read 2 starts at the target end."),
        *readout(graph, "watson_library", "Table 7 Watson primer set",
                 "Read 2 starts at the 14-base UID. Custom Read 1 starts at the target end. "
                 "The Watson-set i5 priming site remains unresolved."),
        '<h2>How the same UID links the two PCR families</h2>',
        '<p>A 3′ adapter carries the UID. Copying installs it on the complementary '
        'strand. Separate nested PCRs preserve the original strand identity, and '
        'the two families are matched computationally using the shared UID and '
        'native fragment information.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("sealed", "dephosphorylated"),
            ("crick_library", "crick_template"),
            ("watson_library", "watson_template"),
        )),
        '<details><summary>Oligo orders, strand-label discrepancy and primer contacts</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{M.CAVEAT}</p><p>{M.SEQUENCING_INTRO}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        *(
            sp.section(plan.library, plan.primers,
                       heading=f"Primer contacts for the {label} primer set",
                       required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                       read_uses=plan.read_uses, unplaced_reads=plan.unplaced_reads,
                       show_read_content=False)
            for label, plan in (
                ("Crick", graph.sequencing["crick_library"]),
                ("Watson", graph.sequencing["watson_library"]),
            )
        ),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
