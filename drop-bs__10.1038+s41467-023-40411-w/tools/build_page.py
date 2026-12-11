#!/usr/bin/env python3
"""Build the Drop-BS workflow and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import drop_bs as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "drop-bs.html"


def render() -> str:
    graph = P.protocol_graph()
    plan, = graph.sequencing.values()
    unpaired = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    route = workflow_from_protocol_graph(
        graph, "loaded_library", stop_steps=frozenset({"end_repair"}),
        omit_unchanged=frozenset({"denature_cleanup", "clean_pre_pcr",
                                  "allocate_library_qc", "mix_for_loading"}),
    )
    return assemble_page(graph, (
        head(P.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>', info(P.SEQUENCING_INTRO),
        panel(duplex_rows(plan.library, label="library", unpaired=unpaired), cls="long", caption=P.FINAL_CAPTION),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        '<h2>From end-repaired chromatin DNA to the indexed library</h2>',
        '<p>The bead barcode marks the genomic fragment before bisulfite conversion. '
        'Random priming copies the converted fragment and adds a sequencing handle. '
        'The first P7 and P5 copies form the duplex that enters index PCR.</p>',
        info("The original cell barcode uses A, G and T. The copied strand therefore uses "
             "A, C and T; Supplementary Figure 1 prints a different symbol for that copy."),
        workflow_panel(route, caption="Barcoding, conversion and copying of the retained Drop-BS fragment"),
        '<details><summary>Full droplet preparation, quality checks and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Sequencing-primer diagrams, component orders and source evidence</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        info(P.CAVEAT), AnnotationSlot.INTRO,
        '<seq>', *oligo_rows(P.oligos()), '</seq>', '</details>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
