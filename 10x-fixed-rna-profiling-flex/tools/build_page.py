#!/usr/bin/env python3
"""Build Flex sequencing readouts and the retained sample workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import flex as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "flex.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                                  plan.acquired_roles, read_length_basis=plan.read_length_basis),
            panel(duplex_rows(library, label=library.name), cls="long", caption=caption),
            info(plan.limitation),
        ))
        references.append(sp.section(
            library, plan.primers, heading=heading, intro=intro, required_roles=plan.required_roles,
            show_read_content=False, read_length_basis=plan.read_length_basis))
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries the 16-base GEM barcode and 12-base UMI in both '
        'libraries. Gene-expression Read 2S identifies the ligated probe '
        'pair from fixed RNA. Protein-expression Read 2N identifies the '
        'antibody feature and its multiplex barcode. Both libraries use '
        'paired 10-base sample-index reads.</p>',
        *readouts,
        '<h2>From two reporter classes to separate indexed libraries</h2>',
        '<p>RNA brings adjacent probe halves together for nick sealing '
        'inside the GEM. Antibody oligos acquire a separate multiplexing '
        'barcode in that same compartment. Both reporter classes receive '
        'the GEM barcode and UMI and are preamplified together. Separate '
        'TS and TN index PCRs finish the two libraries.</p>',
        '<p>The vendor provides both final library layouts. The commercial RNA '
        'probe orders and the exact bond attaching the antibody multiplexing '
        'barcode remain unresolved.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("adjacent", "fixed_labeled_cell"), ("barcoded", "occupied"),
            ("protein_barcoded", "occupied_antibody"),
            ("preamplified", "recovered_reporters"),
            ("flex_pcr_product", "flex_index_template"),
            ("flex_protein_pcr_product", "flex_protein_index_template"),
        )),
        '<details><summary>Oligo orders, primer sites and source scope</summary>',
        info(M.CAVEAT),
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', *references,
        HandoffSection(), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
