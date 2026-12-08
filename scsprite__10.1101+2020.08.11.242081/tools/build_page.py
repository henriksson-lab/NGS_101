#!/usr/bin/env python3
"""Build native scSPRITE library and sequencing views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scsprite as M
import seqprimers as sp
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "scsprite.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    order = Scene()
    order.strand("identifier order", plan.library.segments,
                 label="Logical tag order on one scSPRITE molecule")
    _, support = M.CAVEAT.split("The original SPRITE", 1)
    support, geometry_note = support.split("The inherited SPRITE guide", 1)
    geometry_note, support_tail = geometry_note.split("The companion view", 1)
    support_tail, scope_note = support_tail.split("Source-scope discrepancy:", 1)
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries the DPM tag and genomic sequence. Read 2 carries '
        'the other five tags. The first three parts identify the nucleus. '
        'All six identify a spatial complex within that nucleus.</p>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_INTRO),
        panel(order.rows(), cls="long", caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        info('Source-scope discrepancy:' + scope_note),
        '<h2>From the three-part nuclear barcode to the six-tag library</h2>',
        '<p>DPM, Odd and Even tags are attached while the nuclei are intact. '
        'Released spatial complexes are retained on beads and acquire three '
        'more tags before crosslink reversal. The recovered six-tag DNA is '
        'amplified and size-selected for sequencing.</p>',
        info('The inherited SPRITE guide' + geometry_note),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("cell_barcoded_nuclei", "washed_tailed_nuclei"),
            ("coupled_nhs_mix", "selected_nuclei"),
            ("spatial_odd_tagged", "immobilized_complexes"),
            ("spatial_even_tagged", "spatial_odd_washed"),
            ("six_tagged_complexes", "spatial_even_washed"),
            ("released_tagged_dna", "selected_reversal_tube"),
            ("amplified", "purified_tagged_dna"),
            ("gel_library_eluate", "diluted_library"),
        )),
        '<details><summary>Identifier order and supporting molecular diagrams</summary>',
        info('The original SPRITE' + support + 'The companion view' + support_tail),
        AnnotationSlot.AFTER_WORKFLOW, '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
