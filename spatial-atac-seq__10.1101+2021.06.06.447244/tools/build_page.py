#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "spatial-atac-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>Two perpendicular in-tissue barcode ligations assign accessible chromatin '
        'fragments to tissue pixels.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(M.SEQUENCING_INTRO),
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        panel(M.final_rows(),
              caption="Representative indexed spatial fragment with the two ligated barcodes"),
        info(plan.limitation),
        '<p>Preprocessing extracts A and B from raw Read 1. Its rebuilt Read 1 contains the '
        'genomic sequence and its rebuilt Read 2 carries the spatial barcodes.</p>',
        '<h2>How accessible DNA acquires spatial and sample identifiers</h2>',
        '<p>Tn5 adds the tagged end. The first splint attaches barcode A, and the second '
        'attaches barcode B. Gap fill and PCR complete the final library ends.</p>',
        '<p>The later protocol prints a different Tn5ME-A sequence. The defining '
        '2022 paper’s sequence pairs with the published first ligation linker.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged_fragment", "permeabilized"),
            ("ab_barcoded", "tagged_fragment"),
            ("preamp", "purified_dna"),
            ("amplified", "retained_production_template"),
        )),
        '<details><summary>Oligo orders, defined primer placement and source comparison</summary>',
        AnnotationSlot.INTRO,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
