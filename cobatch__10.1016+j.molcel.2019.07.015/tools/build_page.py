#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import cobatch as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT=H.parent/"cobatch.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return "\n".join([
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The two genomic mates map targeted chromatin fragments. A cell identity '
        'combines the inline T5/T7 barcodes from the first plate with the i5/i7 '
        'indexes added in the second plate. The study example’s processing cuts '
        'identify windows containing the inline barcodes; primer occupancy and '
        'the exact index-read cycles remain open.</p>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(plan.library, label="CoBATCH library"), cls="long",
              caption="Representative T5/T7 duplex with N501 and N701. The two "
                      "genomic mates enter from opposite ends; their exact starts "
                      "remain unresolved."),
        '<h2>How the reads are built</h2>',
        '<p>Antibody-directed tagmentation transfers the first-plate barcodes. '
        'The pooled cells move into a second set of wells. Gap filling preserves '
        'the inline barcodes, and the second-well PCR adds i5 and i7. The pooled '
        'indexed DNA is then size selected.</p>',
        '<p>The published adapter table has shifted equivalence notes; the model '
        'follows the printed sequences. The KAPA master-mix catalogue code remains '
        'unresolved.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("tagged_fragments", "chromatin"),
                        ("amplified_library", "released_fragments"),
                        ("library", "initial_ampure_eluate")),
        ),
        '<details><summary>Oligo orders and source discrepancies</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        info(M.CAVEAT), info(plan.limitation),
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
