#!/usr/bin/env python3
"""Build the NEBNext E6420 cellular RNA library and recommended readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import low_input_rna as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "nebnext-single-cell-low-input-rna.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="E6420 cellular cDNA library", unpaired=unpaired),
              caption="Regional transcript-derived library with a separately selected adapter and index kit"),
        info("The manual gives paired 75-base reads as a typical setting. Both mates "
             "report cDNA. The separately chosen oligo kit controls the index architecture "
             "and exact arm sequences. Run cycles remain experiment-specific."),
        '<h2>From template-switched cDNA to the USER-dependent library</h2>',
        info("The cellular route uses the source RT primer and template-switch oligo "
             "to install amplification handles. The retained cDNA is amplified, "
             "fragmented and dA-tailed. A hairpin adapter ligates to the prepared DNA, "
             "and USER opens the hairpin before index PCR."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "prepared_rna"),
            ("wta_product", "switched"),
            ("user_treated", "cdna_for_fs"),
            ("index_pcr_product", "ligation_pcr_aliquot"),
        )),
        '<details><summary>Hairpin and blunt-end reference geometry</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
