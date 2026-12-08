#!/usr/bin/env python3
"""Build a sequencing-first view of the Stereo-seq expression library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import stereo_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "stereo-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    precursor = graph.materials["library_circle"]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The patterned capture array gives each captured transcript a spatial '
        'coordinate and a molecular identifier.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        '<p>The expression library is sequenced as DNA nanoballs on DNBSEQ-Tx. '
        'A separate SE25 run on the capture array maps each 25-base CID to a chip '
        'coordinate before tissue RNA is captured.</p>',
        panel(precursor.state, cls="long",
              caption="INFERRED — candidate circular precursor to expression-library nanoballs"),
        '<p>The published splint supports both ends of this candidate. The native '
        'circle strand and amplification-primer contact remain unresolved, as do the '
        'in-house Tn5 junction and sample-specific acquisition lengths.</p>',
        '<h2>From surface capture to expression-library nanoballs</h2>',
        '<p>The surface oligo contributes the CID and MID to the cDNA. Sources differ '
        'on the CID precursor and poly(dT) tract, as detailed below.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("switched", "capture_surface"),
                        ("linear", "library_pcr_aliquot"),
                        ("sequencing_dnbs", "purified")),
        ),
        '<details><summary>Source discrepancies, contacts and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
