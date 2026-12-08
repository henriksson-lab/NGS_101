#!/usr/bin/env python3
"""Build a sequencing-first view of the size-fractionated 4sU branch."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, deposited_read_layouts

OUT = HERE.parent / "sf4su-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    library = graph.materials["loaded_library"].state
    spec = chem.SPEC
    return assemble_page(graph, (
        head(spec.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(spec.READ_SPECS, spec.READ_SPECS_NOTE),
        '<p>GSM5452295 is the deposited size-selected HEK293 sample. The four NextSeq '
        '500 lane records contain one 75-base read per spot. The article describes '
        'both transcript ends; alignment provides the 5′ and 3′ coordinates from '
        'the RNA-derived sequence.</p>',
        panel(library.rows(), cls="long",
              caption="INFERRED — library built with the dated E7300 guide’s adapter and primer family"),
        '<p>The study kit revision, actual index member and full primer landings remain open.</p>',
        '<h2>From labelled short RNA to an adapter-primed library</h2>',
        '<p>Capture enriches RNA containing pulse-incorporated 4sU. The retained RNA '
        'can also contain sequence made before the pulse. Gel selection retains '
        'short RNA; the article and deposit differ on exact gel bounds. The '
        'study and predecessor also differ on the capture wash salt.</p>',
        '<p>RppH can expose a 5′ phosphate. The dated kit reference then shows '
        'adapters added to compatible RNA ends, reverse transcription and amplification.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("enriched_rna", "biotin_cleanup_rna"),
                        ("selected_rna", "column_elution_rna"),
                        ("decapped_rna", "size_selected_retained"),
                        ("library_adapter_product", "decap_recovery_rna"),
                        ("library_cdna", "library_adapter_product"),
                        ("library_amplified", "indexed_first_duplex")),
        ),
        '<details><summary>Published differences, archive lanes and dated kit oligos</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        info(spec.CAVEAT), deposited_read_layouts(plan),
        '<seq>', *oligo_rows(spec.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
