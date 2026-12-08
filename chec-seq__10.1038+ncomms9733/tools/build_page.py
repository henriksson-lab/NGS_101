#!/usr/bin/env python3
"""Build the ChEC-seq library page from the recovered cleavage fragments."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "chec-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    strand = graph.materials["native_library"].state.strands["native"]
    endpoint = Scene()
    endpoint.strand("retained", strand.segs, label=strand.label)
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The paired reads locate the two ends of recovered yeast cleavage '
        'fragments. The genome-wide distribution of those ends reports cleavage '
        'near chromatin binding sites.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS),
        panel(endpoint.rows(), cls="long",
              caption="INFERRED — regional map of the recovered yeast insert between "
                      "library ends. The 25-base HiSeq 2500 mates enter opposite insert "
                      "ends. Historical adapter identities, exact read-primer contacts "
                      "and index acquisition remain open."),
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>The short cleavage fragments remain in the unbound fraction of the '
        'size selection. Recovery preserves that fraction for library preparation. '
        'The cited protocols support a regional end-preparation and ligation model. '
        'The defining preparation specifies KAPA library amplification after adapter ligation.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("selected_fragments", "extracted_dna"),
                                          ("native_ligated", "recovered_chec"),
                                          ("native_library", "native_prepared"))),
        '<details><summary>Historical library sources and independent Orsi adapter reference</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        panel(chem.orsi_adapter_scene().rows(),
              caption="Orsi et al. Basic Protocol 3 supplies this adapter reference. "
                      "The ChEC-seq study’s adapter stock remains unassigned."),
        '<h3>Orsi reference oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        '<details><summary>Corrections to the published result table and DNA-shape analysis</summary>',
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
