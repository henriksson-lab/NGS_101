#!/usr/bin/env python3
"""Build the ChEC-seq library page from the recovered cleavage fragments."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations

OUT = HERE.parent / "chec-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The paired reads locate the two ends of recovered yeast cleavage '
        'fragments. The genome-wide distribution of those ends reports cleavage '
        'near chromatin binding sites.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The short cleavage fragments remain in the unbound fraction of the '
        'size selection. Recovery preserves that fraction for library preparation. '
        'The cited preparation supports the inferred TruSeq multiplex route shown. '
        'The defining preparation specifies KAPA library amplification after adapter ligation.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "native_sequenced", stop_steps={"digest_rna"},
            omit_unchanged={"recover_native_repaired", "recover_native_tailed"},
        ), caption="From recovered digest DNA to the candidate TruSeq library"),
        '<details><summary>Complete ChEC preparation and material outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True), '</details>',
        '<details><summary>Historical library sources and independent Orsi adapter reference</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        f'<p>The cited <a href="{chem.HENIKOFF_SI_URL}">2011 library procedure</a> identifies '
        'the end-repair enzymes, dA-tailing and cleanup between the reactions. The 2013 multiplex '
        'procedure changes the adapter family and bead ratios. ChEC names KAPA for amplification.</p>',
        panel(chem.orsi_adapter_scene().rows(),
              caption="Orsi et al. Basic Protocol 3 supplies this adapter reference. "
                      "The 2015 ChEC article does not print its own adapter orders; this is a same-laboratory reference."),
        '<h3>Orsi reference oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        '<details><summary>Corrections to the published result table and DNA-shape analysis</summary>',
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        '</details>',
        SequencingReadout(
            "native_sequenced",
            caption="INFERRED — single-index TruSeq family for the cited multiplex preparation",
            note="The 25-base mates enter opposite ends of recovered yeast cleavage fragments. "
                 "The source does not report the sample-index member or index cycles.",
            reads=(SourceRead("Read 1", 25, "Genomic sequence inward from one fragment end", "include"),
                   SourceRead("Read 2", 25, "Genomic sequence inward from the opposite fragment end", "include")),
        ).render(graph),
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
