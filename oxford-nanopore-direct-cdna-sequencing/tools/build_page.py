#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import direct_cdna as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from nanopore_library import single_strand_rows
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = H.parent / "direct-cdna.html"


def render(model) -> str:
    graph = model.protocol_graph()
    plan = graph.sequencing["loaded_cdna_library"]
    return assemble_page(graph, (
        head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{model.TITLE}</h1>', info(model.VENDOR_PROTOCOL),
        '<p>The historical unbarcoded route converts native polyadenylated transcripts '
        'into PCR-free cDNA for PromethION sequencing.</p>',
        f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.ReadContent(plan.acquired_roles[0], "variable",
                           "One PCR-free cDNA strand, entering from the motor-bearing end",
                           sp.READ_USES["include"]),
        ), "The vendor protocol describes a library and loading route. An executed "
           "sample run, the exact leading bases and the complete motor assembly remain open."),
        panel(single_strand_rows(plan.library), caption="Regional motor-entry view of the adapter-ligated cDNA"),
        '<h2>How a native transcript becomes a PCR-free nanopore template</h2>',
        '<p>VNP primes on the poly(A) tail. Reverse transcription and strand switching copy '
        'the transcript. RNA removal precedes second-strand synthesis. End preparation '
        'adds dA overhangs for ligation to the dT adapter.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("hybrid", "annealed"),
            ("single_cdna", "hybrid"),
            ("duplex", "second_strand_prepared"),
            ("tailed", "cdna_for_end_prep"),
            ("library", "clean_end_cleaned"),
        )),
        '<details><summary>Historical kit, conditional VNP assignment and oligo model</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(model.SOURCE), f'<div class="caveat">{model.CAVEAT}</div><seq>',
        *oligo_rows(model.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
