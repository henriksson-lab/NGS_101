#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import isoseq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "pacbio-isoseq.html"


def render(model) -> str:
    graph = model.protocol_graph()
    plan = graph.sequencing["sequencing_ready_library"]
    if plan.library.top().upper() != model.SMRTBELL.pass_sequence.upper():
        raise ValueError("the displayed Iso-Seq circle differs from the sequencing circuit")
    return assemble_page(graph, (
        head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{model.TITLE}</h1>', info(model.SOURCE),
        '<p>The monomer workflow converts native polyadenylated transcripts to '
        'sample-barcoded cDNA in circular SMRTbell templates.</p>',
        f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(model.READ_SPECS, "Repeated passes traverse both orientations of the "
                           "same cDNA to make one HiFi consensus. The sample barcode lies in "
                           "the amplified cDNA. Exact hairpin bases and sequencing-primer entry remain open."),
        panel(model.final_rows(), caption="Representative bc01 monomer with two hairpins closing one cDNA insert"),
        '<h2>How native transcripts become circular sequencing templates</h2>',
        '<p>Reverse transcription and template switching make cDNA with two terminal '
        'handles. PCR incorporates the sample barcode. End repair and A-tailing '
        'prepare the cDNA for hairpin ligation, and nuclease treatment removes susceptible open molecules.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("full", "annealed_rna"),
            ("amplified", "full_clean"),
            ("tailed", "spk3_input"),
            ("closed", "tailed"),
            ("digested", "closed_clean"),
        )),
        '<details><summary>Barcoded cDNA intermediate</summary>',
        HandoffSection(), '</details>',
        '<details><summary>Oligo orders, full sequencing circuit and revision evidence</summary>',
        AnnotationSlot.SEQUENCING, f'<div class="caveat">{model.CAVEAT}</div>',
        info(plan.limitation), '<seq>', *oligo_rows(model.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
