#!/usr/bin/env python3
"""Build the Jurkat ChRO-seq readout and retained library route."""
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

OUT = HERE.parent / "chro-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal = "jurkat_submitted_library"
    deposits = " and ".join(f'<a href="https://www.ebi.ac.uk/ena/browser/view/{run}">{run}</a>'
                           for run in M.JURKAT_RUN_SAMPLES)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS),
        panel(graph.materials[terminal].state.rows(), cls="long", caption=M.FINAL_CAPTION),
        f'<p>The two Jurkat NextSeq 500 deposits describe one genomic read and a {M.JURKAT_SPOT_LENGTH}-base spot. '
        'The mapped read’s 5′ end marks the nascent RNA 3′ end. Exact instrument cycles '
        f'and separate index acquisition are unassigned. {deposits}</p>',
        '<h2>From the recovered RNA 3′ end to a sequencing duplex</h2>',
        '<p>Run-on incorporates biotin close to the nascent RNA 3′ end before hydrolysis. '
        'Streptavidin enrichment retains that labelled region through library preparation. '
        'VRA3 joins the RNA 3′ end before 5′ end repair. VRA5 then joins the phosphorylated RNA '
        '5′ end. The final library copies both end-adapter intervals and the intervening RNA.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("ligated3", "first_rna"),
            ("phosphorylated", "second_rna"),
            ("ligated5", "ready5"),
            ("library", "third_rna"),
        )),
        '<details><summary>Read evidence and sample-specific molecule identifiers</summary>',
        info(graph.sequencing[terminal].limitation), AnnotationSlot.SEQUENCING, '</details>',
        '<details><summary>Predecessor oligos and alternate primer contacts</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
