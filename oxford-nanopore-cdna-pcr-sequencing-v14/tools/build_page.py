#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cdna_pcr as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "cdna-pcr.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_cdna_library"]
    library = graph.materials["loaded_cdna_library"]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The SQK-PCS114 workflow sequences amplified cDNA from polyadenylated transcripts.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.ReadContent(plan.acquired_roles[0], "variable",
                           "One amplified cDNA strand, entering from the motor-adapter end",
                           sp.READ_USES["include"]),
        ), "MinKNOW basecalls the translocated cDNA. The UMI lies in the strand-switch-derived "
           "interval. ONT does not disclose the rapid-attachment junction chemistry or the motor-bearing adapter assembly beyond RAP T."),
        panel(library.state.rows(), caption="Representative PCR duplex with the Rapid Adapter and motor attached to the cPRM tag by undisclosed ONT rapid chemistry"),
        '<h2>How native transcript ends become sequencing-library ends</h2>',
        '<p>The CRTA adapter joins the poly(A) end. Reverse transcription copies the RNA '
        'and strand switching adds a UMI and the opposite handle. PCR adds rapid-attachment '
        'tags to the selected cDNA. The Rapid Adapter supplies the pore motor.</p>',
        '<p>The vendor text places the strand-switching cytidines at the first cDNA’s 5′ end. '
        'The model places them at the growing cDNA 3′ end, opposite the RNA 5′ end.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("crta_ligated", "crta_annealed"),
            ("full_cdna", "crta_purified"),
            ("amplified_1", "pcr_input_1"),
            ("library", "selected50"),
        )),
        '<details><summary>Oligo orders, cDNA strand-switch evidence and kit revisions</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
