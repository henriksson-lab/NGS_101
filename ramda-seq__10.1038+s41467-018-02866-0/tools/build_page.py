#!/usr/bin/env python3
"""Build the standard-plate RamDA-seq chemistry page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ramda_seq as S
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "ramda-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> samples cDNA from single-cell total RNA. '
        'The standard plate pool uses a single 76-cycle NextSeq read. '
        'Nextera XT i7 and i5 indices identify each well; the article does not report the index-read cycles.</p>',
        sp.diagram(plan.library, plan.primers, caption="INFERRED — Read 1 enters the retained RamDA cDNA"),
        '<p class="caveat">The library drawing shows one compatible Nextera XT '
        'fragment with the standard Nextera XT primers (inferred). Hayashi et al. do not '
        'print the index member used for each well, so the index windows stay symbolic.</p>',
        '<details><summary>Read settings and archived sample</summary>',
        sp.read_spec_table(S.READ_SPECS, S.READ_SPECS_NOTE),
        sequencing_limitation(plan),
        '<p>The first 4,096 archived spots for mouse ES sample RamDA_00h_G03 '
        'contain one 35–76-base read apiece. The sampled reads leave the inferred adapter '
        'structure unconfirmed. <a href="https://www.ebi.ac.uk/ena/browser/view/SRR5516758">'
        'SRR5516758</a></p>',
        '</details>',
        '<h2>How the library is built</h2>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("post_pcr_retained", "cleaned"),)),
        '<details><summary>Mouse NSR primer orders and binding diagrams</summary>',
        f'<p class="caveat">{S.CAVEAT}</p>',
        '<p>All 408 first-strand orders match the Ozsolak mouse pool. Each second-strand '
        'order is the reverse complement of the first-strand order with the same row number. '
        'The two pictured primers illustrate a compatible copying route. The '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5809388/#MOESM6">study oligo table</a> '
        'lists the two full pools.</p>',
        '<seq>', *S.oligos(), '</seq>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Separate C1 procedure and reported temperature</summary>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '</details>',
        f'<p><a href="{S.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
