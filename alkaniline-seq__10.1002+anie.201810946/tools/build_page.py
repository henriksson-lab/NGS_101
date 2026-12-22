#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "alkaniline-seq.html"


def render():
    graph = chem.protocol_graph()
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<p>AlkAniline-seq locates susceptible bases in endogenous yeast RNA by '
        'sequencing the downstream fragments released by cleavage.</p>',
        '<h2>How cleavage selects RNA for sequencing</h2>',
        '<p>Alkaline treatment fragments RNA and converts susceptible bases to abasic sites. '
        'Phosphatase removes background phosphates before aniline exposes a new 5′ phosphate '
        'at N+1. The selected downstream fragment acquires the 5′ adapter at that phosphate.</p>',
        '<p>Figure 1a depicts the loss of background 5′ phosphates. The Supporting Information '
        'describes the phosphatase treatment in terms of its 3′-end activity.</p>',
        f'<p>{chem.CAVEAT}</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("library", "cleaved"),
        )),
        SequencingReadout(
            "loaded_library", caption="Inferred final library for the named NEBNext branch",
            note="The compatible Read 1 footprint ends at the copied 5′ SR adapter. "
                 "The first mapped base at N+1 reports cleavage at the preceding position N. "
                 "Other lesions that form an abasic site can give the same signal.",
            reads=(SourceRead("Read 1", 50, "Selected RNA fragment from N+1. The analysis counts mapped 5′ starts.",
                              "include"),),
        ),
        '<details><summary>Oligo orders and original sources</summary>',
        info(chem.SOURCE),
        '<ul>' + ''.join(f'<li>{oligo}</li>' for oligo in chem.oligos()) + '</ul>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
