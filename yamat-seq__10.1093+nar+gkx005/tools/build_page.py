#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "yamat-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile native mature tRNAs through their discriminator and CCA end. '
        '<a href="https://doi.org/10.1093/nar/gkx005">Shigematsu et al. (2017)</a>.</p>',
        '<p>The Y-3′ adapter’s terminal chemistry differs between the published Methods order '
        '(/3ddC/) and Results description (3′ OH). The drawing follows the Methods order.</p>',
        '<h2>From the mature tRNA ends to the amplified library</h2>',
        '<p>The contact view uses the published synthetic tRNA example to show both nicks. '
        'The retained path shows a native G-discriminator class with Y5-C, followed by '
        'the inferred TruSeq Small RNA amplification route.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(("purified", "recovered"),)),
        '<details><summary>Published oligos, contact example and kit evidence</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            "sequencing_handoff", caption="Inferred TruSeq library from the native G-discriminator class",
            note="The compatible Read 1 footprint ends immediately before the 13-base Y5 extension. "
                 "The tRNA follows at base 14, leaving up to 87 bases of tRNA sequence in a 100-base read.",
            reads=(SourceRead("Read 1", 100, "13 bases of Y5 followed by mature-tRNA-derived cDNA", "include"),),
        ),
        AnnotationSlot.SEQUENCING,
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
