#!/usr/bin/env python3
"""Build the native human Fiber-seq view."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import fiber_seq as S
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "fiber-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join([
        head(S.TITLE),
        '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        '<h1>Fiber-seq — native chromatin marking</h1>', info(S.SOURCE),
        f'<p><a href="{S.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From marked chromatin to a native sequencing library</h2>',
        '<p>Hia5 methylates accessible adenines in native chromatin. '
        'After extraction, mechanical shearing shortens the original DNA '
        'for PCR-free library preparation. The DNA window is an internal example from the '
        'published K562 CTCF locus. Individual methylated bases remain unassigned.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("marked", "nuclei"), ("shear_out", "dna_for_shearing"),
            ("prepared_library", "shear_out"), ("library", "prepared_library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Sequel II System 2.0 records bases and polymerase timing as the polymerase '
        'circulates through both hairpins and copies both strands of the native K562 insert. '
        'The repeated insert passes provide subreads for circular-consensus base calling. '
        'The methylation analysis groups subreads by sequencing well and uses interpulse '
        'durations to call methylated adenines.</p>',
        panel(graph.materials["library"].state.rows(), cls="long",
              caption="INFERRED — closed K562 SMRTbell with two standard SMRTbell hairpins. "
                      "The sequencing primer pairs in a hairpin loop (standard primer v4 contact, inferred)."),
        sp.read_spec_table(S.READ_SPECS),
        '<p>The K562 methylation pipeline starts from insert subreads and maps them to hg38. '
        'It groups mapped subreads by sequencing well and analyzes individual molecules '
        'with at least ten mapped subreads. Its score threshold depends on both coverage '
        'and the read collection. At 20 mapped subreads, the threshold is 18 for each '
        'replicate 1 collection and 15 for replicate 2. '
        '<a href="https://doi.org/10.5281/zenodo.3743228">Original Fiber-seq analysis code and calibration tables</a></p>',
        '<p>Three representative archive headers, one from each K562 rep1 run group and one '
        'from rep2, report Sequel II Binding Kit 1.0 and Sequencing Plate 1.0. '
        'A matching archive record for the illustrated 2.0 branch remains open. '
        '<a href="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&amp;'
        'id=10344498,10344497,10344499&amp;retmode=xml&amp;rettype=full">NCBI original-file metadata</a></p>',
        sequencing_limitation(plan),
        '</section>',
        '<details><summary>Library evidence and source variants</summary>',
        info(S.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
