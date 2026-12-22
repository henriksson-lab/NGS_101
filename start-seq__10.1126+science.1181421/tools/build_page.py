#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "start-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    five = SequencingReadout(
        "five_loaded_library", caption="GSM463298 library with compatible v1 kit ends",
        reads=(SourceRead("Read 1", None, "Starts at the RNA 5′ end and reads toward its 3′ end.",
                          "include"),),
    )
    three = SequencingReadout(
        "three_loaded_library", caption="GSM463299 library with inferred reciprocal arms and 3′ read entry",
        reads=(SourceRead("Read 1", None, "Starts at the RNA 3′ end and reads toward its 5′ end.",
                          "include"),),
    )
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map initiation and promoter-proximal pausing from the ends of short capped nuclear RNAs. '
        '<a href="https://doi.org/10.1126/science.1181421">Nechaev et al. (2010)</a>.</p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>Standard 5′-end library for initiation</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "five_library_recovered", stop_steps={"five_digest_uncapped"},
        ), caption="Compatible standard-linker production"),
        '<h2>Custom 3′-end library for pausing</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "three_library_recovered", stop_steps={"three_digest_uncapped"},
        ), caption="Independent custom-linker production"),
        '<details><summary>Full preparation and material outcomes for both libraries</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Historical kit evidence and separate primer contacts</summary>',
        f'<p>{chem.SOURCE} {chem.SOM}.</p>',
        f'<p><a href="{chem.KIT_URL}">{chem.KIT_SOURCE}</a></p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both untreated S2 deposits report single-end Genome Analyzer II sequencing. '
        'Analysis trimmed reads to 26 bases. Acquired cycles remain open.</p>',
        '<h3>RNA 5′-end library</h3>',
        five.render_library(graph),
        '<h3>RNA 3′-end library</h3>',
        three.render_library(graph),
        '</section>',
        '</main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
