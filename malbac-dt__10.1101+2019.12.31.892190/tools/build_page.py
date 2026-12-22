#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "malbac-dt.html"


def render_page():
    graph = chem.protocol_graph()
    original = SequencingReadout(
        "original_library", caption="Original paired U2OS library with inferred Nextera and Tru2-side regions",
        reads=(SourceRead("Read 1", None, "Compatible Nextera contact on the retained S5 arm",
                          "include"),
               SourceRead("Read 2", None, "Inferred entry from the Tru2 side toward the column barcode, "
                          "row barcode and UMI. The exact native register remains open.", "extract")),
        after_html=(f'<p>The submitted mate files for U2OS 210_1 share the stem '
                    f'<code>{chem.U2OS_RUN_FILE_STEM}</code>. The archive identifies the two 151-base '
                    'deposited fields and lists no separate index file. Native index acquisition '
                    'and adapter contacts remain open. '
                    'The published analysis assigns reads to cells using the inner and outer barcodes '
                    'before removing barcode, adapter and UMI sequence for alignment.</p>'),
    )
    automated = SequencingReadout(
        "automated_library", caption="Automated K562 library with unresolved TruePrep termini",
        reads=(SourceRead("Read 1", 150, "Transcript signal", "include"),
               SourceRead("Read 2", 150, "Cell barcode and UMI from the custom-primer side",
                          "extract")),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p><a href="#sequencing-readout">Jump to sequencing readout</a></p>',
        '<h2>From the original plate to the Nextera library</h2>',
        info("The representative oligo(dT) contact precedes MALBAC amplification and Tru2 addition. "
             "The original column primer is inferred to add the Read 2 region before tagmentation. "
             "The later Ix-Tru2 primer adds the sample-index side during library PCR. "
             "The 20-base UMI consensus comes from read processing."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "original_library", stop_steps={"source_routes"},
            omit_unchanged={"original_pool_cleanup"}),
            caption="Original plate cDNA through pooling and Nextera library preparation"),
        '<details><summary>Independent automated TruePrep library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "automated_library", stop_steps={"source_routes"}), cls="long"),
        '</details>',
        '<details><summary>Complete plate preparation, pooling and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>Original plate library</h3>', original.render_library(graph),
        '<h3>Automated plate library</h3>', automated.render_library(graph),
        '</section>',
        '<details><summary>Primer evidence and source limitations</summary>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
