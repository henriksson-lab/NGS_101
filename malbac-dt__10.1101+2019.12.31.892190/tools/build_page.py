#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "malbac-dt.html"


def render_page():
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<h3>Automated plate library</h3>',
        read_spec_table(chem.READ_SPECS["Automated plate library"],
                        "The NovaSeq paired 150-base run uses a custom Read 2 primer. "
                        "Its sequence and exact landing remain open."),
        '<h3>Original plate library</h3>',
        read_spec_table(chem.READ_SPECS["Original plate library"],
                        "The original plate has a separate Nextera route. Its acquired read layout remains unassigned."),
        '<h2>Build the identifier-bearing cDNA in the original plate</h2>',
        info("The representative oligo(dT) contact precedes MALBAC amplification and Tru2 addition. "
             "The 20-base UMI consensus comes from read processing. Its physical position and "
             "the ordering of the barcode and UMI regions remain open."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "original_finished", stop_steps={"source_routes"}), cls="long"),
        '<h2>Prepare the pooled original-plate cDNA for sequencing</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "original_library", stop_steps={"original_pool_cleanup"}), cls="long"),
        '<details><summary>Independent automated TruePrep library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "automated_library", stop_steps={"source_routes"}), cls="long"),
        '</details>',
        '<details><summary>Complete plate preparation, pooling and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Final library regions, oligo evidence and source limitations</summary>',
        *(panel(duplex_rows(library, label=heading,
                            unpaired=tuple(seg.name + "'" for seg in library if seg.is_role_token())),
                cls="long", caption=caption)
          for heading, library, _primers, caption, _intro in chem.FINAL_LIBRARIES),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
