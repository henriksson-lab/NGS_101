#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scnmt_seq as chem
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "scnmt-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The EL16 RNA and DNA libraries share plate-well identity. '
        'Native primer landing remains open.</p>',
        '<h3>RNA branch</h3>',
        read_spec_table(chem.READ_SPECS["RNA branch"],
                        "Paired transcript-derived reads report expression."),
        '<h3>DNA branch</h3>',
        read_spec_table(chem.READ_SPECS["DNA branch"],
                        "C/T calls report endogenous methylation and accessibility from marked GpC sites."),
        info("The analysis excludes ambiguous GCG contexts and CCG contexts where off-target "
             "marking can affect interpretation."),
        '<h2>Mark accessible DNA and separate it from poly(A) RNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "rna_bound"), cls="long"),
        '<h2>Convert the recovered DNA and amplify it with the well index</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "converted",
                                                    stop_steps={"clean_dna"}), cls="long"),
        info("Two 6NF-directed synthesis stages produce the input to the PE1.0/iTAG PCR. "
             "The 6NF sequence and native primer contacts remain unassigned."),
        workflow_panel(workflow_from_protocol_graph(graph, "dna_amplified",
                                                    stop_steps={"clean_second"}), cls="long"),
        '<details><summary>Independent RNA library from bead-captured transcripts</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"capture_rna"}), cls="long"), '</details>',
        '<details><summary>Complete production routes, primer preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Final library regions and primer evidence</summary>',
        *(panel(duplex_rows(library, label=heading,
                            unpaired=tuple(seg.name + "'" for seg in library if seg.is_role_token())),
                cls="long", caption=caption)
          for heading, library, _primers, caption, _intro in chem.FINAL_LIBRARIES),
        info(chem.CAVEAT),
        *(info(note) for note in chem.READ_SPECS_NOTE.values()),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
