#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "scmt-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>Both libraries come from the same cell.</p>',
        '<h3>Transcriptome library</h3>',
        read_spec_table(chem.READ_SPECS["Transcriptome library"],
                        "Cytosolic cDNA measures transcript abundance."),
        '<h3>DNA methylome library</h3>',
        read_spec_table(chem.READ_SPECS["DNA methylome library"],
                        "Nuclear scRRBS measures genomic methylation through C/T calls after conversion and PCR."),
        info("The nuclear Methods name HiSeq 2500. The Nucleus-6 GEO record GSM2026504 "
             "names HiSeq 2000."),
        '<h2>Attach the methylated adapter to the nuclear DNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "ligated",
                                                    stop_steps={"prepare_ends"}), cls="long"),
        '<h2>Convert and recover the RRBS library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "dna_library",
                                                    stop_steps={"inactivate_ligase"}), cls="long"),
        '<details><summary>Independent cytosolic cDNA library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "submitted_cytosol_library", stop_steps={"separate"}), cls="long"),
        '</details>',
        '<details><summary>Complete preparation, quality checks and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Final library regions and primer evidence</summary>',
        *(panel(duplex_rows(library, label=heading,
                            unpaired=tuple(seg.name + "'" for seg in library if seg.is_role_token())),
                cls="long", caption=caption)
          for heading, library, _primers, caption, _intro in chem.FINAL_LIBRARIES),
        info(chem.CAVEAT),
        *(info(plan.limitation) for plan in graph.sequencing.values()),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
