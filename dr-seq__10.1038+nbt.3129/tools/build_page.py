#!/usr/bin/env python3
"""Build DR-seq native genome and transcriptome readout views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "dr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for material_id, (heading, _, _, caption, intro) in zip(
        ("dna_library", "rna_library"), M.FINAL_LIBRARIES, strict=True,
    ):
        plan = graph.sequencing[material_id]
        library = plan.library
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_spec_table(M.READ_SPECS[heading], plan.limitation),
        ))
        references.extend((
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
            info(intro),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>', *readouts,
        info("The transcriptome product retains the 8-base Ad-1x cell barcode. Exact native "
             "read allocation for that barcode remains unassigned."),
        panel(M.arna_rows(), cls="long",
              caption="Barcoded antisense RNA intermediate, before the final sequencing adapters."),
        '<h2>From the shared amplification to the indexed genome library</h2>',
        info("The main text gives eight random bases in Ad-2. The supplement specifies "
             "a terminal GGG or TTT. The modeled variable region retains eight positions."),
        info("The biotinylated P3 and P2 orders differ as printed. The genome route retains "
             "the saved supernatant and bead washes after magnetic depletion."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_library", omit_unchanged={
                "p2_assay_allocation", "p2_cleanup", "p3_allocation", "sheared_cleanup",
                "sheared_dna_assay_allocation", "depletion_cleanup", "dna_preindex_recovery",
            }), cls="long", caption="Cell lysate to the indexed genome library"),
        '<details><summary>Independent CEL-Seq-derived transcriptome finishing</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"split"}), cls="long"), '</details>',
        '<details><summary>Full shared preparation, branch workups and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Final library regions, oligo orders and source evidence</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW, *references, '</details>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
