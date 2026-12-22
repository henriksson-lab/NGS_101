#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import MolecularState, Workflow, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, SequencingReadout, assemble_page

OUT = HERE.parent / "nextera-xt.html"


def retained_route(graph, library_rows):
    genomic = graph.materials["dna"]
    workflow = Workflow(MolecularState("Native genomic DNA",
                                       tuple(genomic.state.rows())), track_graph=False)
    tagged = graph.materials["neutralized"]
    workflow.react("INFERRED — fragment DNA and transfer partial adapter arms", tagged.state.rows(),
                   name="Neutralized tagmentation products",
                   note="The reference S5 and S7 arms sit at opposite 5′ ends. Their exact native gaps remain open.")
    extended = graph.materials["extended"]
    workflow.react("Extend tagmented fragments during the initial PCR hold", extended.state.rows(),
                   name="Tagmented material entering index amplification",
                   note="The 72 °C hold precedes cycling. The extent of fill-in is unresolved.")
    indexed = graph.materials["index_pcr_product"]
    workflow.react("Add the flow-cell arms and XT-v2 indexes by PCR", indexed.state.rows(),
                   name="Inferred full-length indexed duplex",
                   note="P5 and P7 flank the library. N701 illustrates the eight-base i7 family.")
    workflow.react("Recover the normalized sequencing library", library_rows,
                   name="Bead-normalized single-stranded library class",
                   note="After PCR cleanup and bead normalization, alkaline recovery releases "
                        "single strands. The retained polarity is unassigned.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    rows = graph.materials["library"].state.rows()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>The standard Illumina workflow prepares genomic DNA with XT-v2 indexing '
        'and bead normalization.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full tagmentation, cleanup, quality control and normalization</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Kit evidence and conditional index-primer contacts</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Read 1 and Read 2 enter opposite ends of the same genomic insert. Each '
        'XT-v2 index occupies eight bases on the molecule. The sequencing run determines the '
        'acquired read lengths, indexes and platform-specific i5 workflow.</p>',
        SequencingReadout("library", note=chem.SOURCE_LIMITATION,
                          caption="Inferred alignment of the two library orientations").render_library(graph),
        AnnotationSlot.SEQUENCING,
        '</section>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
