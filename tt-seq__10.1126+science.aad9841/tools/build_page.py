#!/usr/bin/env python3
"""Build the TT-seq chemistry page and its conditional read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tt_seq as S
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "tt-seq.html"


def retained_library(graph):
    materials = graph.materials
    route = Workflow(MolecularState("Pulse-labelled cells", tuple(materials["labelled_rna"].state.rows())),
                     track_graph=False)
    for action, product, explanation in (
        ("Extract study RNA and add spike-in controls", "extracted_rna",
         "A five-minute 4sU pulse labels new RNA. The ERCC species are independent controls "
         "added during extraction; the fixed sequence shown belongs to unlabelled ERCC-00145."),
        ("Fragment the RNA, then biotinylate 4sU", "biotinylated",
         "Fragmentation comes before capture, so the labelled portion of an RNA can be separated "
         "from pieces without 4sU."),
        ("Retain and wash streptavidin-bound RNA", "captured",
         "The magnetic column retains RNA through its biotin tag."),
        ("Release captured RNA with DTT", "eluted",
         "Reduction breaks the biotin disulfide linkage. Purified RNA goes into the library kit."),
        ("INFERRED — make a strand-marked cDNA duplex", "second_strand_cdna",
         "The kit-family reference incorporates an analogue in the second strand."),
        ("INFERRED — attach adapters to the repaired duplex", "adapted",
         "The kit-family reference has analogue-bearing adapter strands. The study ends and "
         "junctions remain unassigned."),
        ("INFERRED — retain eligible first-strand cDNA", "selected_cdna",
         "Cleavage removes the marked strand. InDA-C disables an adapter on affected molecules "
         "in this kit-family reconstruction."),
        ("INFERRED — amplify eligible adapter-bearing cDNA", "library_amplicons",
         "The kit-family product retains both adapter regions. Native PCR contacts remain open."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    return workflow_panel(route)


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    reads = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"], "Captured RNA, converted to cDNA", "include"),
        sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"], "Sample barcode", "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite end of the cDNA fragment", "include"),
    )
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        f'<p class="research-notes"><a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("The study reports two 50-base reads from opposite ends of each cDNA fragment "
             "and a six-base sample barcode for demultiplexing on HiSeq 1500. "
             "The archived mate lengths remain unresolved. Native NuGEN adapter sequences, "
             "PCR contacts and sequencing-primer sites remain open."),
        panel(graph.materials["library"].state.rows(),
              caption="INFERRED — retained cDNA and adapter regions in the historical kit-family model"),
        '<h2>From pulse-labelled RNA fragments to strand-specific cDNA</h2>',
        retained_library(graph),
        '<details><summary>Read assignments and archive comparison</summary>',
        sp.read_spec_table(reads), sequencing_limitation(plan), '</details>',
        '<details><summary>Full 4sU capture, library preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>4sU capture and NuGEN kit-family sources</summary>',
        info(S.CAPTURE_SOURCE), info(S.KIT_SOURCE), info(S.KIT_WORKFLOW),
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True), '</details>',
        '<details><summary>Illumina reference primer sites</summary>',
        panel(duplex_rows(S.FINAL_LIBRARY, label="Illumina reference"), caption=S.FINAL_CAPTION),
        sp.section(plan.library, plan.primers, heading="Conditional sequencing primer sites",
                   required_roles=plan.required_roles, show_read_content=False),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
