#!/usr/bin/env python3
"""Build the paired-end CAGEscan readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "cagescan.html"


def retained_library(graph):
    materials = graph.materials
    route = Workflow(MolecularState("Template RNA", tuple(materials["rna"].state.rows())),
                     track_graph=False)
    cap_linked = Scene()
    cap_linked.strand("Selected cDNA", materials["switched"].state.strands["cap_linked"].segs)
    route.react("Random-prime cDNA and copy the template-switch oligo", cap_linked.rows(),
                name="Cap-linked first strand",
                note="The random primer defines the downstream end. The template switch "
                     "introduces the inline barcode near the cap-proximal end.")
    semi = materials["semi_pcr_product"].state
    route.react("Copy the first strand and amplify by semi-suppressive PCR",
                duplex_rows(semi, unpaired=tuple(part.name + "'" for part in semi if part.is_role_token())),
                name="Selected semi-suppressive duplex",
                note="The forward primer contacts the copied template-switch handle. "
                     "The resulting duplex supplies the reverse contact for later cycles.")
    final = materials["adapter_pcr_product"].state
    route.react("Replace the semi-suppressive ends by paired-end library PCR",
                duplex_rows(final, unpaired=tuple(part.name + "'" for part in final if part.is_role_token())),
                name="Paired-end library with inline barcode",
                note="One reverse contact is supported. Competing forward registers leave "
                     "the complete product unresolved. Independently barcoded libraries are pooled after cleanup.")
    return workflow_panel(route)


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["ga2_ready_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info("Read 1 maps the cap-proximal end after the inline three- or six-base template-switch barcode. "
             "Read 2 maps the random-primed downstream site. Each aligned pair therefore "
             "links a transcription start to a downstream position in that cDNA. "
             "The original Genome Analyzer II uses the custom primer pair from Table 8. "
             "The matched I75 deposit records the inline barcode TTT and retains 30 and 36 "
             "bases for the two transcript reads. "
             "The inward-PCR candidate below supports both read starts. The native final PCR "
             "register and instrument cycle mask remain open."),
        panel(duplex_rows(library, label="CAGEscan library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        '<h2>From cap-proximal template switching to the paired-end library</h2>',
        info("The publisher corrected the concentration units for both PCR primer mixes "
             "from millimolar to nanomolar. The reactions follow the corrected units."),
        retained_library(graph),
        '<details><summary>Read assignments and handling</summary>',
        sp.read_spec_table(M.READ_SPECS),
        info('The <a href="https://www.ncbi.nlm.nih.gov/sra/DRX000214">I75 archive experiment</a> '
             'splits a 72-base spot into a 3-base inline barcode, 3 bases labelled adapter '
             'and two biological intervals of 30 and 36 bases.'), '</details>',
        '<details><summary>Full library preparation, pilot PCRs and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Publisher correction to primer concentration units</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Printed CAGEscan oligos and end-assembly limits</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), info(plan.limitation),
        AnnotationSlot.SEQUENCING, '</details>',
        '<details><summary>PCR intermediates and candidate sequencing-primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
