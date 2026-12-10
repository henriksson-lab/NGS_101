#!/usr/bin/env python3
"""Build original CAGE chemistry and the custom single-read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cage as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "cage.html"


def retained_tag(graph):
    """Follow the selected molecule through the source graph's drawn states."""
    materials = graph.materials
    route = Workflow(MolecularState("First-strand RNA–cDNA hybrid",
                                    tuple(materials["hybrid"].state.rows())),
                     track_graph=False)
    route.react("Biotinylate the oxidized RNA ends", materials["biotinylated"].state.rows(),
                name="Biotinylated RNA–cDNA hybrid",
                note="Oxidation precedes biotin addition. In the illustrated cap-complete hybrid, "
                     "the cap and the exposed RNA 3′ end can both carry biotin.")
    route.react("Remove exposed RNA and capture cap-complete hybrids", materials["captured"].state.rows(),
                name="Cap-trapped RNA–cDNA hybrid",
                note="RNase I removes exposed RNA. The cleaned hybrid retains its cap biotin "
                     "and binds to streptavidin.")
    released = Scene()
    released.strand("cDNA", materials["ss_cdna"].state.segments)
    route.react("Release the captured first-strand cDNA", released.rows(), name="Selected ssDNA",
                note="Alkali separates cDNA from the bead-bound RNA.")
    route.react("Ligate the barcoded 5′ SOL linker", materials["linked"].state.rows(),
                name="Linked first strand",
                note="The mixed N6 and GN5 upper strands supply splints for joining "
                     "the lower linker to the first strand.")
    route.react("Copy the second strand", materials["duplex"].state.rows(),
                name="Biotinylated CAGE duplex",
                note="The biotinylated 2nd SOL primer copies the barcode-bearing end.")
    route.react("Cut the 27-base tag with EcoP15I", materials["cap_tag"].state.rows(),
                name="EcoP15I cap tag",
                note="Prior phosphatase treatment reduces linker dimers. EcoP15I leaves "
                     "a two-base cohesive end on the retained cap-proximal fragment.")
    route.react("Ligate the 3′ linker and recapture biotinylated tags",
                duplex_rows(materials["bead_tags"].state), name="Bead-retained dual-linker tag",
                note="The 3′ linker pairs at the two-base end. Bead capture removes excess "
                     "linker and separates the distal cleavage product.")
    route.react("Amplify and recover the 96-base tags",
                duplex_rows(materials["purified_tags"].state), name="Purified CAGE library",
                note="The forward primer completes the P5 side. Bulk PCR products are pooled "
                     "and purified before the tags are denatured for loading.")
    return workflow_panel(route)


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    reads = sp.read_spec_table((
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "Three-base sample barcode, EcoP15I site and 27-position cap-tag window",
                     "extract_then_include"),
    ), "Selected HiSeq 2000 single-read run. Step 61 also offers a 36-cycle GAIIx run.")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The custom CAGE primer reads the three-base sample barcode, the EcoP15I '
        'site and the 27-position cap-tag window. Its last two positions lie in the '
        '3′ linker overlap. The selected '
        'HiSeq 2000 run uses 50 single-read cycles.</p>',
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=M.FINAL_CAPTION),
        '<h2>From the RNA cap to a barcoded 27-base tag</h2>',
        info("The linker diagrams use Table 1 barcode AGA. The reported N6:GN5 mixture "
             "differs between the Introduction and Box 1. Both linker classes are shown. "
             "Tag recovery follows the CAGE-specific 96-base product and elution in Steps 57–58."),
        retained_tag(graph),
        '<details><summary>Read assignments and tag filtering</summary>', reads,
        '<p>TagDust removes linker artifacts before alignment and tag-start counting.</p>',
        '</details>',
        '<details><summary>Full cap trapping, tag recovery and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Linker ratio, barcode labels and QIAquick source differences</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, '</details>',
        '<details><summary>CAGE oligo orders and custom sequencing primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, intro=plan.limitation),
        '</details>',
        '<details><summary>EcoP15I tag window and cycle-test aliquot</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
