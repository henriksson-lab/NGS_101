#!/usr/bin/env python3
"""Build the TT-seq chemistry page and its conditional read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tt_seq as S
from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, render_annotations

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
        ("Release captured RNA in two DTT elutions", "eluted",
         "Reduction breaks the biotin disulfide linkage. Both eluates feed RNA cleanup."),
        ("Recover the RNA for library preparation", "dnase_cleared_rna",
         "Turbo DNase digests residual DNA. The coauthor’s TT-seq method then removes the DNase "
         "inactivation reagent by centrifugation and carries the clarified RNA into the library kit."),
        ("INFERRED — make a strand-marked cDNA duplex", "second_strand_cdna",
         "The kit-family reference incorporates an analogue in the second strand."),
        ("INFERRED — fragment and end-repair the cDNA duplex", "kit_ligation_input",
         "A separate use of the same kit family shows cDNA shearing. The TT-seq source "
         "reports its earlier RNA fragmentation and leaves the library-kit settings open."),
        ("INFERRED — attach adapters to the repaired duplex", "adapted",
         "The kit-family reference has analogue-bearing adapter strands. The study ends and "
         "junctions remain unassigned."),
        ("INFERRED — retain eligible first-strand cDNA", "indac_pcr_input",
         "Cleavage removes the marked strand. InDA-C disables an adapter on affected molecules "
         "in this kit-family reconstruction."),
        ("INFERRED — amplify eligible adapter-bearing cDNA", "library_amplicons",
         "The kit-family product retains both adapter regions. NuGEN does not print the PCR primers, so their contacts are not drawn."),
        ("Present the retained library for HiSeq 1500 sequencing", "library",
         "Late-cycle Qubit measurements guide when to stop amplification. The study reports "
         "two cDNA reads and a separate barcode read. The NuGEN adaptor sequences, and so their boundaries, are not printed in the sources read."),
    ):
        material = materials[product]
        route.react(action, material.state.rows(), name=material.label, note=explanation)
    route.graph_sequencing_endpoint = material.id in graph.sequencing
    return workflow_panel(route)


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    archives = " · ".join(
        f'<a href="https://www.ncbi.nlm.nih.gov/sra/{run}">{run}</a> <code>{label}</code>'
        for run, label in S.ARCHIVE_BARCODE_LABELS
    )
    readout = SequencingReadout(
        "library", caption="INFERRED — retained cDNA between generic P5/P7 ends; NuGEN adaptor interiors not printed",
        reads=S.READS, note="The supplementary Methods report paired-end sequencing on HiSeq 1500.",
        after_html=(
            '<p>The two original paired FASTQ submissions each store 50 bases per mate. '
            'The filenames carry these six-base sample labels. Their position and orientation '
            f'on the physical adapters is not stated by the study or the kit sources read. {archives}</p>'
        ),
    )
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        f'<p class="research-notes"><a href="{S.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<details><summary>Full 4sU capture, library preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<h2>From pulse-labelled RNA fragments to strand-specific cDNA</h2>',
        retained_library(graph),
        readout.render(graph),
        '<details><summary>Read archive comparison</summary>',
        '<p>Four earlier archive entries report 50 deposited bases per spot and share the spot '
        'counts of their respective 100-base paired submissions. One earlier entry explicitly '
        'has a zero-length first field and a 50-base second mate. Those entries have no '
        'separate original mate-file names in the SRA inventory.</p>',
        '</details>',
        '<details><summary>4sU capture and NuGEN kit-family sources</summary>',
        info(S.CAPTURE_SOURCE), info(S.MICHEL_SOURCE), info(S.KIT_SOURCE), info(S.KIT_WORKFLOW),
        '<p>The displayed MinElute cleanup follows the Science paper’s cited capture method. '
        'Michel’s shared K562 and Jurkat TT-seq method instead describes AMPure XP after DTT elution.</p>',
        info(S.KIT_FRAGMENTATION_SOURCE),
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW, collapse_detail_views=True),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True), '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
