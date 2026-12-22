#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telomere_profiling as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
OUT=HERE.parent/"telomere-profiling.html"
protocol_graph=M.protocol_graph

CAVEAT=("Provenance: reaction conditions and oligos follow the published Science Supplementary Materials "
        "(Materials and Methods pp. 3–4; Table S3, fourteen TeloTag top strands with /5Phos/ and /3BioTEG/; "
        "fig. S1A, NB50 with its six phase splints). Only NB50 splints are printed; the model derives the splint "
        "families of the other TeloTags from their printed strands so that each duplex pairs, and draws NB50. "
        "Published discrepancies: " + "; ".join(M.PUBLISHED_DISCREPANCIES) + ". "
        "INFERRED — the sequencing-adapter DNA is drawn from the adapter strands that ONT prints in its "
        "Chemistry Technical Document (CHTD_500 rev AV, section 15) for current kits; the study used SQK-LSK110 "
        "AMX-F, whose strands ONT does not print separately. Its 3′ dT pairs the end-prep 3′ dA. ONT does not "
        "disclose the motor protein or how it is loaded on the adapter. "
        "Model correction: earlier versions took conditions and splint rows from the superseded bioRxiv v2 preprint "
        "(internal enzymes ClaI/AsiSI/PmeI/BamHI, release by PvuI/PacI/EcoRI, kit SQK-LSK114); the published "
        "Methods specify ClaI, PvuI and SQK-LSK110. Fig. S5 additionally compares AsiSI/PvuI and BamHI/EcoRI "
        "digests to show that fragment length does not affect telomere length; those branches are not drawn.")

def retained_route(graph):
    states = graph.materials
    route = Workflow(MolecularState("Native human chromosome end",
                                    tuple(states["genomic_dna"].state.rows())),
                     track_graph=False)
    route.react("Shorten the genomic DNA and tag the native chromosome end",
                states["telotagged"].state.rows(), name="Telomere with terminal barcode and biotin",
                note="The published Methods place the internal ClaI cut before TeloTag ligation.")
    route.react("Capture tagged telomere molecules on streptavidin",
                states["captured"].state.rows(), name="Bead-bound, barcoded telomere DNA")
    route.react("Release the captured telomere with PvuI",
                states["released"].state.rows(), name="Released telomere retaining its barcode",
                note="The PvuI cut leaves the biotin-bearing remnant on the beads.")
    route.react("Prepare the released ends and attach the sequencing adapter",
                states["loaded_library"].state.rows(), name="Recovered telomere sequencing library",
                note="INFERRED — ONT adapter strands from the ONT Chemistry Technical Document; "
                     "its 3′ dT pairs the added 3′ dA.")
    return workflow_panel(route, cls="long")


def render():
    graph = protocol_graph()
    library = graph.materials["loaded_library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p>Measure human telomere length by sequencing chromosome ends enriched with a '
        'biotinylated sample tag.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "Variable-length DNA read for telomere repeat length and terminal TeloTag",
                         "extract_then_include"),
        ], "The published SQK-LSK110 run uses MinION R9.4.1. Demultiplexing looks "
           "for the 24-base TeloTag barcode near a read end. ONT does not disclose the motor "
           "protein, so which adapter strand enters the pore first is not published."),
        panel(library.state.rows(), caption="INFERRED — representative NB50-tagged human telomere with the ONT adapter DNA (CHTD section 15); motor protein not shown"),
        '<p>Length is measured between the subtelomere boundary and the TeloTag. A terminal '
        '24-base tag match identifies the sample. Adjacent subtelomeric sequence supports '
        'chromosome-end assignment when the alignment is informative.</p>',
        AnnotationSlot.SEQUENCING,
        '<p>The Results summary gives a different order for tagging and digestion. '
        'The diagram follows the Supplementary Methods and places ClaI first. The '
        'printed TeloTag concentrations and table reference also differ.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full restriction, TeloTag capture, released fractions and flow-cell loading</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Oligo orders, published discrepancies and ONT adapter contact</summary>',
        info(M.SOURCE),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{CAVEAT}</div><seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        '<p class="research-notes"><a href="01_telomere-profiling.html">Research notes</a></p></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
