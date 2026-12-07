#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telomere_profiling as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=HERE.parent/"telomere-profiling.html"
protocol_graph=M.protocol_graph

CAVEAT=("Provenance: reaction conditions and oligos follow the published Science Supplementary Materials "
        "(Materials and Methods pp. 3–4; Table S3, fourteen TeloTag top strands with /5Phos/ and /3BioTEG/; "
        "fig. S1A, NB50 with its six phase splints). Only NB50 splints are printed; the model derives the splint "
        "families of the other TeloTags from their printed strands so that each duplex pairs, and draws NB50. "
        "Published discrepancies: " + "; ".join(M.PUBLISHED_DISCREPANCIES) + ". "
        "INFERRED — the ONT reference illustrates a compatible dA/dT contact. "
        "The actual historical SQK-LSK110 motor tip and full assembly remain open. "
        "Model correction: earlier versions took conditions and splint rows from the superseded bioRxiv v2 preprint "
        "(internal enzymes ClaI/AsiSI/PmeI/BamHI, release by PvuI/PacI/EcoRI, kit SQK-LSK114); the published "
        "Methods specify ClaI, PvuI and SQK-LSK110. Fig. S5 additionally compares AsiSI/PvuI and BamHI/EcoRI "
        "digests to show that fragment length does not affect telomere length; those branches are not drawn.")

def render():
    graph = protocol_graph()
    graph.require_publishable()
    return "\n".join([
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p class="research-notes"><a href="01_telomere-profiling.html">Research notes</a></p>',
        info(M.SOURCE),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "Motor-driven nanopore reads from enriched telomere DNA", "include"),
        ], "MinION R9.4.1. The released molecule retains the TeloTag barcode. "
           "The occupied motor-bearing strand and exact first read bases remain open."),
        f'<div class="caveat">{CAVEAT}</div>',
        render_annotations(graph, AnnotationSlot.INTRO),
        info("The walkthrough starts at restriction-shortened DNA with its native telomere "
             "ends. TeloTag ligation adds the barcode and the biotin used for capture. "
             "PvuI release retains the barcode on the telomere molecule."),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(
            graph, first_view=(("recovered_nanopore_library", "digested"),),
        ),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Oligo orders</summary><seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</div>',
    ])


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
