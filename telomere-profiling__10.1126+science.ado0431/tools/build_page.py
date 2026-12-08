#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import telomere_profiling as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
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
    library = graph.materials["loaded_library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p class="research-notes"><a href="01_telomere-profiling.html">Research notes</a></p>',
        info(M.SOURCE),
        '<p>Native human chromosome ends are enriched and sequenced as telomere-bearing DNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "Variable-length DNA read for telomere repeat length and terminal TeloTag",
                         "extract_then_include"),
        ], "The published SQK-LSK110 run uses MinION R9.4.1. Demultiplexing looks "
           "for the 24-base TeloTag barcode near a read end. The occupied motor-bearing "
           "strand and first translocated bases remain open."),
        panel(library.state.rows(), caption="Representative released NB50-tagged human telomere with unresolved motor entry"),
        AnnotationSlot.SEQUENCING,
        '<h2>How native telomeres acquire a recoverable tag</h2>',
        '<p>After ClaI shortens the genomic DNA, TeloTag ligation adds a barcode and biotin. '
        'Streptavidin captures the tagged molecule. PvuI releases the telomere with its '
        'barcode for nanopore adapter attachment.</p>',
        '<p>The Results summary gives a different order for tagging and digestion. '
        'The diagram follows the Supplementary Methods and places ClaI first. The '
        'printed TeloTag concentrations and table reference also differ.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("telotagged", "digested"),
            ("captured", "measured_tagged_dna"),
            ("released", "captured"),
            ("ont_end_prepared", "released_telomere_stock"),
            ("library", "ont_ligation_ready"),
        )),
        '<details><summary>Oligo orders, published discrepancies and conditional motor contacts</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{CAVEAT}</div><seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        '</div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
