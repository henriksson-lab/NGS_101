#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations

OUT = HERE.parent / "spatial-atac-rna-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    dna_readout = SequencingReadout(
        "dna_library", caption=chem.FINAL_CAPTIONS["dna_library"],
        reads=(
            SourceRead("Read 1", 150, "Genomic sequence", "include"),
            SourceRead("Read 2", 150, "Spatial barcodes B and A, plus genomic sequence", "extract"),
        ),
    )
    rna_readout = SequencingReadout(
        "rna_library", caption="Inferred RNA library with Nextera S5 and S7 arms",
        reads=(
            SourceRead("Read 1", 150, "Transcript-derived sequence", "include"),
            SourceRead("Read 2", 150, "Spatial barcodes B and A and the RNA UMI", "extract"),
        ),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The same two spatial barcodes mark accessible chromatin and RNA-derived cDNA. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>From tissue tagmentation to spatially indexed DNA and cDNA</h2>',
        '<p>Tn5 tags accessible genomic DNA. In situ RNA copying adds '
        'the RNA UMI and a biotin-bearing primer. Two splinted ligations mark '
        'both molecule classes with the same spatial coordinates. Streptavidin '
        'retains the original cDNA on beads while genomic DNA continues from '
        'the supernatant into a dedicated indexing PCR. The RNA workflow '
        'copies the bead-bound cDNA and removes the original templates with the '
        'beads. Nextera XT adds S5 and S7 arms to free daughter DNA. Copying these '
        'arms supplies the P5 and P7 indexing primer contacts.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged", "permeabilize_out"),
            ("rt_out", "tag_wash_out"),
            ("lig_a_out", "rt_wash_out"),
            ("lig_b_out", "lig_a_wash_out"),
            ("dna_supernatant", "lysate_cleanup_out"),
            ("dna_additional_out", "dna_cleanup_out"),
            ("dna_final_cleanup_out", "dna_additional_out"),
            ("switch_out", "rna_bound"),
            ("rna_first_mixture", "rna_denatured_reference"),
            ("free_cdna", "rna_first_mixture"),
            ("rna_more_pcr_out", "rna_add_dye_out"),
            ("rna_tagment_out", "rna_1ng"),
            ("rna_xt_completed", "rna_stop_out"),
            ("rna_index_pcr_out", "rna_xt_completed"),
            ("rna_final_cleanup_out", "rna_index_pcr_out"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both libraries use NovaSeq 6000 paired-end 150. The A and B barcodes connect '
        'accessibility and transcript reads to the same tissue pixel.</p>',
        '<h3>Chromatin-accessibility library</h3>',
        '<p>In the released DNA workflow, both raw reads contribute genomic sequence. '
        'Raw Read 2 also supplies the A/B spatial barcodes. The authors’ README reverses '
        'the raw read names relative to that workflow. '
        '<a href="https://github.com/di-0579/Spatial_epigenome-transcriptome_co-sequencing/blob/e8750d04733ed67b99fd8caad85742cf11f8ab32/README.md#spatial_atac-seq">Author README</a> · '
        '<a href="https://github.com/di-0579/Spatial_epigenome-transcriptome_co-sequencing/blob/e8750d04733ed67b99fd8caad85742cf11f8ab32/Data_preprocessing/Spatial-ATAC-seq/Snakefile">Released workflow</a>.</p>',
        dna_readout.render_library(graph),
        '<h3>RNA-derived library</h3>', rna_readout.render_library(graph),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</section>',
        '<details><summary>Spatial barcode, RT and indexing oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Native template and primer evidence</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
