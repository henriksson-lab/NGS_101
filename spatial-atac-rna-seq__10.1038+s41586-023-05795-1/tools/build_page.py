#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "spatial-atac-rna-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    dna = graph.sequencing["dna_library"]
    rna = graph.sequencing["rna_library"]
    dna_rows = duplex_rows(
        dna.library, label="library",
        unpaired=tuple(part.name + "'" for part in dna.library if part.is_role_token()),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both libraries use NovaSeq 6000 paired-end 150. The combined '
        'A and B barcodes link accessibility and transcript reads to the '
        'same tissue pixel at the intersection of two channels. Native '
        'index-read acquisition remains open.</p>',
        '<h3>Chromatin-accessibility library</h3>',
        '<p>In the released DNA workflow, both raw reads contribute genomic sequence. '
        'Raw Read 2 also supplies the A/B spatial barcodes. The authors’ README reverses '
        'the raw read names relative to that workflow. '
        '<a href="https://github.com/di-0579/Spatial_epigenome-transcriptome_co-sequencing/blob/e8750d04733ed67b99fd8caad85742cf11f8ab32/README.md#spatial_atac-seq">Author README</a> · '
        '<a href="https://github.com/di-0579/Spatial_epigenome-transcriptome_co-sequencing/blob/e8750d04733ed67b99fd8caad85742cf11f8ab32/Data_preprocessing/Spatial-ATAC-seq/Snakefile">Released workflow</a>.</p>',
        panel(dna_rows, cls="long", caption=chem.FINAL_CAPTIONS["dna_library"]),
        '<h3>RNA-derived library</h3>',
        '<p>Read 1 maps transcript-derived sequence. Read 2 gives the A/B '
        'coordinates and the RNA UMI.</p>',
        panel(graph.materials["rna_library"].state.rows(), cls="long",
              caption="Regional RNA library output. Native P5/P7 orders and occupied primer sites remain open."),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From tissue tagmentation to spatially indexed DNA and cDNA</h2>',
        '<p>Tn5 tags accessible genomic DNA. In situ RNA copying adds '
        'the RNA UMI and a biotin-bearing primer. Two splinted ligations mark '
        'both molecule classes with the same spatial coordinates. Streptavidin '
        'retains the original cDNA on beads while genomic DNA continues from '
        'the supernatant into a dedicated indexing PCR. The RNA workflow '
        'copies the bead-bound cDNA, removes the original templates with the '
        'beads, then amplifies and indexes the free daughter DNA.</p>',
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
            ("rna_index_pcr_out", "rna_stop_out"),
            ("rna_final_cleanup_out", "rna_index_pcr_out"),
        )),
        '<details><summary>Read tables and computed genomic primer sites</summary>',
        '<h3>Chromatin-accessibility read roles</h3>',
        sp.read_content_table(
            dna.library, dna.primers, dna.read_lengths, dna.read_uses,
            dna.acquired_roles, unassigned_roles=dna.unassigned_roles,
        ),
        sequencing_limitation(dna),
        sp.section(dna.library, dna.primers, required_roles=dna.required_roles,
                   read_lengths=dna.read_lengths, read_uses=dna.read_uses,
                   unassigned_roles=dna.unassigned_roles, show_read_content=False),
        '<h3>RNA-derived read roles</h3>',
        sp.unresolved_read_content_table(
            None, rna.limitation, read_lengths=rna.read_lengths,
            acquired_roles=rna.acquired_roles, declared_only=True, read_uses=rna.read_uses,
        ),
        sequencing_limitation(rna),
        '</details>',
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
