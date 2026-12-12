#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "spatial-cuttag-rna-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    dna = graph.sequencing["dna_library"]
    rna = graph.sequencing["rna_library"]
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>From tissue tagmentation to the histone-mark DNA library</h2>',
        '<p>Antibody-tethered pA-Tn5 tags histone-mark DNA. In situ RNA copying adds '
        'the RNA UMI and a biotin-bearing primer. Two splinted ligations mark '
        'both molecule classes with the same spatial coordinates. Streptavidin '
        'retains the original cDNA on beads. This diagram follows the genomic '
        'DNA in the supernatant through indexing. The bead fraction starts '
        'the RNA-library workflow below.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_library", stop_steps={"tn5_wash"},
            omit_unchanged={"stop_tn5", "tag_wash", "rt_wash", "lig_a_wash", "lig_b_wash",
                            "lysate_cleanup", "dna_cleanup", "dna_final_cleanup", "allocate_dna_qc"},
        ), caption="Tissue through the affinity split to the histone-mark DNA library"),
        '<details><summary>RNA library from the bead fraction at the affinity split</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"separate"},
            omit_unchanged={"bound_wash", "switch_wash", "rna_add_dye", "rna_preamp_cleanup",
                            "rna_stop", "rna_final_cleanup", "allocate_rna_qc"},
        ), caption="Bead-bound cDNA from the affinity split to the RNA library"), '</details>',
        '<details><summary>Full tissue preparation, recovery and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Spatial barcode, RT and indexing oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Native template and primer evidence</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Both libraries use NovaSeq 6000 paired-end 150. The A and B barcodes '
        'assign molecules to the intersection of two tissue channels. '
        'Native index-read acquisition remains open.</p>',
        '<h3>Histone-mark DNA library</h3>',
        '<p>Read 1 maps antibody-targeted genomic DNA. Read 2 carries the A/B spatial '
        'coordinates. The compatible Nextera read directions are inferred. '
        'The i5 and i7 markers locate example sample indexes.</p>',
        sp.diagram(dna.library, dna.primers, caption=chem.FINAL_CAPTIONS["dna_library"],
                   short_labels=True, feature_labels={chem.I5.id: "example i5", chem.I7.id: "example i7"}),
        sp.read_content_table(
            dna.library, dna.primers, dna.read_lengths, dna.read_uses,
            dna.acquired_roles, unassigned_roles=dna.unassigned_roles,
        ),
        sequencing_limitation(dna),
        '<h3>RNA-derived library</h3>',
        '<p>Read 1 maps transcript-derived sequence. Read 2 gives the A/B '
        'coordinates and the RNA UMI.</p>',
        sp.diagram(rna.library, rna.primers, caption=chem.RNA_XT_CAPTION, short_labels=True),
        sp.read_content_table(
            rna.library, rna.primers, rna.read_lengths, rna.read_uses,
            rna.acquired_roles, unassigned_roles=rna.unassigned_roles,
        ),
        sequencing_limitation(rna),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<details><summary>Sequencing-primer sites and Nextera arm evidence</summary>',
        sp.section(dna.library, dna.primers, required_roles=dna.required_roles,
                   read_lengths=dna.read_lengths, read_uses=dna.read_uses,
                   unassigned_roles=dna.unassigned_roles, show_read_content=False),
        f'<p>The publication names Nextera XT for the RNA library. The '
        f'<a href="{chem.XT_ADAPTER_SOURCE}">Illumina Nextera adapter table</a> '
        'gives the S5 and S7 arm sequences. The RNA model marks these as '
        'inferred and leaves the sample-specific junctions and indexed orders open.</p>',
        panel(graph.materials["transposome"].state.rows(), cls="long",
              caption="Study-printed pA-Tn5 adapter duplexes for the histone-mark DNA preparation."),
        '</details>',
        '</section>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
