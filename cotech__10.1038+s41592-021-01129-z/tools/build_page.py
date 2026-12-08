#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_model import molecule
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "cotech.html"


def strand_rows(material, strand_name, label):
    strand = material.state.strands[strand_name]
    scene = Scene()
    scene.strand(strand_name, strand.segs, label=label, mod5=strand.mod5, mod3=strand.mod3)
    return scene.rows()


def library_rows(plan):
    return molecule(plan.library.name, tuple(plan.library)).rows()


def retained_routes(graph, dna_rows, rna_rows):
    tagged = graph.materials["firstwell_tagged"]
    chromatin = Workflow(MolecularState(
        "First-well barcoded chromatin fragment",
        tuple(strand_rows(tagged, "T5native", "Representative first-well T5-bearing strand"))),
        track_graph=False)
    chromatin.react("Enrich and index the chromatin library", dna_rows,
                    name="Role-level chromatin library",
                    note="The DNA-directed enrichment and its index PCR add library regions. "
                         "The exact occupied sites and recovery from the mixed preparation remain open.")
    rna = Workflow(MolecularState("Independent RNA in the first-well mixture",
                                   tuple(strand_rows(tagged, "RNA", "Native poly(A) RNA"))),
                   track_graph=False)
    copied = graph.materials["firstwell"]
    rna.react("Copy RNA with the separate well barcode and UMI",
              strand_rows(copied, "cDNA", "Inferred first-well cDNA"), name="Barcoded first-strand cDNA",
              note="The barcoded oligo(dT) supplies the eight-base UMI before cells are redistributed.")
    preamplified = graph.materials["native_prepared"]
    rna.react("Recover and preamplify the cDNA after redistribution",
              strand_rows(preamplified, "cDNA products", "Inferred first IS-primed copy"),
              name="Representative selected cDNA interval",
              note="The open drawing shows the supported first copy, with complete preamplification products unresolved.")
    rna.react("Tagment and index the transcript library", rna_rows,
              name="Role-level RNA library",
              note="RNA-specific tagmentation precedes the final index PCR. The exact native priming sites remain open.")
    return [
        '<h3>Chromatin branch</h3>', workflow_panel(chromatin, cls="long"),
        '<h3>Transcript branch</h3>', workflow_panel(rna, cls="long"),
    ]


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna_rows = library_rows(graph.sequencing["dna_library"])
    rna_rows = library_rows(graph.sequencing["rna_library"])
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Measure chromatin occupancy and endogenous RNA from the same cells. '
        '<a href="https://doi.org/10.1038/s41592-021-01129-z">Xiong et al. (2021)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both branches use paired 150-base reads. Published Extended Data Fig. 1 reports '
        'TruSeq acquisition for the chromatin branch and both Nextera and TruSeq primers for the '
        'RNA branch. Exact occupied primer sites and acquired index cycles remain open.</p>',
        read_spec_table(chem.READ_SPECS),
        '<h3>Chromatin library</h3>',
        panel(dna_rows, caption='Reported native chromatin and combinatorial well identifier roles. '
                                'Their complete physical arrangement remains open.'),
        '<h3>Transcript library</h3>',
        panel(rna_rows, caption='Reported RNA cDNA, independent RT well barcode and eight-base UMI. '
                                'The positions of these identifiers in acquisition remain unassigned.'),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular routes</h2>',
        '<p>The first well contains both labelled chromatin and RNA. The branch drawings follow '
        'the two molecular classes through a shared source preparation whose physical allocation '
        'remains open.</p>',
        *retained_routes(graph, dna_rows, rna_rows),
        '<details><summary>Full first-well processing, redistribution and branch finishing</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Published component orders and conditional contacts</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
