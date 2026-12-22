#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import tell_seq as chem
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "tell-seq.html"


def retained_route(graph, library_rows):
    captured = graph.materials["captured"]
    workflow = Workflow(MolecularState("Bead-associated human DNA with the molecular barcode",
                                       tuple(chem.rows(captured.state, "on bead"))), track_graph=False)
    double_tagged = graph.materials["double_tagged"]
    workflow.react("Install the other sequencing region on captured genomic fragments",
                   chem.rows(double_tagged.state, "on bead"),
                   name="Two-ended bead-linked fragment class",
                   note="The second transpososome supplies the alternate end of the amplifiable fragment.")
    released = graph.materials["released"]
    workflow.react("Recover barcoded subfragments after disrupting the complexes", released.state.rows(),
                   name="Barcoded material retained on the beads",
                   note="The retained molecules preserve the linked-molecule identifier during bead washing.")
    workflow.react("Amplify and recover the paired-read library", library_rows,
                   name="Human library with a separate sample index",
                   note="PCR adds the sample-index region. The cleaned amplified libraries are quantified "
                        "and pooled for the selected human NovaSeq run.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["human_novaseq_pool"]
    rows = chem.rows(plan.library, "library")
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Associate genomic reads from the same long human DNA molecule using a linked bead barcode. '
        '<a href="https://doi.org/10.1101/gr.260380.119">Chen et al. (2020)</a>.</p>',
        '<p class="note"><strong>Inferred sequence.</strong> Neither the paper nor the UST kit guides print '
        'the bead adaptor, transposon or primer oligos. The Read 1-region, Mu-end, Read 2-side and '
        'bead-side tracts are drawn from adapter read-through in a deposited TELL-seq run of this paper '
        '(SRR10584145, a microbial MiniSeq library from the same kit); they mark observed library '
        'sequence, not oligo boundaries.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the selected human NovaSeq run, both genomic reads used 146 cycles. Index 1 '
        'read the 18-base linked-molecule barcode. Index 2 read the eight-base sample index.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<p>The Long Ranger analysis places a derived barcode into processed Read 1 records. '
        'The acquired linked-molecule barcode comes from Index 1.</p>',
        '<p>The Rev B guide requires custom Read 1, Read 2 and Index 1 primers but UST does not '
        'publish their sequences. Each must lie within the read-backed tract beside the insert or '
        'barcode that its read starts after.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The opening molecule acquired its identifier while a strand-transfer complex '
        'associated it with a barcoded bead.</p>',
        retained_route(graph, rows),
        '<details><summary>Full bead capture, amplification, cleanup and quantification</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Platform-specific primer roles and processed barcode records</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.SEQUENCING_ENDING}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
