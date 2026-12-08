#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import miclip as chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_content_table, section

OUT = HERE.parent / "miclip.html"


def retained_route(graph, library_rows):
    released = graph.materials["released_rna"]
    workflow = Workflow(MolecularState("Recovered linker-bearing RNA with a crosslink remnant",
                                       tuple(released.state.rows())), track_graph=False)
    copied = graph.materials["pooled_cdna"]
    single = Scene()
    single.strand("cDNA", tuple(copied.state), label="Inferred cDNA with inline identifiers")
    workflow.react("Record a reverse-transcription substitution or stop", single.rows(),
                   name="Representative first-strand cDNA class",
                   note="Crosslink-induced changes depend on the antibody. The RT primer supplies the inline identifiers.")
    circle = graph.materials["circular_cdna"]
    workflow.react("Join the selected first-strand ends", circle.state.rows(),
                   name="Inferred closed cDNA",
                   note="Closing the strand places its original ends next to one another.")
    opened = graph.materials["opened_cdna"]
    linear = Scene()
    linear.strand("cDNA", tuple(opened.state), label="Inferred reopened cDNA")
    workflow.react("Open the circle to position the identifiers next to the read arm", linear.rows(),
                   name="Relinearized cDNA with reordered regions",
                   note="The cut site is in the RT-primer region and the retained insert stays in the same molecule.")
    workflow.react("Amplify the opened cDNA", library_rows,
                   name="Representative library duplex",
                   note="The endpoint is reconstructed from the later same-lab miCLIP reference.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    rows = duplex_rows(plan.library, label="library")
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map m6A and m6Am candidates in endogenous HEK293 RNA using antibody-dependent '
        'reverse-transcription signatures. '
        '<a href="https://doi.org/10.1038/nmeth.3453">Linder et al. (2015)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The study used paired-end sequencing of short inserts to reduce mutation noise. '
        'C-to-T changes at a neighboring cytosine or mapped cDNA truncations support '
        'site calls in the corresponding antibody analyses. The 2017 reference explains '
        'the Read 1 inline UMI and sample barcode. Its 50-cycle recommendation and '
        'Read 1 contact are shown below with their later-source scope.</p>',
        read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                           acquisition_unspecified=plan.acquisition_unspecified,
                           read_length_basis=plan.read_length_basis),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<p>The 2015 run lengths and Read 2 primer remain open. The cited iCLIP and later '
        'miCLIP references order different L3 terminal modifications. The diagram uses '
        'the later miCLIP linker as a conditional reference.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The opening RNA has been antibody-enriched and 3′-adapted before release. '
        'The crosslink remnant can influence copying at the site.</p>',
        retained_route(graph, rows),
        '<details><summary>Full antibody capture, adapter attachment and library workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Original iCLIP and later miCLIP oligo and primer evidence</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO,
                required_roles=plan.required_roles, read_lengths=plan.read_lengths,
                read_uses=plan.read_uses, show_read_content=False,
                acquisition_unspecified=plan.acquisition_unspecified,
                read_length_basis=plan.read_length_basis),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
