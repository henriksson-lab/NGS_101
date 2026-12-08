#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import nanopore_read_content_table

OUT = HERE.parent / "nano3p-seq.html"


def retained_route(graph):
    start = graph.materials["rna"]
    workflow = Workflow(MolecularState("Native RNA with its original 3′ end",
                                       tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("full_cdna", "Capture the original RNA 3′ end in cDNA",
         "Template switching extends the single degenerate starter base into the RNA-derived copy."),
        ("ligation_ready", "Anneal CompA to the recovered cDNA handle",
         "After the RNA templates have been digested, CompA provides the short local duplex with a 3′ dA end."),
        ("amx_ligated", "Attach the motor adapter to the cDNA",
         "The compatible AMX-derived dT and seal are inferred. Cleanup retains the motor-bearing library for loading."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    loaded = graph.materials["loaded_library"]
    plan = graph.sequencing[loaded.id]
    role = plan.acquired_roles[0]
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile endogenous RNA 3′ ends with PCR-free cDNA sequencing. '
        '<a href="https://doi.org/10.1038/s41592-022-01714-w">Begik et al. (2023)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        f'<p>{chem.SEQUENCING_INTRO} The one degenerate starter base assists capture '
        'at the native RNA end and carries no molecule identifier.</p>',
        nanopore_read_content_table(plan.library, chem.MOTOR_ADAPTER_NAME, role=role,
                                    handling=plan.read_uses.get(role, "undetermined")),
        panel(loaded.state.rows(), cls="long", caption=chem.FINAL_CAPTION),
        f'<p>{chem.SEQUENCING_UNAVAILABLE}</p>',
        AnnotationSlot.SEQUENCING,
        '<p>The article and Supplementary Protocol report different CompA annealing temperatures '
        'and AMX ligation volumes. The full route uses the article’s conditions.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full RNA processing, cleanup and flow-cell loading</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Starter and CompA oligos, motor inference and published variants</summary>',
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
