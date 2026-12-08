#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table, section

OUT = HERE.parent / "structure-seq2.html"


def retained_route(graph, library_rows):
    probed = graph.materials["probed"]
    workflow = Workflow(MolecularState("DMS-probed native rice RNA",
                                       tuple(probed.state.rows())), track_graph=False)
    cdna = graph.materials["rt_page_recovered"]
    workflow.react("Copy RNA until a reverse-transcription stop", cdna.state.rows(),
                   name="Recovered stop-defined cDNA",
                   note="The cDNA 3′ end records where random-primed copying stopped. "
                        "PAGE retains extended cDNA for adapter ligation.")
    ligated = graph.materials["ligated"]
    workflow.react("Attach the hairpin donor to the cDNA stop end", ligated.state.rows(),
                   name="Representative ligated cDNA",
                   note="The donor’s variable region supports one compatible contact next "
                        "to its 5′ phosphate.")
    workflow.react("Add the sample index and recover the library", library_rows,
                   name="Gel-selected indexed sequencing duplex",
                   note="The custom sequencing primer enters at the retained cDNA insert.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["final_page_recovered"]
    unknown = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    rows = duplex_rows(plan.library, label="library", unpaired=unknown)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map RNA accessibility in rice shoots using DMS-induced stops and a matched '
        'untreated control. <a href="https://doi.org/10.1093/nar/gkx533">Ritchey et al. (2017)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>On MiSeq, the custom Read 1 primer starts at the cDNA insert, past the 22-base '
        'common sequence. Mapped insert starts locate reverse-transcription stops; '
        'comparison with untreated RNA supports accessibility calls.</p>',
        read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The open route shows the PAGE purification branch.</p>',
        retained_route(graph, rows),
        '<details><summary>Full probe, reverse transcription and PAGE workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Hairpin and primer orders, index contacts and variant scope</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO,
                required_roles=plan.required_roles, read_lengths=plan.read_lengths,
                read_uses=plan.read_uses, show_read_content=False),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
