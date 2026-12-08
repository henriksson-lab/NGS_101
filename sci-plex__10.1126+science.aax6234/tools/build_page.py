#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import sci_plex as chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import PARTIAL_GEOMETRY_NOTE, read_spec_table, section

OUT = HERE.parent / "sci-plex.html"


def retained_route(graph, library_rows):
    hash_oligo = graph.materials["hash_oligo"].state
    original = Scene()
    original.strand("hash", tuple(hash_oligo), label="Polyadenylated nuclear hash")
    workflow = Workflow(MolecularState("Sample hash carried with a recovered nucleus",
                                       tuple(original.rows())), track_graph=False)
    first = graph.materials["first_index_copies"].state.strands["hash copy"]
    copy = Scene()
    copy.strand("hash copy", first.segs, label=first.label)
    workflow.react("Copy the sample hash and attach the first well barcode", copy.rows(),
                   name="First-indexed hash copy",
                   note="The same first-index primer supplies a UMI and well barcode to the separate transcript class.")
    duplex = graph.materials["pilot_duplexes"]
    workflow.react("Copy the complementary strand after well redistribution", duplex.state.rows(),
                   name="Inferred hash-derived duplex interval",
                   note="The sample hash and the first well barcode are carried into the second well.")
    workflow.react("Index and pool the second-round products", library_rows,
                   name="Representative hash-derived sequencing molecule",
                   note="PCR supplies the second well index. The displayed Read 2 handle originates in "
                        "the hash itself; exact study PCR arms remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    unknown = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    rows = duplex_rows(plan.library, label="library", unpaired=unknown)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Assign sample identity to endogenous transcriptomes in the two-level human–mouse '
        'species-mixing pilot. '
        '<a href="https://doi.org/10.1126/science.aax6234">Srivatsan et al. (2020)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        f'<p>{chem.SEQUENCING_INTRO}</p>',
        read_spec_table(chem.READ_SPECS, PARTIAL_GEOMETRY_NOTE),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<h2>Retained molecular route</h2>',
        '<p>The open route tracks the sample hash. Transcript-derived copies with the same '
        'well-index combination carry gene-expression information in the pooled library.</p>',
        retained_route(graph, rows),
        '<details><summary>Full nuclear preparation, transcript and hash workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Hash order, compatible read site and study evidence</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        section(plan.library, plan.primers, required_roles=plan.required_roles,
                show_read_content=False, unplaced_reads=plan.unplaced_reads,
                unassigned_roles=plan.unassigned_roles),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
