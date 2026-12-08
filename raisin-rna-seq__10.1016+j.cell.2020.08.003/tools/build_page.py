#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Scene, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "raisin-rna-seq.html"


def library_rows(library):
    unknown = tuple(s.name + "'" for s in library if s.is_role_token())
    return duplex_rows(library, label="library", unpaired=unknown)


def retained_route(graph, final_rows):
    purified = graph.materials["purified_rna"].state
    transcript = purified.strands["exteriorRNA"]
    rna = Scene()
    rna.strand("associated RNA", transcript.segs, label=transcript.label)
    workflow = Workflow(MolecularState("Representative RNA recovered from a sorted RAISIN well",
                                       tuple(rna.rows())), track_graph=False)
    switched = graph.materials["switched"].chemical_state
    copied = Scene()
    copied.strand("first-strand cDNA", tuple(switched),
                  label="Inferred template-switched cDNA", mod3="OH")
    workflow.react("Copy polyadenylated RNA and add the SMART handle",
                   copied.rows(), name="Representative template-switched cDNA",
                   note="The oligo(dT) primer starts copying the transcript. The locked template-switching "
                        "oligo supplies the opposite handle.")
    amplified = graph.materials["amplified"]
    workflow.react("Amplify the recovered transcript cDNA", amplified.state.rows(),
                   name="Representative full-length SMART duplex",
                   note="After the first complementary copy, one primer can bind the two opposing SMART handles.")
    workflow.react("Tagment and assign a well barcode before pooling", final_rows,
                   name="Regional library from the indexed plate output",
                   note="Nextera XT acts on the amplified cDNA. Custom barcode adapters label the well’s products.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["submitted_pool"]
    rows = library_rows(plan.library)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>The plate workflow captures endogenous nuclear and associated RNA from sorted '
        'RAISIN particles. '
        '<a href="https://doi.org/10.1016/j.cell.2020.08.003">Drokhlyansky et al. (2020)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>NextSeq 500 reads come from tagmented transcript cDNA pooled across 384 uniquely '
        'barcoded wells. The reported 75-cycle reagent kit leaves mate and index cycle allocations open.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<p>The study describes custom Nextera XT barcode adapters. The actual oligos, '
        'barcode positions and occupied sequencing-primer sites remain open.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The opening RNA has been recovered from a lysed sorted particle. Nuclear '
        'RNA and the associated transcripts remain distinct populations in the well.</p>',
        retained_route(graph, rows),
        '<details><summary>Full particle sorting, RNA recovery and plate library workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>SMART oligo orders and cited plate-method scope</summary>',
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
