#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import low_bias_small_rna as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "nebnext-low-bias-small-rna.html"


def retained_route(graph, library_rows):
    start = graph.materials["melted"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("three", "Attach the 3′ adapter",
         "The selected RNA supplies a 3′ hydroxyl."),
        ("processed", "Process excess 3′ adapter",
         "The retained RNA keeps the ligated adapter."),
        ("dual", "Attach the 5′ adapter and generate the RT priming contribution",
         "The adapter-derived RT priming moiety has unresolved connectivity."),
        ("copied", "Copy the adapted small RNA",
         "The first strand records the small-RNA insert and adapter-derived regions."),
        ("rt_eluate", "Select and recover the size-fractionated cDNA",
         "Retain the selected first-strand preparation for indexing."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the indexed small-RNA library", library_rows,
                   name=graph.materials["pcr_product"].label,
                   note="The guide’s miRNA-focused 8A selection recovers the short-insert library.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    library_rows = duplex_rows(library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Prepare an Illumina library from endogenous small RNA using the miRNA-focused '
        f'selection in Section 8A. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The E3420 guide recommends one 56-base read for typical small-RNA inserts. '
        'Read 1 can continue from a short insert into the supplied trim sequence. '
        'In a paired run, Read 2 can continue into the opposite trim sequence. '
        'The exact run recipe, occupied primer sites and selected index remain open.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(library_rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full 8A preparation, size selection and analytical aliquots</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Local library sequence evidence and illustrative dual-index members</summary>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
