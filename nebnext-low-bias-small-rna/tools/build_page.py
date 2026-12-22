#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import low_bias_small_rna as chem
from chemdraw import MolecularState, Workflow, duplex_rows, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, WorkflowSection, assemble_page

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
         "Whether the RT primer (the splint remainder after the 5′ ligation) stays tethered to the 3′ adapter during RT is not printed by NEB."),
        ("copied", "Copy the adapted small RNA",
         "The first strand records the small-RNA insert and adapter-derived regions."),
        ("rt_eluate", "Select and recover the size-fractionated cDNA",
         "Retain the selected first-strand preparation for indexing."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the indexed small-RNA library", library_rows,
                   name=graph.materials["pcr_product"].label,
                   note="The LV UDI pair supplies the inferred dual-index ends.")
    workflow.react("Recover the short-insert library", library_rows,
                   name=graph.materials["post_elution_transfer"].label,
                   note="The first bead fraction removes large fragments. The second captures "
                        "the short library carried into the recovered eluate.")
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
        SequencingReadout(
            'library', caption=chem.FINAL_CAPTION,
            note='Read 1 enters the small-RNA insert and can continue into the first trim interval. '
                 'Optional Read 2 enters from the other side. Its diagram shows the 32-base contact '
                 'supported by the printed interval. The eight-base index windows represent '
                 'the LV UDI v2.0 family. The selected index pair remains open.'),
        AnnotationSlot.SEQUENCING,
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
