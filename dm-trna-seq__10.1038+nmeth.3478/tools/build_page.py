#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "dm-trna-seq.html"


def retained_route(graph, library_rows):
    start = graph.materials["trna"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("demethylated_trna", "Remove methylations that impede reverse transcription",
         "AlkB treatment reduces specific methylation-dependent stops."),
        ("extended_starter", "Switch from the starter duplex onto mature tRNA",
         "The starter’s single DNA T overhang contacts the terminal A of full-length CCA-ended tRNA."),
        ("ss_cdna", "Recover single-stranded tRNA cDNA",
         "Remove the RNA and retain the selected DNA strand."),
        ("circular_cdna", "Circularize the retained cDNA",
         "The joined ends place the starter-derived primer regions around the tRNA copy."),
        ("first_circle_copy", "Copy the circular junction",
         "The representative PCR extension preserves the tRNA-derived interval."),
        ("first_index_copy", "Copy from the indexed primer",
         "The representative daughter carries the sample index and joins it to the retained tRNA region."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    workflow.react("Amplify the indexed cDNA", library_rows, name=graph.materials["library"].label,
                   note="The complete run-primer footprint and selected index remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    library_rows = duplex_rows(library, label="library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>Sequence mature cellular tRNAs after demethylation and TGIRT copying. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The HiSeq output is indexed tRNA-derived cDNA. Mapping records tRNA identity and '
        'copying outcomes such as modification-dependent stops or mismatches. The sample-index '
        'width, acquired cycles and occupied sequencing sites remain open.</p>',
        read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        panel(library_rows, cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<p>The article’s total-RNA Methods give inconsistent D135S dose and molar-factor '
        'values. The selected molecular model leaves that dose unresolved.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full tRNA preparation and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Printed oligo orders, starter inference and source discrepancy</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
