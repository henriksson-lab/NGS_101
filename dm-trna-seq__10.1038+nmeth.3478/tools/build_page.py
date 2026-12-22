#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "dm-trna-seq.html"


def retained_route(graph, library_rows):
    start = graph.materials["trna"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("demethylated_trna", "Remove methylations that impede reverse transcription",
         "AlkB treatment reduces specific methylation-dependent stops."),
        ("rt_ready_trna", "Prepare the tRNA 3′ hydroxyl",
         "The selected GEO sample records polynucleotide kinase treatment before template switching."),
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
                   note="The next multiplex-primer copy places the published P5 and P7 arms "
                        "at opposite ends of the retained amplicon.")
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
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full tRNA preparation and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Printed oligo orders, starter inference, cited older preparation and source discrepancy</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        '<p>Cited older TGIRT preparation compared with the 2015 Methods '
        f'(<a href="{chem.KATIBAH_SI}">Katibah et al. 2014 SI Methods</a>). '
        'The comparison is not imported into the drawn route.</p>',
        '<table><tr><th>Feature</th><th>Katibah 2014</th><th>DM 2015</th></tr>',
        *(f'<tr><td>{a}</td><td>{b}</td><td>{c}</td></tr>' for a, b, c in chem.TGIRT_COMPARISON),
        '</table>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library', caption=chem.FINAL_CAPTION,
            note='The compatible RA5-side footprint reads into the tRNA-derived interval. '
                 'Mapping records tRNA identity and copying outcomes such as modification-dependent '
                 'stops or mismatches.',
            reads=(SourceRead('Read 1', 'unassigned', 'tRNA-derived sequence', 'include'),)),
        f'<p><a href="{chem.GEO_SAMPLE}">Treated tRNA sample</a> · '
        f'<a href="{chem.RUN_RECORD}">Archived run SRR1836125</a></p>',
        AnnotationSlot.SEQUENCING,
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
