#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import slam_seq as chem
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "slam-seq.html"


def retained_route(graph, library_rows):
    extracted = graph.materials["total_rna"]
    workflow = Workflow(MolecularState("Recovered RNA from the metabolic pulse",
                                       tuple(extracted.state.rows())), track_graph=False)
    alkylated = graph.materials["alkylated"]
    workflow.react("Alkylate the incorporated 4sU", alkylated.state.rows(),
                   name="RNA containing a modified 4sU class",
                   note="The RNA retains a modified uridine at the affected position.")
    copied = graph.materials["cdna"]
    workflow.react("Copy the transcript from its poly(A) end", copied.state.rows(),
                   name="QuantSeq first-strand cDNA",
                   note="Reverse transcriptase can incorporate G opposite the alkylated nucleotide.")
    duplex = graph.materials["second_strand_duplex"]
    workflow.react("Complete the QuantSeq cDNA duplex", duplex.state.rows(),
                   name="Inferred local double-stranded cDNA",
                   note="The second-strand primer supplies the Read 1 handle in the FWD kit reference.")
    workflow.react("Amplify and recover the sequencing library", library_rows,
                   name="Recovered indexed 3′-end library",
                   note="The study-specific kit-end sequences and index acquisition remain open.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    unknown = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    rows = duplex_rows(plan.library, label="library", unpaired=unknown)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Measure pulse-labelled endogenous transcripts in mouse embryonic stem cells. '
        '<a href="https://doi.org/10.1038/nmeth.4435">Herzog et al. (2017)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>QuantSeq Read 1 reports the transcript 3′ region. A reference T can be read as C after '
        'reverse transcription and copying of an alkylated 4sU site. The RNA intermediate itself '
        'carries the alkylated uridine.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        f'<p>{chem.SEQUENCING_INTRO}</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, rows),
        '<details><summary>Full metabolic pulse, RNA recovery and kit workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>QuantSeq reference and native kit-end limits</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
