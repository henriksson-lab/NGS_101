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
from seqprimers import read_content_table, section

OUT = HERE.parent / "scone-seq.html"


def retained_route(graph, library_rows):
    materials = graph.materials
    workflow = Workflow(MolecularState("One-Tn5 adds the DNA tag and UMI",
                                       materials["released"].state.rows()), track_graph=False)
    workflow.react("Copy RNA with the tagged RT primers", materials["rt_products"].state.rows(),
                   name="Tagged DNA and first-strand cDNA",
                   note="The three RT primers supply the same tag and UMI prefix. "
                        "A genomic strand remains a separate molecule in the mixture.")
    workflow.react("Copy the poly(C)-tailed cDNA into a duplex", materials["co_templates"].state.rows,
                   name="Tagged genomic DNA and transcript-derived duplexes",
                   note="The 3′ adaptor provides the opposite common amplification handle.")
    amplified = graph.materials["purified_preamp"]
    workflow.react("Co-amplify both tagged molecule classes", amplified.state.rows,
                   name="Recovered mixed preamplification",
                   note="The shared amplification handle is present on the independently tagged DNA and cDNA.")
    retagged = graph.materials["tagged_end_fragments"].state.strands["tagged-end candidate"]
    end_fragment = Scene()
    end_fragment.strand("retained candidate", retagged.segs, label=retagged.label)
    workflow.react("Attach the Read 1 end to a fragment retaining its original tag",
                   end_fragment.rows(), name="Inferred retagmented tagged-end candidate",
                   note="The selected end preserves the branch tag and UMI supplied earlier.")
    workflow.react("Index and recover the sequencing library", library_rows,
                   name="Representative intact DNA-branch library",
                   note="Index PCR and pool recovery precede sequencing. The original branch "
                        "tag still identifies genomic DNA or transcript-derived material.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["depleted_library"]
    unknown = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    rows = duplex_rows(plan.library, label="library", unpaired=unknown)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Co-profile genomic DNA and endogenous transcripts from the same cell. '
        f'{chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the inferred NextSeq structure, Read 1 enters the insert from the second '
        'tagmentation end. Read 2 starts on the opposite side and carries the branch tag '
        'and UMI before entering the insert. The i7 read approaches the sample index.</p>',
        read_content_table(plan.library, plan.primers, acquired_roles=plan.acquired_roles),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        '<p>The Supplementary Text places the branch tag in Read 2. In Table S2, the primer '
        'labelled i7 points there and the primer labelled Read 2 points into i7. The actual '
        'primer loading and acquisition cycles remain open. The diagrams follow the printed '
        'five-base branch tags, while the Results describe six bases.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The opening DNA received its branch tag and UMI from One-Tn5. The separate '
        'transcript class received its tag and UMI during internally primed reverse '
        'transcription and second-strand assembly. Both classes then follow the common library route.</p>',
        retained_route(graph, rows),
        '<details><summary>Full DNA and transcript preparation, indexing and library recovery</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Oligo orders, computed primer directions and source discrepancies</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        section(plan.library, plan.primers, intro=chem.SEQUENCING_INTRO,
                required_roles=plan.required_roles, show_read_content=False),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
