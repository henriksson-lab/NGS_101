#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import dms_mapseq as chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, WorkflowSection, assemble_page

OUT = HERE.parent / "dms-mapseq.html"


def retained_route(graph):
    start = graph.materials["rrna_depleted"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("cdna", "Copy modified RNA with TGIRT",
         "The 3′ end of the RT primer pairs to the linker. The copied RNA region can record "
         "lesions as mismatches, and the original RNA is still present."),
        ("clean_cdna", "Hydrolyse the original RNA",
         "The mutation-bearing cDNA keeps its 5′ phosphate and internal spacer."),
        ("purified_cdna", "Recover the selected first-strand cDNA",
         "The selected DNA retains the mutation record after removal of the RNA and excess primer."),
        ("circle", "Close the cDNA into a circle",
         "The physical circle retains the RT primer’s non-nucleotide spacer."),
        ("index_first_copy", "Copy from the indexing PCR primer",
         "The checked first-copy path carries the sample index and cDNA interval."),
        ("first_pcr_duplex", "Make the complementary strand with oNTI231",
         "The resulting duplex has both primer sites for amplification."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Profile RNA accessibility in native cellular transcripts with the '
        f'genome-wide TGIRT route. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The custom oNTI202 primer reads mutation-bearing cDNA in 50 bases on HiSeq '
        '4000. Mismatches record copying across lesions and support inference of RNA '
        'accessibility. The library carries a six-base sample index. Its acquisition '
        'and cycle count remain open.</p>',
        panel(chem.final_primer_scene().rows(), cls="long",
              caption="Representative PCR endpoint using the printed primer orders. "
                      "The diagram shows the compatible oNTI202 entry into cDNA."),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The view starts with 3′-linker-ligated RNA. TGIRT copies across modified bases, '
        'then the isolated cDNA closes into a circle. The illustrated PCR route starts '
        'at the indexing primer and leads to a duplex that both PCR primers can copy. '
        'Polymerase behavior at the original circle’s non-nucleotide spacer remains open.</p>',
        retained_route(graph),
        '<details><summary>Full modification, library workup and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Printed oligos, calculated read entry and variant scope</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        PrimerBindingSection("library", "Calculated sequencing primer sites", "Sequencing primers",
                             show_read_content=False),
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
