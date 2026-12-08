import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import (MolecularState, Workflow, panel, workflow_from_protocol_graph,
                      workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "screpli-seq.html"


def retained_route(graph, library_rows):
    states = graph.materials
    route = Workflow(MolecularState("Genomic DNA in one S-phase cell",
                                    tuple(states["s_cell"].state.rows())),
                     track_graph=False)
    route.react("Make whole-genome copies with SeqPlex",
                states["s_phase_wga"].state.rows(), name="Amplified genomic DNA with temporary handles",
                note="Pre-amplification and WGA copy the cell’s genomic DNA before sample indexing.")
    route.react("Digest the temporary handles and retain the WGA DNA",
                states["s_phase_adaptor_removed"].state.rows(), name="WGA DNA after short-adapter depletion",
                note="Eco57I and bead cleanup deplete the SEQXE handles. Residual handle sequence may enter Read 1.")
    route.react("Prepare the fragment ends and ligate a cell library index",
                states["s_phase_ligated"].state.rows(), name="Indexed DNA with a conditional local junction",
                note="End repair and dA tailing prepare the DNA for NEXTflex ligation.")
    route.react("Amplify, clean and retain the indexed library",
                library_rows, name="Representative contribution to the S-phase library pool",
                note="TPC1/TPC2 amplification copies adapter-bearing DNA. The retained library keeps "
                     "its cell identity when mixed with other indexed libraries.")
    return workflow_panel(route, cls="long")


def render_page():
    graph = chem.protocol_graph()
    endpoint = "s_phase_sequencing_pool"
    plan = graph.sequencing[endpoint]
    library_rows = graph.materials[endpoint].state.rows()
    return assemble_page(graph, [
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        '<p>Estimate which genomic domains have replicated in an individual S-phase cell '
        'by comparing its DNA copy number with G1 controls.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(chem.SPEC.READ_SPECS, (
            "The HiSeq 1500 example sequences one 80-base genomic read per cluster. "
            "After demultiplexing and trimming, genomic coverage in each S-phase cell is "
            "normalized using separately prepared G1 controls to estimate replication timing."
        )),
        panel(library_rows, cls="long",
              caption="Regional S-phase library view. Each drawn TPC-initiated strand is a physical daughter. "
                      "Complete library arms and the native index position remain unassigned."),
        '<p>Read 1 counts genomic coverage after mapping. Index 1 identifies the cell library. '
        'Coverage over windows is normalized with separately prepared G1 controls to estimate '
        'the cell’s replicated and unreplicated domains. Replication timing is inferred from this '
        'copy-number pattern.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Sequencing example, G1 archive and index scope</summary>',
        info(chem.SOURCE), info(plan.limitation), '</details>',
        '<details><summary>Independent G1 control library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "g1_sequencing_pool"),
                       cls="long", reference=True),
        '</details>',
        '<details><summary>Whole-genome amplification, diagnostic PCR and complete material routes</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Oligo orders and regional geometry limits</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq>', info(chem.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.SPEC.NOTES}">Research notes</a></p>',
        '</main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
