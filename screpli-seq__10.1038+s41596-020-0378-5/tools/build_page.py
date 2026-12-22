import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "screpli-seq.html"


def retained_route(graph):
    states = graph.materials
    route = Workflow(MolecularState("Genomic DNA in one S-phase cell",
                                    tuple(states["s_cell"].state.rows())),
                     track_graph=False)
    for endpoint, label, name, note in (
        ("s_phase_wga", "Make whole-genome copies with SeqPlex",
         "Amplified genomic DNA with temporary handles",
         "Pre-amplification and WGA copy the cell’s genomic DNA before sample indexing."),
        ("s_phase_adaptor_removed", "Digest the temporary handles and retain the WGA DNA",
         "WGA DNA after short-adapter depletion",
         "Eco57I and bead cleanup deplete the SEQXE handles. Residual handle sequence may enter Read 1."),
        ("s_phase_tailed", "Repair the fragment ends and add dA",
         "Retained DNA with a 3′ dA at each end",
         "End repair precedes on-bead dA tailing."),
        ("s_phase_ligated", "Ligate NEXTflex forks with the cell library index",
         "Compatible double-ended ligation product",
         "The 3′ dT of each adapter pairs to a 3′ dA on the fragment. The six-base index slot "
         "arrives on the longer indexed strand."),
        ("s_phase_pcr_product", "Copy both adapter arms with TPC2 and TPC1",
         "Compatible amplified library",
         "TPC2 copies the original ligated strand through P5. TPC1 then binds the copied P5 "
         "region and preserves the indexed arm in the reciprocal daughter."),
        ("s_phase_sequencing_pool", "Recover, pool and submit the indexed libraries",
         "Representative cell library in the sequencing pool",
         "The selected DNA survives bead cleanup. Its index identifies the cell after pooling."),
    ):
        route.react(label, states[endpoint].state.rows(), name=name, note=note)
    return workflow_panel(route, cls="long")


def render_page():
    graph = chem.protocol_graph()
    return assemble_page(graph, [
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>Estimate which genomic domains have replicated in an individual S-phase cell '
        'by comparing its DNA copy number with G1 controls. The diagram follows the '
        'published NEXTflex single-index option.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Independent G1 control library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "g1_sequencing_pool"),
                       cls="long", reference=True),
        '</details>',
        '<details><summary>Whole-genome amplification, diagnostic PCR and complete material routes</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Adapter and primer orders and reciprocal PCR contacts</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq>', info(chem.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        AnnotationSlot.SEQUENCING,
        SequencingReadout(
            "s_phase_sequencing_pool",
            caption="Compatible NEXTflex single-index library from an S-phase cell",
            note="The HiSeq 1500 example reports one 80-base read. The depicted six-base "
                 "i7 slot comes from the kit oligo order. The acquired index-cycle count and the "
                 "historical index member remain open.",
            reads=(
                SourceRead("Read 1", 80, "Genomic WGA DNA after removing possible residual SEQXE "
                           "sequence. Mapped coverage is compared with independently prepared G1 controls.",
                           "include"),
                SourceRead("Index 1 (i7)", None, "Ligated i7 identifies the cell library after pooling.",
                           "demultiplex"),
            ),
        ),
        f'<p class="research-notes"><a href="{chem.SPEC.NOTES}">Research notes</a></p>',
        '</main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
