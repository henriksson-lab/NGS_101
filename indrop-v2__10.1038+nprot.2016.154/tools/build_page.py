#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "indrop-v1__10.1016+j.cell.2015.04.044" / "tools"))
import page_parts
import indrop
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from indrop_v2_graph import TABLE1_CYCLES, protocol_graph
OUT = HERE.parent / "indrop-v2.html"


def v2_sequencing(protocol: str, graph) -> tuple[str, str]:
    """v2 read layout from the main text (custom primers, Table 1 and Step 166)."""
    if protocol != indrop.V2:
        raise ValueError(protocol)
    plan = graph.sequencing["loaded_nextseq_pool"]
    contents = {
        "Read 1": "transcript (sense cDNA)",
        "Index 1 (i7)": "6-nt sample index from the PE1 primer",
        "Read 2": "barcode 1 (8–11), W1 (22), barcode 2 (8), UMI (6), then poly(T)",
    }
    specs = [sp.read_spec(role, plan.read_lengths.get(role), contents[role], plan.read_uses[role])
             for role in plan.acquired_roles]
    rows = [(name, kit, str(r1), str(ix), str(r2)) for name, kit, r1, ix, r2 in TABLE1_CYCLES]
    return (
        '<h2>Sequencing readout</h2>'
        + sp.read_spec_table(specs, plan.limitation),
        '<details><summary>Primer placement and alternative run configurations</summary>'
        + sp.diagram(plan.library, plan.primers)
        + table(("Configuration", "Kit", "Read 1", "Index", "Read 2"), rows)
        + '<p>The separate mouse immune-cell data example reports NextSeq 35/6/51 cycles.</p>'
        + '</details>'
    )


def render() -> str:
    graph = protocol_graph()
    intro = page_parts.preamble(indrop.V2).replace(
        '<div class="wrap">', '<div class="wrap" data-protocol-complete="true">', 1)
    readout, sequencing_detail = v2_sequencing(indrop.V2, graph)
    library = graph.sequencing["loaded_nextseq_pool"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return "\n".join([
        head("inDrop v2 library chemistry"), intro, readout,
        panel(duplex_rows(library, label="inDrop v2", unpaired=unpaired), cls="long",
              caption="Final v2 library. Read 1 enters the transcript and Read 2 enters the cell barcode and UMI."),
        '<h2>Copy the barcoded cDNA by T7 transcription</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "arna", stop_steps={"purify_post_rt"}), cls="long"),
        '<h2>Recover sense cDNA and add the sample index</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "sense_cdna_rt", stop_steps={"recover_fragmented_arna"}), cls="long"),
        info("The printed sequences and Supplementary Table 2 assign the index to PE1. "
             "One sentence in the reagent setup calls the indexed variants PE2."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "indexed_product", stop_steps={"allocate_diagnostic_qpcr"}), cls="long"),
        sequencing_detail,
        '<details><summary>Full bead preparation, diagnostic PCR and sequencing pool</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Bead and library oligo orders and source evidence</summary>',
        page_parts.bead_oligos(indrop.V2), page_parts.library_oligos(indrop.V2),
        *(render_annotations(graph, slot, collapse_detail_views=True) for slot in AnnotationSlot),
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
