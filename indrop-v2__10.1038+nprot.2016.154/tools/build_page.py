#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "indrop-v1__10.1016+j.cell.2015.04.044" / "tools"))
import page_parts
import indrop
import seqprimers as sp
from page import table
from indrop_v2_graph import TABLE1_CYCLES, protocol_graph
OUT = HERE.parent / "indrop-v2.html"


def v2_sequencing(protocol: str, graph) -> str:
    """v2 read layout from the main text (custom primers, Table 1 and Step 166)."""
    if protocol != indrop.V2:
        raise ValueError(protocol)
    plan = graph.sequencing["multiplexed_nextseq_pool"]
    contents = {
        "Read 1": "transcript (sense cDNA)",
        "Index 1 (i7)": "6-nt sample index from the PE1 primer",
        "Read 2": "barcode 1 (8–11), W1 (22), barcode 2 (8), UMI (6), then poly(T)",
    }
    specs = [sp.read_spec(role, plan.read_lengths.get(role), contents[role], plan.read_uses[role])
             for role in plan.acquired_roles]
    rows = [(name, kit, str(r1), str(ix), str(r2)) for name, kit, r1, ix, r2 in TABLE1_CYCLES]
    return ('<h2>Read layout</h2>' + sp.diagram(plan.library, plan.primers)
            + '<h3>Selected Table 1 configuration for multiplexed NextSeq</h3>'
            + sp.read_spec_table(specs, plan.limitation + " Custom Read 1, Index and Read 2 "
                                 "primers are printed in the main-text Reagent Setup and "
                                 "Supplementary Table 2.")
            + '<h3>Table 1 sequencing configurations</h3>'
            + table(("Configuration", "Kit", "Read 1", "Index", "Read 2"), rows)
            + '<p>The separate mouse immune-cell data example reports NextSeq 35/6/51 cycles.</p>'
            + '</div>')


if __name__ == "__main__":
    graph = protocol_graph()
    page_parts.sequencing = lambda protocol: v2_sequencing(protocol, graph)
    page_parts.render_page(indrop.V2, OUT, graph)
