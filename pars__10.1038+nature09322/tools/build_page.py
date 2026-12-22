#!/usr/bin/env python3
"""Build the original yeast PARS library workflow and SOLiD readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info

OUT = HERE.parent / "pars.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    parts = [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> starts at an RNA cleavage site. V1 preferentially cuts '
        'paired RNA and S1 preferentially cuts single-stranded RNA. Comparing read starts '
        'estimates local base-pairing propensity. Adapter ends are inferred from the kit PCR primers; '
        'the kit barcode member and index acquisition are not reported.</p>',
    ]
    for terminal, enzyme in (("v1_library", "V1"), ("s1_library", "S1")):
        library = graph.sequencing[terminal].library
        unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3>{enzyme} library</h3>',
                      panel(duplex_rows(library, label=f"{enzyme} library", unpaired=unpaired),
                            caption="SOLiD endpoint: kit P1, cleavage-defined insert, inferred internal adapter, unreported barcode and kit P2")))
    parts.extend((
        '<h2>From V1 cleavage to the SOLiD library</h2>',
        '<p>Refolded poly(A) RNA enters separate V1 and S1 reactions. The first adapter '
        'selects fragments with a nuclease-generated 5′ phosphate, preserving the cleavage '
        'boundary that Read 1 measures.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "v1_library", stop_steps=frozenset({"split"}),
            omit_unchanged=frozenset({"v1_gel_recovery", "v1_precipitate_rna"})),
            caption="From the V1 RNA aliquot to the sequencing beads"),
        '<details><summary>S1 cleavage and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "s1_library", stop_steps=frozenset({"split"}),
            omit_unchanged=frozenset({"s1_gel_recovery", "s1_precipitate_rna"})),
            caption="From the independent S1 RNA aliquot to sequencing beads"),
        '</details>',
        '<details><summary>Full RNA preparation and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings, historical Mix A and P1/P2</summary>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        info(M.CAVEAT), info(M.SEQUENCING_ENDING),
        '<seq>', *oligo_rows(M.oligos()), '</seq></details></div>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
