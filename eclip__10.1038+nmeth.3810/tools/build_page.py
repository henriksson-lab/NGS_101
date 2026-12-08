#!/usr/bin/env python3
"""Build the eCLIP workflow and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import eclip as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "eclip.html"


def render(protocol) -> str:
    graph = protocol.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    unpaired = tuple(s.name + "'" for s in plan.library if s.is_role_token())
    return assemble_page(graph, (
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>', info(protocol.SEQUENCING_INTRO),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles),
        sequencing_limitation(plan),
        panel(duplex_rows(plan.library, label="library", unpaired=unpaired), cls="long", caption=protocol.FINAL_CAPTION),
        '<h2>From a crosslinked RNA fragment to indexed cDNA</h2>',
        info(protocol.SUMMARY),
        info("The published RNA-length equivalents for the 75 kDa membrane window differ. "
             "The diagram follows that protein-mass window and uses the listed rand103Tr3 "
             "oligo at the cDNA 3′ end despite the supplement’s differing step label."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("enriched", "rbp_rna"),
            ("adapter_rna", "enriched"),
            ("released_rna", "washed_rna_adapter_complexes"),
            ("truncated_cdna", "released_rna"),
            ("dual_adapter", "clean_cdna"),
            ("amplified", "pcr_cdna_stock"),
            ("library_gel_slice", "amplified"),
        )),
        '<details><summary>Membrane cut and cDNA adapter source discrepancies</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>RNA adapter pair and sample index examples</summary>',
        info(protocol.CAVEAT), '</details>',
        '<details><summary>Sequencing primer contacts</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details>',
        '<details><summary>Founding PCR extension views</summary>',
        *(f'<h3>{title}</h3>{markup}' for title, markup in protocol.TOPOLOGY_PANELS),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
