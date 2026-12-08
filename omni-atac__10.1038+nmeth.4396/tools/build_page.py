#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "omni-atac.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["size_selected"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>Omni-ATAC preserves nuclei through permeabilization and a wash before '
        'tagmenting accessible chromatin.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(M.SEQUENCING_INTRO),
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              caption="Representative single-index Ad1/Ad2 duplex with inferred Tn5 junctions"),
        '<h2>How accessible chromatin becomes the indexed library</h2>',
        '<p>Tagmentation marks the two ends of accessible DNA. Gap fill completes the '
        'template for amplification, and Ad1/Ad2 PCR adds the flow-cell arms and the '
        'sample index. The deep sequencing route selects pooled fragments above 100 bp.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged", "nuclei"),
            ("preamp", "purified"),
            ("amplified", "preamp_remainder"),
            ("size_selected", "deep_library_pool"),
        )),
        '<details><summary>Oligo orders, inferred loading ends and primer placement</summary>',
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
