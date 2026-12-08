#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import strand_seq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "strand-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    primer_views = [item for title, diagram in M.TOPOLOGY_PANELS
                    for item in (f"<h3>{title}</h3>", diagram)]
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two 76-base mates sequence a copy of the retained parental '
        'template. Mapping orientation distinguishes Watson and Crick '
        'templates. The intervening seven-cycle read identifies the cell.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        panel(duplex_rows(plan.library, label="historical indexed PE library"), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>The paper prints seven variable positions in the custom PCR primer '
        'but describes a six-base barcode. The model places the seventh sequencing '
        'cycle on the next fixed base.</p>',
        '<h2>From BrdU-labeled chromatids to parental template copies</h2>',
        '<p>BrdU labels nascent strands during replication. The fragmented DNA '
        'receives the historical Illumina PE adapter before Hoechst and UV nick '
        'the labeled strands. PCR copies the intact parental templates.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("replicated", "cells"), ("repaired", "replicated"),
            ("tailed", "recover_end_repair_retained"),
            ("adapted", "recover_atailed_retained"),
            ("amplified_library", "recover_ligation_retained"),
            ("size_selected_pool", "pooled_libraries"),
        )),
        '<details><summary>Historical primer contacts and source scope</summary>',
        *primer_views,
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, show_read_content=False),
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
