#!/usr/bin/env python3
"""Build original RAMPAGE library chemistry and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import rampage as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import sequencing_limitation

OUT = HERE.parent / "rampage.html"


def render(protocol) -> str:
    graph = protocol.protocol_graph().require_publishable()
    plan = graph.sequencing["loaded_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return "\n".join((
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(protocol.SEQUENCING_INTRO),
        sp.read_content_table(library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        panel(duplex_rows(library, label="library", unpaired=unpaired), caption=protocol.FINAL_CAPTION),
        sequencing_limitation(plan),
        info("The six-base inline library barcode comes from the template-switch oligo. "
             "The original sample’s barcode is unassigned. The 15-base Read 2 "
             "prefix comes from random RT priming and supports duplicate classification "
             "alongside alignment coordinates."),
        '<h2>From a capped RNA 5′ end to a paired-end library</h2>',
        info(protocol.SUMMARY),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("complete", "rt_priming_mix"),
            ("rt_product_pool", "complete"),
            ("oxidized", "pooled"),
            ("trimmed", "oxidation_recovered"),
            ("released", "cleaned_hybrids"),
            ("library", "cleaned_cdna"),
        )),
        '<details><summary>RAMPAGE primer orders and inline barcode provenance</summary><seq>',
        *oligo_rows(protocol.oligos()), '</seq>', info(protocol.CAVEAT), '</details>',
        '<details><summary>Custom Read 1 and SBS8 primer contacts</summary>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
