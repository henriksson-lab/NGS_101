#!/usr/bin/env python3
"""Build a sequencing-first view of the ligation-first MethylC-seq library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import methylc_seq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "methylc-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["methylc_library"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles,
                              acquisition_unspecified=plan.acquisition_unspecified),
        panel(duplex_rows(library, label="compatible library model"), cls="long",
              caption="Representative single-index NEXTflex library with an unassigned genomic insert"),
        '<p>The protocol stops at library quantification. The positions shown '
        'describe compatible Read 1, i7 and Read 2 sites and establish neither '
        'acquired roles nor run lengths. Ordinary bisulfite readout combines '
        '5mC and 5hmC as C. Unmodified C becomes U and is copied as T.</p>',
        '<h2>From protected adapter ligation to the converted insert</h2>',
        '<p>End repair and dA tailing make a substrate for methylated NEXTflex '
        'adapters. Bisulfite transforms the genomic insert while protected '
        'adapter bases retain their coding identities. Uracil-tolerant PCR '
        'copies the converted template into the sequenceable library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("end_repaired_dna", "fragmented_dna"),
                        ("da_tailed_dna", "end_repair_cleanup_eluate"),
                        ("ligated_dna", "da_tail_cleanup_eluate"),
                        ("converted_template", "conversion_input"),
                        ("amplified_library", "converted_eluate")),
        ),
        '<details><summary>NEXTflex kit-family evidence and compatible primer sites</summary>',
        info(M.CAVEAT), info(plan.limitation),
        sp.section(library, plan.primers, show_read_content=False, acquisition_unspecified=True),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
