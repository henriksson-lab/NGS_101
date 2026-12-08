#!/usr/bin/env python3
"""Build a sequencing-first view of original amplification-free PBAT."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pbat as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "pbat.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_stock"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", "121 (mouse astrocytes), 101 (mouse neurons)",
                         "Generally G-poor genomic sequence complementary to the converted DNA", "include"),
        ), "Table 1 reports single-end reads on GAIIx for astrocytes and "
           "HiSeq 2000 for neurons. The original library has no sample index."),
        panel(duplex_rows(library, label="amplification-free library"), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>The modelled Read 1 starts in the first N4 tract and can reach '
        'the opposite handle on a short insert. Bisulfite conversion makes the '
        'template C-poor, so Read 1 usually reports its G-poor complement. The original study also '
        'observed occasional C-poor reads from the opposite strand.</p>',
        '<h2>From converted single strands to two sequencing handles</h2>',
        '<p>Two successive N4 priming events add opposite library handles. The '
        'first copy stays attached by biotin during template removal. '
        'Primer-3 extension completes the full P5-bearing library without '
        'library PCR. The selected interval excludes shorter fragments.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("first_extension_product", "converted_ssdna"),
                        ("bead_bound_first_strand", "washed_capture"),
                        ("completed_second", "wash_bead_strand_tris_kept"),
                        ("pbat_library", "completed_second"),
                        ("selected_library", "exoi_treated")),
        ),
        '<details><summary>Other published reads, primer sites and oligo orders</summary>',
        info(M.CAVEAT),
        '<p>The source’s other Table 1 dataset uses GAIIx with 116-base single reads. '
        'Supplementary Figure S3 presents a candidate mechanism for opposite-strand reads.</p>',
        sp.section(library, plan.primers, required_roles=plan.required_roles, show_read_content=False),
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
