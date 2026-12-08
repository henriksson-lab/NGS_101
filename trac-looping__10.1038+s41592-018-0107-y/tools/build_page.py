#!/usr/bin/env python3
"""Build the TrAC-looping contact-library page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import trac_looping as P
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "trac-looping.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    mate_primers = tuple(p for p in plan.primers if p.role in plan.acquired_roles)
    return "\n".join((
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p>Read 1 and Read 2 map the two genomic ends of a retained TrAC-looping '
        'product. The analysis uses their genomic separation to interpret the '
        'pair. Very short pairs inform accessibility, and longer pairs '
        'support chromatin contact calls. N501 and N701 illustrate the physical '
        'i5 and i7 sample indexes. The published HiSeq 2500 run was paired-end. '
        'Mate lengths and index-read acquisition remain open.</p>',
        sp.diagram(plan.library, mate_primers,
                   'INFERRED — representative N501/N701 duplex. The two mates enter '
                   'opposite genomic regions of the modeled contact insert. The exact '
                   'circle-to-library traversal remains open.'),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>The bivalent bridge links nearby accessible genomic regions. '
        'After gap repair and recovery of DNA above 300 bp, the NlaIII '
        'route uses streptavidin to retain the biotinylated products. '
        'Dilute ligation closes the recovered molecules for rolling-circle '
        'amplification. Indexed PCR completes the library, and gel '
        'recovery selects the 250–650 bp sequencing fraction.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("bridged_contacts", "chromatin"),
                                          ("selected", "purified"),
                                          ("captured_contacts", "nla_aliquot"),
                                          ("contact_circles", "eluted"),
                                          ("rca_product", "prepared_rca_template"),
                                          ("amplified_library", "index_pcr_aliquot"),
                                          ("sequencing_library", "amplified_library"))),
        '<details><summary>Read table, compatible index contacts and oligo orders</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        info(P.CAVEAT), handoff_section(graph),
        sp.diagram(plan.library, plan.primers,
                   'Compatible sites on the N501/N701 reference. Acquired index reads remain unassigned.'),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(P.oligos()), '</seq>',
        '</details>',
        '<details><summary>Parallel MluCI preparation</summary>',
        '<p>The source takes a separate aliquot of the recovered DNA for MluCI. '
        'The retained molecular route above follows the NlaIII aliquot.</p>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
