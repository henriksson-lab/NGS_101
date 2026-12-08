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
        '<p>A bivalent linker joins nearby accessible chromatin regions. Mapping '
        'the two genomic mates of the retained library identifies the contact pair.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p>The published HiSeq 2500 run is paired-end. N501 and N701 are '
        'examples of the printed PCR primers that install physical i5 and i7 '
        'sample indexes. Acquired mate lengths and index-read settings remain unassigned.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles,
                              unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, mate_primers,
                   'INFERRED — representative N501/N701 duplex. The two mates enter '
                   'opposite genomic regions of the modeled contact insert. The exact '
                   'circle-to-library traversal remains open.'),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>Bivalent transfer records the contact before library ligation. '
        'After gap repair, the selected NlaIII fraction is cut and the biotinylated '
        'contact products are captured. Ligation closes each retained DNA '
        'molecule for rolling-circle amplification. Indexed PCR completes the library, '
        'and gel recovery selects the sequenced fragments. The source also uses a '
        'parallel MluCI digest.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("bridged_contacts", "chromatin"),
                                          ("captured_contacts", "nla_aliquot"),
                                          ("contact_circles", "eluted"),
                                          ("rca_product", "prepared_rca_template"),
                                          ("amplified_library", "index_pcr_aliquot"))),
        '<details><summary>Compatible index contacts, source limits and oligo orders</summary>',
        info(P.CAVEAT), handoff_section(graph),
        sp.diagram(plan.library, plan.primers,
                   'Compatible sites on the N501/N701 reference. Acquired index reads remain unassigned.'),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(P.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
