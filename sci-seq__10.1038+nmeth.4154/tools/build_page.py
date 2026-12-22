#!/usr/bin/env python3
"""Build the SCI-seq whole-genome readout and barcode workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sci_seq as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "sci-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>Paired reads map genomic DNA. Four index fields record the two wells '
        'that together identify the nucleus.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        sp.diagram(plan.library, plan.primers,
                   'Representative duplex. The genomic mates enter opposite ends. '
                   'Each index reads the 8-base Tn5 barcode, advances through fixed '
                   'sequence with imaging off, and reads the 10-base PCR barcode. '
                   'The bases of individual index members are placeholders.'),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>Indexed transposition adds one pair of barcodes to DNA in each '
        'nucleosome-depleted nucleus. Nuclei are pooled and resorted '
        'before gap filling and PCR add the second pair and the outer flow-cell arms. '
        'The study evaluates LAND and xSDS nucleosome depletion routes before '
        'this common library workflow.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tagged", "depleted"),
                                          ("resorted", "tagged"),
                                          ("loaded_library", "resorted"))),
        '<details><summary>Sequencing handoff and source conventions</summary>',
        info(M.CAVEAT), handoff_section(graph), '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
