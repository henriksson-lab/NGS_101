#!/usr/bin/env python3
"""Build original oxRRBS and the separate later reference schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import oxrrbs_2012 as original
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "oxbs-seq.html"
protocol_graph = original.protocol_graph
PCR_PRIMER_EXCEPTIONS = original.PCR_PRIMER_EXCEPTIONS


def render() -> str:
    graph = protocol_graph()
    later = chem.reference_graph()
    ox_endpoint = SequencingReadout(
        "oxrrbs_stock", caption="Original 2012 oxRRBS with inferred outer ends and Read 1 contact")
    bs_endpoint = SequencingReadout(
        "rrbs_stock", caption="Matched 2012 RRBS with inferred outer ends and Read 1 contact")

    return assemble_page(graph, (
        head(chem.SPEC.TITLE), '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        f'<h1>{chem.SPEC.TITLE}</h1>', info(chem.SPEC.SOURCE + " " + original.SOURCE),
        f'<p class="research-notes"><a href="{chem.SPEC.NOTES}">Research notes</a></p>',
        '<p>The original 2012 mouse ES-cell experiment starts with MspI fragments. '
        'Matched portions of one adapter-ligated preparation provide the oxidized and '
        'ordinary bisulfite libraries. Both branches recover desulfonated DNA from the FFPE column '
        'workup before PCR. <a href="#sequencing-readout">Jump to sequencing readout</a>.</p>',
        '<h2>Original 2012 oxRRBS preparation</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "oxrrbs_stock"),
                       caption="MspI digestion to the recovered oxidized sequencing library"),
        workflow_panel(workflow_from_protocol_graph(graph, "rrbs_stock", stop_steps={"split"}),
                       caption="Matched library from the reserved nonoxidized aliquot"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The GAIIx run yields one 40-base read. The illustrated unmodified terminal C '
        'is reported as T after PCR. An original 5mC at an informative position reads as C '
        'in both libraries. Original 5hmC reads as T after oxidation and as C in ordinary BS. '
        'The difference in C calls at a matched genomic position estimates 5hmC. '
        'The source reprocessed the first three low-diversity positions with OLB.</p>',
        '<h3>Oxidized oxRRBS library</h3>', ox_endpoint.render_library(graph),
        '<h3>Nonoxidized RRBS library</h3>', bs_endpoint.render_library(graph),
        '</section>',
        '<details><summary>2013 sonicated TruSeq reference workflow</summary>',
        '<p>The later whole-genome method starts from sonicated DNA and uses TruSeq DNA LT '
        'Set A FC-121-2001. It reports MiSeq or HiSeq without assigning acquired read cycles. '
        'Its kit-specific arms remain a separate source question.</p>',
        workflow_panel(workflow_from_protocol_graph(later, "oxbs_sequencing_stock"),
                       caption="2013 reference oxidation and bisulfite preparation", reference=True),
        workflow_panel(workflow_from_protocol_graph(later, "bs_sequencing_stock",
                                                    stop_steps={"reserve_bs_aliquot"}),
                       caption="Matched 2013 nonoxidized reference", reference=True),
        '</details>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
