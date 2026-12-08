#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "scrb-seq__10.1101+003236" / "tools"
sys.path.insert(0, str(SHARED))
from page_parts import oligos, preamble
from chem import protocol_graph
import scrb
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "mcscrb-seq.html"


def render() -> str:
    graph = protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    specs = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "Six-base well barcode and ten-base UMI", "extract"),
        sp.read_spec("Index 1 (i7)", "8 when multiplexed",
                     "Library sample index", "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                     "Transcript cDNA in the mRNA sense", "include"),
    )
    return assemble_page(graph, [
        head(f"{scrb.MCSCRB} library chemistry"),
        preamble(scrb.MCSCRB, complete=True),
        '<h2>Sequencing readout</h2>', sp.read_spec_table(specs, plan.limitation),
        panel(duplex_rows(plan.library, label="sequencing library"), cls="long",
              caption="Barcoded 3′ cDNA library. Read 2 enters the transcript in mRNA sense."),
        '<h2>From the barcoded RT primer to the retained 3′ fragment</h2>',
        '<p>The RT primer adds the well barcode and UMI. Template switching adds '
        'the opposite amplification handle. After tagmentation, the selected '
        'fragment retains the original oligo(dT) end. Gap filling and indexing PCR '
        'complete the sequencing library.</p>',
        '<p>Both sources start gel selection at 300 bp. The article ends at 800 bp '
        'and its linked protocol ends at 900 bp.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("template_switched_cdna", "mrna"),
                        ("tagmented_capture_fragment", "nextera_input"),
                        ("library", "stopped_tagmentation")),
        ),
        '<details><summary>Size-range evidence, primer placement and oligo orders</summary>',
        AnnotationSlot.INTRO, sp.diagram(plan.library, plan.primers), oligos(scrb.MCSCRB),
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
