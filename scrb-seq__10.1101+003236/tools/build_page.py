#!/usr/bin/env python3
"""Build the native human SCRB-seq transcript library page."""
from pathlib import Path

import scrb
from page_parts import oligos, preamble, protocol_graph
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head

OUT = Path(__file__).resolve().parents[1] / "scrb-seq.html"


def render() -> str:
    graph = protocol_graph(scrb.SCRB)
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    return "\n".join((
        head("SCRB-seq library chemistry"), preamble(scrb.SCRB, complete=True, fold_sources=True),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        '<p>Read 1 continues one base into poly(T) after the identifiers. '
        'Read 2 reports cDNA in the mRNA sense.</p>',
        panel(duplex_rows(plan.library, label="SCRB-seq library"), cls="long",
              caption="Read 1 enters from the oligo(dT) side, opposite the transcript read. "
                      "The separate i7 read identifies the pooled library."),
        '<h2>How per-well identifiers survive library enrichment</h2>',
        '<p>Reverse transcription adds the well barcode and UMI before pooling. '
        'Nextera XT fragmentation and enrichment retain the oligo(dT) end and add i7.</p>',
        '<p>The Supplementary Table S2 set-1 heading repeats D2. '
        'The depicted barcode window leaves the particular set and well unassigned.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("first_strand", "spiked_well"),
            ("template_switched_cdna", "first_strand"),
            ("amplified_cdna", "founding_cdna"),
            ("tagmented_capture_fragment", "quantified_cdna"),
            ("enriched_library", "tagmented_capture_fragment"),
            ("library_gel_slice", "library_bead_eluate"),
        )),
        '<details><summary>Full oligo orders and primer placement</summary>',
        oligos(scrb.SCRB),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
