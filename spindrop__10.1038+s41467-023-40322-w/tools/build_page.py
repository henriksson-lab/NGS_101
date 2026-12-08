#!/usr/bin/env python3
"""Build the native spinDrop page around its reported NextSeq acquisition."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "spindrop.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    lengths = plan.read_lengths
    reads = (
        sp.read_spec("Read 1", lengths["Read 1"], "3′ transcript cDNA, inferred", "include"),
        sp.read_spec("Index 1 (i7)", lengths["Index 1 (i7)"], "Index content unassigned",
                     "undetermined"),
        sp.read_spec("Index 2 (i5)", lengths["Index 2 (i5)"], "Index content unassigned",
                     "undetermined"),
        sp.read_spec("Read 2", lengths["Read 2"], "Cell/molecule identifier sequence, inferred",
                     "extract"),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.DEFINITION.summary),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(reads, "Cycle counts come from the published NextSeq run. "
                           "The cited inDrop protocol assigns transcript to Read 1 and "
                           "cell/molecule identifiers to Read 2. Those roles are inferred for spinDrop; "
                           "the v3 oligo spans, read direction and index composition remain unassigned."),
        panel([strand_row(plan.library, prefix="", suffix="")],
              caption="Inferred v3 library roles. The order and spacing of individual barcode "
                      "blocks and primer landing sites remain open."),
        '<h2>How selected droplets yield the barcoded library</h2>',
        '<p>Fluorescence sorting selects the occupied droplets, then UV releases the bead primer. '
        'Picoinjected RT extends that primer on cellular mRNA. The following amplification '
        'and finishing route is inferred from the cited inDrop protocol.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_droplets", "cells_and_microgels"),
            ("released_primers", "lysed_droplets"),
            ("library_cdna", "library_rt_template"),
            ("reference_second_strand", "pooled_first_strand"),
            ("ivt_mixture", "reference_second_strand"),
            ("reference_fragmented_arna", "reference_recovered_arna"),
            ("reference_library_cdna", "reference_recovered_arna_fragments"),
            ("reference_library_amplified", "reference_library_pre_pcr"),
        )),
        '<details><summary>Bead-primer evidence and inherited inDrop scope</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
