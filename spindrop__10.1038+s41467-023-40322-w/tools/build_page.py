#!/usr/bin/env python3
"""Build the native spinDrop page around its reported NextSeq acquisition."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import OligoEntry, OligoSection, SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "spindrop.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    meanings = (
        ("Transcript sequence near the captured RNA’s 3′ end", "include"),
        ("Cell barcode half BC1", "extract"),
        (M.INDEX_TWO_CONTENT, "demultiplex"),
        ("Cell barcode half BC2 (8 bases), then UMI (6 bases)", "extract"),
    )
    reads = tuple(SourceRead(role, plan.read_lengths[role], content, use)
                  for role, (content, use) in zip(plan.acquired_roles, meanings))
    readout = SequencingReadout(
        "loaded_library",
        note="Cycle counts are from spinDrop’s NextSeq run. The barcode assignments draw on both the v3 decoder and the spinDrop analysis configuration.",
        caption="INFERRED — inDrops v3 library: R1-N6 and P5 primer on the transcript side, v3 handle and P7 beyond BC1",
        reads=reads,
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.DEFINITION.summary),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>How selected droplets yield the barcoded library</h2>',
        '<p>UV releases the barcode primer in the selected droplets. It primes cDNA '
        'synthesis once the reverse transcriptase enters the droplets. The following amplification '
        'and finishing route is inferred from the cited inDrop protocol.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_droplets", "cells_and_microgels"),
            ("released_primers", "lysed_droplets"),
            ("library_cdna", "library_rt_template"),
            ("clean_first_strand", "pooled_first_strand"),
            ("reference_second_strand", "clean_first_strand"),
            ("ivt_mixture", "reference_second_strand"),
            ("reference_fragmented_arna", "reference_recovered_arna"),
            ("reference_library_cdna", "reference_recovered_arna_fragments"),
            ("reference_library_amplified", "reference_library_pre_pcr"),
        )),
        readout.render(graph),
        '<details><summary>Bead-primer evidence and inherited inDrop scope</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '</details>',
        '<details><summary>Klein v1 and independent inDrops v3 primer orders</summary>',
        OligoSection(
            "Published library PCR primers",
            tuple(OligoEntry(name, parts) for name, parts in M.reference_finishing_orders()),
            note_html="The two designs use the same outer Illumina tails on different arms. "
                      "Tattikota’s printed indexed order uses eight Xs, with six stated in the surrounding prose. "
                      "The page draws the Tattikota v3 orders, which Bowling et al. (2020) print identically. "
                      "spinDrop cites the v3 scheme without printing its own orders or i5 indices.",
        ),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
