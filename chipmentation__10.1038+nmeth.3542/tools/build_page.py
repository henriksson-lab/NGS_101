#!/usr/bin/env python3
"""Build the native ChIPmentation route and its selected sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chipmentation as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "chipmentation.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    deposit, = plan.deposited_reads
    unpaired = tuple(seg.name + "'" for seg in plan.library if seg.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the selected K562 sample, mapped ends of tagmented fragments '
        'locate chromatin enriched by the H3K4me1 antibody.</p>',
        sp.read_spec_table(M.READ_SPECS, "K562 H3K4me1 replicate 1, HiSeq 2000, GSM1782725."),
        f'<p><a href="{deposit.source_url}">Run {deposit.accession}</a> records one forward application read. '
        'Supplementary Table 2 lists this single-read preparation as ID 25 and '
        'separate paired-end H3K4me1 runs as IDs 26 and 27.</p>',
        panel(duplex_rows(plan.library, label="representative indexed daughter", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<h2>From the ChIP-selected duplex to sequencing</h2>',
        '<p>The H3K4me1 antibody selects chromatin before Tn5 tags the DNA on beads. '
        'The retained duplex passes through crosslink reversal and supernatant recovery. '
        'Nick translation precedes library PCR. A separate analytical qPCR aliquot '
        'supplies the cycle count for the production reaction.</p>',
        '<p>The native adapter ends and their fill register remain unassigned. The cited '
        'ATAC-seq primer family supplies the inferred ends in the representative daughter.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("bound", "sonicated_supernatant"),
            ("tagment_out", "pretag_wash_out"),
            ("tagged_eluate", "final_chip_wash_out"),
            ("amp", "main_template"),
            ("size_lower_bound", "amp"),
        )),
        '<details><summary>Mapped read starts and the Tn5 offset</summary>',
        info(M.READ_SPECS_NOTE), '</details>',
        '<details><summary>Cited ATAC primer orders and conditional library reconstruction</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '</div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
