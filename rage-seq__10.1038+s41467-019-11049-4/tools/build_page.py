#!/usr/bin/env python3
"""Build native RAGE-Seq library paths and source-qualified readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "rage-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    long_read = graph.materials["long_loaded"]
    expression = graph.sequencing["expression_loaded"]
    expression_reads = (
        sp.read_spec("Read 1", "unassigned", "Cell barcode and UMI in the Chromium 3′ v2 reference",
                     "extract"),
        sp.read_spec("Index 1 (i7)", "unassigned", "Sample index in the Chromium 3′ v2 reference",
                     "undetermined"),
        sp.read_spec("Index 2 (i5)", "unassigned", "Study acquisition unassigned", "undetermined"),
        sp.read_spec("Read 2", "unassigned", "Transcript sequence in the Chromium 3′ v2 reference",
                     "include"),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Long-read receptor library</h3>',
        sp.read_spec_table(M.READ_SPECS["Long-read receptor library"],
                           "The selected MinION 1D route uses SQK-LSK108 and R9.4.1. "
                           "Read processing searches both ends and both orientations for the "
                           "cell barcode from the matched Illumina library. It removes the "
                           "UMI-bearing interval before receptor consensus assembly."),
        panel(long_read.state.rows(omit=("background",)),
              caption="One inferred AMX1D ligation orientation. Native motor body and opposite junction remain open."),
        '<h3>Matched expression library</h3>',
        sp.read_spec_table(expression_reads,
                           'The paper reports NextSeq 500 “150 bp, paired-end”. The assignments follow '
                           "the Chromium 3′ v2 guide. Exact acquired mate and index lengths remain open."),
        panel([strand_row(expression.library, prefix="", suffix="")],
              caption="Matched expression-library regions with unassigned native outer ends"),
        '<h2>How receptor and expression libraries share cell identifiers</h2>',
        '<p>Both branches inherit a 16-base cell barcode and 10-base UMI from the '
        'same full-length Chromium cDNA stock. The receptor aliquot goes through two '
        'capture rounds before motor-adapter ligation. The expression aliquot is '
        'fragmented and finished for short-read sequencing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("capture1_captured", "capture_input"),
            ("capture2_captured", "post_capture1_pcr_product"),
            ("lsk108_ligated", "lsk108_end_cleanup_kept"),
            ("expression_fragments", "expression_branch"),
            ("expression_ligated", "expression_size_select_kept"),
            ("expression_indexed", "expression_ligation_cleanup_kept"),
        )),
        '<details><summary>Common cDNA input, full oligo orders and historical kit scope</summary>',
        HandoffSection(), f'<div class="caveat">{M.CAVEAT}</div><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
