#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import telotag as M
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "yeast-telotag.html"
SOURCE = M.SOURCE
TITLE = M.TITLE
protocol_graph = M.protocol_graph


def render():
    graph = protocol_graph()
    library = graph.materials["sequencing_library"]
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_yeast-telotag.html">Research notes</a></p>',
        info(SOURCE),
        '<p>TeloTag marks genomic DNA from wild-type <i>Saccharomyces cerevisiae</i> '
        'so native telomeres can be measured by chromosome end.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "Nanopore DNA strand with native sample barcodes and the internal TeloTag near the telomere",
                         "extract_then_include"),
        ], "MinION or Flongle R9.4.1. Both end barcodes must pass demultiplexing. "
           "Telomere repeat and TeloTag selection then occurs in the reads. The "
           "sequenced strand and exact first bases relative to AMII remain open."),
        panel(library.state.rows(), cls="long",
              caption="Representative tagged chromosome end with unresolved native-barcode and AMII junctions."),
        '<h2>How native telomere DNA acquires the TeloTag</h2>',
        '<p>Poly(A) supplies the priming site for TeloTag extension. Nick sealing '
        'retains the internal tag through size selection, native barcoding and '
        'motor adapter attachment.</p>',
        '<p>The Methods point to Supplemental Table S6 for the TeloTags. '
        'The five oligo orders are printed in Table S5.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("polya_tailed", "genomic_dna"),
            ("sealed", "polya_tailed"),
            ("size_selected", "tag_cleaned"),
            ("kit_end_prepared", "size_selected"),
            ("barcoded", "barcode_portion"),
            ("library", "motor_portion"),
        )),
        '<details><summary>Oligo orders, source discrepancy and ONT reference</summary>',
        '<p>The 35-base poly(A) interval represents the first printed primer’s '
        'paired extent. Full tail lengths and chromosome-specific bases remain '
        'open. Supplemental Table S6 lists plasmids. The archived ONT workflow '
        'supports the inferred dA ends and shows the kit barcode set. The exact '
        'study revision, assigned barcode member and motor assembly remain open.</p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
