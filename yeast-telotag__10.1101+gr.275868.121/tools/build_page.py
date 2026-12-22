#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import telotag as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "yeast-telotag.html"
SOURCE = M.SOURCE
TITLE = M.TITLE
protocol_graph = M.protocol_graph


def render():
    graph = protocol_graph()
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_yeast-telotag.html">Research notes</a></p>',
        info(SOURCE),
        '<p>TeloTag marks genomic DNA from wild-type W303 <i>Saccharomyces cerevisiae</i> '
        'so native telomeres can be measured by chromosome end.</p>',
        '<p><a href="#sequencing-readout">Jump to sequencing readout</a></p>',
        '<h2>How native telomere DNA acquires the TeloTag</h2>',
        '<p>Poly(A) supplies the priming site for the TeloTag oligo(dT). Both recessed '
        'ends are filled in the same reaction. Nick sealing retains the tag through '
        'size selection, native barcoding and motor adapter attachment.</p>',
        '<p>The Methods point to Supplemental Table S6 for the TeloTags. '
        'The five oligo orders are printed in Table S5.</p>',
        '<p>The study heat-treats the tailed DNA at 70 °C for 10 minutes before tagging. '
        'The contemporaneous NEB M0315 instructions list 75 °C for 20 minutes for inactivation. '
        'Residual TdT activity after the study’s treatment is unreported. '
        '<a href="https://web.archive.org/web/20210507015558id_/https://www.neb.com/products/m0315-terminal-transferase">NEB M0315 instructions, May 2021</a>.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("polya_tailed", "genomic_dna"),
            ("sealed", "polya_tailed"),
            ("sre_pellet", "tag_cleaned"),
            ("size_selected", "sre_pellet"),
            ("kit_end_prepared", "size_selected"),
            ("barcoded", "barcode_portion"),
            ("library", "motor_portion"),
        )),
        SequencingReadout(
            "loaded_gridion",
            note="Selected endogenous W303 parent on GridION (PRJNA730563, SRR14729850 / SRR14729834). "
                 "The archive records a single-read layout. The exact flow-cell format and FASTQ trimming stage remain open.",
            caption="INFERRED — TeloTag-bearing duplex with the ONT-printed native barcode flanks and AMII strands inferred from ONT Dorado templates; ONT does not publish the motor or leader",
            reads=(SourceRead("Sequencing output", "variable",
                              "Single-strand read spanning genomic DNA and, where present, the "
                              "native barcodes and the terminal TeloTag",
                              "extract_then_include"),),
        ),
        '<details><summary>TeloTag oligo orders and kit evidence</summary>',
        '<p>The 35-base poly(A) interval represents the first printed primer’s '
        'paired extent. Full tail lengths and chromosome-specific bases remain '
        'open. Supplemental Table S6 lists plasmids. The archived ONT workflow '
        'shows the dA/dT contacts and the kit barcode set. The exact '
        'study revision and assigned barcode member remain open. The barcode flanks (AAGGTTAA…CAGCACCT and GGTGCTG…TTAACCTTAGCAAT) are printed in ONT CHTD_500 rev AV section 14. INFERRED — the AMII top strand (AATGT start, 17-base stem, ATTGCT cohesive end) follows ONT’s Dorado LSK109 template and the read junction ATTGCT|AAGGTTAA; its partner stem follows the printed Native Adapter by analogy. ONT does not publish the AMII motor, leader or partner-strand continuation. The archived Circulomics XS guide supports progressive depletion below about 10 kb. The actual study handbook revision remains unassigned.</p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
