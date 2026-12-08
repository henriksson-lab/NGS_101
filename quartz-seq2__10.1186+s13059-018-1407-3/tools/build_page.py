#!/usr/bin/env python3
"""Build the diagram-centric Quartz-Seq2 chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import quartz_seq2 as Q
import seqprimers as sp
from chemdraw import Segment, duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info, table


OUT = HERE.parent / "quartz-seq2.html"


def seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


def oligos() -> str:
    rows = [
        oligo("1536-well RT primer", Q.rt_primer()),
        oligo("Tagging primer", Q.tagging_primer()),
        oligo("gM suppression primer", [seg("G", "G"), seg("M handle", Q.M, "tso")]),
        oligo("rYshapeP5 short strand", [seg("stem", Q.RYSHAPE_P5[:12], "r1"),
                                          seg("unpaired arm", Q.RYSHAPE_P5[12:], "r1")]),
        oligo("rYshapeP7LT06 long strand",
              [seg("P7", Q.RYSHAPE_P7_LT06[:24], "p7"),
               seg("i7", Q.LT06_OLIGO_INDEX, "cbc"),
               seg("TruSeq Read 2", Q.RYSHAPE_P7_LT06[-34:], "r2")]),
        oligo("P5-gMac selective PCR primer",
              [seg("truncated P5", Q.P5_GMAC[:28], "p5"), seg("TT", "TT"),
               seg("gM + AC", Q.P5_GMAC[30:], "tso")],
              mods="two 3'-terminal phosphorothioates"),
        oligo("Read1DropQuartz sequencing primer", [seg("custom R1", Q.READ1_DROPQUARTZ, "r1")]),
    ]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"



def primer_placement(plan) -> str:
    lib = plan.library
    rows = []
    for primer, hit in Q.primer_landings(lib):
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f'''{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
<h3>Read 1 barcode layout</h3>
{table(("Cycles", "Content"), Q.read1_layout(lib), scroll=False)}

'''


def main() -> None:
    graph = Q.protocol_graph()
    plan = graph.sequencing["submitted_library"]
    first_copy, second_copy = Q.selective_pcr_copies()
    page = "\n".join((
        head("Quartz-Seq2 library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>Quartz-Seq2 &mdash; barcoded 3′ single-cell RNA sequencing</h1>',
        info('Defining source: <a href="https://doi.org/10.1186/s13059-018-1407-3">'
             'Sasagawa et al., <i>Genome Biology</i> (2018)</a>.'),
        '<p><a href="01_quartz-seq2.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        panel(duplex_rows(plan.library, label="v3.2 library"), cls="long",
              caption="v3.2 ligation library with the representative LT06 sample index"),
        '<p>Custom Read1DropQuartz reads the 15-base well barcode and eight-base UMI. '
        'Read 2 enters the transcript-derived fragment from the opposite end. '
        'The v3.2 run acquires 63 Read 2 cycles; processing often uses 62 bases. '
        'The separate v3.1 mask is 22/6/64–118.</p>',
        '<p>The v3.2 barcode table contains a “14 mer” line. Its printed orders and '
        'the Methods support the 15-base barcode shown here.</p>',
        '<h2>From the barcoded RT primer to the selected library</h2>',
        '<p>RT installs the well barcode and UMI. RNase H and TdT act in one '
        'mixture, leaving a dA tail for second-strand tagging. After amplification '
        'and shearing, a truncated adapter joins the fragment. P5-gMac binds '
        'the gM–AC site to select the barcode-bearing end.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("first", "sample"),
                        ("tailed", "pooled_column_retained"),
                        ("second_1", "aliquot_1"),
                        ("ligated", "tailed_fragments"),
                        ("amplified_library", "ligation_pcr_input")),
        ),
        '<details><summary>Run alternatives and barcode table evidence</summary>',
        info(plan.limitation),
        '<p>Additional file 5, Table S4, v3.2 sheet labels the heading '
        '“SeqLv15mer” but the next line says “14 mer.” The printed eMDRT0001 '
        'barcode <code>ATCAATCCTATCTGC</code> has 15 bases, and the Methods '
        'likewise specify 15 nt for v3.2. The conflicting line remains unresolved.</p>',
        '</details>',
        '<details><summary>Selective PCR copy views</summary>',
        panel(first_copy.rows(),
              caption="P5-gMac first binds the internal gM–AC site on the selected ligated strand."),
        panel(second_copy.rows(),
              caption="TPC2 binds the rYshapeP7 arm copied by the P5-gMac extension."),
        '</details>',
        '<details><summary>Oligo orders and sequencing-primer placement</summary>',
        oligos(), primer_placement(plan), '</details>', '</div>',
    ))
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
