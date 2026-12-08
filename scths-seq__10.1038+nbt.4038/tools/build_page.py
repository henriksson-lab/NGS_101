#!/usr/bin/env python3
"""Build the diagram-centric scTHS-seq chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nextera as nx
import scths as S
import seqprimers as sp
from chemdraw import annotation_rows, duplex_rows, oligo, panel, strand_row, protocol_graph_panels
from protocol_views import PrimerBindingSection
from page import head, info

OUT = HERE.parent / "scths-seq.html"


def oligos() -> str:
    rows = [
        oligo("Barcoded r5/T7 transposon", S.r5_transposon()),
        oligo("Shared phosphorylated ME bottom", [S.seg("ME reverse complement", nx.ME_RC, "me")], mods="/5Phos/"),
        oligo("s7-only second transposon", S.s7_transposon()),
        oligo("scT7 S502 PCR primer", [S.seg("P5", S.il.P5, "p5"),
                                       S.seg("i5", S.I5_OLIGO_INDEX, "cbc"),
                                       S.seg("connector", S.CONNECTOR, "t7")]),
        oligo("N701 PCR primer", [S.seg("P7", S.il.P7, "p7"),
                                   S.seg("i7", S.I7_OLIGO_INDEX, "cbc"),
                                   S.seg("s7", nx.S7, "s7")]),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def construction() -> str:
    ivt = S.ivt_template()
    lib = S.final_library()
    return f'''<h2>Library construction</h2>
<h3>(1) Tagment nuclei in 384 wells with a barcoded T7/r5/s5 homodimer</h3>
{panel(S.first_tagmented_scene().rows(), cls="small",
       caption="Each accessible-site insertion carries a T7 promoter, 6-nt round-1 barcode and s5/ME sequence.")}
<h3>(2) Sort single nuclei, fill gaps and transcribe each insertion end</h3>
{panel([strand_row(ivt), *annotation_rows(ivt)], cls="small",
       caption="Gap fill makes the promoter double-stranded. T7 IVT starts in the connector and amplifies each insertion independently.")}
<h3>(3) Random-prime RNA, make dsDNA from the connector, then tagment with s7-only Tn5</h3>
{panel([strand_row(ivt), *annotation_rows(ivt)], cls="small",
       caption="The connector primer restores dsDNA whose original accessible-site end remains identifiable by the r5 barcode.")}
<h3>(4) Add i5/P5 at the connector end and i7/P7 at the new s7 end</h3>
{panel([*S.final_scene().rows(), *annotation_rows(lib)], cls="small",
       caption="Final single-end library. Each molecule contains one original r5-tagged insertion and one downstream s7 cut.")}'''


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["sequencing_pool"]
    return "\n".join([head("scTHS-seq library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>scTHS-seq &mdash; T7-amplified single-cell accessibility</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/nbt.4038">Lake et al., <i>Nature Biotechnology</i> (2018)</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The HiSeq 2500 uses one 50-base genomic read from the original '
        'insertion side. The two index reads carry the i5, i7 and r5 fields '
        'used together to identify a nucleus. The 32-cycle Index 2 crosses '
        'i5, the connector, the r5 barcode and three s5 bases.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        panel(duplex_rows(plan.library, label="representative indexed duplex"), cls="long",
              caption="One original r5-tagged insertion and one downstream s7 cut."),
        '<h2>From the first accessible-site insertion to the library</h2>',
        '<p>The first tagmentation adds the T7 promoter and r5 barcode. '
        'Each second-round well receives 100 nuclei. Gap filling enables '
        'T7 transcription from each insertion end. '
        'The connector restores double-stranded DNA and preserves the '
        'first end when s7-only tagmentation creates the second one.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("first_tagged", "nuclei"), ("gap_filled", "sorted_tagged"),
            ("ivt_rna", "gap_filled"), ("cdna", "recovered_ivt_rna"),
            ("second_tagged", "rna_depleted"), ("library", "second_gap_filled"),
            ("size_selected_pool", "pooled_qpcr_library"),
        )),
        '<details><summary>Oligo orders, HiSeq primer contacts and MiSeq validation</summary>',
        PrimerBindingSection("sequencing_pool", "Primer binding", "HiSeq 2500 primer positions",
                             show_read_content=False).render(graph),
        '<p>The separate MiSeq validation used 50/32/32 cycles for Read 1, '
        'Index 1 and Index 2.</p>',
        oligos(), '</details></main>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
