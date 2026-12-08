#!/usr/bin/env python3
"""Build the diagram-centric s3-WGS chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import illumina as il
import nextera as nx
import s3wgs as S
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, annotation_rows, duplex_rows, oligo, panel,
                      protocol_graph_panels, strand_row)
from page import head, info

OUT = HERE.parent / "s3-wgs.html"


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def key_oligos() -> str:
    rows = [
        oligo("Indexed U-ME transposon strand", S.tn5_transfer_segments()),
        oligo("Mosaic-end bottom strand",
              [seg("mosaic end reverse complement", nx.ME_RC, "me")], mods="/5Phos/"),
        oligo("A14-LNA-ME adapter-switching oligo", S.switching_oligo_segments(),
              mods="ME bases 9, 11, 13, 15, 17 and 19 are LNA; /3InvdT/"),
        oligo("i7 PCR primer",
              [seg("P7", il.P7, "p7"), seg("i7", S.I7_PRIMER_INDEX, "cbc"),
               seg("TruSeq Read 2", il.TRUSEQ_READ2, "r2")]),
        oligo("i5 PCR primer",
              [seg("P5", il.P5, "p5"), seg("i5", S.I5_INDEX, "cbc"),
               seg("s5", nx.S5, "s5")]),
    ]
    return f"<h2>Key oligos</h2><seq>{''.join(rows)}</seq>"


def transposome() -> str:
    sc = Scene()
    sc.strand("transfer", S.tn5_transfer_segments(), label="transferred strand")
    sc.anneal("bottom", [seg("ME reverse complement", nx.ME_RC, "me")],
              to="transfer", pair=("ME reverse complement", "mosaic end"),
              label="Tn5-bound strand", mod5="p")
    sc.mark("transfer", "dU", "polymerase stop")
    return panel(sc.rows(), cls="small",
                 caption="Each of the 96 first-round barcodes is loaded on the same single "
                         "adaptor species. The internal dU sits immediately before the mosaic end.")


def tagmentation() -> str:
    left = S.tn5_transfer_segments()
    right = [seg("opposite mosaic end", nx.ME_RC, "me"),
             seg("opposite dU", "A", "w1"),
             seg("opposite Tn5 barcode", "b" * 8, "cbc", placeholder=True),
             seg("opposite partial Read 2", "r" * len(S.SBS12_PARTIAL), "r2", placeholder=True)]
    fragment = Construct([
        *left, seg("genomic DNA", "X" * 28, placeholder=True), *right
    ], name="symmetrically tagmented fragment")
    return panel([strand_row(fragment), *annotation_rows(fragment)], cls="small",
                 caption="Representative strand after symmetric tagmentation and gap closure. "
                         "Both fragment ends derive from the same indexed U-ME adaptor.")


def gap_fill_and_switch() -> str:
    pre = S.pre_switch_strand()
    sc = Scene()
    sc.strand("target", list(pre), label="gap-filled strand")
    sc.anneal("switch", S.switching_oligo_segments(), to="target",
              pair=("LNA mosaic end", "copied mosaic end"), label="A14-LNA-ME",
              mod3="/3InvdT/")
    sc.mark("target", "dU", "gap-fill polymerase stops here")
    sc.arrow("switch", "polymerase copies s5 onto the target strand")
    after = S.switched_strand()
    return f"""<h3>(2) Gap fill stops at dU</h3>
{panel([strand_row(pre), *annotation_rows(pre)], cls="small",
       caption="Nextera polymerase closes the tagmentation gap and copies the mosaic end, "
               "but does not copy the dU, barcode or partial Read-2 handle.")}
<h3>(3) Switch one end to s5 with A14-LNA-ME</h3>
{panel(sc.rows(), cls="small",
       caption="The blocked LNA oligo anneals to the newly copied mosaic end and acts only as "
               "a template. Ten denature/anneal/extend cycles maximize switching.")}
{panel([strand_row(after), *annotation_rows(after)], cls="small",
       caption="One converted strand: the original indexed end remains at the left and a copied "
               "s5 sequence now supplies the other PCR entry point.")}"""


def final_library() -> str:
    lib = S.final_library()
    return f"""<h3>(4) Uracil-tolerant indexed PCR completes the flow-cell adapters</h3>
{panel([*Scene.duplex(list(lib)).rows(), *annotation_rows(lib)], cls="small",
       caption="Final s3-WGS library, P5 to P7'. Q5U reads through the original dU, which "
               "therefore appears as A on the strand shown and T on its complement.")}
<p><info>Read&nbsp;1 enters genomic DNA directly. Read&nbsp;2 first reports the 8-nt Tn5 barcode,
then T + the 19-nt mosaic end, and reaches genomic DNA at cycle&nbsp;29.</info></p>"""


def render() -> str:
    graph = S.protocol_graph()
    plan, = graph.sequencing.values()
    return "\n".join([
        head("s3-WGS library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>s3-WGS &mdash; symmetrical-strand combinatorial-indexed whole-genome sequencing</h1>',
        '<p class="research-notes"><a href="01_s3-wgs.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-021-00962-z">Mulqueen '
             'et al., <i>Nature Biotechnology</i> (2021)</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        '<p>The table follows the published WGS Methods, which use the preceding '
        '85-cycle paired-read schedule. The linked WGS protocol’s step 44 gives '
        '74 cycles per mate. Both sources give two 10-cycle index reads. '
        'The executed settings of individual WGS runs remain unverified. '
        '<a href="https://doi.org/10.17504/protocols.io.beb3jaqn">Authors’ WGS protocol</a></p>',
        panel(duplex_rows(plan.library, label="s3-WGS library"), cls="long",
              caption="Read 1 starts in genomic DNA. Read 2 starts with the Tn5 barcode, "
                      "then T and the mosaic end, and reaches genomic DNA at cycle 29."),
        '<h2>How the three indexes enter one genomic fragment</h2>',
        '<p>Tagmentation adds the first barcode. Gap fill stops at dU. Adapter '
        'switching supplies the opposite PCR contact, and indexed PCR adds i5 and i7. '
        'Supplementary Table 5 repeats the i7 heading, but its oligo names and '
        'sequences identify the i5 set.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("tagmented_fragments", "nuclei"),
            ("switched", "tagmented_fragments"),
            ("amplified", "switched"),
        )),
        '<details><summary>Oligo orders, primer contacts and read processing</summary>',
        key_oligos(),
        sp.section(plan.library, plan.primers,
                   intro="Stock Nextera primers read Read 1 and Index 2. Stock TruSeq primers "
                         "read Read 2 and Index 1. Cycle 29 is a molecular coordinate. The "
                         "published processing section builds the cell identifier before paired "
                         "alignment and leaves the fixed Read 2 clipping length unassigned.",
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False),
        '</details>',
        '</div>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
