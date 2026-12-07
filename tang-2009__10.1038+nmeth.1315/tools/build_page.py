#!/usr/bin/env python3
"""Generate the diagram-centric Tang 2009 chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import tang2009 as T
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, annotation_rows, complement_segments, oligo, panel,
                      protocol_graph_panels)
from page import head, info

OUT = HERE.parent / "tang-2009.html"


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


def preamble() -> str:
    return """<div class="wrap" data-protocol-complete="true">
<h1>Tang 2009 &mdash; single-cell mRNA sequencing</h1>
<p><info>Defining protocol: <a href="https://doi.org/10.1038/nmeth.1315">Tang et al.
(2009)</a>. Oligo-dT reverse transcription and TdT tailing make amplified cDNA; an
unbarcoded SOLiD fragment library is then prepared from it.</info></p>
<div class="caveat"><b>Source boundary.</b> The recovered 2009 Online Methods and supplementary oligo table
define this unbarcoded workflow: 80–130 bp sheared cDNA, 150–200 bp adapter-ligated
gel fraction and 8–10 library-PCR cycles. The later 2010 barcoded P2 extension is excluded. The UP1 pairing assumes a complete UP2 copy.</div>
"""


def oligos() -> str:
    rows = [
        oligo("UP1 (reverse transcription)",
              [seg("UP1", T.UP1_HANDLE, "r1"), seg("dT", "T" * T.DT_LEN, "tso")]),
        oligo("UP2 (second strand)",
              [seg("UP2", T.UP2_HANDLE, "r2"), seg("dT", "T" * T.DT_LEN, "tso")]),
        oligo("AUP1", [seg("", T.AUP1, "r1")], mods="NH2"),
        oligo("AUP2", [seg("", T.AUP2, "r2")], mods="NH2"),
        oligo("SOLiD P1, top", [seg("", T.P1_TOP, "p5")]),
        oligo("SOLiD P1, bottom", [seg("", T.P1_BOTTOM, "p5")]),
        oligo("SOLiD P2, top", [seg("", T.P2_TOP, "p7")]),
        oligo("SOLiD P2, bottom", [seg("", T.P2_BOTTOM, "p7")]),
    ]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"


def first_strand() -> str:
    mrna = [seg("RNA", "XXXXXXXXXXXX", placeholder=True),
            seg("poly(A)", "A" * T.DT_LEN, "tso")]
    primer = [seg("UP1 handle", T.UP1_HANDLE, "r1"),
              seg("dT", "T" * T.DT_LEN, "tso")]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA")
    sc.anneal("UP1", primer, to="mRNA", pair=("dT", "poly(A)"), label="UP1")
    sc.arrow("UP1", "reverse transcriptase")
    return panel(sc.rows(), cls="small",
                 caption="(1) UP1 oligo-dT primes the poly(A) tail; reverse transcriptase copies the RNA.")


def tail_and_second_strand() -> str:
    first = [seg("UP1 handle", T.UP1_HANDLE, "r1"),
             seg("dT", "T" * T.DT_LEN, "tso"),
             seg("cDNA", "XXXXXXXXXXXX", placeholder=True),
             seg("TdT poly(A)", "A" * 12, "tso")]
    up2 = [seg("UP2 handle", T.UP2_HANDLE, "r2"), seg("dT", "T" * 12, "tso")]
    sc = Scene()
    sc.strand("first", first, label="first strand")
    sc.anneal("UP2", up2, to="first", pair=("dT", "TdT poly(A)"), label="UP2")
    sc.arrow("UP2", "second-strand synthesis")
    return panel(sc.rows(), cls="small",
                 caption="(2–4) Exonuclease I removes free UP1. TdT adds a second poly(A) tail; UP2 primes it and is extended.")


def amplified() -> str:
    lib = T.amplified_cdna()
    sc = Scene()
    sc.strand("top", list(lib), label="", mod5="NH2")
    sc.anneal("bottom", complement_segments(list(lib)), to="top",
              pair=("UP2 handle'", "UP2 handle"), label="", mod5="NH2")
    sc.labels("top")
    return panel(sc.rows(), cls="long",
                 caption="(5–7) PCR with UP1/UP2, then 5'-amine-blocked AUP1/AUP2. Products of 0.5–3 kb are selected. The amines prevent intact cDNA ends from accepting SOLiD adapters.")


def solid_adapters() -> str:
    p1 = Scene()
    p1.strand("top", [seg("paired", T.P1_TOP, "p5")], label="P1 top")
    p1.anneal("bottom", [seg("paired'", T.P1_BOTTOM[:-2], "p5"),
                          seg("TT", T.P1_BOTTOM[-2:], "p5")],
              to="top", pair=("paired'", "paired"), label="P1 bottom")
    p1.mark("bottom", "TT", "distal 3'-TT overhang")

    p2 = Scene()
    p2.strand("top", [seg("paired", T.P2_TOP[:-2], "p7"),
                       seg("TT", T.P2_TOP[-2:], "p7")], label="P2 top")
    p2.anneal("bottom", [seg("paired'", T.P2_BOTTOM, "p7")],
              to="top", pair=("paired'", "paired"), label="P2 bottom")
    p2.mark("top", "TT", "distal 3'-TT overhang")
    return (panel(p1.rows(), cls="small", caption="The unbarcoded 2009 SOLiD P1 adapter.")
            + panel(p2.rows(), cls="small", caption="The unbarcoded 2009 SOLiD P2 adapter."))


def solid_library() -> str:
    lib = T.final_library()
    duplex = Scene.duplex(lib.segments)
    duplex.strands["top"].label = duplex.strands["bottom"].label = ""
    duplex.junction("top", "SOLiD P1", "cDNA fragment")
    duplex.junction("top", "cDNA fragment", "SOLiD P2")
    rows = [*duplex.rows(), *annotation_rows(lib, prefix_width=4)]
    return ("<h2>Fragment library</h2>\n"
            + info("The 2009 Online Methods specifies shearing to 80–130 bp, endrepair, unbarcoded SOLiD P1/P2 adapter ligation, selection of the 150–200 bp gel fraction, then 8–10 library-PCR cycles.")
            + solid_adapters()
            + panel(rows, cls="long",
                    caption="2009 final library: one cell per unbarcoded library. Adapter ligation is not directional, so either cDNA strand may face P1.")
            + sp.unavailable_diagram(lib, "the loaded SOLiD sequencing oligo is outside this model evidence scope",
                                     roles=("Read 1",))
            + "<h3>Sequencing</h3>\n"
            + info("SOLiD single-end reads are 35 or 50 bases and enter the cDNA from P1. Online Methods specifies 50-base output; supplementary tables also label 35-mer runs. The loaded sequencing oligo has not been established by this model.")
            + sp.read_spec_table([sp.read_spec("Sequencing output", "35 or 50",
                  "single-end cDNA sequence entered from P1", "include")],
                  "The source declares SOLiD output; instrument-primer identity remains outside the modeled evidence.")
            + '<details class="sources"><summary>Related source</summary><ul>'
              '<li><a href="https://doi.org/10.1038/nprot.2009.236">Tang et al. 2010 '
              'protocol</a>: adds sixteen 6-nt barcoded P2 adapters for multiplexing; '
              'this is not part of the 2009 schematic.</li>'
              '</ul></details></div>')


def sequencing(graph) -> str:
    (terminal, plan), = graph.sequencing.items()
    lib = Construct(graph.materials[terminal].state.strands["daughter"].segs,
                    name="Tang 2009 unbarcoded SOLiD library")
    return ("<h2>Sequencing readout</h2>"
            +info("The selected Online Methods run acquires a 50-base SOLiD read from P1. The supplementary tables also label 35-mer runs. The loaded sequencing oligo remains unassigned.")
            +sp.read_spec_table([sp.read_spec(role, plan.read_lengths.get(role),
                "single-end cDNA sequence entered from P1",plan.read_uses[role])
                for role in plan.acquired_roles],
                "The source declares SOLiD output; instrument-primer identity remains outside the modeled evidence.")
            +sp.unavailable_diagram(lib, "The loaded SOLiD sequencing oligo remains unassigned.",
                                    roles=("Read 1",))
            +'<details class="sources"><summary>Related source</summary><ul>'
             '<li><a href="https://doi.org/10.1038/nprot.2009.236">Tang et al. 2010 '
             'protocol</a>: adds sixteen 6-nt barcoded P2 adapters for multiplexing; '
             'this is not part of the 2009 schematic.</li></ul></details>')


def main() -> None:
    graph = T.protocol_graph()
    blocked_pcr = graph.steps["blocked_pcr"].geometry
    parts = [head("Tang 2009 library chemistry"), preamble(), sequencing(graph),
             "<h2>From end-blocked cDNA to the SOLiD library</h2>",
             info("The earlier cDNA PCR with amine-modified primers blocks the original "
                  "amplicon ends. The selected library comes from sheared, adapter-ligated "
                  "cDNA fragments."),
             protocol_graph_panels(graph, cls="long", annotations=True,
                                   first_view=(("library_cleanup_retained",
                                                "blocked_cleanup_retained"),)),
             '<details><summary>Conditional amine-primer binding</summary>',
             panel(blocked_pcr.rows(), cls="long",
                   caption="The two amine-modified primers face inward on a representative purified cDNA duplex."),
             '</details><details><summary>Oligo orders</summary>', oligos(), '</details></div>']
    OUT.write_text("\n".join(parts), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
