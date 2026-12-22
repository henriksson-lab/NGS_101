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
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, annotation_rows,
                      complement_segments, duplex_rows, oligo, panel, protocol_graph_panels,
                      workflow_panel)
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
            + sp.unavailable_diagram(lib, "Tang et al. do not print the SOLiD sequencing primer; Table 9 identifies P1 only as the standard SOLiD adaptor",
                                     roles=("Read 1",))
            + "<h3>Sequencing</h3>\n"
            + info("SOLiD single-end reads are 35 or 50 bases and enter the cDNA from P1. Online Methods specifies 50-base output; supplementary tables also label 35-mer runs. Tang et al. do not print the SOLiD sequencing primer that anneals in P1.")
            + sp.read_spec_table([sp.read_spec("Sequencing output", "35 or 50",
                  "single-end cDNA sequence entered from P1", "include")],
                  "The source declares SOLiD output. Tang et al. do not print the SOLiD sequencing primer.")
            + '<details class="sources"><summary>Related source</summary><ul>'
              '<li><a href="https://doi.org/10.1038/nprot.2009.236">Tang et al. 2010 '
              'protocol</a>: adds sixteen 6-nt barcoded P2 adapters for multiplexing; '
              'this is not part of the 2009 schematic.</li>'
              '</ul></details></div>')


def sequencing(graph) -> str:
    (terminal, plan), = graph.sequencing.items()
    lib = Construct(graph.materials[terminal].state.strands["daughter"].segs,
                    name="Tang 2009 unbarcoded SOLiD library")
    return (
        '<h2 id="sequencing-readout">Sequencing readout</h2>'
        + '<p>The selected Online Methods run acquires a 50-base SOLiD read from P1. '
          'The supplementary tables also label 35-mer runs. Either cDNA strand can '
          'face P1 because adapter ligation is non-directional. Tang et al. do not print '
          'the SOLiD sequencing primer that anneals in the P1 adaptor.</p>'
        + sp.read_spec_table([sp.read_spec(role, plan.read_lengths.get(role),
            "single-end cDNA sequence entered from P1", plan.read_uses[role])
            for role in plan.acquired_roles],
            "The source declares SOLiD output. Tang et al. do not print the SOLiD sequencing primer.")
        + panel(duplex_rows(lib, label="SOLiD"), cls="long",
                caption="Representative unbarcoded SOLiD P1–cDNA–P2 daughter. "
                        "A single-cell library carries no added sample barcode.")
    )


def retained_route(graph):
    start = graph.materials["blocked_cleanup_retained"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("fragments", "Shear the end-blocked cDNA",
         "Shearing exposes internal fragment ends while the original terminal amine blocks remain."),
        ("repaired", "Prepare the fragmented cDNA ends",
         "The 2009 method delegates end repair to the historical fragment kit."),
        ("ligated", "Ligate the unbarcoded SOLiD adapters",
         "The selected fragment acquires the P1 and P2 ends."),
        ("selected", "Select the adapter-ligated size fraction",
         "Only the selected gel interval proceeds to library PCR."),
        ("amplified_library", "Amplify the selected P1/P2 library",
         "The retained SOLiD daughter supplies the sequencing template after purification."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def main() -> None:
    graph = T.protocol_graph()
    blocked_pcr = graph.steps["blocked_pcr"].geometry
    parts = [head("Tang 2009 library chemistry"), preamble(), sequencing(graph),
             "<h2>Retained molecular route</h2>",
             '<p>Oligo(dT)-primed cDNA receives a TdT tail and UP2-derived second '
             'strand before amplification. Amine-labelled primers block the original '
             'cDNA ends. Sheared internal fragments then enter the SOLiD library.</p>',
             retained_route(graph),
             '<details><summary>Full cDNA preparation, library workup and material outcomes</summary>',
             protocol_graph_panels(graph, cls="long", annotations=True, collapse_precursors=True),
             '</details>',
             '<details><summary>Oligo orders, conditional primer binding and protocol scope</summary>',
             panel(blocked_pcr.rows(), cls="long",
                   caption="The two amine-modified primers face inward on a representative purified cDNA duplex."),
             oligos(), solid_adapters(),
             '<p>The 2009 Online Methods specify 80–130 bp sheared cDNA, the 150–200 bp '
             'adapter-ligated gel fraction and 8–10 library-PCR cycles. UP1 contact '
             'assumes a complete UP2 copy. The later 2010 protocol adds barcoded P2 adapters.</p>',
             '<p><a href="https://doi.org/10.1038/nprot.2009.236">Tang et al. (2010), later barcoded protocol</a></p>',
             '</details>',
             '<p class="research-notes"><a href="01_tang-2009.html">Research notes</a></p></div>']
    OUT.write_text("\n".join(parts), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
