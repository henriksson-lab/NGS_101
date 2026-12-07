#!/usr/bin/env python3
"""Generate atrandi_wgs.html -- the scg_lib_structs-style chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import atrandi as A
import illumina as il
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, annotation_rows, complement_segments, oligo,
                      panel, protocol_graph_panels, strand_row)
from endprep import dA_tailed_scene, repair_and_dA_tail
from page import head
from protocol_views import assemble_page
from protocol_graph import AnnotationSlot

OUT = HERE.parent / "atrandi_wgs.html"


def seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


# ============================================================== shared sequence objects
LIG_TOP = [seg("", A.LIGADAPT_STEM, "s5"), seg("", A.LIGADAPT_ARM, "s5")]
LIG_BOT = [seg("", A.LIGADAPT_BOT, "s5")]
I7_PRIMER = [seg("P7", A.P7_SEQ, "p7"), seg("i7 index", A.ATRANDI_I7_INDEX),
             seg("i7 anneal", A.ATRANDI_I7_ANNEAL, "t7")]
# NB: P5_SEQ and the Read-1 annealing portion overlap by "ACAC" -- do not concatenate them,
# split the real primer instead, so the rendered line always equals ATRANDI_P5 exactly.
P5_PRIMER = [seg("", A.P5_SEQ, "p5"), seg("", A.ATRANDI_P5[len(A.P5_SEQ):], "s5")]
# The same primer split where it matters for annealing: 25-nt tail + 20-nt arm-pairing 3' end.
P5_PRIMER_ANNEAL = [seg("P5 tail", A.ATRANDI_P5_TAIL, "p5"),
                    seg("P5 anneal", A.ATRANDI_P5_ANNEAL, "s5")]
INDEX1_SEQ = il.INDEX1_PRIMER                        # standard TruSeq Index 1 read primer
_I1_TAIL = len(INDEX1_SEQ) - len(A.ATRANDI_I7_ANNEAL)  # its 5' GATCGG
INDEX1_PRIMER = [seg("I1 tail", INDEX1_SEQ[:_I1_TAIL], "t7"),
                 seg("I1 anneal", INDEX1_SEQ[_I1_TAIL:], "t7")]
lib = A.final_library()
PRE = 4  # width of the "5'- " prefix


# =========================================================================== page parts
def preamble() -> str:
    return f"""<div class="wrap" data-protocol-complete="true">
<h1>Atrandi semi-permeable capsules + PTA &mdash; single-microbe whole-genome sequencing</h1>

<p><info>Protocol: <a href="https://doi.org/10.1101/2025.06.20.660799">Gourl&eacute; et al.</a>, using
the Atrandi Single-Microbe DNA Barcoding Kit with PTA amplification. This declaration omits debranching on its represented PTA path, following the branch-specific Methods description; that omission is an interpretation, not an explicit statement that the experiment did not include it.
The endpoint shown uses the V3 vendor example adapter and six-base i7 primer; it is not an assertion of the exact custom index or run mask used for every preprint experiment.</info></p>

<div class="caveat">
<b>Inferred structure.</b> The six-base primer, two phosphorothioate linkages and alpha-thio-ddN below illustrate research-grade PTA; their identity in the commercial ResolveDNA kit is unverified here.
The complete barcode-cassette strand geometry, the assignment of linker bases to the kit
and part of the Read&nbsp;2 arm are not established in this declaration. V3 Figure&nbsp;6
contains a base-resolved example, but its readable barcode examples disagree with the
listed V3 barcode sets (see the source notice below). The recovered manuals also print
barcode identities, modified ligation adapters and index primers; the remaining source review is open. Dotted regions and steps labelled <b>INFERRED</b> show the minimal model used here.
</div>
"""


def oligos() -> str:
    rows = [
        oligo("Exo-resistant random primer (PTA)",
              [seg("", "NpNpNpNpsNpsN", "tso", placeholder=True, inferred=True)],
              mods=""),
        oligo("Terminator (PTA)", [seg("", "alpha-thio-ddNTP", "w1", placeholder=True, inferred=True)], five="", three=""),
        oligo("Ligation Adapter, top strand (CRP-LGA1)", LIG_TOP, mods="/5Phos/"),
        oligo("Ligation Adapter, bottom strand", LIG_BOT, mods="/5AmMC6/"),
        oligo("Barcode cassette, rounds A-D (CRP-PLT1)",
              [seg("", "[8-bp barcode]", "cbc", placeholder=True),
               seg("", "[4-nt linker]", "r2", placeholder=True, inferred=True)],
              five="", three=""),
        oligo("Indexed Library PCR Primer 1 (i7)", I7_PRIMER),
        oligo("Library PCR Primer 2 (P5)", P5_PRIMER),
    ]
    our_rows = [oligo(f"{k} i7 + P7", [seg("", A.P7_SEQ, "p7"), seg("", v),
                                       seg("", A.ATRANDI_I7_ANNEAL, "t7")])
                for k, v in A.OUR_I7_INDEX.items()]
    our_rows.append(oligo("Generic P5", P5_PRIMER))
    return f"""<h2>Adapter and primer sequences</h2>
<seq>
{chr(10).join(rows)}
</seq>
<p>V3 modification transcription: the ligation top strand and both example indexing primers each carry one terminal phosphorothioate linkage. The bottom adapter has a 5′ amino-C6 group; its terminal T is the source-known overhang.</p>

<h3>Indexing primers</h3>
<seq>
{chr(10).join(our_rows)}
</seq>
"""


# ------------------------------------------------------------------------------ steps
def step_pta() -> str:
    # The template is given 5'->3' and drawn 3'->5', so the primer reads 5'->3' left to right
    # and phi29 extends to the right, towards the template's 5' end.
    ph = dict(placeholder=True)
    tmpl = [seg("ahead", "XXXXXXXXXXXXXXXXXXXXXXXX...XXXXXXXX", **ph), seg("site", "XXXXXX", **ph),
            seg("behind", "XXXXXXXX...XXXXXXXX", **ph)]
    prime = Scene()
    prime.strand("template", tmpl, label="genomic DNA", rev=True)
    prime.anneal("primer", [seg("primer", "N" * A.PTA_PRIMER_LEN, "tso", inferred=True, **ph)], to="template",
                 pair=("primer", "site"), label="primer")
    prime.arrow("primer", "phi29 extends, displacing any downstream strand,", length=12)
    prime.note("primer", "...until an alpha-thio-ddN is incorporated")
    amp = Scene()
    amp.strand("amplicon", [seg("primer", "N" * A.PTA_PRIMER_LEN, "tso", inferred=True, **ph),
                            seg("body", "XXXXXXXXXXXX...XXXXXXXXXXXX", **ph),
                            seg("ddN", "N", "w1", inferred=True, **ph)], label="")
    amp.mark("amplicon", "primer", "random primer: 5'-OH, NpNpNpNpsNpsN (two 3' phosphorothioates)")
    amp.mark("amplicon", "ddN", "alpha-thio-ddN: no 3'-OH")
    p1 = panel(prime.rows(), caption="INFERRED -- illustrative research-grade PTA molecular details, not verified commercial-kit identities. Random primers anneal; phi29 "
                                     "extends with strand displacement.")
    p2 = panel(amp.rows(), caption="INFERRED -- illustrative research-grade PTA amplicon (displaced, so single-"
                                   "stranded). Both termini are chemically distinctive and both "
                                   "matter downstream.")
    return f"""<h3>(2) PTA conditions from the preprint; INFERRED molecular illustration (BioSkryb ResolveDNA #100954; 30&nbsp;&deg;C
2.5&nbsp;h &rarr; 65&nbsp;&deg;C 5&nbsp;min)</h3>
{p1}
{p2}
"""


def step_endprep() -> str:
    body = seg("body", "XXXXXXXXXXXX...XXXXXXXXXXXX", placeholder=True)
    prepared = repair_and_dA_tail(Construct([body], name="extendable PTA product"))
    rows = dA_tailed_scene(prepared, label="").rows()
    dead = Scene()
    dead.strand("top", [seg("5' end", "N"), body, seg("ddN", "N", "w1", inferred=True)], label="")
    dead.anneal("bottom", [seg("5' end", "N"), *complement_segments([body]),
                           seg("ddN", "N", "w1", inferred=True)], to="top", pair=("ddN", "5' end"), label="")
    dead.mark("top", "ddN", "alpha-thio-ddN: no 3'-OH, cannot be A-tailed")
    dead.mark("bottom", "ddN", "alpha-thio-ddN")
    dead = dead.rows()
    return f"""<h3>(3) End preparation (20&nbsp;&deg;C 30&nbsp;min &rarr; 65&nbsp;&deg;C
30&nbsp;min): blunting, 5'-phosphorylation and dA-tailing</h3>
{panel(rows, caption="Ends carrying a normal 3'-OH are blunted, kinased and dA-tailed, ready for "
                     "T-overhang ligation.")}
{panel(dead, caption="INFERRED -- research-grade terminator illustration: ends terminating in the alpha-thio-dideoxynucleotide are not: no 3'-OH to "
                     "extend, and the phosphorothioate linkage resists the exonuclease that would "
                     "otherwise trim it back.")}
"""


def _bc(letter):
    return seg(f"BC-{letter}", letter * A.BARCODE_LEN, "cbc", placeholder=True)


def _linker(name="L"):
    return seg(name, "L" * A.LINKER_LEN, "r2", placeholder=True, inferred=True)


INSERT = seg("insert", "XXXXXXXX...XXXXXXXX", placeholder=True)


def step_barcode_a() -> str:
    cas_top = [_linker(), _bc("A"), seg("T", "T")]
    cas = Scene()
    cas.strand("top", cas_top, label="", mod5="p")
    cas.anneal("bottom", complement_segments([_bc("A")]), to="top", pair=("BC-A'", "BC-A"), label="",
               mod5="p")
    cas.mark("top", "L", "4-nt 5' overhang left for round B")
    cas.mark("top", "T", "3'-T overhang, joins the dA-tailed amplicon")
    cassette = cas.rows()
    # after ligation: the cassette's T sits opposite the amplicon's dA
    j_top = [_linker(), _bc("A"), seg("T", "T"), INSERT]
    j_bot = complement_segments([INSERT]) + [seg("dA", "A")] + complement_segments([_bc("A")])
    joined = Scene.duplex(j_top, on="BC-A", bottom=j_bot)
    joined.mark("bottom", "dA", "the amplicon's dA tail")
    joined = joined.rows()
    return f"""<h3>(4) Round A: split into 24 wells and ligate the first barcode</h3>
{panel(cassette, cls="small",
       caption="INFERRED -- exact cassette strand/end geometry remains a model limitation. To join the "
               "dA-tailed amplicon it must present a 3'-T overhang, and to accept round B it must "
               "leave a fresh overhang behind. Barcodes and linkers are placeholders.")}
{panel(joined, cls="small",
       caption="After ligation. The T/A junction base is the '+1' the demultiplexer trims "
               "(8+4+8+4+8+4+8+1 = 45). Lowercase marks the complement of a placeholder.")}
"""


def step_barcode_bcd() -> str:
    # 5'->3' bottom strand: the 5'-p overhang that pairs with the growing molecule's LLLL,
    # then the barcode complement.
    cas = Scene()
    cas.strand("top", [_linker(), _bc("B")], label="", mod5="p")
    cas.anneal("bottom", [*complement_segments([_linker("L join")]), *complement_segments([_bc("B")])], to="top",
               pair=("BC-B'", "BC-B"), label="", mod5="p")
    cas.mark("top", "L", "5' overhang for the next round")
    cas.mark("bottom", "L join'", "5' overhang: anneals to the growing molecule's LLLL")
    cassette = cas.rows()
    blk = A.final_library()
    block = Construct(blk.segments[blk.segments.index(blk.get("BC-D")):
                                   blk.segments.index(blk.get("insert")) + 1])
    done = [strand_row(block, "top"), strand_row(block, "bottom")]
    return f"""<h3>(5) Rounds B, C and D: three more 24-way splits, each adding a barcode</h3>
{panel(cassette, cls="small",
       caption="INFERRED -- rounds B, C and D join through a 4-nt cohesive overhang and leave "
               "another behind. All 24 barcodes within a round share one linker, which is why four "
               "barcodes are separated by exactly three linkers. The two overhangs of one "
               "cassette must differ in sequence (one linker per junction), or cassettes of a "
               "round would concatemerise; the placeholder letters do not show that.")}
{panel(done, cls="small", caption="After all four rounds.")}
<p><info>Ligation order is <b>A &rarr; B &rarr; C &rarr; D</b>, so D ends up outermost and is read
<b>first</b> in Read&nbsp;2.</info></p>
"""


def step_release_frag() -> str:
    near = seg("near", "XXXXXXXX...XXXXXXXX", placeholder=True)
    far = seg("far", "XXXXXX...XXXXXX", placeholder=True)
    top = [_linker(), _bc("A"), seg("T", "T"), near, far]
    bot = complement_segments([near, far]) + [seg("dA", "A")] + complement_segments([_bc("A")])
    sc = Scene.duplex(top, on="BC-A", bottom=bot)
    sc.mark("bottom", "far'", "FS cuts somewhere in here; only the barcode-proximal "
                              "fragment becomes a library molecule")
    frag = sc.rows()
    return f"""<h3>(6) Release from the capsules and 0.8X AMPure XP purification, then (7) enzymatic fragmentation
(NEBNext Ultra II FS, #E7805S; 10&nbsp;min at 37&nbsp;&deg;C, then 30&nbsp;min at 65&nbsp;&deg;C)</h3>
{panel(frag, cls="small",
       caption="The Release reagent opens the capsules and the released DNA is purified with "
               "0.8X AMPure XP; the FS enzyme mix then fragments, end-repairs and dA-tails in one tube.")}
"""


def step_adapter() -> str:
    ad = A.ligation_adapter().rows()
    both = A.adapter_both_ends()
    return f"""<h3>(8) Ligate the Atrandi adapter (NEBNext Ultra II Ligation Master Mix + Enhancer, 20&nbsp;&deg;C, 15&nbsp;min &mdash; no USER step), then 0.8X AMPure XP</h3>
{panel(ad, cls="small",
       caption="The Atrandi ligation adapter. This is NOT a forked/Y adapter: the 13-nt bottom "
               "strand pairs over all 12 of its 5'-proximal bases, leaving one arm, not two.")}
{panel([strand_row(both, "top"), strand_row(both, "bottom")], cls="small",
       caption="A fragment that received the adapter but NO barcode: the same Read-1 / P5 site at "
               "both ends.")}
"""


def pre_pcr_scene() -> Scene:
    """Barcoded, adapter-ligated molecule. The bottom strand ends at the adapter's 13-nt
    amino-blocked oligo, so the 20-nt arm is single-stranded."""
    pp = A.pre_pcr()
    assert pp.segments[-1].name == "TruSeq Read 1"
    top = pp.segments[:-1] + [seg("stem", A.LIGADAPT_STEM, "s5"), seg("arm", A.LIGADAPT_ARM, "s5")]
    return Scene.duplex(top, bottom=complement_segments(top[:-1]), mod5="/5AmMC6/")


def step_pcr() -> str:
    sc = pre_pcr_scene()
    # i7 primer = top-strand sense: it anneals to the BOTTOM strand; P5 primer's 3' end is the
    # revcomp of the arm: it anneals to the TOP strand's single-stranded arm.
    sc.anneal("i7 primer", I7_PRIMER, to="bottom", pair=("i7 anneal", "TruSeq Read 2'"))
    sc.arrow("i7 primer", "")
    sc.anneal("P5 primer", P5_PRIMER_ANNEAL, to="top", pair=("P5 anneal", "arm"), above=True)
    sc.arrow("P5 primer", "")
    sc.strands["top"].label, sc.strands["bottom"].label = "top", "bottom"
    return f"""<h3>(9) Indexing PCR (NEBNext Ultra II Q5 Master Mix; 98&nbsp;&deg;C 20&nbsp;s / 54&nbsp;&deg;C 30&nbsp;s /
72&nbsp;&deg;C 20&nbsp;s, 8&ndash;14 cycles), then double-sided 0.6X/0.8X AMPure XP</h3>
{panel(sc.rows(),
       caption="The P5 primer lands on the top strand's 20-nt single-stranded adapter arm with "
               "zero slack -- its 25-nt P5 tail hangs off the end. The i7 primer lands on the "
               "bottom strand's copy of the Read-2 arm supplied by the round-D cassette, its P7 "
               "and index tail unpaired. Each tail is copied in on the next cycle.")}
"""


def step_final() -> str:
    rows = [strand_row(lib, "top"), strand_row(lib, "bottom")] + annotation_rows(lib, prefix_width=PRE)
    return f"""<h3>(10) Final library structure</h3>
{panel(rows, caption="INFERRED -- complete cassette geometry and part of the Read-2 arm remain unverified in this declaration; dotted "
                     "segments show the modelled portions.")}
<p><info>Total {len(lib) - len(lib.get("insert"))}&nbsp;bp excluding the insert. There is <b>no UMI</b> in this chemistry, and
the i5 position carries no index &mdash; Atrandi's P5 primer is the plain universal primer, so i5 is
optional.</info></p>
"""


def lib_scene() -> Scene:
    sc = Scene.duplex(lib.segments)
    sc.strands["top"].label, sc.strands["bottom"].label = "top", "bottom"
    return sc


_R2_CONTENT = {"BC-D": "Barcode D (ligated last, read first)",
               "BC-A": "Barcode A (ligated first, read last)"}


def barcode_layout_rows() -> str:
    """Barcode-read offsets, computed from A.barcode_read() (the same construct the selftest pins to
    Bascet)."""
    rows, pos = [], 0
    for s in A.barcode_read():
        if s.name == "insert":
            rows.append(f"<tr><td>{pos}&ndash;</td><td>&mdash;</td><td>genomic insert</td></tr>")
            break
        what = (_R2_CONTENT.get(s.name, f"Barcode {s.name[3:]}") if s.name.startswith("BC-")
                else "linker" if s.tag == "r2" else "dA/dT ligation junction")
        if s.inferred:
            what += " <i>(inferred)</i>"
        span = f"{pos}" if len(s) == 1 else f"{pos}&ndash;{pos + len(s) - 1}"
        rows.append(f"<tr><td>{span}</td><td>{len(s)}</td><td>{what}</td></tr>")
        pos += len(s)
    return "\n".join(rows)


def sequencing() -> str:
    # These panels use the same shared standard-primer definitions that are matched to the
    # final construct for the generated table below.
    r1 = lib_scene()
    r1.anneal("Read 1 primer", [seg("R1", A.TRUSEQ_R1, "s5")], to="top",
              pair=("R1", "dA"), above=True)
    r1.arrow("Read 1 primer", "Read 1: genomic insert")
    r2 = lib_scene()
    r2.anneal("Read 2 primer", [seg("R2", A.TRUSEQ_R2, "t7")], to="bottom",
              pair=("R2", "TruSeq Read 2'"))
    r2.arrow("Read 2 primer", "Read 2: D, C, B, A, genomic DNA")
    i1 = lib_scene()
    i1.anneal("Index 1 primer", INDEX1_PRIMER, to="top", pair=("I1 anneal", "TruSeq Read 2"),
              above=True)
    i1.arrow("Index 1 primer", "Index 1: i7", length=4)
    readout = sp.read_spec_table((
        sp.read_spec("Read 1", 128, "Genomic DNA from the non-barcode end", "include"),
        sp.read_spec("Index 1 (i7)", 6, "Sample index in the vendor primer example", "demultiplex"),
        sp.read_spec("Read 2", 172, "Four cell barcodes in D, C, B, A order, then genomic DNA",
                     "extract_then_include"),
    ), "Atrandi library-prep guide V3 example. Index use and length depend on primer selection. "
       "The study reports NovaSeq X with custom indexing. Its exact acquisition mask remains open.")
    return f"""<h2>Sequencing readout</h2>
{readout}
{panel(lib_scene().rows(), caption="INFERRED — library with the V3 example adapter and i7 primer")}

<details><summary>Reference sequencing-primer footprints</summary>
<h3>Read 1 &mdash; genomic DNA from the non-barcode adapter</h3>
{panel(r1.rows())}

<h3>Index 1 read &mdash; the 6-bp i7 sample index (top strand as template)</h3>
{panel(i1.rows())}

<h3>Read 2 &mdash; cell barcode then genomic DNA</h3>
{panel(r2.rows())}

<div id="seqprimers"></div>
{sp.section(lib, A.SEQ_PRIMERS,
            required_roles=A.ACQUIRED_ROLES,
            read_lengths={"Index 1 (i7)": 6}, show_read_content=False)}
</details>

<h2>Read 2 barcode layout</h2>
<div class="tw">
<table>
<tr><th>Offset (0-based)</th><th>Length</th><th>Content</th></tr>
{barcode_layout_rows()}
</table>
</div>
"""


def main() -> None:
    graph = A.protocol_graph()
    parts = [head("Atrandi PTA Library Chemistry"), preamble(), sequencing(), AnnotationSlot.INTRO,
             "<h2>Finish the sequencing library</h2>",
             protocol_graph_panels(graph, first_view=(("library", "pre_pcr"),)),
             "<details><summary>Source oligos and supporting molecular views</summary>",
             oligos(), step_pta(), step_endprep(), step_barcode_a(), step_barcode_bcd(),
             step_release_frag(), step_adapter(), step_pcr(), step_final(), "</details>", "</div>"]
    OUT.write_text(assemble_page(graph, parts), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
