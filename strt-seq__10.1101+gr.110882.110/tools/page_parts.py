#!/usr/bin/env python3
"""Shared drawing implementation for the three individual STRT pages."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import strt as S
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, Scene, Segment, complement_segments, oligo, panel,
                      protocol_graph_panels, revcomp)
from endprep import dA_tail_only, dA_tailed_scene
import illumina as il
import nextera as nx
from page import head, info, table
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, AnnotationSlot, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)
from protocol_views import assemble_page
import seqprimers as sp


PAPERS = {
    S.STRT: ("10.1101/gr.110882.110", "STRT-seq"),
    S.C1: ("10.1038/nmeth.2772", "STRT-C1"),
    S.TWO_I: ("10.1038/s41598-017-16546-4", "STRT-seq-2i"),
}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def preamble(protocol: str, *, complete: bool = False) -> str:
    doi, title = PAPERS[protocol]
    notes = {
        S.STRT: "01_strt-seq.html",
        S.C1: "../strt-seq__10.1101+gr.110882.110/01_strt-seq.html",
        S.TWO_I: "../strt-seq__10.1101+gr.110882.110/01_strt-seq.html",
    }[protocol]
    caveat = ""
    if protocol == S.STRT:
        caveat = '<div class="caveat"><b>Inferred primer site.</b> The custom Read 1 primer assignment remains unverified in this capped pass. Its landing site is reconstructed from the published construct; the original supplement is deferred.</div>'
    elif protocol == S.C1:
        caveat = '<div class="caveat"><b>Partial methods.</b> The accessible Supplementary Note defines the molecule and says it is sequenced without library PCR; the paywalled Online Methods contain the unavailable selection details.</div>'
    elif protocol == S.TWO_I:
        caveat = '<div class="caveat"><b>Inferred junction.</b> The published P2 PCR primer overlaps the first three bases of the subarray barcode. The dotted barcode/P7 end shows the full-barcode outcome; the paper does not state whether proofreading instead trims the primer or overwrites those bases.</div>'
    complete_attr = ' data-protocol-complete="true"' if complete else ""
    return f'''<div class="wrap"{complete_attr}>
<h1>{title} &mdash; 5'-end single-cell RNA sequencing</h1>
<p class="research-notes"><a href="{notes}">Research notes</a></p>
{info(f'Defining source: <a href="https://doi.org/{doi}">doi:{doi}</a>.')}
{caveat}
'''


def oligos(protocol: str) -> str:
    if protocol == S.STRT:
        rows = [
            oligo("STRT-V3-T30", [seg("SMART handle", S.H, "tso"), seg("SalI junction", S.STRT_DT_LINK), seg("T30", "T" * S.STRT_DT_LEN), seg("VN", "VN", placeholder=True)], mods="biotin"),
            oligo("STRT-V2-n TSO", [seg("SMART handle", S.H, "tso"), seg("spacer", S.STRT_TSO_LINK, "r1"), seg("cell barcode", "B" * 6, "cbc", placeholder=True), seg("rGrGrG", "rGrGrG", placeholder=True)]),
            oligo("STRT-PCR", [seg("SMART handle", S.H, "tso")], mods="biotin"),
            oligo("P2 adapter, top", [seg("P7 fragment", il.P7[:22], "p7"), seg("stem + T", il.TRUSEQ_READ2[-12:], "r2")]),
            oligo("Library PCR 1", [seg("P5 fragment", il.P5[:25], "p5"), seg("SMART handle", S.H, "tso")]),
            oligo("Library PCR 2", [seg("P7 fragment", il.P7[:22], "p7")]),
        ]
    elif protocol == S.C1:
        rows = [
            oligo("C1-P1-T31", [seg("C1 handle", S.C1_HANDLE, "p5"), seg("PvuI junction", S.C1_DT_LINK), seg("T31", "T" * S.C1_DT_LEN)], mods="Bio"),
            oligo("C1-P1-RNA-TSO", [seg("C1 handle", S.C1_HANDLE, "p5"), seg("UMI", "N" * 5, "umi", placeholder=True), seg("rGrGrG", "rGrGrG", placeholder=True)], mods="Bio; all-ribo"),
            oligo("C1-P1-PCR-2", [seg("extra G", "G"), seg("C1 handle", S.C1_HANDLE, "p5")], mods="Bio"),
            oligo("C1-TN5-x", S.tn5_indexed_top()),
            oligo("C1-TN5-U", [seg("paired tail'", S.TN5_U, "me")], mods="5Phos"),
        ]
    else:
        read1 = [seg("P5 minus first base", il.P5[1:], "p5"),
                 seg("degenerate", "N" * 6, placeholder=True), seg("P1B", S.P1B, "r1")]
        if "".join(s.top for s in read1) != S.TWO_I_READ1:
            raise ValueError("displayed DI-Read1-Seq differs from the declared Read 1 primer")
        rows = [
            oligo("STRT-P1-T31", [seg("C1 handle", S.C1_HANDLE, "p5"), seg("CG", S.C1_DT_LINK), seg("T31", "T" * S.C1_DT_LEN)], mods="Bio"),
            oligo("P1B-UMI-RNA-TSO", [seg("P1B", S.P1B, "r1"), seg("UMI", "N" * 6, "umi", placeholder=True), seg("rGrGrG", "rGrGrG", placeholder=True)], mods="Bio; all-ribo"),
            oligo("DI-PCR-P1A", [seg("P5 fragment", il.P5[:20], "p5")], mods="Bio"),
            oligo("DI-P1A-idx-P1B", [seg("P5", il.P5, "p5"), seg("well index", "W" * 5, "cbc", placeholder=True), seg("P1B minus terminal T", S.P1B[:-1], "r1")], mods="Bio"),
            oligo("STRT-Tn5-Idx", S.tn5_indexed_top()),
            oligo("STRT-TN5-U", [seg("paired tail'", S.TN5_U, "me")], mods="5Phos"),
            oligo("P1/P2 second-PCR primers", [seg("P5 fragment", il.P5[:24], "p5"), seg(" / ", "", placeholder=True), seg("P7", il.P7, "p7")]),
            oligo("DI-Read1-Seq", read1),
        ]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"


def rt_scenes(protocol: str) -> tuple[Scene, Scene, Scene]:
    body = seg("body", "XXXXXXXX...XXXXXXXX", placeholder=True)
    if protocol == S.STRT:
        poly = "A" * S.STRT_DT_LEN
        primer = [seg("handle", S.H, "tso"), seg("CGAC", S.STRT_DT_LINK),
                  seg("dT", "T" * S.STRT_DT_LEN)]
        tso = [seg("TSO handle", S.H, "tso"), seg("spacer", S.STRT_TSO_LINK, "r1"), S.variable("cell barcode", S.STRT_BC_LEN, "B", "cbc"), seg("GGG", "GGG", "tso")]
    elif protocol == S.C1:
        poly = "A" * S.C1_DT_LEN
        primer = [seg("handle", S.C1_HANDLE, "p5"), seg("CG", S.C1_DT_LINK), seg("dT", "T" * S.C1_DT_LEN)]
        tso = [seg("TSO handle", S.C1_HANDLE, "p5"), seg("UMI", "N" * 5, "umi", placeholder=True), seg("GGG", "GGG", "tso")]
    else:
        poly = "A" * S.C1_DT_LEN
        primer = [seg("handle", S.C1_HANDLE, "p5"), seg("CG", S.C1_DT_LINK), seg("dT", "T" * S.C1_DT_LEN)]
        tso = [seg("P1B", S.P1B, "r1"), seg("UMI", "N" * 6, "umi", placeholder=True), seg("GGG", "GGG", "tso")]
    mrna = [body, seg("poly(A)", poly)]
    first = [*primer, *complement_segments([body]), seg("CCC", "CCC", "tso")]
    p = Scene(); p.strand("mRNA", mrna); p.anneal("oligo-dT", primer, to="mRNA", pair=("dT", "poly(A)"), mod5="biotin"); p.arrow("oligo-dT", "reverse transcriptase")
    first_copy = Scene()
    first_copy.strand("mRNA", mrna)
    first_copy.anneal("first cDNA", first, to="mRNA", pair=("dT", "poly(A)"), mod5="biotin")
    switched = Scene()
    switched.strand("switched cDNA", [*first, *complement_segments(tso[:-1])],
                    mod5="biotin", label="Representative template-switched first strand")
    return p, first_copy, switched


def indexed_tn5_scene() -> Scene:
    top = S.tn5_indexed_top()
    sc = Scene(); sc.strand("indexed top", top, label="indexed strand"); sc.anneal("TN5-U", [seg("paired tail'", S.TN5_U, "me")], to="indexed top", pair=("paired tail'", "GCGTC"), label="TN5-U", mod5="p")
    sc.mark("indexed top", "subarray barcode", "8-nt Tn5 barcode")
    return sc


def strt_tso_fragment() -> Construct:
    return Construct([
        seg("TSO end", S.H, "tso"),
        seg("TSO spacer", S.STRT_TSO_LINK, "r1"),
        S.variable("cell barcode", S.STRT_BC_LEN, "B", "cbc"),
        seg("GGG", "GGG", "tso"),
        seg("5′ cDNA fragment", "XXXXXXXX...XXXXXXXX", placeholder=True),
    ], name="Representative STRT TSO-end fragment")


def strt_p2_scene(recipient: Scene) -> Scene:
    """The original STRT TSO-end fragment after P2-adapter ligation."""
    native_parts = recipient.strands["top"].segs
    dA = native_parts[-1]
    adapter_complement = revcomp(S.P2_TOP)
    if dA.top != adapter_complement[0]:
        raise ValueError("The retained cDNA dA must pair with the printed P2 dT tip")
    continuation = seg("P2 adapter beyond the paired dA", adapter_complement[1:], "p7")
    sc = Scene.duplex([*native_parts, continuation])
    sc.junction("top", dA.name, continuation.name, "P2 ligation after the retained cDNA dA")
    return sc


def strt_p2_adapter_scene() -> Scene:
    """Source-exact P2 fork before ligation to the dA-tailed cDNA fragment."""
    top = [seg("paired stem", S.P2_TOP[:-1], "r2"),
           seg("3′ T", S.P2_TOP[-1], "r2")]
    bottom = [seg("paired stem reverse complement", revcomp(S.P2_TOP[:-1]), "r2")]
    sc = Scene(); sc.strand("top", top, label="P2 adapter top")
    sc.anneal("bottom", bottom, to="top",
              pair=("paired stem reverse complement", "paired stem"),
              label="P2 adapter bottom", mod5="p")
    sc.overhang("top", "3′ T", polarity="3-prime", owner="adapter",
                text="adapter 3′-T overhang")
    return sc


def _front(graph: ProtocolGraph, protocol: str):
    prime, first_state, switched_state = rt_scenes(protocol)
    mrna = graph.input("mrna", "polyadenylated RNA from one cell",
                       MaterialKind.BIOLOGICAL, state=prime, primary=True)
    if protocol == S.STRT:
        dt_state = Construct([seg("SMART handle", S.H), seg("SalI junction", S.STRT_DT_LINK),
                              seg("T30", "T" * S.STRT_DT_LEN),
                              seg("VN", "VN", placeholder=True)])
        tso_state = Construct([seg("SMART handle", S.H),
                               seg("spacer", S.STRT_TSO_LINK),
                               S.variable("cell barcode", S.STRT_BC_LEN, "B", "cbc"),
                               seg("GGG", "GGG")])
    elif protocol == S.C1:
        dt_state = Construct([seg("C1 handle", S.C1_HANDLE),
                              seg("PvuI junction", S.C1_DT_LINK),
                              seg("T31", "T" * S.C1_DT_LEN)])
        tso_state = Construct([seg("C1 handle", S.C1_HANDLE),
                               seg("UMI", "N" * S.C1_UMI_LEN, placeholder=True),
                               seg("GGG", "GGG")])
    else:
        dt_state = Construct([seg("C1 handle", S.C1_HANDLE),
                              seg("CG", S.C1_DT_LINK),
                              seg("T31", "T" * S.C1_DT_LEN)])
        tso_state = Construct([seg("P1B", S.P1B),
                               seg("UMI", "N" * S.TWO_I_UMI_LEN, placeholder=True),
                               seg("GGG", "GGG")])
    dt = graph.input("oligo_dt", "biotinylated oligo-dT primer",
                     MaterialKind.OLIGO, state=dt_state)
    rt = graph.input("reverse_transcriptase", "template-switching reverse transcriptase",
                     MaterialKind.CATALYST)
    first = graph.product("first_strand", "first-strand cDNA",
                          MaterialKind.MOLECULAR, state=first_state)
    graph.react("reverse_transcription", "Reverse-transcribe polyadenylated RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((mrna, InputRole.TEMPLATE), (dt, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "template-switching oligo", MaterialKind.OLIGO,
                      state=tso_state)
    switched = graph.product("template_switched_cdna", "template-switched cDNA",
                             MaterialKind.MOLECULAR, state=switched_state,
                             chemical_state=Construct(switched_state.strands["switched cDNA"].segs))
    graph.react("template_switch", "Copy the TSO at the transcript 5′ end",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (switched,))
    return switched, ["mrna", "oligo_dt", "reverse_transcriptase",
                      "reverse_transcription", "tso", "template_switch"]


def _pool(graph: ProtocolGraph, material, state, *, identifier: str, label: str):
    peers = graph.input(identifier + "_peers", label, MaterialKind.MOLECULAR, state=state)
    pooled = graph.product(identifier, label.replace("other ", "pooled "),
                           MaterialKind.MOLECULAR, state=state)
    graph.react(identifier + "_step", "Pool after molecular indexing", StepKind.POOL,
                ((material, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    return pooled, [identifier + "_peers", identifier + "_step"]


def _tagment(graph: ProtocolGraph, template, state, reviewed, *, inferred=False,
             source=""):
    transposome = graph.input(
        "indexed_transposome", "indexed STRT Tn5 transposome", MaterialKind.ADAPTER,
        state=indexed_tn5_scene(), inferred=inferred,
        source=(source + " (transposase source/selection details unavailable)"
                if inferred else None))
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST,
                      inferred=inferred,
                      source=(source + " (transposase source unavailable)"
                              if inferred else None))
    # Every tagmentation product stays in the tube; the caller's later selection
    # step (if its source describes one) owns the physical removal of the others.
    tagged = graph.product("tagmented_cdna",
                           "indexed tagmented cDNA (transcript-5′ product drawn)",
                           MaterialKind.MOLECULAR, state=state, inferred=inferred,
                           source=(source + " (selected tagmentation product reconstructed)"
                                   if inferred else None))
    graph.react("tagment", "Tagment amplified cDNA with the indexed adapter",
                StepKind.TAGMENTATION,
                ((template, InputRole.TEMPLATE),
                 (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,))
    reviewed.extend(("indexed_transposome", "tn5", "tagment"))
    return tagged


def graph_for(protocol: str) -> ProtocolGraph:
    if protocol != S.STRT:
        raise ValueError(f"unknown STRT protocol: {protocol!r}")
    source = "https://doi.org/" + PAPERS[protocol][0]
    graph = ProtocolGraph(protocol, authority=source)
    switched, reviewed = _front(graph, protocol)

    beads = graph.input("cleanup_beads", "MyOne carboxylate beads in PEG/NaCl, added separately per well",
                        MaterialKind.SELECTION)
    well_beads = graph.product("well_cdna_beads", "Barcoded cDNA retained on beads from one well",
                               MaterialKind.MOLECULAR, state=switched.state)
    well_liquid = graph.product("well_liquid", "Per-well liquid left outside the bead pool",
                                MaterialKind.WASTE)
    graph.react("bind_well_cdna", "Capture cDNA on carboxylate beads in each well",
                StepKind.CLEANUP,
                ((switched, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (well_beads, well_liquid))
    graph.discard(well_liquid, "Outside the pooled bead fraction; exact primer and cDNA carryover open.")
    pooled, pool_reviewed = _pool(
        graph, well_beads, well_beads.state, identifier="pooled_cdna",
        label="other well-barcoded cDNA on separately prepared beads")
    reviewed.extend(pool_reviewed)
    wash_elute = graph.input("pooled_bead_workup", "Two 70% ethanol washes and 37 µL EBT elution",
                             MaterialKind.CONDITION)
    clean = graph.product("clean_cdna", "Pooled cDNA recovered in EBT",
                          MaterialKind.MOLECULAR, state=pooled.state,
                          chemical_state=Construct(pooled.state.strands["switched cDNA"].segs))
    clean_waste = graph.product("cleanup_waste", "Excluded ethanol washes and residual beads",
                                MaterialKind.WASTE)
    graph.react("pool_cleanup", "Wash and dry the pooled beads before eluting cDNA",
                StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (wash_elute, InputRole.CONDITION)),
                (clean, clean_waste))
    graph.discard(clean_waste, "Physical wash and bead fractions; exact cDNA recovery open.")
    primer = PCRPrimer("STRT-PCR", S.H)
    preamp_primer = graph.input("preamp_primer", "biotinylated STRT-PCR primer",
                                MaterialKind.OLIGO,
                                state=Construct([seg("STRT-PCR", S.H)]))
    polymerase = graph.input("preamp_polymerase", "Advantage2 polymerase",
                             MaterialKind.CATALYST)
    template = Construct(clean.state.strands["switched cDNA"].segs,
                         name="Recovered switched cDNA")
    founding = PrimerExtension(template, preamp_primer.state, len(S.H),
                               "The single STRT-PCR primer first copies the switched cDNA.")
    preamp_state = founding.product("Representative STRT-PCR founding strand")
    paired_view = Scene()
    paired_view.strand("first PCR copy", list(preamp_state), mod5="biotin")
    paired_view.anneal("original cDNA", list(template), to="first PCR copy",
                       pair=(template.segments[-1].name, preamp_state.segments[0].name),
                       mod5="biotin")
    founder = graph.product("founding_cdna", "First STRT-PCR copy with its template",
                            MaterialKind.MOLECULAR, state=paired_view, chemical_state=preamp_state)
    pcr_source = "Islam et al. 2011 published Methods, sample preparation, PMC3129258 line 1283"
    carried_primer = graph.product("preamp_primer_carried","STRT-PCR primer carried within the same tube",
                                   MaterialKind.OLIGO,state=preamp_primer.state)
    carried_polymerase = graph.product("preamp_polymerase_carried","Advantage2 mix in the same tube",
                                       MaterialKind.CATALYST)
    graph.react("copy_strt_primer", "Extend STRT-PCR on the switched template within preamplification",
                StepKind.EXTENSION, ((clean, InputRole.TEMPLATE),
                                     (preamp_primer, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (founder,carried_primer,carried_polymerase),
                geometry=founding,source=pcr_source)
    graph.declare_reviewed_scope(("copy_strt_primer",), source + "; first-strand synthesis and PCR")
    amplified = graph.product("amplified_cdna", "biotinylated amplified cDNA",
                              MaterialKind.MOLECULAR, state=preamp_state)
    graph.react("preamp", "Amplify pooled cDNA: 20 cycles with the single STRT-PCR primer",
                StepKind.PCR,
                ((founder, InputRole.TEMPLATE),
                 (carried_primer, InputRole.STRUCTURAL),
                 (carried_polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.symmetric(
                    preamp_state, primer, statement="The first copy makes the opposite SMART contact."))
    qc_template = graph.product("preamp_qc_aliquot", "5 µL cDNA aliquot for the sizing check",
                                MaterialKind.MOLECULAR,state=preamp_state)
    retained_preamp = graph.product("preamp_production_stock", "Remaining 45 µL of amplified cDNA",
                                    MaterialKind.MOLECULAR,state=preamp_state)
    graph.react("allocate_preamp_qc", "Withdraw a preamplification sizing aliquot",
                StepKind.SPLIT,((amplified,InputRole.TEMPLATE),),(qc_template,retained_preamp),
                changes_molecule=False)
    gel_sample = graph.product("preamp_gel_sample", "Analytical cDNA for the agarose sizing gel",
                               MaterialKind.QC,state=preamp_state)
    graph.react("amplify_preamp_qc", "Amplify the analytical aliquot for five additional cycles",
                StepKind.PCR,((qc_template,InputRole.TEMPLATE),(preamp_primer,InputRole.STRUCTURAL),
                              (polymerase,InputRole.CATALYST)),(gel_sample,),
                geometry=PCRGeometry.symmetric(preamp_state,primer,
                    statement="The QC reaction continues the same single-primer amplification."))
    gel = graph.input("preamp_e_gel", "1.2% agarose E-gel", MaterialKind.CONDITION)
    sizing = graph.product("preamp_sizing_result", "E-gel cDNA size-range observation", MaterialKind.QC)
    graph.react("assess_preamp_size", "Visualize the amplified analytical aliquot",
                StepKind.GENERIC, ((gel_sample, InputRole.TEMPLATE), (gel, InputRole.CONDITION)),
                (sizing,), changes_molecule=False)
    graph.mark_terminal(Terminal(sizing.id, Disposition.QC, "Confirms the cDNA size range."))
    capture = graph.input("streptavidin_beads", "streptavidin beads",
                          MaterialKind.SELECTION)
    bound = graph.product("bead_bound_cdna", "streptavidin-bound amplified cDNA",
                          MaterialKind.MOLECULAR, state=preamp_state)
    unbound = graph.product("capture_waste", "unbound amplification material",
                            MaterialKind.WASTE)
    graph.react("immobilize", "Immobilize biotinylated cDNA", StepKind.AFFINITY_CAPTURE,
                ((retained_preamp, InputRole.TEMPLATE),
                 (capture, InputRole.SELECTION)), (bound, unbound),
                changes_molecule=False)
    graph.discard(unbound, "not retained by streptavidin capture")
    bead_workup_scope = source + "; Methods, Sample preparation for high-throughput sequencing"

    def wash_bead_bound_cdna(key, template, label):
        buffer = graph.input(key + "_buffer", "Source fresh EBT wash buffer",
                             MaterialKind.CONDITION, source=bead_workup_scope)
        kept = graph.product(key + "_kept", "cDNA retained on the washed streptavidin beads",
                             MaterialKind.MOLECULAR, state=template.state)
        removed = graph.product(key + "_removed", "Separated enzyme, buffer and released material",
                                MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
                    (kept, removed), changes_molecule=False, source=bead_workup_scope)
        graph.discard(removed, "Excluded with the source washes.")
        graph.declare_reviewed_scope((key, buffer.id), bead_workup_scope)
        return kept

    dnase = graph.input("dnase_i", "DNase I", MaterialKind.CATALYST)
    manganese = graph.input("dnase_manganese", "Source MnCl₂-supplemented DNase I buffer",
                            MaterialKind.CONDITION, source=bead_workup_scope)
    fragments = graph.product("fragments", "Bead-bound cDNA fragments and co-present digestion material",
                              MaterialKind.MOLECULAR, state=strt_tso_fragment())
    graph.react("fragment", "Fragment bead-bound cDNA", StepKind.FRAGMENTATION,
                ((bound, InputRole.TEMPLATE), (dnase, InputRole.CATALYST),
                 (manganese, InputRole.CONDITION)),
                (fragments,), source=bead_workup_scope)
    graph.declare_reviewed_scope(("dnase_manganese",), bead_workup_scope)
    washed_fragments = wash_bead_bound_cdna(
        "wash_dnase", fragments, "Stop fragmentation with five EBT washes")
    repair = graph.input("end_repair_enzymes", "end-repair enzyme mix",
                         MaterialKind.CATALYST)
    repair_reference = "Islam et al. 2011 Methods; NEBNext End Repair Module E6050, product description."
    repaired_state = Scene.duplex(
        list(washed_fragments.state), mod5="p", mod3="OH",
        label="Representative blunt TSO-end cDNA; internal sequence and length unresolved")
    repaired_state.strands["top"].mod5 = "p"
    repaired_state.strands["top"].mod3 = "OH"
    repaired = graph.product("repaired_fragments", "end-repaired cDNA fragments",
                             MaterialKind.MOLECULAR, state=repaired_state)
    graph.react("end_repair", "End-repair cDNA fragments", StepKind.END_REPAIR,
                ((washed_fragments, InputRole.TEMPLATE),
                 (repair, InputRole.CATALYST)), (repaired,), source=repair_reference)
    washed_repair = wash_bead_bound_cdna(
        "wash_end_repair", repaired, "Wash end-repaired DNA on the beads twice with EBT")
    da_enzyme = graph.input("da_tailing_enzyme", "dA-tailing polymerase",
                            MaterialKind.CATALYST)
    top, bottom = (washed_repair.state.strands[name] for name in ("top", "bottom"))
    da_product = dA_tail_only(
        Construct(top.segs, name="Blunt TSO-end cDNA entering tailing"),
        top_five_prime_phosphate=top.mod5 == "p",
        bottom_five_prime_phosphate=bottom.mod5 == "p",
    )
    tailed = graph.product("da_tailed_fragments", "3′-dA-tailed fragments",
                           MaterialKind.MOLECULAR,
                           state=dA_tailed_scene(da_product))
    graph.react("da_tail", "Add 3′ dA overhangs", StepKind.TAILING,
                ((washed_repair, InputRole.TEMPLATE),
                 (da_enzyme, InputRole.CATALYST)), (tailed,))
    washed_tail = wash_bead_bound_cdna(
        "wash_da_tail", tailed, "Wash dA-tailed DNA on the beads twice with EBT")
    adapter = graph.input("p2_adapter", "P2 forked adapter", MaterialKind.ADAPTER,
                          state=strt_p2_adapter_scene())
    ligase = graph.input("dna_ligase", "T4 DNA ligase", MaterialKind.CATALYST)
    ligated = graph.product("p2_ligated_fragments", "P2-ligated cDNA fragments",
                            MaterialKind.MOLECULAR, state=strt_p2_scene(washed_tail.state))
    geometry = AdapterLigationGeometry.known(
        "cohesive", washed_tail.state, adapter.state,
        statement="The printed P2 adapter exposes a 3′-T for the cDNA 3′-dA.")
    sali = graph.input("sali", "SalI-HF in the same ligation mix", MaterialKind.CATALYST)
    carried_sali = graph.product("sali_in_ligation_mix", "SalI-HF already present in the P2 ligation mixture",
                                 MaterialKind.CATALYST)
    graph.react("ligate_p2", "Ligate the P2 adapter in the combined ligase/SalI mix", StepKind.LIGATION,
                ((washed_tail, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (sali, InputRole.CATALYST)),
                (ligated, carried_sali), geometry=geometry)
    selected = graph.product("tso_end_fragments", "bead-bound TSO-end fragments",
                             MaterialKind.MOLECULAR, state=ligated.state)
    released = graph.product("released_three_prime_fragments",
                             "released oligo-dT-end fragments", MaterialKind.MOLECULAR)
    graph.react("sali_select", "Release oligo-dT-end fragments with SalI-HF",
                StepKind.DIGESTION,
                ((ligated, InputRole.TEMPLATE),
                 (carried_sali, InputRole.CATALYST)), (selected, released))
    ebt = graph.input("ebt_wash", "EBT wash", MaterialKind.SELECTION)
    washed = graph.product("washed_fragments", "Washed PCR-ready bead-bound TSO ends",
                           MaterialKind.MOLECULAR, state=selected.state,
                           chemical_state=Construct(selected.state.strands["top"].segs,
                                                    name="Washed TSO-end cDNA with ligated P2"))
    wash_waste = graph.product("wash_waste", "Released fragments and ligation wash fractions",
                               MaterialKind.WASTE)
    graph.react("wash_ligated", "Wash away the released 3′ fragments before PCR",
                StepKind.CLEANUP,
                ((selected, InputRole.TEMPLATE), (released, InputRole.TEMPLATE),
                 (ebt, InputRole.SELECTION)), (washed, wash_waste))
    graph.discard(wash_waste, "The released material leaves with the source washes.")
    final = S.strt_library()
    f_primer = PCRPrimer("library PCR 1", S.STRT_LIB_PCR1)
    r_primer = PCRPrimer("library PCR 2", S.STRT_LIB_PCR2)
    forward = graph.input("library_pcr1", f_primer.name, MaterialKind.OLIGO,
                          state=Construct([seg(f_primer.name, f_primer.sequence)]))
    reverse = graph.input("library_pcr2", r_primer.name, MaterialKind.OLIGO,
                          state=Construct([seg(r_primer.name, r_primer.sequence)]))
    lib_polymerase = graph.input("library_polymerase", "Phusion polymerase",
                                 MaterialKind.CATALYST)
    unselected_library = graph.product("unselected_library", "amplified STRT library",
                                       MaterialKind.MOLECULAR, state=final)
    graph.react("library_pcr", "Amplify selected TSO-end fragments: 12 cycles",
                StepKind.PCR,
                ((washed, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL),
                 (lib_polymerase, InputRole.CATALYST)), (unselected_library,),
                geometry=PCRGeometry.exact(
                    washed.chemical_state,
                    f_primer, r_primer,
                    statement="The printed primers bind the retained SMART and ligated P2 ends. "
                              "The P5 fragment is a primer tail on this template."))
    ampure = graph.input("ampure", "AMPure XP", MaterialKind.SELECTION)
    purified = graph.product("purified_library", "AMPure-purified PCR library",
                             MaterialKind.MOLECULAR, state=unselected_library.state)
    bead_waste = graph.product("bead_waste", "Excluded bead cleanup fractions", MaterialKind.WASTE)
    graph.react("clean_pcr", "Purify PCR product with AMPure XP before gel selection",
                StepKind.CLEANUP, ((unselected_library, InputRole.TEMPLATE),
                                   (ampure, InputRole.SELECTION)), (purified, bead_waste))
    graph.discard(bead_waste, "Separated during post-PCR cleanup.")
    size_reagent = graph.input("size_selection", "200–400 bp size-selection matrix",
                               MaterialKind.SELECTION)
    excised = graph.product("excised_library", "200–400 bp STRT-seq library in the excised gel",
                             MaterialKind.MOLECULAR, state=final)
    size_waste = graph.product("size_waste", "out-of-range library molecules",
                               MaterialKind.WASTE)
    graph.react("size_select", "Select 200–400 bp library molecules",
                StepKind.SELECTION,
                ((purified, InputRole.TEMPLATE),
                 (size_reagent, InputRole.SELECTION)), (excised, size_waste))
    graph.discard(size_waste, "outside the reported 200–400 bp library interval")
    extraction = graph.input("gel_extraction", "QIAquick Gel Extraction with vigorous agitation",
                             MaterialKind.CONDITION)
    library = graph.product("library", "Recovered STRT-seq sequencing library",
                            MaterialKind.LIBRARY, state=final)
    residue = graph.product("gel_extraction_waste", "Nonretained gel and extraction material",
                            MaterialKind.WASTE)
    graph.react("recover_selected_library", "Recover the selected DNA from the gel",
                StepKind.EXTRACTION,
                ((excised, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (library, residue))
    graph.discard(residue, "Material outside the recovered library eluate.")
    acquisition_source = "Islam et al. 2011, Sample preparation for high-throughput sequencing."
    instrument = graph.input("genome_analyzer_iix", "Illumina Genome Analyzer IIx cluster generation and SBS",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_strt_library", "Gel-recovered STRT library presented on the GAIIx",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("present_ga2x_library", "Present the selected strand library for GAIIx acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("genome_analyzer_iix", "present_ga2x_library", "loaded_strt_library"),
                                  acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=final, primers=(S.STRT_READ1,), acquired_roles=("Read 1",),
        read_lengths={"Read 1": 55}, limitation="The GAIIx run is source-described. The custom primer site remains a derived reference; "
                                   "the reviewed oligo supplement does not identify a full tested binding site."))
    reviewed.extend([
        "cleanup_beads", "bind_well_cdna", "pooled_bead_workup", "pool_cleanup", "preamp_primer", "preamp_polymerase",
        "preamp", "allocate_preamp_qc", "amplify_preamp_qc", "preamp_e_gel", "assess_preamp_size", "streptavidin_beads", "immobilize", "dnase_i", "fragment",
        "end_repair_enzymes", "end_repair", "da_tailing_enzyme", "da_tail",
        "p2_adapter", "dna_ligase", "ligate_p2", "sali", "sali_select", "ebt_wash", "wash_ligated",
        "library_pcr1", "library_pcr2", "library_polymerase", "library_pcr",
        "ampure", "clean_pcr", "size_selection", "size_select", "gel_extraction", "recover_selected_library", "library",
    ])
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph() -> ProtocolGraph:
    """The defining STRT-seq chemistry for source and molecular audits."""
    return graph_for(S.STRT)


def sequencing(protocol: str) -> str:
    lib = S.library(protocol)
    if protocol == S.STRT:
        primers = (S.STRT_READ1,)
        hit = sp.locate(lib, S.STRT_READ1)
        rows = [("Read 1", "55", "6-nt cell barcode &middot; three to six C residues &middot; transcript 5' end")]
        note = "The custom primer assignment remains unverified; the drawn reference site ends immediately before the barcode. The original article reports 55-base reads and three to six C residues after the barcode; GGG in the opposite construct orientation is representative rather than a fixed-length tail."
    elif protocol == S.C1:
        primers = S.C1_PRIMERS
        hits = [sp.locate(lib, p) for p in S.C1_PRIMERS]
        if any(h is None for h in hits): raise ValueError("C1 read site missing")
        rows = [("Read 1", "50", "5-nt UMI &middot; GGG &middot; transcript 5' end"), ("Index 1", "8", "Tn5 cell barcode")]
        note = "Read 1 and index-primer sequences are not printed in the accessible paper materials; their landing sites follow from the published molecule."
    else:
        primers = S.TWO_I_INDEX_PRIMERS
        hits = [sp.locate(lib, p) for p in S.TWO_I_INDEX_PRIMERS]
        if any(h is None for h in hits): raise ValueError("2i index site missing")
        rows = [("Read 1", "45 or 48", "6-nt UMI &middot; GGG &middot; transcript 5' end"), ("Index 1", "8", "subarray index"), ("Index 2", "5", "well index")]
        note = "The paper reports 45 cycles in Methods and 48 in its supplement. Its printed Read-1 primer contains six N opposite a five-base well index; the constant 3' P1B portion still fixes the read start."
        # Scene enforces the printed degenerate primer against the published P5+5-index+P1B template.
        sc = Scene.duplex([seg("P5", il.P5, "p5"),
                           seg("well index", "W" * 5, "cbc", placeholder=True),
                           seg("P1B", S.P1B, "r1"),
                           seg("UMI", "N" * 6, "umi", placeholder=True)])
        sc.anneal("DI-Read1-Seq", [seg("P1B primer (paired 3' end)", S.P1B, "r1")],
                  to="bottom", pair=("P1B primer (paired 3' end)", "P1B'"))
        sc.arrow("DI-Read1-Seq", "UMI, then transcript")
        note += panel(sc.rows(), cls="small", caption="The printed 6-N Read-1 primer spans the last P5 base plus the five-base well index, then pairs exactly over P1B.")
    if protocol == S.STRT and hit is None:
        raise ValueError("STRT Read 1 site missing")
    specs = [sp.read_spec({"Index 1": "Index 1 (i7)",
                           "Index 2": "Index 2 (i5)"}.get(r, r),
                          c, content.replace("&middot;", "·"),
                          "extract_then_include" if r == "Read 1" else "extract")
             for r, c, content in rows]
    if protocol == S.STRT:
        return ('<h2>Read layout</h2>' + sp.read_spec_table(specs, note)
                + '<details><summary>Conditional primer placement</summary>'
                + sp.diagram(lib, primers) + '</details>')
    return ('<h2>Read layout</h2>' + sp.diagram(lib, primers)
            + table(("Read", "Cycles", "Content"), rows) + info(note)
            + sp.read_spec_table(specs, "Read roles and cycle counts are reported by the defining source.")
            + '</div>')


def render_page(protocol: str, out: Path, *, graph=None) -> None:
    title = PAPERS[protocol][1]
    graph = graph if graph is not None else graph_for(protocol)
    workflow = "<h2>Library generation</h2>\n" + protocol_graph_panels(graph)
    intro = [head(f"{title} library chemistry"), preamble(protocol, complete=True),
             AnnotationSlot.INTRO]
    if protocol == S.STRT:
        body = [sequencing(protocol), workflow, AnnotationSlot.AFTER_WORKFLOW,
                '<details><summary>Oligo orders</summary>', oligos(protocol),
                '</details></div>']
    else:
        body = [oligos(protocol), workflow, AnnotationSlot.AFTER_WORKFLOW,
                sequencing(protocol)]
    out.write_text(assemble_page(graph, [*intro, *body]), encoding="utf-8")
    print(f"wrote {out}  ({out.stat().st_size:,} bytes)")
