"""Construct model shared by the individual SPLiT-seq and microSPLiT pages."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind, Terminal)
import illumina as il
import nextera as nx
import seqprimers as sp
import re

R1_HANDLE = "ACTGTGG"
R1_BARCODE = "ACTCGTAA"
SPLIT_R1_HANDLE = "AGGCCAGAGCATTCG"
SPLIT_R1_BARCODE = "AACGTGAT"  # Supplementary Table S12, Round1_01
SPLIT_HEXAMER_EXAMPLE = "GATAGACA"  # Supplementary Table S12, Round1_49
R2_HEAD = "CATCGGCGTACGACT"
R2_BARCODE = "AACGTGAT"
R2_TAIL = "ATCCACGTGCTTGAG"
R3_HEAD = "CAGACGTGTGCTCTTCCGATCT"
R3_UMI_NT = 10
R3_BARCODE = "AACGTGAT"
R3_TAIL = "GTGGCCGATGTTTCG"
LINK2 = "CCACAGTCTCAAGCACG"
LINK3 = "TACGCCGATGCGAAACATCG"
TSO_BODY = "AAGCAGTGGTATCAACGCAGAGTGAAT"
TSO = TSO_BODY + "GGG"  # chemical 3' tail is rGrG+G
BC_0062 = R3_HEAD
BC_0108 = "AAGCAGTGGTATCAACGCAGAGT"
# The 2018 Table S12 and later microSPLiT original each identify these same oligos.
MICRO_PREAMP_FWD = BC_0062
MICRO_PREAMP_REV = BC_0108
MICRO_LIBRARY_FWD = il.TRUSEQ_P5_FULL         # BC_0027
MICRO_I7 = "GATCTG"                          # BC_0076 / TSBC07
MICRO_LIBRARY_REV = il.P7 + MICRO_I7 + il.TRUSEQ_READ2
SPLIT_LIBRARY_FWD = "AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"  # BC_0118
SPLIT_LIBRARY_REV = "CAAGCAGAAGACGGCATACGAGATGATCTGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"  # BC_0076
SPLIT_I5 = SPLIT_LIBRARY_FWD[len(il.P5):-len(nx.ADAPTOR_S5)]
SPLIT_I7 = SPLIT_LIBRARY_REV[len(il.P7):-len(il.TRUSEQ_READ2)]
SPLIT_LINK2 = "CGAATGCTCTGGCCTCTCAAGCACGTGGAT"  # BC_0215
SPLIT_LINK3 = "AGTCGTACGCCGATGCGAAACATCGGCCAC"  # BC_0060
MICRO_SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])

SPLIT_SEQ_PRIMERS = (
    sp.custom("Read 1", "Inferred Nextera entry", nx.READ1_PRIMER,
              "Rosenberg et al. Supplementary Table S12, BC_0118"),
    sp.custom("Read 2", "Inferred barcode-side entry", il.TRUSEQ_READ2,
              "Rosenberg et al. Supplementary Table S12, BC_0076"),
    sp.TRUSEQ["I1"],
)
SPLIT_METHODS = "Rosenberg et al. 2018, published Science Supplementary Materials"
SPLIT_CUT_SOURCE = (
    f"{SPLIT_METHODS} p. 5, Tagmentation and Table S12 (BC_0062, BC_0118, "
    "BC_0076–BC_0083). The selected S5-ended product is inferred."
)
SPLIT_READ_LENGTHS = {"Read 1": 66, "Read 2": 94, "Index 1 (i7)": 6}

BC1_FEATURE=feature("cell_barcode_round1","cell_barcode","combinatorial",group="cell_barcode",part="RT round")
BC2_FEATURE=feature("cell_barcode_round2","cell_barcode","combinatorial",group="cell_barcode",part="ligation round 2")
BC3_FEATURE=feature("cell_barcode_round3","cell_barcode","combinatorial",group="cell_barcode",part="ligation round 3")
UMI_FEATURE=feature("umi","umi","random")
SPLIT_I5_FEATURE = feature(
    "split_seq_fixed_n501", "sample_index", "fixed",
    note="Fixed N501 oligo bases from Table S12. The study reports one six-base sublibrary index read.")
SPLIT_I7_FEATURE = feature(
    "split_seq_sublibrary_i7", "sample_index", "whitelist",
    whitelist="TSBC07-TSBC14 in Supplementary Table S12")
FEATURES={"barcode 1":BC1_FEATURE,"barcode 2":BC2_FEATURE,"barcode 3":BC3_FEATURE,"UMI":UMI_FEATURE}

def _s(name, top, tag=None, **kw):
    kw.setdefault("feature",FEATURES.get(name)); return Segment(name, top, tag, **kw)

def round1(protocol: str):
    if protocol == "microSPLiT":
        return [_s("round-1 handle", R1_HANDLE), _s("barcode 1", R1_BARCODE, "cbc"),
                _s("oligo-dT", "T" * 15), _s("VN", "VN", placeholder=True)]
    if protocol == "SPLiT-seq":
        return [_s("round-1 handle", SPLIT_R1_HANDLE),
                _s("barcode 1", SPLIT_R1_BARCODE, "cbc"),
                _s("oligo-dT", "T" * 15),
                _s("VN", "VN", placeholder=True)]
    raise ValueError(protocol)

def rt_scene(protocol: str):
    mrna = [_s("body", "XXXXXXXXXXXX", placeholder=True), _s("junction", "BB", placeholder=True),
            _s("poly(A)", "A" * 15)]
    sc = Scene(); sc.strand("mRNA", mrna, label="mRNA")
    sc.anneal("RT primer", round1(protocol), to="mRNA", pair=("oligo-dT", "poly(A)"),
              label="RT primer")
    sc.arrow("RT primer", "reverse transcriptase")
    return sc

def round2():
    return [_s("round-2 head", R2_HEAD), _s("barcode 2", R2_BARCODE, "cbc"),
            _s("round-2 tail", R2_TAIL)]

def round3():
    return [_s("round-3 handle", R3_HEAD, "r2"),
            _s("UMI", "N" * R3_UMI_NT, "umi", placeholder=True),
            _s("barcode 3", R3_BARCODE, "cbc"), _s("round-3 tail", R3_TAIL)]

def barcoded_first_strand(protocol: str, through: int) -> Construct:
    r1 = round1(protocol)
    segs = [*r1, _s("cDNA", "XXXXXXXX...XXXXXXXX", placeholder=True)]
    if through >= 2:
        segs = [*round2(), *segs]
    if through >= 3:
        segs = [*round3(), *segs]
    return Construct(segs, name=f"{protocol} after barcode round {through}")

def _split_seq_splint_parts(round_no: int):
    """Table S12 splints: each 30-nt linker spans both full 15-nt arms."""
    if round_no == 2:
        adapter, substrate, source = round2(), [_s("round-1 handle", SPLIT_R1_HANDLE)], SPLIT_LINK2
        arms = [_s("round-2 tail arm", R2_TAIL), substrate[0]]
    elif round_no == 3:
        adapter, substrate, source = round3(), [_s("round-2 head", R2_HEAD)], SPLIT_LINK3
        arms = [_s("round-3 tail arm", R3_TAIL), _s("round-2 head arm", R2_HEAD)]
    else:
        raise ValueError(round_no)
    linker = complement_segments(arms)
    if "".join(x.top for x in linker) != source:
        raise ValueError(f"SPLiT-seq round-{round_no} linker no longer bridges its two arms")
    return adapter, substrate, linker


def split_seq_splint_ligation_scene(round_no: int) -> Scene:
    """The SPLiT-seq barcode oligo and prior-round 5′-phosphate end on its Table S12 linker."""
    adapter, substrate, linker = _split_seq_splint_parts(round_no)
    sc = Scene(); sc.strand("linker", linker, label=f"round-{round_no} linker")
    sc.anneal("substrate", substrate, to="linker",
              pair=(substrate[0].name, linker[0].name),
              label="previous-round cDNA", mod5="p")
    sc.anneal("adapter", adapter, to="linker",
              pair=(adapter[-1].name, linker[-1].name),
              label=f"round-{round_no} barcode oligo")
    sc.ligation_end("substrate", substrate[0].name, kind="splinted",
                    polarity="5-prime", owner="substrate",
                    text="5′-phosphate at the ligation nick")
    sc.ligation_end("adapter", adapter[-1].name, kind="splinted",
                    polarity="3-prime", owner="adapter",
                    text="3′-OH at the ligation nick")
    return sc


def split_seq_splint_scene(round_no: int) -> Scene:
    """The sealed SPLiT-seq junction still held by its Table S12 linker."""
    adapter, substrate, linker = _split_seq_splint_parts(round_no)
    sc = Scene(); sc.strand("joined strand", [*adapter, *substrate], label="barcoded cDNA")
    sc.anneal("linker", linker, to="joined strand",
              pair=(linker[0].name, substrate[0].name), label="linker")
    sc.junction("joined strand", adapter[-1].name, substrate[0].name)
    return sc


def splint_scene(round_no: int) -> Scene:
    if round_no == 2:
        left, right, source = round2(), [_s("round-1 handle", R1_HANDLE)], LINK2
        arms = [_s("round-2 tail arm", R2_TAIL[-10:]), right[0]]
    elif round_no == 3:
        left, right, source = round3(), [_s("round-2 head", R2_HEAD)], LINK3
        arms = [_s("round-3 tail arm", R3_TAIL[-10:]),
                _s("round-2 head arm", R2_HEAD[:10])]
    else: raise ValueError(round_no)
    junction = [*left, *right]
    # The source splint must equal the derived complement across the nick.
    derived = complement_segments(arms)
    if "".join(s.top for s in derived) != source:
        raise ValueError(f"round-{round_no} linker no longer bridges its two arms")
    sc = Scene(); sc.strand("joined strand", junction, label="barcoded cDNA")
    sc.anneal("linker", derived, to="joined strand",
              pair=(derived[0].name, right[0].name), label="splint")
    sc.junction("joined strand", left[-1].name, right[0].name)
    return sc

def splint_ligation_scene(round_no: int) -> Scene:
    """The two still-separate oligos aligned at the source-defined nick."""
    if round_no == 2:
        adapter, substrate, source = round2(), [_s("round-1 handle", R1_HANDLE)], LINK2
        arms = [_s("round-2 tail arm", R2_TAIL[-10:]), substrate[0]]
    elif round_no == 3:
        adapter, substrate, source = round3(), [
            _s("round-2 terminal arm", R2_HEAD[:10])], LINK3
        arms = [_s("round-3 tail arm", R3_TAIL[-10:]),
                _s("round-2 head arm", substrate[0].top)]
    else:
        raise ValueError(round_no)
    linker = complement_segments(arms)
    if "".join(s.top for s in linker) != source:
        raise ValueError(f"round-{round_no} linker no longer bridges its two arms")
    sc = Scene(); sc.strand("linker", linker, label=f"round-{round_no} splint")
    sc.anneal("substrate", substrate, to="linker",
              pair=(substrate[0].name, linker[0].name),
              label="previous-round cDNA", mod5="p")
    sc.anneal("adapter", adapter, to="linker",
              pair=(adapter[-1].name, linker[-1].name),
              label=f"round-{round_no} barcode oligo")
    sc.ligation_end("substrate", substrate[0].name, kind="splinted",
                    polarity="5-prime", owner="substrate",
                    text="5′-phosphate at the ligation nick")
    sc.ligation_end("adapter", adapter[-1].name, kind="splinted",
                    polarity="3-prime", owner="adapter",
                    text="3′-OH at the ligation nick")
    return sc

def final_boundary(protocol: str) -> Construct:
    if protocol == "microSPLiT":
        first_strand = barcoded_first_strand(protocol, 3)
        variable_barcodes = [
            replace(part, top="B" * len(part), placeholder=True)
            if part.feature is not None and part.feature.role == "cell_barcode" else part
            for part in first_strand.segments[1:]
        ]
        final = Construct([
            _s("P5", il.P5, "p5"),
            _s("TruSeq Read 1 remainder", il.TRUSEQ_READ1[4:], "r1"),
            *complement_segments(variable_barcodes),
            _s("TruSeq Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
            _s("i7 reverse complement", revcomp(MICRO_I7), "cbc",
               feature=feature("microsplit_sublibrary_i7", "sample_index", "whitelist",
                               whitelist="TSBC07-TSBC14")),
            _s("P7 reverse complement", il.P7_RC, "p7"),
        ], name="microSPLiT final library (representative TSBC07)")
        problems = sp.verify(final, MICRO_SEQ_PRIMERS,
                             required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
        if problems:
            raise ValueError("invalid microSPLiT library: " + "; ".join(problems))
        return final
    if protocol == "SPLiT-seq":
        return protocol_graph().materials["library"].state
    raise ValueError(protocol)


def split_seq_terminal_fragment(amplicon: Scene) -> Scene:
    """One barcode-retaining terminal fragment with S5 transfer across the cut."""
    parent = Construct(amplicon.strands["top"].segs)
    head = parent.segments[0]
    if head.top != BC_0062 or not SPLIT_LIBRARY_REV.endswith(head.top):
        raise ValueError("The original BC_0062 head must provide the BC_0076 3′ contact")
    insert_window = barcoded_first_strand("SPLiT-seq", 3).segments[-1].top
    insert, = (part for part in parent if part.placeholder and part.top == insert_window)
    retained = list(parent.slice(head.name, insert.name))
    retained[-1] = replace(retained[-1], top="N" * len(insert), name="Retained transcript window")
    opposite = complement_segments(retained)
    handle = _s("Transferred S5 handle", nx.S5, "s5", inferred=True)
    mosaic = _s("Transferred mosaic end", nx.ME, "me", inferred=True)
    stagger = _s("Nine-base insert window at the stagger", "N" * nx.TAGMENTATION_GAP,
                 placeholder=True, inferred=True)
    partner, = complement_segments((mosaic,))
    scene = Scene()
    scene.strand("round-3 end", retained, label="Barcode-retaining strand")
    scene.anneal("S5 transfer", [handle, mosaic, stagger, *opposite],
                 to="round-3 end", pair=(opposite[-1].name, head.name), label="S5-transferred strand")
    scene.anneal("S5 short partner", [partner], to="S5 transfer", pair=(partner.name, mosaic.name))
    scene.same_line("round-3 end", "S5 short partner", inner_ends=False)
    if scene.strands["S5 short partner"].col - scene.strands["round-3 end"].end() != nx.TAGMENTATION_GAP:
        raise ValueError("The selected SPLiT-seq cut must leave the canonical nine-base stagger")
    scene.footer("Inferred selected product · nine-base gap at the cut", "round-3 end")
    return scene


def split_seq_indexed_copies(template, forward, reverse):
    """Check the ordered BC_0076 and BC_0118 contacts on real precursor strands."""
    contacts = StrandPCRGeometry(
        template, (PCRStrandContact("S5 transfer", reverse.id, reverse.state, len(BC_0062)),),
        "The 3′ end of BC_0076 can copy the S5-transferred strand from its retained round-3 end.",
    )
    first_copy, = contacts.bindings()
    daughter = first_copy.product("Inferred BC_0076 daughter")
    reciprocal = PrimerExtension(
        daughter, forward.state, len(nx.ADAPTOR_S5),
        "BC_0118 can copy the BC_0076 daughter from the complementary S5–mosaic-end arm.",
    )
    copied = reciprocal.product("Inferred SPLiT-seq library (TSBC07 representative)")
    final = Construct(
        tuple(replace(part, name=re.sub(r"^(?:(?:5′|site) / )+", "", part.name).rstrip("'"))
              for part in copied), name=copied.name,
    )
    # A subsequent reverse copy completes the complement of the new P5/i5 tail.
    completed = PrimerExtension(final, reverse.state, len(il.TRUSEQ_READ2),
                                "Copy the BC_0118 daughter from the full barcode-side handle.")
    if not PrimerExtension.matches_reference(
            completed.product(), Construct(complement_segments(final.segments))):
        raise ValueError("The indexed daughters must define a complementary library")
    return final, contacts, reciprocal



def _validate():
    rt_scene("SPLiT-seq").rows(); rt_scene("microSPLiT").rows()
    splint_scene(2).rows(); splint_scene(3).rows()
    splint_ligation_scene(2).rows(); splint_ligation_scene(3).rows()
    for n in (2, 3):
        split_seq_splint_ligation_scene(n).rows(); split_seq_splint_scene(n).rows()
_validate()


def switched_split_strand():
    """A productive original SPLiT-seq molecule after the S12 TSO is copied."""
    return Construct([
        *barcoded_first_strand("SPLiT-seq", 3).segments,
        role("template-switch junction; non-templated bases unassigned", inferred=True),
        _s("BC_0127 copied DNA body", revcomp(TSO_BODY), inferred=True),
    ], name="template-switched SPLiT-seq native single strand")


def copy_view(construct, *, mod5=""):
    sc = Scene()
    sc.strand("tracked strand", list(construct), label=construct.name, mod5=mod5)
    return sc


def prepare_original_preamp(graph, substrate, forward, reverse, polymerase):
    """Trace the founding copies within the original SPLiT-seq preamp tube."""
    first = PrimerExtension(substrate.chemical_state, reverse.state, len(BC_0108),
                            statement="Table S12 BC_0108 pairs to the copied BC_0127 body.")
    first_copy = first.product("first BC_0108-derived copy")
    second = PrimerExtension(first_copy, forward.state, len(BC_0062),
                             statement="Table S12 BC_0062 pairs to the copied round-3 head.")
    top = second.product("BC_0062-derived strand with both primer sites")
    third = PrimerExtension(top, reverse.state, len(BC_0108),
                            statement="BC_0108 completes the representative duplex.")
    bottom = third.product("completed opposite cDNA strand")
    if not PrimerExtension.matches_reference(bottom, Construct(complement_segments(top.segments))):
        raise ValueError("SPLiT-seq preamp copies do not define complementary strands")
    duplex = Scene.duplex(list(top), label="representative completed preamp duplex",
                          unpaired=tuple(x.name + "'" for x in top if x.is_role_token()))
    stages = (
        ("bc0108_first", first, reverse, first_copy, copy_view(first_copy),
         "BC_0108 copies template-switched cDNA"),
        ("bc0062_copy", second, forward, top, copy_view(top),
         "BC_0062 copies the newly made opposite strand"),
        ("bc0108_complete", third, reverse, bottom, duplex,
         "BC_0108 completes the representative preamp duplex"),
    )
    for key, geometry, primer, product, state, caption in stages:
        result = graph.product(key + "_product", product.name, MaterialKind.MOLECULAR,
                               state=state, chemical_state=product, inferred=True)
        retained_forward = graph.product(key + "_retained_forward", forward.label,
                                         forward.kind, state=forward.state)
        retained_reverse = graph.product(key + "_retained_reverse", reverse.label,
                                         reverse.kind, state=reverse.state)
        retained_polymerase = graph.product(key + "_retained_polymerase", polymerase.label,
                                            polymerase.kind)
        selected = reverse if primer.id == "preamp_reverse" else forward
        peer = forward if selected is reverse else reverse
        graph.react(key, "INFERRED within preamp — " + caption, StepKind.EXTENSION,
                    ((substrate, InputRole.TEMPLATE), (selected, InputRole.STRUCTURAL),
                     (peer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                    (result, retained_forward, retained_reverse, retained_polymerase),
                    geometry=geometry)
        substrate = result
        forward, reverse, polymerase = retained_forward, retained_reverse, retained_polymerase
    paired = graph.product("completed_preamp_duplex", top.name, MaterialKind.MOLECULAR,
                           state=duplex, chemical_state=top, inferred=True)
    view = "identify_completed_preamp_duplex"
    graph.react(view, "Track the paired template after the founding copies",
                StepKind.GENERIC, ((substrate, InputRole.TEMPLATE),), (paired,),
                changes_molecule=False)
    geometry = PCRGeometry.exact(paired.chemical_state, PCRPrimer("BC_0062", BC_0062),
                                 PCRPrimer("BC_0108", BC_0108),
                                 statement="The published Table S12 primers face inward "
                                           "after the representative founding copies.")
    reviewed = tuple(key for stage in stages for key in (stage[0], stage[0] + "_product"))
    return paired, duplex, geometry, (forward, reverse, polymerase), (*reviewed, view, paired.id)


def graph_for(protocol: str):
    if protocol not in ("SPLiT-seq","microSPLiT"):
        raise ValueError(protocol)
    doi=("10.1126/science.aam8999" if protocol=="SPLiT-seq"
         else "10.1126/science.aba5257")
    source=f"Defining source: https://doi.org/{doi}"
    graph=ProtocolGraph(protocol+" split-pool RNA library",authority=source)
    cells=graph.input("fixed_cells","fixed permeabilized cells",MaterialKind.BIOLOGICAL,
                      primary=True)
    rt_oligo=graph.input("round1_primer","round-1 barcoded oligo-dT primer",
                         MaterialKind.OLIGO,state=tuple(round1(protocol)),
                         source=source+(" Supplementary Table S12" if protocol=="SPLiT-seq" else ""))
    rt=graph.input("reverse_transcriptase","reverse transcriptase",MaterialKind.CATALYST)
    first=graph.product("round1_cdna","round-1 barcoded first-strand cDNA",
                        MaterialKind.MOLECULAR,state=barcoded_first_strand(protocol,1),
                        source=source+(" Supplementary Table S12" if protocol=="SPLiT-seq" else ""))
    allocation_scope = []
    original = protocol == "SPLiT-seq"
    split_source = f"{SPLIT_METHODS} pp. 2–4 and main text Fig. 1A"
    if original:
        selected_well = graph.product("round1_selected_well", "Cells allocated to the selected RT well",
                                      MaterialKind.BIOLOGICAL, state=cells.state)
        other_wells = graph.product("round1_other_wells", "Cells allocated to other RT wells",
                                    MaterialKind.BIOLOGICAL, state=cells.state)
        graph.react("distribute_round1", "Distribute fixed cells into the round-1 plate",
                    StepKind.SPLIT, ((cells, InputRole.TEMPLATE),),
                    (selected_well, other_wells), source=split_source, changes_molecule=False)
        graph.mark_terminal(Terminal(other_wells.id, Disposition.UNRESOLVED,
                                     "This branch follows one RT well; other wells run separately."))
        cells = selected_well
        allocation_scope.append("distribute_round1")
    rt_inputs = ((cells, InputRole.TEMPLATE), (rt_oligo, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST))
    rt_products = (first,)
    if original:
        hexamer = graph.input(
            "round1_hexamer", "Barcoded random hexamer family, representative 5′-phosphorylated Round1_49 order",
            MaterialKind.OLIGO,
            state=Construct([_s("round-1 handle", SPLIT_R1_HANDLE),
                             _s("hexamer barcode example", SPLIT_HEXAMER_EXAMPLE),
                             _s("hexamer", "N" * 6, placeholder=True)]),
            source=f"{SPLIT_METHODS} p. 2 and Table S12",
        )
        other_rt = graph.product("random_primed_cdna", "Concurrently generated random-primed cDNAs",
                                 MaterialKind.MOLECULAR)
        rt_inputs += ((hexamer, InputRole.STRUCTURAL),)
        rt_products += (other_rt,)
        allocation_scope.append(hexamer.id)
    graph.react("reverse_transcribe","Install barcode 1 during in-cell reverse transcription",
                StepKind.REVERSE_TRANSCRIPTION, rt_inputs, rt_products)
    if original:
        graph.mark_terminal(Terminal(other_rt.id, Disposition.UNRESOLVED,
                                     "The main route illustrates one oligo-dT cDNA."))
    ligase=graph.input("dna_ligase","DNA ligase",MaterialKind.CATALYST)
    current=first
    for n,adapter_parts in ((2,round2()),(3,round3())):
        if original:
            prior_round = n - 1
            peers = graph.input(f"other_round{prior_round}_products",
                                f"Barcoded cells from the other round-{prior_round} wells",
                                MaterialKind.MOLECULAR, source=split_source)
            pooled = graph.product(f"round{prior_round}_pool",
                                   f"Pool with the separate round-{prior_round} cDNAs",
                                   MaterialKind.MOLECULAR, state=current.state)
            pool_step = f"pool_round{prior_round}"
            graph.react(pool_step, f"Pool the cells after barcoding round {prior_round}",
                        StepKind.POOL, ((current, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                        (pooled,), source=split_source, changes_molecule=False)
            selected = graph.product(f"round{n}_selected_well",
                                     f"Selected round-{n} well carrying the prior barcodes",
                                     MaterialKind.MOLECULAR, state=pooled.state)
            rest = graph.product(f"round{n}_other_wells", f"Other round-{n} wells",
                                 MaterialKind.MOLECULAR, state=pooled.state)
            split_step = f"distribute_round{n}"
            graph.react(split_step, f"Redistribute the cell pool into the round-{n} plate",
                        StepKind.SPLIT, ((pooled, InputRole.TEMPLATE),), (selected, rest),
                        source=split_source, changes_molecule=False)
            graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                         "Other wells receive distinct barcode stocks in parallel."))
            current = selected
            allocation_scope.extend((peers.id, pool_step, split_step))
        adapter=graph.input(f"round{n}_adapter",f"round-{n} split-pool barcode adapter",
                            MaterialKind.ADAPTER,state=tuple(adapter_parts),
                            source=source+(" Supplementary Table S12" if protocol=="SPLiT-seq" else ""))
        splint=graph.input(f"round{n}_splint",f"round-{n} ligation splint",
                          MaterialKind.ADAPTER,
                          state=Construct([_s("splint",SPLIT_LINK2 if n==2 else SPLIT_LINK3)])
                          if protocol=="SPLiT-seq" else None,
                          source=source+(" Supplementary Table S12" if protocol=="SPLiT-seq" else ""))
        product=graph.product(f"round{n}_cdna",f"cDNA after barcode round {n}",
                              MaterialKind.MOLECULAR,
                              state=barcoded_first_strand(protocol,n),
                              source=source+(" Supplementary Table S12" if protocol=="SPLiT-seq" else ""))
        if protocol == "SPLiT-seq":
            expected_adapter, expected_prior, expected_linker = _split_seq_splint_parts(n)
            if (adapter.state[-1].top != expected_adapter[-1].top
                    or current.state.segments[0].top != expected_prior[0].top
                    or splint.state.top() != "".join(part.top for part in expected_linker)):
                raise ValueError(f"SPLiT-seq round-{n} actual stocks disagree with the Table S12 nick")
        geometry=(AdapterLigationGeometry.known(
                    "splinted",splint_ligation_scene(n),splint_scene(n),
                    statement=f"The microSPLiT oligo table establishes the round-{n} splinted nick.")
                  if protocol=="microSPLiT" else
                  AdapterLigationGeometry.known(
                    "splinted",split_seq_splint_ligation_scene(n),split_seq_splint_scene(n),
                    statement=(f"Table S12 prints the 5′-phosphorylated prior-round oligo, the "
                               f"round-{n} barcode oligo and the 30-nt linker "
                               f"{'BC_0215' if n==2 else 'BC_0060'}; the linker is computed to pair "
                               f"with both full 15-nt arms across the nick. The paper describes pre-annealing "
                               f"the splint and barcode and blocking in each well after ligation.")))
        graph.react(f"ligate_round{n}",f"Ligate split-pool barcode round {n}",
                    StepKind.LIGATION,
                    ((current,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                     (splint,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
                    (product,),geometry=geometry)
        current=product
        if original:
            blocker_name = "BC_0216" if n == 2 else "BC_0066"
            linker = SPLIT_LINK2 if n == 2 else SPLIT_LINK3
            block_source = f"{SPLIT_METHODS} pp. 3–4, Preparing Oligonucleotides for Ligations, and Table S12"
            blocker = graph.input(f"round{n}_blocker", blocker_name, MaterialKind.OLIGO,
                                  state=Construct([_s(blocker_name, revcomp(linker))]), source=block_source)
            blocked_well = graph.product(f"round{n}_blocked_well", f"Round-{n} well after blocking",
                                         MaterialKind.MOLECULAR, state=current.state)
            graph.react(f"block_round{n}", "Block residual unligated barcodes before pooling",
                        StepKind.BINDING, ((current, InputRole.TEMPLATE), (blocker, InputRole.STRUCTURAL)),
                        (blocked_well,), source=block_source, changes_molecule=False)
            allocation_scope.extend((blocker.id, f"block_round{n}", blocked_well.id))
            current = blocked_well
    if original:
        other_wells = graph.input("other_round3_wells", "Barcoded cells or nuclei from the other round-3 wells",
                                  MaterialKind.MOLECULAR, primary=True)
        pooled = graph.product("round3_pool", "Pooled cells or nuclei after three barcoding rounds",
                               MaterialKind.MOLECULAR, state=current.state)
        graph.react("pool_round3", "Pool cells or nuclei after round 3", StepKind.POOL,
                    ((current, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
                    (pooled,), changes_molecule=False)
        selected = graph.product("selected_sublibrary", "Selected post-round-3 sublibrary",
                                 MaterialKind.MOLECULAR, state=pooled.state)
        others = graph.product("other_sublibraries", "Other independently allocated sublibraries",
                               MaterialKind.MOLECULAR, state=pooled.state)
        graph.react("split_sublibraries", "Allocate the pool to separate sublibraries", StepKind.SPLIT,
                    ((pooled, InputRole.TEMPLATE),), (selected, others), changes_molecule=False)
        graph.mark_terminal(Terminal(others.id, Disposition.UNRESOLVED,
                                     "Separate sublibraries sit outside the selected preparation."))
        lysis_source = f"{SPLIT_METHODS} p. 4, Lysis and Sublibrary Generation"
        proteinase = graph.input("lysis_proteinase", "Proteinase K with SDS lysis and crosslink reversal",
                                  MaterialKind.CATALYST, source=lysis_source)
        lysate = graph.product("sublibrary_lysate", "Released three-barcode cDNA in the selected lysate",
                               MaterialKind.MOLECULAR, state=selected.state)
        graph.react("lyse_sublibrary", "Release the selected sublibrary cDNA and reverse crosslinks",
                    StepKind.CHEMICAL_CONVERSION,
                    ((selected, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)),
                    (lysate,), source=lysis_source)
        current = lysate
        allocation_scope.extend(("other_round3_wells", "pool_round3", "split_sublibraries",
                                 proteinase.id, "lyse_sublibrary", lysate.id))
    capture_source = f"{SPLIT_METHODS} p. 4, Purification of cDNA" if original else source
    beads=graph.input("streptavidin",
                      "Dynabeads MyOne Streptavidin C1 in binding and wash buffer" if original
                      else "streptavidin capture beads", MaterialKind.SELECTION, source=capture_source)
    captured=graph.product("captured_cdna","captured round-3-biotinylated cDNA",
                           MaterialKind.MOLECULAR,
                           state=current.state)
    uncaptured=graph.product("uncaptured","uncaptured cellular material",MaterialKind.WASTE)
    graph.react("capture","Capture biotinylated barcoded cDNA",StepKind.AFFINITY_CAPTURE,
                ((current,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (captured,uncaptured),changes_molecule=False, source=capture_source,
                relations=(MolecularRelation.STRAND_ORDER,))
    graph.discard(uncaptured,"material not linked to the biotinylated round-3 oligo is washed away")
    tso=graph.input("tso","template-switch oligo",MaterialKind.OLIGO,
                    state=Construct([_s("BC_0127",TSO_BODY+"GGG")]),
                    source=source+(" Supplementary Table S12; 3' rGrG+G" if protocol=="SPLiT-seq" else " Supplementary Table S3; 3' rGrG+G"))
    native_switched = switched_split_strand() if original else None
    switched=graph.product("switched_cdna","template-switched three-barcode cDNA",
                           MaterialKind.MOLECULAR, inferred=original,
                           state=copy_view(native_switched, mod5="biotin") if original else None,
                           chemical_state=native_switched)
    graph.react("template_switch","INFERRED — install the distal amplification handle"
                if original else "Install the distal amplification handle",
                StepKind.TEMPLATE_SWITCHING,
                ((captured,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(switched,))
    preamp_fwd=graph.input(
        "preamp_forward","round-3-handle cDNA amplification primer",MaterialKind.OLIGO,
        state=Construct([_s("BC_0062", MICRO_PREAMP_FWD)]),
        source=source+(" Supplementary Table S3" if protocol=="microSPLiT" else " Supplementary Table S12"))
    preamp_rev=graph.input(
        "preamp_reverse","template-switch-handle cDNA amplification primer",MaterialKind.OLIGO,
        state=Construct([_s("BC_0108", MICRO_PREAMP_REV)]),
        source=source+(" Supplementary Table S3" if protocol=="microSPLiT" else " Supplementary Table S12"))
    preamp_pol=graph.input("preamp_polymerase",
                          "Kapa HiFi HotStart Master Mix" if original else "cDNA PCR polymerase",
                          MaterialKind.CATALYST)
    if original:
        preamp_input, preamp_state, preamp_geometry, stocks, preamp_scope = prepare_original_preamp(
            graph, switched, preamp_fwd, preamp_rev, preamp_pol)
        preamp_fwd, preamp_rev, preamp_pol = stocks
    else:
        preamp_input = switched
        preamp_state = barcoded_first_strand(protocol, 3)
        preamp_geometry = PCRGeometry.unavailable(
            preamp_state, reason="The available source record does not establish both primer-binding scenes.")
        preamp_scope = ()
    amplified=graph.product("amplified_cdna","amplified three-barcode cDNA",
                            MaterialKind.MOLECULAR,state=preamp_state)
    graph.react("cdna_pcr","Amplify, remove capture beads and monitor remaining PCR to plateau" if original else
                "Amplify captured template-switched cDNA",StepKind.PCR,
                ((preamp_input,InputRole.TEMPLATE),(preamp_fwd,InputRole.STRUCTURAL),
                 (preamp_rev,InputRole.STRUCTURAL),(preamp_pol,InputRole.CATALYST)),
                (amplified,), geometry=preamp_geometry,
                source=f"{SPLIT_METHODS} p. 5, PCR" if original else source)
    if protocol=="SPLiT-seq":
        preamp_beads = graph.input("preamp_spri", "0.8× SPRI for amplified cDNA",
                                    MaterialKind.SELECTION, source=SPLIT_CUT_SOURCE)
        cleaned_cdna = graph.product("cleaned_cdna", "Purified three-barcode cDNA duplex",
                                     MaterialKind.MOLECULAR, state=amplified.state)
        preamp_waste = graph.product("preamp_spri_waste", "Discarded preamp cleanup fraction",
                                     MaterialKind.WASTE)
        graph.react("clean_preamp", "Recover amplified cDNA by 0.8× SPRI",
                    StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (preamp_beads, InputRole.SELECTION)),
                    (cleaned_cdna, preamp_waste), source=SPLIT_CUT_SOURCE, changes_molecule=False)
        graph.discard(preamp_waste, "Discarded fraction from preamp cleanup.")
        transposome=graph.input("transposome","Nextera XT transferred adapter",
                                MaterialKind.ADAPTER, source=SPLIT_CUT_SOURCE)
        tn5=graph.input("tn5","Nextera XT Amplicon Tagment enzyme",MaterialKind.CATALYST,
                       source=SPLIT_CUT_SOURCE)
        tagged_view = split_seq_terminal_fragment(cleaned_cdna.state)
        tagged=graph.product("tagged_cdna", "S5-tagged fragment retaining the round-3 end",
                             MaterialKind.MOLECULAR, state=tagged_view, inferred=True,
                             source=SPLIT_CUT_SOURCE)
        other_fragments = graph.product("other_tagged_cdna", "Other tagmented fragment classes",
                                        MaterialKind.MOLECULAR)
        graph.react("tagment","INFERRED — tagment cDNA and track one barcode-retaining fragment",
                    StepKind.TAGMENTATION,
                    ((cleaned_cdna,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                     (tn5,InputRole.CATALYST)),(tagged, other_fragments), source=SPLIT_CUT_SOURCE)
        stop = graph.input("tagment_neutralizer", "Nextera XT neutralization buffer",
                           MaterialKind.CONDITION, source=SPLIT_CUT_SOURCE)
        pcr_template = graph.product("neutralized_cdna", "Selected product in the neutralized mixture",
                                     MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
        graph.react("neutralize_tagment","Neutralize the tagmentation mixture",
                    StepKind.QUENCHING, ((tagged,InputRole.TEMPLATE),
                    (other_fragments,InputRole.TEMPLATE),(stop,InputRole.CONDITION)),
                    (pcr_template,), source=SPLIT_CUT_SOURCE, changes_molecule=False)
        downstream_scope=(preamp_beads.id, "clean_preamp", cleaned_cdna.id, "transposome", "tn5",
                          "tagment", stop.id, "neutralize_tagment")
    else:
        fragmentation=graph.input("fragmentation_mix","WGS enzymatic fragmentation mix",
                                  MaterialKind.CATALYST)
        fragmented=graph.product("fragmented_cdna","enzymatically fragmented barcoded cDNA",
                                 MaterialKind.MOLECULAR)
        graph.react("fragment","Fragment amplified cDNA",StepKind.FRAGMENTATION,
                    ((amplified,InputRole.TEMPLATE),(fragmentation,InputRole.CATALYST)),
                    (fragmented,))
        prepared=graph.product("prepared_fragments","end-repaired, dA-tailed cDNA fragments",
                               MaterialKind.MOLECULAR,inferred=True,
                               source=source+" (dA tail inferred from the disclosed 3′-T adapter)")
        graph.react("end_prepare","Prepare fragment ends for the 3-prime-T adapter",
                    StepKind.END_REPAIR,
                    ((fragmented,InputRole.TEMPLATE),(fragmentation,InputRole.CATALYST)),
                    (prepared,),source=source+" (end repair/dA tail inferred from adapter compatibility)")
        adapter=graph.input("library_adapter","pre-annealed BC_0243/BC_0244 adapter",
                            MaterialKind.ADAPTER)
        library_ligase=graph.input("library_ligase","WGS DNA ligase",MaterialKind.CATALYST)
        pcr_template=graph.product("adapter_ligated","adapter-ligated barcoded cDNA fragments",
                                   MaterialKind.MOLECULAR)
        graph.react("adapter_ligation","Ligate the 3-prime-T library adapter",
                    StepKind.LIGATION,
                    ((prepared,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                     (library_ligase,InputRole.CATALYST)),(pcr_template,),
                    geometry=reported_adapter_end(
                        "BC_0243/BC_0244 adapter",kind="cohesive",polarity="3-prime",
                        terminal_sequence="T",
                        statement="The microSPLiT oligo table and fragmentation method disclose a duplex adapter with a terminal 3′ T."))
        downstream_scope=("fragmentation_mix","fragment","end_prepare","library_adapter",
                          "library_ligase","adapter_ligation")
    exact_micro = protocol == "microSPLiT"
    fwd_seq = MICRO_LIBRARY_FWD if exact_micro else SPLIT_LIBRARY_FWD
    rev_seq = MICRO_LIBRARY_REV if exact_micro else SPLIT_LIBRARY_REV
    if exact_micro:
        forward_parts = [_s("BC_0027", fwd_seq)]
    else:
        forward_parts = [
            _s("P5", il.P5, "p5"),
            _s("Fixed N501 i5", SPLIT_I5, "cbc", feature=SPLIT_I5_FEATURE),
            _s("Nextera adapter-end segment", nx.ADAPTOR_S5, "r1"),
        ]
        if "".join(part.top for part in forward_parts) != fwd_seq:
            raise ValueError("BC_0118 component sequence differs from the Table S12 order")
    fwd=graph.input("pcr_forward","library PCR forward primer",MaterialKind.OLIGO,
                    state=Construct(forward_parts, name="BC_0027" if exact_micro else "BC_0118 / N501"),
                    source=source+(" Supplementary Table S3" if exact_micro
                                   else " Supplementary Table S12"))
    if exact_micro:
        reverse_parts = [_s("BC_0076 / TSBC07", rev_seq)]
    else:
        reverse_parts = [
            _s("P7", rev_seq[:len(il.P7)], "p7"),
            _s("TSBC07", SPLIT_I7, "cbc", feature=SPLIT_I7_FEATURE),
            _s("Read 2 handle", rev_seq[-len(il.TRUSEQ_READ2):], "r2"),
        ]
    rev=graph.input("pcr_reverse","indexed library PCR reverse primer",MaterialKind.OLIGO,
                    state=Construct(reverse_parts, name="BC_0076 / TSBC07"),
                    source=source+(" Supplementary Table S3" if exact_micro
                                   else " Supplementary Table S12, General Oligonucleotides, BC_0076"))
    pol=graph.input("pcr_polymerase","Nextera PCR mix" if original else "library PCR polymerase",
                    MaterialKind.CATALYST)
    if exact_micro:
        final = final_boundary(protocol)
        geometry = PCRGeometry.exact(
            final, PCRPrimer("BC_0027", MICRO_LIBRARY_FWD),
            PCRPrimer("BC_0076 / TSBC07", MICRO_LIBRARY_REV),
            statement="Supplementary Table S3 prints the complete terminal PCR pair.",
        )
    else:
        final, geometry, reciprocal = split_seq_indexed_copies(pcr_template.state, fwd, rev)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final,
                          inferred=not exact_micro,
                          source=source+(" Supplementary Table S3" if exact_micro
                                        else " Table S12 and inferred S5-retaining fragment"))
    graph.react("library_pcr","Build the indexed sequencing library",StepKind.PCR,
                ((pcr_template,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                 (rev,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(library,), geometry=geometry,
                source=SPLIT_CUT_SOURCE if original else source)
    if not exact_micro:
        graph.annotate(DetailView("library_pcr", "Reciprocal BC_0118 primer contact",
                                  reciprocal.statement, state=reciprocal))
    retained_library = library
    if protocol=="SPLiT-seq":
        cleanup = graph.input("library_spri", "0.7× SPRI for the indexed PCR aliquot",
                              MaterialKind.SELECTION, source=SPLIT_CUT_SOURCE)
        retained_library = graph.product("recovered_library", "Recovered indexed sublibrary",
                                         MaterialKind.LIBRARY, state=library.state)
        aliquot = graph.product("library_cleanup_aliquot", "40 µL indexed PCR aliquot",
                                MaterialKind.LIBRARY, state=library.state)
        residual = graph.product("library_residual_pcr", "Residual indexed PCR mixture",
                                  MaterialKind.LIBRARY, state=library.state)
        graph.react("allocate_final_cleanup", "Take 40 µL of the indexed PCR for purification",
                    StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (aliquot, residual),
                    source=SPLIT_CUT_SOURCE, changes_molecule=False)
        graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                     "The source follows only the 40 µL aliquot."))
        final_waste = graph.product("library_spri_waste", "Discarded library cleanup fraction",
                                    MaterialKind.WASTE)
        graph.react("recover_library", "Recover the indexed duplex from the PCR aliquot",
                    StepKind.CLEANUP, ((aliquot, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                    (retained_library, final_waste), source=SPLIT_CUT_SOURCE, changes_molecule=False)
        graph.discard(final_waste, "Discarded fraction from library cleanup.")
        downstream_scope += (cleanup.id, "allocate_final_cleanup", aliquot.id, residual.id,
                             "recover_library", retained_library.id)
        graph.annotate(SourceDiscrepancy(
            "pcr_reverse","Number of round-4 sublibrary index primers",
            (SourceClaim("Rosenberg et al. 2018 main text, Introduction (PMC7643870 JATS line 72)",
                         "the fourth barcoding round uses 24 PCR reactions (96 x 96 x 96 x 24 = 21,233,664)"),
             SourceClaim("Main text, developing-brain experiment (JATS line 80)",
                         "four rounds of barcoding were 48 x 96 x 96 x 14"),
             SourceClaim("Supplementary Table S12, General Oligonucleotides",
                         "eight indexed Nextera tagmentation PCR primers, BC_0076-BC_0083 (TSBC07-TSBC14), all used with the single forward primer BC_0118 (N501)")),
            model_choice="The graph draws BC_0076 (TSBC07) as a representative reverse primer and does not choose a full index set.",
            evidence="Table S12 prints only eight distinct i7 primers and one i5 primer; the main text describes 24 possible and 14 used sublibrary barcodes.",
            uncertainty="The recovered Supplementary Materials p. 5 also names BC_0076–BC_0083. "
                        "The additional orders and their sublibrary assignments remain open."))
    lengths=({"Read 1":74,"Read 2":86,"Index 1 (i7)":6}
             if protocol=="microSPLiT" else SPLIT_READ_LENGTHS)
    graph.sequence(retained_library,SequencingPlan(
        library=final,
        primers=MICRO_SEQ_PRIMERS if exact_micro else SPLIT_SEQ_PRIMERS,
        acquired_roles=("Read 1", "Read 2", "Index 1 (i7)") if exact_micro
                       else ("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths=lengths,
        read_uses={"Read 1": "include", "Read 2": "extract", "Index 1 (i7)": "demultiplex"},
        limitation=("" if exact_micro else
                    "The Supplementary Materials report MiSeq or NextSeq paired-end acquisition, "
                    "with 66-base Read 1, 94-base Read 2 and a six-base sublibrary index read. "
                    "The fixed N501 i5 is carried on the molecule. The depicted sequencing "
                    "contacts are inferred from the representative indexed product.")))
    graph.declare_reviewed_scope(("fixed_cells","round1_primer","reverse_transcriptase",
      "reverse_transcribe","dna_ligase","round2_adapter","round2_splint","ligate_round2",
      "round3_adapter","round3_splint","ligate_round3",*allocation_scope,"streptavidin","capture","tso",
      "template_switch","preamp_forward","preamp_reverse","preamp_polymerase","cdna_pcr",
      *preamp_scope,*downstream_scope,"pcr_forward","pcr_reverse","pcr_polymerase","library_pcr",
      "library"),source)
    return graph.require_publishable()


def protocol_graph() -> ProtocolGraph:
    """The defining SPLiT-seq chemistry for source and molecular audits."""
    return graph_for("SPLiT-seq")


def start_split_pool(graph: ProtocolGraph, *, protocol: str, source: str):
    cells = graph.input("fixed_cells", "fixed permeabilized cells", MaterialKind.BIOLOGICAL,
                        primary=True)
    rt_oligo = graph.input("round1_primer", "round-1 barcoded oligo-dT primer",
                           MaterialKind.OLIGO, state=tuple(round1(protocol)), source=source)
    rt = graph.input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    first = graph.product("round1_cdna", "round-1 barcoded first-strand cDNA",
                          MaterialKind.MOLECULAR, state=barcoded_first_strand(protocol, 1),
                          source=source)
    graph.react("reverse_transcribe", "Install barcode 1 during in-cell reverse transcription",
                StepKind.REVERSE_TRANSCRIPTION,
                ((cells, InputRole.TEMPLATE), (rt_oligo, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first,))
    ligase = graph.input("dna_ligase", "DNA ligase", MaterialKind.CATALYST)
    return first, rt, ligase


def ligate_split_pool_round(graph: ProtocolGraph, current, ligase, *, n: int,
                            protocol: str, source: str, splint_state):
    """One splinted barcode round; the caller supplies its source-transcribed splint."""
    adapter = graph.input(f"round{n}_adapter", f"round-{n} split-pool barcode adapter",
                          MaterialKind.ADAPTER,
                          state=tuple(round2() if n == 2 else round3()), source=source)
    splint = graph.input(f"round{n}_splint", f"round-{n} ligation splint",
                         MaterialKind.ADAPTER, state=splint_state, source=source)
    product = graph.product(f"round{n}_cdna", f"cDNA after barcode round {n}",
                            MaterialKind.MOLECULAR,
                            state=barcoded_first_strand(protocol, n), source=source)
    graph.react(f"ligate_round{n}", f"Ligate split-pool barcode round {n}",
                StepKind.LIGATION,
                ((current, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (splint, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (product,), geometry=AdapterLigationGeometry.known(
                    "splinted", splint_ligation_scene(n), splint_scene(n),
                    statement=f"The microSPLiT oligo table establishes the round-{n} splinted nick."))
    return product


def capture_split_pool_cdna(graph: ProtocolGraph, current, *, protocol: str):
    beads = graph.input("streptavidin", "streptavidin capture beads", MaterialKind.SELECTION)
    captured = graph.product("captured_cdna", "captured round-3-biotinylated cDNA",
                             MaterialKind.MOLECULAR,
                             state=barcoded_first_strand(protocol, 3))
    waste = graph.product("uncaptured", "uncaptured cellular material", MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated barcoded cDNA", StepKind.AFFINITY_CAPTURE,
                ((current, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, waste), changes_molecule=False,
                relations=(MolecularRelation.STRAND_ORDER,))
    graph.discard(waste, "material not linked to the biotinylated round-3 oligo is washed away")
    return captured


def switch_and_amplify_split_pool(graph: ProtocolGraph, captured, rt, *,
                                  protocol: str, source: str):
    tso = graph.input("tso", "template-switch oligo", MaterialKind.OLIGO,
                      state=Construct([_s("BC_0127", TSO_BODY + "GGG")]),
                      source=source + " Supplementary Table S3; 3' rGrG+G")
    switched = graph.product("switched_cdna", "template-switched three-barcode cDNA",
                             MaterialKind.MOLECULAR)
    graph.react("template_switch", "Install the distal amplification handle",
                StepKind.TEMPLATE_SWITCHING,
                ((captured, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (switched,))
    forward = graph.input("preamp_forward", "round-3-handle cDNA amplification primer",
                          MaterialKind.OLIGO,
                          state=Construct([_s("BC_0062", MICRO_PREAMP_FWD)]),
                          source=source + " Supplementary Table S3")
    reverse = graph.input("preamp_reverse", "template-switch-handle cDNA amplification primer",
                          MaterialKind.OLIGO,
                          state=Construct([_s("BC_0108", MICRO_PREAMP_REV)]),
                          source=source + " Supplementary Table S3")
    polymerase = graph.input("preamp_polymerase", "cDNA PCR polymerase", MaterialKind.CATALYST)
    amplified = graph.product("amplified_cdna", "amplified three-barcode cDNA",
                              MaterialKind.MOLECULAR,
                              state=barcoded_first_strand(protocol, 3))
    graph.react("cdna_pcr", "Amplify captured template-switched cDNA", StepKind.PCR,
                ((switched, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    barcoded_first_strand(protocol, 3),
                    reason="The available source record does not establish both primer-binding scenes."))
    return amplified
