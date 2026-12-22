"""Molecular construct model for PETRI-seq (Blattman et al., 2020)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

UMI_FEATURE = feature("umi", "umi", "random")
I5_FEATURE = feature("sample_index_i5", "sample_index", "fixed")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    if name == "UMI": kw.setdefault("feature", UMI_FEATURE)
    elif name == "i5 index": kw.setdefault("feature", I5_FEATURE)
    elif name == "i7 index read": kw.setdefault("feature", I7_FEATURE)
    return Segment(name=name, top=top, tag=tag, **kw)


R1_PREFIX = "GCCAGA"
R2_PREFIX = "GCTTCGC"
R2_SUFFIX = "CCTCCTAC"
R3_PREFIX = "AGAATACACGACGCTCTTCCGATCT"
R3_SUFFIX = "GGTCCTTG"
LINKER_R2 = "STCTGGCGTAGGAGGW"
LINKER_R3 = "GCGAAGCCAAGGACCW"
# Members 1 and 2 of the three 96-well oligo sets in Supplementary Table 3.
R1_MEMBERS = tuple(R1_PREFIX + bc + "N" * 6 for bc in ("CAGAGAA", "CCAGGAA"))
R2_MEMBERS = tuple(R2_PREFIX + bc + R2_SUFFIX for bc in ("GACCTTA", "AGAGTGA"))
R3_MEMBERS = tuple(R3_PREFIX + "N" * 7 + bc + R3_SUFFIX
                   for bc in ("GTGTGAA", "TTGGTGA"))
I5_OLIGO_INDEX = il.NEBNEXT_I5_SET1["i501"]
I7_OLIGO_INDEX = "TAAGGCGA"
I7_INDEX_READ = "TCGCCTTA"
# The paper names the kits only (NEB E7600 i50x, Nextera Index Kit v2 Set A N70x).
# Standard vendor sequences, inferred, with example members i501 and N701.
I5_PRIMER = il.nebnext_i5_primer(I5_OLIGO_INDEX)
I7_PRIMER = nx.n7xx_primer(I7_OLIGO_INDEX)
I5_PCR = PCRPrimer("NEB i501 primer", I5_PRIMER, anneal_nt=21, inferred=True)
I7_PCR = PCRPrimer("Nextera N701 primer", I7_PRIMER, anneal_nt=len(nx.S7), inferred=True)


def barcode(name: str) -> Segment:
    round_name = name.replace("barcode ", "round ")
    return seg(name, "B" * 7, "cbc", placeholder=True,
               feature=feature(name.replace(" ", "_"), "cell_barcode", "combinatorial",
                               group="cell_barcode", part=round_name))


def round1_primer() -> list[Segment]:
    return [seg("round-1 constant", R1_PREFIX), barcode("barcode 1"),
            seg("random hexamer", "N" * 6, placeholder=True)]


def round2_oligo() -> list[Segment]:
    return [seg("round-2 constant", R2_PREFIX), barcode("barcode 2"),
            seg("round-2 junction", R2_SUFFIX)]


def round3_oligo() -> list[Segment]:
    return [seg("round-3 library handle", R3_PREFIX, "r1"),
            seg("UMI", "N" * 7, "umi", placeholder=True), barcode("barcode 3"),
            seg("round-3 junction", R3_SUFFIX)]


def after_round1(insert_nt: int = 28) -> Construct:
    return Construct([*round1_primer(), seg("cDNA", "X" * insert_nt, placeholder=True)],
                     name="PETRI-seq after RT barcode")


def after_round2(insert_nt: int = 28) -> Construct:
    return Construct([*round2_oligo(), *after_round1(insert_nt)],
                     name="PETRI-seq after second barcode")


def after_round3(insert_nt: int = 28) -> Construct:
    return Construct([*round3_oligo(), *after_round2(insert_nt)],
                     name="PETRI-seq after third barcode")


def splint_geometry(round_no: int) -> AdapterLigationGeometry:
    linker = LINKER_R2 if round_no == 2 else LINKER_R3
    old_head = R1_MEMBERS[0][:len(R1_PREFIX) + 1] if round_no == 2 else R2_PREFIX
    incoming = R2_MEMBERS if round_no == 2 else R3_MEMBERS
    new_tail = incoming[0][-(len(linker) - len(old_head)):]
    old_name = f"round-{round_no - 1} phosphorylated head"
    new_name = f"round-{round_no} incoming 3-prime end"
    sc = Scene()
    sc.strand("splint", [seg("old-side splint", linker[:len(old_head)], placeholder=True),
                         seg("new-side splint", linker[len(old_head):], placeholder=True)],
              label=f"round-{round_no} linker")
    sc.anneal("old barcode oligo", [seg(old_name, old_head)],
              to="splint", pair=(old_name, "old-side splint"),
              label="retained 5′-phosphorylated oligo", mod5="p")
    sc.anneal("incoming barcode oligo", [seg(new_name, new_tail)],
              to="splint", pair=(new_name, "new-side splint"),
              label="incoming 3′-OH oligo")
    if sc.strands["old barcode oligo"].end() != sc.strands["incoming barcode oligo"].col:
        raise ValueError(f"round-{round_no} linker must place both termini at the nick")
    sc.ligation_end("old barcode oligo", old_name, kind="splinted", polarity="5-prime",
                    owner="substrate", text="Retained cDNA 5′ phosphate")
    sc.ligation_end("incoming barcode oligo", new_name, kind="splinted", polarity="3-prime",
                    owner="adapter", text="Incoming barcode 3′ hydroxyl")
    return AdapterLigationGeometry.known(
        "splinted", sc,
        statement=f"The printed round-{round_no} linker pairs with {len(old_head)} bases "
                  f"of the retained end and {len(new_tail)} bases of the incoming end.")


def first_strand_view(cdna: Construct, *, phosphorylated: bool) -> Scene:
    scene = Scene()
    scene.strand("retained first strand", cdna.segments,
                 label="Barcoded first-strand cDNA", mod5="p" if phosphorylated else "")
    return scene


SEQ_PRIMERS = tuple([sp.TRUSEQ["R1"], sp.NEXTERA["I1"],
                     sp.TRUSEQ["I2"], sp.NEXTERA["R2"]])


def final_library(insert_nt: int = 28) -> Construct:
    """Selected round-3-handle/s7 product after mixed NEB-i5/Nextera-i7 PCR."""
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("i5 index", I5_OLIGO_INDEX, "cbc"),
        seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
        seg("UMI", "N" * 7, "umi", placeholder=True), barcode("barcode 3"),
        seg("round-3 junction", R3_SUFFIX), seg("round-2 constant", R2_PREFIX),
        barcode("barcode 2"), seg("round-2 junction", R2_SUFFIX),
        seg("round-1 constant", R1_PREFIX), barcode("barcode 1"),
        seg("random-hexamer-derived bases", "N" * 6, placeholder=True),
        seg("cDNA", "X" * insert_nt, placeholder=True),
        seg("mosaic end reverse complement", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 index read", I7_INDEX_READ, "cbc"),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="PETRI-seq sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final PETRI-seq construct: " + "; ".join(problems))
    return lib


def gap_filled(insert_nt: int = 28) -> Construct:
    """Barcode-end Tn5 fragment after the initial 72 °C gap-fill extension (inferred)."""
    return Construct([*after_round3(insert_nt).segments,
                      seg("mosaic end reverse complement", nx.ME_RC, "me", inferred=True),
                      seg("s7 reverse complement", nx.S7_RC, "s7", inferred=True)],
                     name="gap-filled barcode-end fragment")


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def read1_layout() -> list[tuple[str, str]]:
    spans=sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 1":58})
    by_start={x.cycle_start:(x.cycles,x.feature.label+(
              f" ({x.feature.part})" if x.feature.part else "")) for x in spans}
    return [by_start[1],by_start[8], ("15–29", "round-3/round-2 junction"),
            by_start[30], ("37–50", "round-2/round-1 junction"), by_start[51],
            ("58", "first random-hexamer-derived base")]


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/s41564-020-0729-6"
    graph = ProtocolGraph("PETRI-seq", authority=source)
    first = after_round1()
    second = after_round2()
    third = after_round3()
    first_view = first_strand_view(first, phosphorylated=True)
    second_view = first_strand_view(second, phosphorylated=True)
    third_view = first_strand_view(third, phosphorylated=False)
    cells = graph.input("cells", "fixed, permeabilized E. coli MG1655 cells",
                        MaterialKind.BIOLOGICAL, primary=True)
    r1 = graph.input("round1_primers", "round-1 barcoded random-hexamer RT primers",
                     MaterialKind.OLIGO, state=tuple(R1_MEMBERS), source=source + "; Supplementary Table 3")
    rt = graph.input("reverse_transcriptase", "reverse transcriptase",
                     MaterialKind.CATALYST)
    well1 = graph.product("round1_well_a", "representative round-1 well A cells",
                          MaterialKind.BIOLOGICAL)
    well2 = graph.product("round1_well_b", "representative round-1 well B cells",
                          MaterialKind.BIOLOGICAL)
    graph.react("round1_split", "Split fixed cells across round-1 RT wells",
                StepKind.SPLIT, ((cells, InputRole.TEMPLATE),), (well1, well2))
    cdna1 = graph.product("round1_cdna_a", "round-1-barcoded cDNA from well A",
                          MaterialKind.MOLECULAR, state=first_view)
    cdna2 = graph.product("round1_cdna_b", "round-1-barcoded cDNA from well B",
                          MaterialKind.MOLECULAR, state=first_view)
    graph.react("round1_rt_a", "Reverse-transcribe with round-1 barcode set A",
                StepKind.REVERSE_TRANSCRIPTION,
                ((well1, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna1,))
    graph.react("round1_rt_b", "Reverse-transcribe with round-1 barcode set B",
                StepKind.REVERSE_TRANSCRIPTION,
                ((well2, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna2,))
    pooled1 = graph.product("round1_pool", "pooled round-1-barcoded cells",
                            MaterialKind.MOLECULAR, state=first_view)
    graph.react("round1_pooling", "Pool round-1 wells", StepKind.POOL,
                ((cdna1, InputRole.TEMPLATE), (cdna2, InputRole.TEMPLATE)), (pooled1,))

    r2 = graph.input("round2_oligos", "round-2 barcode oligos",
                     MaterialKind.ADAPTER, state=tuple(R2_MEMBERS), source=source + "; Supplementary Table 3")
    linker2 = graph.input("round2_linker", "round-2 splint linker",
                          MaterialKind.OLIGO, state=LINKER_R2, source=source + "; Supplementary Table 2")
    ligase = graph.input("ligase", "DNA ligase", MaterialKind.CATALYST)
    r2a = graph.product("round2_well_a", "representative round-2 well A cells",
                        MaterialKind.MOLECULAR, state=first_view)
    r2b = graph.product("round2_well_b", "representative round-2 well B cells",
                        MaterialKind.MOLECULAR, state=first_view)
    graph.react("round2_split", "Redistribute cells across round-2 ligation wells",
                StepKind.SPLIT, ((pooled1, InputRole.TEMPLATE),), (r2a, r2b))
    lig2a = graph.product("round2_product_a", "round-2-ligated cells from well A",
                          MaterialKind.MOLECULAR, state=second_view)
    lig2b = graph.product("round2_product_b", "round-2-ligated cells from well B",
                          MaterialKind.MOLECULAR, state=second_view)
    for suffix, substrate, output in (("a", r2a, lig2a), ("b", r2b, lig2b)):
        graph.react("round2_ligation_" + suffix,
                    "Splint-ligate the round-2 barcode in representative well " + suffix.upper(),
                    StepKind.LIGATION,
                    ((substrate, InputRole.TEMPLATE), (r2, InputRole.STRUCTURAL),
                     (linker2, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                    (output,), geometry=splint_geometry(2))
    pooled2 = graph.product("round2_pool", "pooled two-barcode cells",
                            MaterialKind.MOLECULAR, state=second_view)
    graph.react("round2_pooling", "Pool round-2 wells", StepKind.POOL,
                ((lig2a, InputRole.TEMPLATE), (lig2b, InputRole.TEMPLATE)), (pooled2,))

    r3 = graph.input("round3_oligos", "round-3 UMI/barcode oligos",
                     MaterialKind.ADAPTER, state=tuple(R3_MEMBERS), source=source + "; Supplementary Table 3")
    linker3 = graph.input("round3_linker", "round-3 splint linker",
                          MaterialKind.OLIGO, state=LINKER_R3, source=source + "; Supplementary Table 2")
    r3a = graph.product("round3_well_a", "representative round-3 well A cells",
                        MaterialKind.MOLECULAR, state=second_view)
    r3b = graph.product("round3_well_b", "representative round-3 well B cells",
                        MaterialKind.MOLECULAR, state=second_view)
    graph.react("round3_split", "Redistribute cells across round-3 ligation wells",
                StepKind.SPLIT, ((pooled2, InputRole.TEMPLATE),), (r3a, r3b))
    lig3a = graph.product("round3_product_a", "round-3-ligated cells from well A",
                          MaterialKind.MOLECULAR, state=third_view)
    lig3b = graph.product("round3_product_b", "round-3-ligated cells from well B",
                          MaterialKind.MOLECULAR, state=third_view)
    for suffix, substrate, output in (("a", r3a, lig3a), ("b", r3b, lig3b)):
        graph.react("round3_ligation_" + suffix,
                    "Splint-ligate the round-3 UMI/barcode in representative well " + suffix.upper(),
                    StepKind.LIGATION,
                    ((substrate, InputRole.TEMPLATE), (r3, InputRole.STRUCTURAL),
                     (linker3, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                    (output,), geometry=splint_geometry(3))
    pooled3 = graph.product("round3_pool", "pooled three-barcode cDNA",
                            MaterialKind.MOLECULAR, state=third_view)
    graph.react("round3_pooling", "Pool round-3 wells", StepKind.POOL,
                ((lig3a, InputRole.TEMPLATE), (lig3b, InputRole.TEMPLATE)), (pooled3,))
    proteinase = graph.input("proteinase_k", "proteinase K lysis,55°C for1h; recovery summarized", MaterialKind.CATALYST)
    recovered = graph.product("recovered_cdna", "cDNA recovered after barcoded-cell lysis",
                              MaterialKind.MOLECULAR, state=third_view)
    graph.react("lyse_barcoded_cells", "Lyse pooled barcoded cells and recover cDNA", StepKind.DEPROTEINIZATION,
                ((pooled3, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)), (recovered,))
    second_pol = graph.input("second_strand_polymerase", "second-strand polymerase",
                             MaterialKind.CATALYST)
    duplex = graph.product("double_stranded_cdna", "double-stranded barcoded cDNA",
                           MaterialKind.MOLECULAR,
                           state=Scene.duplex(third.segments, label="Barcoded cDNA duplex"))
    graph.react("second_strand", "Synthesize the second cDNA strand",
                StepKind.EXTENSION,
                ((recovered, InputRole.TEMPLATE), (second_pol, InputRole.CATALYST)),
                (duplex,))
    transposome = graph.input("transposome", "Nextera transposome",
                              MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    precursor = Scene()
    precursor.strand("selected cDNA", third.segments,
                     label="Retained barcode end and cDNA interval of a selected fragment")
    precursor.strand("transfer arm", [seg("N7 transfer arm", nx.ADAPTOR_S7, "s7")],
                     label="Transferred arm joined to the opposite strand; gap filled before PCR")
    precursor.note("selected cDNA", "Other tagmented classes remain in the reaction.")
    tagged = graph.product("tagmented_cdna", "Tagmented barcoded cDNA mixture",
                           MaterialKind.MOLECULAR, state=precursor, inferred=True)
    graph.react("tagment", "Tagment double-stranded cDNA", StepKind.TAGMENTATION,
                ((duplex, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,))
    stop = graph.input("tagmentation_stop", "Nextera XT Neutralize Tagment Buffer",
                       MaterialKind.CONDITION, source=source)
    stopped = graph.product("stopped_tagmentation", "Neutralized tagmentation mixture",
                            MaterialKind.MOLECULAR, state=precursor)
    graph.react("stop_tagmentation", "Neutralize tagmentation before adding the PCR mix",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), source=source)
    vendor = ("standard vendor sequence, inferred; the paper names NEB E7600 i50x and "
              "Nextera Index Kit v2 Set A N70x without printing them; example member ")
    i5 = graph.input("i5_primer", "NEB i50x PCR primer (P5, i5 index, TruSeq Read 1)",
                     MaterialKind.OLIGO, state=I5_PRIMER, inferred=True,
                     source=source + "; " + vendor + "i501")
    i7 = graph.input("i7_primer", "Nextera N7xx PCR primer (P7, i7 index, s7)",
                     MaterialKind.OLIGO, state=I7_PRIMER, inferred=True,
                     source=source + "; " + vendor + "N701")
    polymerase = graph.input("pcr_polymerase", "Nextera PCR Master Mix", MaterialKind.CATALYST)
    reagents = ((i5, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
                (polymerase, InputRole.CATALYST))
    filled = gap_filled()
    gapfilled = graph.product("gap_filled", "Gap-filled barcode-end fragment",
                              MaterialKind.MOLECULAR,
                              state=Scene.duplex(list(filled), label="gap-filled fragment"),
                              inferred=True,
                              source=source + "; standard Nextera XT initial extension, inferred")
    graph.react("gap_fill", "Extend the recessed 3′ end across the transferred Tn5 arm",
                StepKind.EXTENSION, ((stopped, InputRole.TEMPLATE),
                                     (polymerase, InputRole.CATALYST)), (gapfilled,))
    final = final_library()
    first_pcr = graph.product("first_pcr_products", "Mixture after the first eight cycles",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("selective_pcr", "Select round-3-handle/Tn5 fragments in the first eight cycles",
                StepKind.PCR, ((gapfilled, InputRole.TEMPLATE), *reagents), (first_pcr,),
                geometry=PCRGeometry.exact(
                    filled, I5_PCR, I7_PCR,
                    statement="INFERRED — NEB i501 pairs with 21 bases of the round-3 handle; "
                              "Nextera N701 pairs with the s7 complement added by gap filling."))
    assay = graph.product("qpcr_aliquot", "Aliquot withdrawn for qPCR", MaterialKind.QC,
                          state=first_pcr.state)
    retained = graph.product("retained_pcr", "Remaining library PCR mixture",
                             MaterialKind.MOLECULAR, state=first_pcr.state)
    graph.react("allocate_qpcr", "Withdraw a qPCR aliquot after eight cycles",
                StepKind.SPLIT, ((first_pcr, InputRole.TEMPLATE),), (assay, retained),
                changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(assay.id, Disposition.QC, "Monitored separately to guide production cycling."))
    amplified = graph.product("amplified_library", "Indexed library mixture after cycling",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("continue_pcr", "Continue cycling the retained production reaction",
                StepKind.PCR, ((retained, InputRole.TEMPLATE), *reagents), (amplified,),
                geometry=PCRGeometry.exact(
                    final, I5_PCR, I7_PCR,
                    statement="INFERRED — both example primers pair fully with the "
                              "first-round daughter ends."),
                source=source)
    selection = graph.input("final_ampure", "AMPure XP for the amplified library",
                            MaterialKind.SELECTION, source=source)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final)
    excluded = graph.product("final_ampure_excluded", "Excluded bead cleanup fraction", MaterialKind.WASTE)
    graph.react("final_cleanup", "Recover the amplified library with AMPure XP",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (library, excluded), source=source)
    graph.discard(excluded, "Outside the retained library eluate.")
    graph.sequence(library, SequencingPlan(
        library=final, primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
        read_lengths={"Read 1": 58, "Index 1 (i7)": 8,
                      "Index 2 (i5)": 8, "Read 2": 17},
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "demultiplex", "Read 2": "include"}))
    graph.declare_reviewed_scope(("proteinase_k", "lyse_barcoded_cells",
        "cells", "round1_primers", "reverse_transcriptase", "round1_split",
        "round1_rt_a", "round1_rt_b", "round1_pooling", "round2_oligos",
        "round2_linker", "ligase", "round2_split", "round2_ligation_a",
        "round2_ligation_b", "round2_pooling", "round3_oligos", "round3_linker",
        "round3_split", "round3_ligation_a", "round3_ligation_b", "round3_pooling",
        "second_strand_polymerase", "second_strand", "transposome", "tn5",
        "tagment", "tagmentation_stop", "stop_tagmentation", "gap_fill", "gap_filled", "i5_primer", "i7_primer", "pcr_polymerase", "selective_pcr",
        "allocate_qpcr", "continue_pcr", "final_ampure", "final_cleanup", "library"), source)
    graph.annotate(SourceDiscrepancy(
        target="round1_rt_a", title="SB5/SB6 qPCR-pair table labels",
        claims=(
            SourceClaim("Blattman et al. Supplementary Table 2, SB5/SB6 descriptions",
                        "Each oligo's pairing description names itself ('with SB5' / 'with SB6')."),
            SourceClaim("Blattman et al. Methods, qPCR quality-control pair",
                        "SB5 and SB6 are used together as the qPCR pair.")),
        model_choice="The schematic's sequenced construct does not include this quality-control PCR; SB5 and SB6 are treated as a pair in the source notes.",
        evidence="The Methods explicitly name the pair used for genomic DNA and random-hexamer cDNA checks.",
        uncertainty="The supplementary table has no formal corrected version in the sources reviewed.",
        slot=AnnotationSlot.INTRO))
    return graph.require_publishable()
