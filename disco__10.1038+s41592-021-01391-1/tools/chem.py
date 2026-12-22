"""Protocol-owned source, molecular workflow and reaction graph for DisCo.

The EPFL bench protocol defines the displayed reaction conditions. The named
bead and sequencing primer support the inferred SeqB capture interval. The
cited Tn5 and Nextera sources support the tagmented end and indexed product.
"""
from dataclasses import replace

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import nextera as nx
import rt
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import chain, molecule, role
from extended_protocols import Definition
import seqprimers as sp
from tagmentation import loaded_tn5_adapter

DEFINITION = Definition('DisCo', '10.1038/s41592-021-01391-1', 'Bues et al., Nature Methods (2022)', 'Machine vision and multilayer valves deterministically co-encapsulate one low-input cell and one mRNA-capture bead; captured RNA is reverse-transcribed with template switching on barcoded beads, amplified by SMART PCR and tagmented into a 3′ RNA-seq library.', 'Read 1 (custom Drop-seq SeqB primer, 20 cycles) reports the bead-derived cell barcode and UMI; Read 2 (50 cycles) reports cDNA from the Tn5 end.', '01_disco.html')

AUTHOR_PROTOCOL = ("Bues, Biocanin, Pezoldt et al., DisCo step-by-step laboratory protocol "
                   "(EPFL Deplancke lab, PDF 14 Sep 2021; "
                   "https://www.epfl.ch/labs/deplanckelab/wp-content/uploads/2021/09/DisCo_protocol.pdf)")

# --- Oligos as printed in the author protocol, p. 2 "Required primers" ---------------
# Source transcriptions, kept with their written modifications.
TSO_AS_WRITTEN = "AAGCAGTGGTATCAACGCAGAGTGAATrGrGrG"
PUBLISHED_METHODS = "Bues et al. 2022, author-accepted Supplementary Methods, Material and reagent list items 3, 5 and 7"
SMART_PCR_AS_WRITTEN = "AAGCAGTGGTATCAACGCAGAGT"
P5_SMART_AS_WRITTEN = "AATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGT*A*C"
SEQB_AS_WRITTEN = "GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC"

# Decomposition into canonical parts (computed and checked below, never retyped
# into a sequence column).
SPACER = "GCCTGTCCGCGG"          # between P5 and the SMART handle in P5 SMART PCR / SeqB
PRIMER_3P = "AC"                 # 3'-terminal bases of P5 SMART PCR (written *A*C) and SeqB
TSO_LINKER = "GAAT"


def _letters(written: str) -> str:
    return written.replace("r", "").replace("*", "")


def _decompose() -> None:
    """Fail construction if the printed oligos do not decompose as modelled."""
    expected = {
        "TSO": (TSO_AS_WRITTEN, rt.SMART_HANDLE + TSO_LINKER + "GGG"),
        "SMART PCR": (SMART_PCR_AS_WRITTEN, rt.SMART_HANDLE),
        "P5 SMART PCR": (P5_SMART_AS_WRITTEN, il.P5 + SPACER + rt.SMART_HANDLE + PRIMER_3P),
        "SeqB": (SEQB_AS_WRITTEN, SPACER + rt.SMART_HANDLE + PRIMER_3P),
    }
    for name, (written, parts) in expected.items():
        if _letters(written) != parts:
            raise ValueError(f"{name} printed sequence does not decompose as modelled")


_decompose()

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "random")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")
BEAD_SOURCE = "Macosko et al. 2015, supplement Table S6 (Barcoded Bead SeqB and Read1CustomSeqB)"
TAGMENT_SOURCE = "DisCo bench protocol, Tagmentation and enrichment PCR; Picelli et al. 2014, Transposome assembly in solution"
INDEX_SOURCE = "Buenrostro et al. 2013, Supplementary Table 1, Ad2 indexing-primer family"
AD2_BINDING = "GTCTCGTGGGCTCGGAGATGT"


def bead_primer() -> Construct:
    return Construct([
        Segment("bead SMART handle", rt.SMART_HANDLE, "tso", inferred=True),
        Segment("SeqB bead constant", PRIMER_3P, inferred=True),
        Segment("cell barcode", "N" * 12, "cbc", placeholder=True, feature=CELL_BARCODE, inferred=True),
        Segment("UMI", "N" * 8, "umi", placeholder=True, feature=UMI_FEATURE, inferred=True),
        Segment("bead poly(T)", "T" * 30, inferred=True),
    ], name="Capture oligo, SeqB bead interval")


def tso() -> Construct:
    return Construct([Segment("SMART handle", rt.SMART_HANDLE, "tso"),
                      Segment("GAAT", TSO_LINKER),
                      Segment("rGrGrG (RNA)", "GGG", "tso")], name="Template Switch Oligo")


def smart_pcr_primer() -> Construct:
    return Construct([Segment("SMART handle", rt.SMART_HANDLE, "tso")], name="SMART PCR primer")


def p5_smart_pcr() -> Construct:
    return Construct([Segment("P5", il.P5, "p5"), Segment("spacer", SPACER, "r1"),
                      Segment("SMART handle", rt.SMART_HANDLE, "tso"),
                      Segment("A*C (two phosphorothioates)", PRIMER_3P)],
                     name="P5 SMART PCR")



def first_smart_extension() -> PrimerExtension:
    template = Construct([
        *bead_primer(),
        Segment("antisense cDNA", "X" * 48, placeholder=True),
        Segment("copied TSO junction", revcomp(TSO_LINKER + "GGG"), "tso", inferred=True),
        Segment("copied SMART handle", revcomp(SMART_PCR_AS_WRITTEN), "tso"),
    ], name="Bead-bound template-switched cDNA")
    return PrimerExtension(
        template, smart_pcr_primer(), len(SMART_PCR_AS_WRITTEN),
        "The printed SMART primer pairs to the copied TSO handle on the bead-bound first strand.")


FIRST_SMART_COPY = first_smart_extension()
SECOND_SMART_COPY = PrimerExtension(
    FIRST_SMART_COPY.product(), smart_pcr_primer(), len(SMART_PCR_AS_WRITTEN),
    "The inferred bead-side SeqB handle gives the first daughter a reciprocal SMART contact.",
)


def ad2_primer() -> Construct:
    return Construct([
        Segment("P7", il.P7, "p7"),
        Segment("i7 sample index", "N" * 8, "cbc", placeholder=True, feature=I7_FEATURE),
        Segment("Ad2 annealing arm", AD2_BINDING, "s7"),
    ], name="Buenrostro Ad2 family (index member unknown)")


def transferred_adapter() -> list[Segment]:
    return [Segment("Nextera B arm", nx.S7, "s7", inferred=True),
            Segment("mosaic end", nx.ME, "me", inferred=True)]


def tagmented_and_filled(template: Scene) -> tuple[Scene, Construct]:
    """Follow the bead-end fragment at one representative staggered cut."""
    amplicon = template.strands["top"].segs
    insert = amplicon[len(bead_primer().segments)]
    if not insert.placeholder or len(insert) <= nx.TAGMENTATION_GAP:
        raise ValueError("The retained bead end must continue into the variable cDNA")
    prefix = [*amplicon[:len(bead_primer().segments)],
              Segment("retained cDNA", "X" * (len(insert) - nx.TAGMENTATION_GAP), placeholder=True)]
    stagger = Segment("staggered cDNA", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    adapter = transferred_adapter()
    bead_anchor = prefix[1].name
    scene = Scene()
    scene.strand("bead strand", prefix, label="Bead-derived strand with a recessed 3′ end")
    scene.anneal("tagged strand", [*adapter, *complement_segments([*prefix, stagger])],
                 to="bead strand", pair=(bead_anchor + "'", bead_anchor),
                 label="Tn5 transfers the Nextera B arm to the opposing DNA 5′ end")
    scene.anneal("ME partner", [Segment("ME complement", nx.ME_RC, "me")],
                 to="tagged strand", pair=("ME complement", "mosaic end"), mod5="p",
                 label="Separate mosaic-end partner")
    scene.same_line("bead strand", "ME partner", inner_ends=False)
    scene.footer("Nine bases separate the recessed 3′ end from the adapter partner", "bead strand")
    return scene, Construct([*prefix, stagger, *complement_segments(adapter)],
                            name="Bead-end strand after gap fill")


def indexed_product(filled: Scene) -> tuple[Construct, StrandPCRGeometry]:
    p5 = p5_smart_pcr()
    ad2 = ad2_primer()
    geometry = StrandPCRGeometry(filled, (
        PCRStrandContact("bottom", "carried_p5_smart_pcr", p5, len(rt.SMART_HANDLE + PRIMER_3P)),
        PCRStrandContact("top", "carried_i7_index_primer", ad2, len(AD2_BINDING)),
    ), "The SeqB bead contact and the Ad2 contact face into the filled cDNA from opposite ends.")
    forward, reverse = geometry.bindings()
    opposite = reverse.product()
    complete = PrimerExtension(opposite, p5, forward.anneal_nt, geometry.statement).product("Indexed DisCo bead-end library")
    reciprocal = PrimerExtension(forward.product(), ad2, reverse.anneal_nt, geometry.statement).product()
    if not PrimerExtension.matches_reference(reciprocal, Construct(complement_segments(complete.segments))):
        raise ValueError("The two DisCo PCR products disagree at the library boundaries")
    return complete, geometry


def smart_duplex() -> Scene:
    selected = SECOND_SMART_COPY.product()
    bead = bead_primer()
    copied_bead = Construct(selected.segments[:len(bead.segments)])
    if not PrimerExtension.matches_reference(copied_bead, bead):
        raise ValueError("The SMART duplex lost a bead-derived feature")
    names = [*(part.name for part in bead), "antisense cDNA", "TSO junction", "copied SMART handle"]
    parts = [replace(part, name=name) for part, name in zip(selected, names, strict=True)]
    return Scene.duplex(parts, label="SMART-amplified bead-derived cDNA")

SEQB = SPACER + rt.SMART_HANDLE + PRIMER_3P


def seq_primers():
    return (sp.custom("Read 1", "Custom Drop-seq SeqB sequencing primer", SEQB,
                      AUTHOR_PROTOCOL + ", p. 2 and Sequencing Strategy"),
            sp.NEXTERA["R2"], sp.NEXTERA["I1"])


READ_LENGTHS = {"Read 1": 20, "Read 2": 50}


TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = (f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a> '
          f'. Displayed conditions follow the authors\' '
          f'<a href="https://www.epfl.ch/labs/deplanckelab/wp-content/uploads/2021/09/DisCo_protocol.pdf">'
          f'DisCo step-by-step laboratory protocol</a> (EPFL, Sep 2021).')
SUMMARY = (
    "The capture bead contributes the cell barcode and UMI. Tn5 transfer, gap fill and "
    "index PCR make the opposing library end."
)
CAVEAT = (
    "The pictured bench preparation uses the SeqB-compatible interpretation of the named "
    "ChemGenes bead. The companion journal recipe uses 0.6× CleanPCR for the final cleanup. "
    "The bench preparation uses 0.7× AMPure."
)
SEQUENCING_UNAVAILABLE = (
    "The selected barcode, Ad2 index member and Index 1 acquisition remain unassigned. "
    "The Read 2 and Index 1 footprints show compatible sites on the reconstructed Nextera end."
)


def oligos():
    def row(name, written, note):
        return f"<b>{name}</b>: 5′-{written}-3′ <small>({note})</small>"
    return (
        row("Template Switch Oligo", TSO_AS_WRITTEN, "rGrGrG = three 3′ riboguanosines; 2.5 µM final in RT"),
        row("SMART PCR primer", SMART_PCR_AS_WRITTEN, "cDNA amplification"),
        row("P5 SMART PCR", P5_SMART_AS_WRITTEN, "* = phosphorothioate; library PCR"),
        row("Custom Drop-seq SeqB sequencing primer", SEQB_AS_WRITTEN, "Read 1"),
        row("Tn5 Nextera B transferred strand", nx.ADAPTOR_S7, "Picelli et al., transposome assembly"),
        row("Tn5 mosaic-end partner", "[5′ phosphate]" + nx.ME_RC, "Picelli et al., transposome assembly"),
        row("Ad2 index-primer family", il.P7 + "NNNNNNNN" + AD2_BINDING,
            "Buenrostro et al., Supplementary Table 1. N8 is the variable printed index."),

    )


def workflow():
    return chain(molecule("low-input cell suspension and mRNA-capture beads", (role("single cells"), role("barcoded capture bead"))), (
        ("Machine-vision position exactly one cell and one bead at separate valves",
         molecule("deterministically paired cell and bead", (role("one cell"), role("one bead"))),
         "Active positioning replaces Poisson co-loading for low-input samples."),
        ("Co-eject the pair into one lysis droplet and route it to the sample outlet",
         molecule("occupied DisCo droplet", (role("lysed cell RNA"), role("bead oligo(dT)"))),
         "Droplets are collected under stuffer droplets and transferred to the bead-capture chip."),
        ("RT with template switching on the captured beads, Exo I, SMART PCR",
         molecule("amplified full-length cDNA", (role("SMART handle"), role("cell barcode"), role("UMI"),
                                                 role("poly(T)"), role("cDNA"), role("SMART handle"))),
         "Maxima H− RT with the TSO; Exonuclease I; SMART PCR on eluted beads."),
        ("Tagment with p7|ME-loaded Tn5 and amplify with P5 SMART PCR + i7 index primer",
         molecule("DisCo bead-end library", (role("indexed bead-end cDNA"),)),
         "Only bead-end fragments carry the SMART handle followed by AC at the P5 side."),
    ))


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    article = f"{d.citation}; doi:{d.doi}"
    proto = AUTHOR_PROTOCOL
    graph = ProtocolGraph(d.title, authority=article)
    scope: dict[str, str] = {}

    def from_protocol(*ids):
        for x in ids:
            scope["src_" + x] = x

    inputs = graph.input(
        "cells_and_beads", "low-input cells and barcoded mRNA-capture beads in lysis buffer",
        MaterialKind.BIOLOGICAL,
        state=molecule("low-input suspension and capture beads", (
            role("single cells"), role("barcoded capture bead"))), primary=True, source=proto)
    positioning = graph.input("vision_positioning", "machine-vision valve positioning condition",
                              MaterialKind.CONDITION)
    paired = graph.product("paired_cell_bead", "deterministically paired cell and bead",
                           MaterialKind.MOLECULAR,
                           state=molecule("deterministically paired cell and bead", (
                               role("one cell"), role("one bead"))))
    rejected = graph.product("positioning_rejects", "empty or mis-paired valve events",
                             MaterialKind.WASTE)
    graph.react("position_pair", "Position exactly one cell and one bead",
                StepKind.PARTITION,
                ((inputs, InputRole.TEMPLATE), (positioning, InputRole.CONDITION)),
                (paired, rejected))
    graph.discard(rejected, "fails deterministic one-cell/one-bead positioning")
    droplet_condition = graph.input("droplet_condition", "co-ejection and droplet-sorting condition",
                                    MaterialKind.CONDITION)
    occupied = graph.product("occupied_droplet", "occupied DisCo droplet with lysed cell RNA",
                             MaterialKind.MOLECULAR,
                             state=molecule("occupied DisCo droplet", (
                                 role("lysed cell RNA"), role("bead oligo(dT)"))))
    failed_droplets = graph.product("failed_droplets", "droplets routed to the waste outlet",
                                    MaterialKind.WASTE)
    graph.react("make_droplet", "Co-eject the pair and sort the droplet to the sample outlet",
                StepKind.PARTITION,
                ((paired, InputRole.TEMPLATE), (droplet_condition, InputRole.CONDITION)),
                (occupied, failed_droplets))
    graph.discard(failed_droplets, "does not reach the sample outlet")
    scope.update({"src_cells_and_beads": "cells_and_beads",
                  "src_vision_positioning": "vision_positioning",
                  "src_position_pair": "position_pair",
                  "src_droplet_condition": "droplet_condition",
                  "src_make_droplet": "make_droplet"})

    # Bead capture chip: droplets transferred, beads retained on pillars, washed.
    cp_chip = graph.input("cp_chip_wash", "bead-capture (cp) chip pillars; 2x 6X SSC and 1x RT-buffer washes",
                          MaterialKind.SELECTION, source=proto)
    captured = graph.product("captured_beads", "beads with hybridized poly(A) RNA retained on the cp-chip",
                             MaterialKind.MOLECULAR, source=proto,
                             state=molecule("captured beads", (role("bead oligo(dT)"), role("poly(A) RNA"))))
    emulsion_waste = graph.product("emulsion_waste", "oil, stuffer droplets and wash flow-through",
                                   MaterialKind.WASTE, source=proto)
    graph.react("capture_beads", "Recover beads on the cp-chip and wash (6X SSC, RT buffer)",
                StepKind.CLEANUP,
                ((occupied, InputRole.TEMPLATE), (cp_chip, InputRole.SELECTION)),
                (captured, emulsion_waste), source=proto)
    graph.discard(emulsion_waste, "flows through the bead-capture chip")

    bead_oligo = graph.input("bead_oligo_dt", "SeqB-compatible capture oligo interval, inferred for the named bead",
                             MaterialKind.OLIGO, source=PUBLISHED_METHODS + "; " + BEAD_SOURCE,
                             state=bead_primer(), inferred=True)
    rtase = graph.input("maxima_h", "Maxima H− reverse transcriptase (Maxima 5x RT buffer, Ficoll PM-400, dNTPs, RNase inhibitor)",
                        MaterialKind.CATALYST, source=proto)
    first = graph.product("first_strand", "bead-bound first-strand cDNA with 3′ non-templated C overhang",
                          MaterialKind.MOLECULAR, source=proto, inferred=True,
                          state=Construct([*FIRST_SMART_COPY.template.segments[:-2],
                                           Segment("added cytosines", "CCC", inferred=True)],
                                          name="Bead-derived first-strand cDNA"))
    graph.react("rt", "Reverse-transcribe on the cp-chip, 42 °C 90 min",
                StepKind.REVERSE_TRANSCRIPTION,
                ((captured, InputRole.TEMPLATE), (bead_oligo, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (first,), source=proto,
                reason="RT mix contains the TSO; the C-overhang intermediate is the standard template-switching inference, not printed.")
    tso_in = graph.input("tso", "Template Switch Oligo (rGrGrG)", MaterialKind.OLIGO,
                         state=tso(), source=proto + ", p. 2")
    switched = graph.product("switched_cdna", "bead-bound cDNA ending in the copied TSO",
                             MaterialKind.MOLECULAR, source=proto,
                             state=molecule("template-switched cDNA", tuple(FIRST_SMART_COPY.template)),
                             chemical_state=FIRST_SMART_COPY.template)
    graph.react("template_switch", "Template switch onto the TSO (same RT reaction)",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso_in, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (switched,), source=proto)
    rt_wash = graph.input("rt_wash", "TE-SDS once, TE-TW twice, 10 mM Tris once", MaterialKind.CONDITION, source=proto)
    washed = graph.product("washed_beads", "washed beads carrying cDNA", MaterialKind.MOLECULAR,
                           state=switched.state, source=proto)
    rt_waste = graph.product("rt_waste", "RT mix including free TSO, RNA and enzyme", MaterialKind.WASTE, source=proto)
    graph.react("rt_wash_step", "Wash beads on chip after RT", StepKind.CLEANUP,
                ((switched, InputRole.TEMPLATE), (rt_wash, InputRole.CONDITION)), (washed, rt_waste), source=proto)
    graph.discard(rt_waste, "washed off the cp-chip")

    exo = graph.input("exo_i", "Exonuclease I (10X Exo I buffer), 37 °C 45 min", MaterialKind.CATALYST, source=proto)
    exo_beads = graph.product("exo_beads", "beads with cDNA after Exo I", MaterialKind.MOLECULAR,
                              state=switched.state, source=proto)
    digested = graph.product("exo_digest", "nucleotides from unextended single-stranded bead oligos (expected Exo I substrate; purpose not stated in protocol)",
                             MaterialKind.WASTE, source=proto, inferred=True)
    graph.react("exo_digest_step", "Exonuclease I treatment on chip", StepKind.DIGESTION,
                ((washed, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (exo_beads, digested), source=proto)
    graph.discard(digested, "removed by the TE-SDS / 2x TE-TW / water washes that follow Exo I on the chip")
    elution = graph.input("bead_elution", "TE-SDS, 2x TE-TW, water washes; elute beads from cp-chip with water; pellet",
                          MaterialKind.CONDITION, source=proto)
    eluted = graph.product("eluted_beads", "eluted cDNA beads in PCR tube", MaterialKind.MOLECULAR,
                           state=switched.state, chemical_state=FIRST_SMART_COPY.template, source=proto)
    exo_wash = graph.product("exo_wash", "Exo I mix and wash supernatant", MaterialKind.WASTE, source=proto)
    graph.react("elute", "Wash and elute beads from the cp-chip", StepKind.CLEANUP,
                ((exo_beads, InputRole.TEMPLATE), (elution, InputRole.CONDITION)), (eluted, exo_wash), source=proto)
    graph.discard(exo_wash, "supernatant removed before PCR")

    smart = graph.input("smart_pcr_primer", "SMART PCR primer", MaterialKind.OLIGO,
                        state=smart_pcr_primer(), source=proto + ", p. 2")
    kapa_rm = graph.input("kapa_readymix", "2x KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST, source=proto)
    pcr_water = graph.input("smart_pcr_water", "Water added to the 50 µL cDNA PCR preparation",
                            MaterialKind.CONDITION, source=proto)
    carried_smart = graph.product("carried_smart_primer", "SMART primer in the same reaction",
                                  MaterialKind.OLIGO, state=smart.state)
    carried_mix = graph.product("carried_smart_readymix", "Readymix in the same reaction",
                                MaterialKind.CATALYST)
    graph.declare_reviewed_scope((pcr_water.id,), proto + ", cDNA amplification")
    first_copy = FIRST_SMART_COPY.product("SMART-primed copy of bead-bound cDNA")
    smart_template = Scene()
    smart_template.strand("SMART daughter", list(first_copy), label=first_copy.name)
    first_pcr_copy = graph.product(
        "first_pcr_copy", "first SMART-primed strands in the cDNA PCR tube",
        MaterialKind.MOLECULAR, state=smart_template,
        chemical_state=first_copy, source=PUBLISHED_METHODS)
    original_beads = graph.product(
        "original_cdna_beads", "bead-bound original cDNA retained in the same PCR tube",
        MaterialKind.MOLECULAR, state=eluted.state, source=proto)
    graph.react("first_smart_copy", "First SMART extension within the cDNA PCR",
                StepKind.EXTENSION,
                ((eluted, InputRole.TEMPLATE), (smart, InputRole.STRUCTURAL),
                 (kapa_rm, InputRole.CATALYST), (pcr_water, InputRole.CONDITION)),
                (first_pcr_copy, original_beads, carried_smart, carried_mix),
                geometry=FIRST_SMART_COPY, source=PUBLISHED_METHODS)
    amplified_view = smart_duplex()
    amplified = graph.product("amplified_cdna", "SMART-amplified cDNA with beads",
                              MaterialKind.MOLECULAR, state=amplified_view, source=proto, inferred=True)
    graph.react("cdna_pcr", "Continue the same SMART PCR from the copied bead handle", StepKind.PCR,
                ((first_pcr_copy, InputRole.TEMPLATE), (original_beads, InputRole.TEMPLATE),
                 (carried_smart, InputRole.STRUCTURAL), (carried_mix, InputRole.CATALYST)),
                (amplified,), source=proto,
                geometry=StrandPCRGeometry(
                    smart_template,
                    (PCRStrandContact("SMART daughter", carried_smart.id,
                                      smart_pcr_primer(), len(SMART_PCR_AS_WRITTEN)),),
                    SECOND_SMART_COPY.statement, template_id=first_pcr_copy.id, symmetric_species=True))
    recovery_source = proto + ", cDNA amplification, steps 6–8"
    water = graph.input("bead_recovery_water", "Water for diluting the PCR before bead removal",
                        MaterialKind.CONDITION, source=recovery_source)
    diluted = graph.product("diluted_amplified_cdna", "PCR mixture diluted for bead removal",
                            MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("dilute_before_bead_removal", "Dilute the amplified PCR and carry the beads to centrifugation",
                StepKind.GENERIC, ((amplified, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=recovery_source)
    bead_removal = graph.input("bead_removal", "Centrifuge capture beads before transferring supernatant",
                               MaterialKind.CONDITION, source=recovery_source)
    soluble = graph.product("soluble_cdna", "bead-free amplified cDNA", MaterialKind.MOLECULAR,
                            state=amplified.state, source=recovery_source)
    spent_beads = graph.product("spent_beads", "capture beads retaining bead-bound strands",
                                 MaterialKind.WASTE, state=original_beads.state, source=recovery_source)
    graph.react("remove_beads", "Separate the PCR supernatant from the capture beads",
                StepKind.CLEANUP,
                ((diluted, InputRole.TEMPLATE), (bead_removal, InputRole.CONDITION)), (soluble, spent_beads),
                source=recovery_source)
    graph.discard(spent_beads, "Left behind when the supernatant is transferred.")
    graph.declare_reviewed_scope((water.id, "dilute_before_bead_removal"), recovery_source)
    ampure1 = graph.input("ampure_06x", "0.6x AMPure beads", MaterialKind.SELECTION, source=proto)
    cdna = graph.product("purified_cdna", "purified cDNA (Qubit)", MaterialKind.MOLECULAR,
                         state=soluble.state, source=proto)
    small1 = graph.product("small_cdna_waste", "fragments below ~200 bp and primers", MaterialKind.WASTE, source=proto)
    graph.react("cdna_cleanup", "0.6x AMPure cleanup", StepKind.CLEANUP,
                ((soluble, InputRole.TEMPLATE), (ampure1, InputRole.SELECTION)), (cdna, small1), source=proto)
    graph.discard(small1, "left in the 0.6x supernatant")

    tn5_adapter = graph.input(
        "tn5_p7_me", "Loaded Tn5 Nextera B adapter and mosaic-end partner",
        MaterialKind.ADAPTER, source=TAGMENT_SOURCE, inferred=True,
        state=loaded_tn5_adapter(transferred_adapter(), mosaic_end="mosaic end"))
    tn5 = graph.input("tn5", "In-house Tn5 in TAPS buffer", MaterialKind.CATALYST, source=TAGMENT_SOURCE)
    selected, filled = tagmented_and_filled(cdna.state)
    tagged = graph.product("tagmented", "Staggered bead-end cDNA fragment",
                           MaterialKind.MOLECULAR, source=TAGMENT_SOURCE, state=selected, inferred=True)
    other_fragments = graph.product("other_tagged_fragments", "Tagmented fragments without the bead-side SMART contact",
                                    MaterialKind.MOLECULAR, source=TAGMENT_SOURCE)
    graph.react("tagment", "Transfer the Nextera B arm onto the opposing 5′ end", StepKind.TAGMENTATION,
                ((cdna, InputRole.TEMPLATE), (tn5_adapter, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)),
                (tagged, other_fragments), source=TAGMENT_SOURCE,
                reason="The representative cut retains the bead-side contact required for the selected PCR product.")
    graph.mark_terminal(Terminal(other_fragments.id, Disposition.UNRESOLVED,
                                 "Their separate recovery and later molecular fates are unspecified."))
    sds = graph.input("sds_stop", "1.5 µL 0.2% SDS, RT 5 min", MaterialKind.CONDITION, source=proto)
    stopped = graph.product("tagmented_stopped", "SDS-stopped tagmentation", MaterialKind.MOLECULAR,
                            state=tagged.state, source=proto)
    graph.react("stop_tn5", "Stop tagmentation with SDS", StepKind.QUENCHING,
                ((tagged, InputRole.TEMPLATE), (sds, InputRole.CONDITION)), (stopped,), source=proto)

    p5s = graph.input("p5_smart_pcr", "P5 SMART PCR (two 3′ phosphorothioates)", MaterialKind.OLIGO,
                      state=p5_smart_pcr(), source=proto + ", p. 2")
    i7 = graph.input("i7_index_primer", "Buenrostro Ad2 indexing-primer family",
                     MaterialKind.OLIGO, state=ad2_primer(), source=INDEX_SOURCE)
    kapa = graph.input("kapa_hifi", "KAPA HiFi polymerase", MaterialKind.CATALYST, source=proto)
    pcr_dntp = graph.input("library_pcr_dntp", "dNTP stock for the indexed amplification master mix",
                           MaterialKind.MOLECULAR, source=proto,
                           chemical_state={"input_class": "nucleotide reagent stock"})
    pcr_buffer = graph.input("library_pcr_buffer", "KAPA HiFi PCR buffer", MaterialKind.CONDITION, source=proto)
    library_reagents = (
        (p5s, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
        (kapa, InputRole.CATALYST), (pcr_dntp, InputRole.STRUCTURAL),
        (pcr_buffer, InputRole.CONDITION),
    )
    carried_reagents = tuple(
        (graph.product("carried_" + reagent.id, "Carried in the same PCR tube: " + reagent.label,
                       reagent.kind, state=reagent.state, chemical_state=reagent.chemical_state,
                       source=proto), role)
        for reagent, role in library_reagents
    )
    filled_duplex = Scene.duplex(filled.segments, label=filled.name)
    extended = graph.product("library_extended", "Filled bead-end duplex",
                             MaterialKind.MOLECULAR, state=filled_duplex, source=TAGMENT_SOURCE, inferred=True)
    final, index_geometry = indexed_product(filled_duplex)
    indexed_duplex = Scene.duplex(final.segments, label=final.name)
    extension_program = graph.input("library_initial_extension_program", "72 °C for 3 min",
                                    MaterialKind.CONDITION, source=proto)
    library_program = graph.input(
        "library_program", "98 °C for 30 s, then 16 cycles of 98 °C for 10 s, 63 °C for 30 s "
        "and 72 °C for 1 min, then 72 °C for 5 min and hold at 12 °C",
        MaterialKind.CONDITION, source=proto,
    )
    graph.declare_reviewed_scope((extension_program.id, library_program.id),
                                 proto + ", Tagmentation and enrichment PCR, step 8")
    graph.react("library_initial_extension", "Copy the staggered cDNA and transferred adapter",
                StepKind.EXTENSION, ((stopped, InputRole.TEMPLATE), *library_reagents, (extension_program, InputRole.CONDITION)),
                (extended, *(reagent for reagent, _ in carried_reagents)), source=proto)
    pcr_product = graph.product("indexed_pcr", "indexed bead-end library PCR product", MaterialKind.MOLECULAR,
                                state=indexed_duplex, chemical_state=final, source=proto, inferred=True)
    graph.react("library_pcr", "P5 SMART and Ad2 primers complete the two library ends",
                StepKind.PCR, ((extended, InputRole.TEMPLATE), *carried_reagents, (library_program, InputRole.CONDITION)),
                (pcr_product,), source=proto,
                geometry=index_geometry)
    ampure2 = graph.input("ampure_07x", "0.7x AMPure XP", MaterialKind.SELECTION, source=proto)
    library = graph.product("library", "DisCo sequencing library", MaterialKind.LIBRARY,
                            state=indexed_duplex, chemical_state=final, source=proto, inferred=True)
    small2 = graph.product("small_lib_waste", "short products and primers", MaterialKind.WASTE, source=proto)
    graph.react("library_cleanup", "Retain the indexed library and remove short products", StepKind.CLEANUP,
                ((pcr_product, InputRole.TEMPLATE), (ampure2, InputRole.SELECTION)), (library, small2), source=proto)
    graph.discard(small2, "left in the 0.7x supernatant")
    graph.sequence(library, SequencingPlan(
        library=final, primers=seq_primers(), acquired_roles=("Read 1", "Read 2"), read_lengths=READ_LENGTHS,
        read_uses={"Read 1": "extract", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)",), read_length_basis="recommended",
        limitation=SEQUENCING_UNAVAILABLE))

    from_protocol("cp_chip_wash", "capture_beads", "bead_oligo_dt", "maxima_h", "rt", "tso",
                  "template_switch", "rt_wash", "rt_wash_step", "exo_i", "exo_digest_step",
                  "bead_elution", "elute", "smart_pcr_primer", "kapa_readymix", "first_smart_copy", "cdna_pcr",
                  "bead_removal", "remove_beads", "ampure_06x", "cdna_cleanup", "tn5_p7_me", "tn5",
                  "tagment", "sds_stop", "stop_tn5", "p5_smart_pcr", "i7_index_primer", "kapa_hifi",
                  "library_pcr_dntp", "library_pcr_buffer", "library_initial_extension",
                  "library_pcr", "ampure_07x", "library_cleanup", "library")
    graph.declare_reviewed_scope(scope, proto + "; positioning/droplet stages also " + article)
    return graph.require_publishable()
