"""Protocol-owned reaction graph for ChAIR (Chai et al., Nature Methods 2025).

Sources inspected (2026-10-17 bounded pass):
- published article, PMC12955729 JATS, Methods "ChAIR" (xml.txt line 179) and
  "ChAIR data processing" (line 187);
- the article's Supplementary Information (Springer MOESM1, "A step-by-step ChAIR
  protocol", dated 9.30.2024), steps 1-82 and the Addendum "Bridge linker preparation";
- the 10x kit it names (Chromium Next GEM Single Cell Multiome ATAC + Gene Expression,
  1000283; user guide CG000338, no revision cited by ChAIR): the Rev G appendix
  "Sequences" (p. 80) supplies the ATAC-library shell drawn below.
The bioRxiv preprint (10.1101/2024.05.03.592322) is superseded and not used.
"""
import illumina as il
import nextera as nx
from copy import deepcopy

from chemdraw import Construct, Scene, Segment, complement, feature, revcomp
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal, Disposition)
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import molecule, role

TITLE = "ChAIR — chromatin accessibility, interaction and RNA"
DOI = "10.1038/s41592-025-02658-7"
CITATION = "Chai et al., Nature Methods (2025)"
SUMMARY = ("In-situ AluI (or AluI + HpyCH4V) digestion, Klenow dA-tailing and ligation of a "
           "biotinylated T-overhang bridge linker record chromatin contacts; Tn5 then tags "
           "accessible chromatin and 10x Multiome droplets barcode DNA and RNA together. "
           "Streptavidin capture separates the biotinylated DNA component from the cDNA.")
NOTES = "01_chair.html"
SOURCE = (f'Defining source: <a href="https://doi.org/{DOI}">{CITATION}</a>, Methods and '
          'Supplementary Information (step-by-step protocol).')
CAVEAT = ("10x kit components (ATAC Buffer B/Enzyme B, Multiome Gel Beads, Pre-Amp Primers, "
          "SI-PCR Primer B, Sample Index N, cDNA Primers and the GEX library reagents) are "
          "kit-defined. ChAIR names kit 1000283 and guide CG000338 but no revision; the drawn "
          "ATAC shell is from the CG000338 Rev G appendix. Kit primer and adaptor sequences come "
          "from other 10x guides that print the same part numbers; Pre-Amp Primers PN-2000271 are "
          "printed in none of them. ChAIR does not report its sample-index wells. Read lengths are not stated (\"sequenced in accordance with "
          "the manufacturer's guidelines\").")

# Supplementary Information, Addendum "Bridge linker preparation" (MOESM1 lines 375-376)
# and the published Methods (JATS line 179): 5'-/5Phos/CGTGATATT/iBIOdT/CACGACTCT-3' and
# 5'-/5Phos/GAGTCGTGAAATATCACGT-3'. The biotin is carried on the T at position 10.
BRIDGE_TOP = "CGTGATATTTCACGACTCT"
BRIDGE_BOTTOM = "GAGTCGTGAAATATCACGT"
BRIDGE_BIOTIN_POS = 10   # 1-based position of /iBIOdT/ in BRIDGE_TOP
MULTIOME_SPACER = "CGCGTCTG"   # CG000338 Rev G appendix p. 80, ATAC library

# Kit 1000283 primer part numbers (CG000338 Rev G reagent tables, lines 333-357, 739-759)
# carry no bases in that guide. The same part numbers are printed in other 10x guides:
ATAC_PRIMER_SOURCE = ("10x CG000496 Rev A Appendix, Sample Index PCR: SI-PCR Primer B "
                      "PN-2000128 and Single Index Plate N Set A PN-3000427")
CDNA_PRIMER_SOURCE = "10x CG000331 Rev E Appendix, cDNA Amplification: cDNA Primers PN-2000089"
TT_PRIMER_SOURCE = ("10x CG000317 Rev C Appendix §3.5, Sample Index PCR: "
                    "Dual Index Kit TT Set A PN-1000215")
ADAPTOR_SOURCE = "10x CG000317 Rev C Appendix §3.3, Adaptor Ligation: Adaptor Oligos PN-2000094"
PREAMP_EXCEPTION = (
    "Pre-Amp Primers PN-2000271 are a Multiome-kit stock. The inspected CG000338 Rev G "
    "reagent tables (lines 333, 510), §4.1 and Appendix (pp. 80–81) name the part without "
    "bases, and no other inspected 10x guide prints this part number. ChAIR names only the "
    "kit reagent.")
PCR_PRIMER_EXCEPTIONS = {
    "dna_preamp_pcr": PREAMP_EXCEPTION,
    "cdna_preamp_pcr": PREAMP_EXCEPTION,
}
SI_PCR_PRIMER_B = Construct((Segment("SI-PCR Primer B (partial P5)", il.P5[:22], "p5", inferred=True),),
                            name="SI-PCR Primer B PN-2000128")
SAMPLE_INDEX_N_PRIMER = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("N Set A i7 (well not reported by ChAIR)", "N" * 8, "cbc", placeholder=True,
            inferred=True, feature=feature("chair.atac.i7", "sample_index", "fixed")),
    Segment("partial Read 2N (s7)", nx.S7, "s7", inferred=True),
), name="Single Index Plate N Set A primer family")
CDNA_FORWARD = Construct((Segment("cDNA primer, partial Read 1", "CTACACGACGCTCTTCCGATCT",
                                  "r1", inferred=True),), name="cDNA Primers PN-2000089, Read 1 side")
CDNA_REVERSE = Construct((Segment("cDNA primer, TSO side", "AAGCAGTGGTATCAACGCAGAG",
                                  inferred=True),), name="cDNA Primers PN-2000089, TSO side")
GEX_I5_PRIMER = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("TT Set A i5 (well not reported by ChAIR)", "N" * 10, "cbc", placeholder=True,
            inferred=True, feature=feature("chair.gex.i5", "sample_index", "fixed")),
    Segment("TT Set A partial Read 1", "ACACTCTTTCCCTACACGACGCTC", "r1", inferred=True),
), name="Dual Index Plate TT Set A i5 primer family")
GEX_I7_ARM = "GTGACTGGAGTTCAGACGTGT"   # CG000317 Rev C Appendix §3.5, printed 21-nt arm
if not il.TRUSEQ_READ2.startswith(GEX_I7_ARM):
    raise ValueError("TT Set A i7 arm must be the 5′ part of TruSeq Read 2")
ADAPTOR_LONG = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"   # CG000317 Rev C §3.3, printed
ADAPTOR_SHORT = "GCTCTTCCGATCT"                         # printed 3′-TCTAGCCTTCTCG-5′
if ADAPTOR_LONG != il.INDEX1_PRIMER:
    raise ValueError("PN-2000094 long strand must equal the TruSeq Read 2-side tract")


def bridge_linker_ends() -> tuple[int, str, str]:
    """Anneal the two printed strands; return (duplex bp, top 3' overhang, bottom 3' overhang).

    Raises unless they form one duplex with single-base 3'-T overhangs, the ends that
    the Klenow (3'->5' exo-) dA-tailing step makes ligatable (Methods line 179).
    """
    top, bottom = BRIDGE_TOP, revcomp(BRIDGE_BOTTOM)   # bottom in top orientation
    for shift in range(-3, 4):
        a0, b0 = max(0, shift), max(0, -shift)
        n = min(len(top) - a0, len(bottom) - b0)
        if n >= 15 and top[a0:a0 + n] == bottom[b0:b0 + n]:
            top_3 = top[a0 + n:]
            bottom_3 = complement(bottom[:b0])[::-1]
            if a0 or b0 + n != len(bottom) or top_3 != "T" or bottom_3 != "T":
                break
            return n, top_3, bottom_3
    raise ValueError("ChAIR bridge-linker strands no longer form a 3'-T/3'-T duplex")


def contact_junction() -> str:
    """Top strand across fragment A (dA-tailed) + bridge linker + fragment B.

    The top-strand reading is dA + the top oligo; it must equal the reverse complement
    of (dA + bottom oligo), i.e. both dA tails pair with the two 3'-T overhangs. One
    linker orientation is shown; the opposite orientation reads the reverse complement.
    """
    bridge_linker_ends()
    junction = "A" + BRIDGE_TOP
    if revcomp(junction) != "A" + BRIDGE_BOTTOM:
        raise ValueError("bridge linker does not seal to two dA-tailed ends")
    return junction


CELL = role("10x ATAC cell barcode", tag="cbc", length_bp=16,
            molecular_feature=feature("cell_barcode", "cell_barcode", "whitelist",
                                      whitelist="10x Multiome ATAC gel-bead barcodes"))
SAMPLE = role("Sample Index N", tag="cbc", length_bp=8,
              molecular_feature=feature("sample_index", "sample_index", "unknown"))


def dna_library() -> Construct:
    """ChAIR-DNA contact (PET) molecule inside the CG000338 Rev G ATAC-library shell."""
    return Construct([
        Segment("P5", il.P5, "p5"), CELL,
        Segment("10x spacer", MULTIOME_SPACER, None),
        Segment("Read 1N (s5 + mosaic end)", nx.ADAPTOR_S5, "s5"),
        role("Tn5-cut end of restriction fragment A"),
        Segment("dA tail of fragment A", "A", None),
        Segment(f"bridge linker top strand (biotin-dT at {BRIDGE_BIOTIN_POS})",
                BRIDGE_TOP, "w1"),
        role("restriction fragment B to its Tn5-cut end"),
        Segment("mosaic end + s7 (Read 2N side)", nx.ME_RC + nx.S7_RC, "s7"),
        SAMPLE,
        Segment("P7", il.P7_RC, "p7"),
    ], name="ChAIR-DNA library (contact molecule)")


GEX_CELL = role("10x GEX cell barcode", tag="cbc",
                molecular_feature=feature("gex_cell_barcode", "cell_barcode", "whitelist",
                                          whitelist="10x Multiome GEX gel-bead barcodes"))
GEX_UMI = role("GEX UMI", tag="umi",
               molecular_feature=feature("gex_umi", "umi", "random"))
RNA_LIBRARY = Construct([role("10x Multiome GEX P5 end"), GEX_CELL, GEX_UMI,
                         role("poly(dT)VN and cDNA insert"), role("10x GEX P7 end with sample index")],
                        name="ChAIR-RNA library roles")

FINAL_LIBRARY = dna_library()
FINAL_CAPTION = ("ChAIR-DNA contact molecule in the Multiome ATAC shell (CG000338 Rev G "
                 "appendix): the 20-bp dA + bridge-linker junction is computed from the two "
                 "printed linker strands; one of two linker orientations is shown. "
                 "Accessibility (ChAIR-ATAC) reads come from the same library without a "
                 "linker; ChAIR-PIPE separates them by linker trimming.")
SEQ_PRIMERS = ()
SEQUENCING_INTRO = FINAL_CAPTION
READ_LENGTHS = None
SEQUENCING_ENDING = ("ChAIR-DNA and ChAIR-RNA libraries were \"prepared and sequenced in "
                     "accordance with the manufacturer's guidelines\" and demultiplexed with "
                     "bcl2fastq (Methods). ChAIR-ATAC and ChAIR-PET are computational "
                     "partitions of the ChAIR-DNA reads (linker trimming in ChAIR-PIPE).")
SEQUENCING_UNAVAILABLE = ("ChAIR does not report instrument cycles or the CG000338 revision it followed; "
                          "sequencing-primer contacts are therefore not placed.")


def oligos():
    return (f"bridge linker top — 5′-/5Phos/{BRIDGE_TOP[:BRIDGE_BIOTIN_POS - 1]}/iBIOdT/"
            f"{BRIDGE_TOP[BRIDGE_BIOTIN_POS:]}-3′",
            f"bridge linker bottom — 5′-/5Phos/{BRIDGE_BOTTOM}-3′")


def contact_state():
    junction = contact_junction()
    scene = Scene.duplex([
        Segment("restriction fragment A", "XXXXXXXX", placeholder=True),
        Segment("bridge-adjacent dA", junction[:1], "insert"),
        Segment("bridge linker top", junction[1:], "w1"),
        Segment("restriction fragment B", "XXXXXXXX", placeholder=True),
    ], label="Representative sealed contact in one bridge orientation")
    scene.junction("top", "bridge-adjacent dA", "bridge linker top", "T/A ligation")
    scene.junction("top", "bridge linker top", "restriction fragment B", "T/A ligation")
    return scene


def gem_state():
    scene = Scene()
    scene.strand("DNA", [CELL, role("Transposed ChAIR DNA")], label="Cell-barcoded ChAIR DNA")
    scene.strand("cDNA", [GEX_CELL, GEX_UMI, role("mRNA-derived cDNA")],
                 label="Cell-barcoded GEX cDNA")
    return scene


def _pcr(g, ident, label, template, primer_supply, hifi, out, *, source=None,
         primers=(None, None), primer_source=None, placement=None, reverse_contact=False,
         program=None):
    """Preserve the protocol's separate additions and its combined primer stocks."""
    source = source or "Published ChAIR Supplementary Information, DNA and RNA library construction"
    reverse = primers[1]
    if isinstance(primer_supply, tuple):
        a, b = (
            g.input(f"{ident}_primer_{position}", name, MaterialKind.OLIGO, state=state,
                    inferred=state is not None, source=primer_source or source)
            for position, (name, state) in enumerate(zip(primer_supply, primers), 1)
        )
        supply_description = " and ".join(primer_supply)
    else:
        stock = g.input(ident + "_primer_stock", primer_supply,
                        MaterialKind.MOLECULAR, source=source)
        a, b = (
            g.product(f"{ident}_primer_{position}", f"Primer component {position} of {primer_supply}",
                      MaterialKind.OLIGO, state=state, inferred=state is not None,
                      source=primer_source if state is not None else None)
            for position, state in zip((1, 2), primers)
        )
        g.react(ident + "_primer_components", "Identify the components of the supplied primer stock",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (a, b),
                changes_molecule=False, source=source)
        supply_description = primer_supply
    if not reverse_contact:
        geometry = PCRGeometry.unavailable(template.state, reason=placement)
    else:
        geometry = StrandPCRGeometry(
            template.state, (PCRStrandContact("retained GEX strand", b.id, reverse,
                                              len(GEX_I7_ARM)),),
            "The printed TT Set A i7 arm pairs on the ligated PN-2000094 Read 2-side tract. "
            "The i5 primer's Read 1 contact lies on the opposite arm, which this view "
            "traces only as a role.")
    conditions = ()
    if program:
        conditions = ((g.input(ident + "_program", program, MaterialKind.CONDITION, source=source),
                       InputRole.CONDITION),)
    g.react(ident, label, StepKind.PCR,
            ((template, InputRole.TEMPLATE), (a, InputRole.STRUCTURAL),
             (b, InputRole.STRUCTURAL), (hifi, InputRole.CATALYST), *conditions), (out,),
            source=source, geometry=geometry)


def protocol_graph():
    source = f"{CITATION}; doi:{DOI}"
    kit = "10x CG000338 (revision not cited by ChAIR); kit-defined reagent"
    g = ProtocolGraph(TITLE, authority=source)
    M, R, C, S, T = (MaterialKind.MOLECULAR, InputRole.TEMPLATE, InputRole.CATALYST,
                     InputRole.STRUCTURAL, InputRole.CONDITION)

    nucleus = g.input("nucleus", "FA-EGS-crosslinked cells or nuclei (50,000-300,000)",
                      MaterialKind.BIOLOGICAL, primary=True)
    sds = g.input("sds", "0.1% SDS FA lysis buffer, then 0.1% SDS", MaterialKind.CONDITION)
    perm = g.product("permeabilized", "lysed, SDS-permeabilized nuclei", M)
    g.react("permeabilize", "Lyse (omit for nuclei) and permeabilize with 0.1% SDS",
            StepKind.PERMEABILIZATION, ((nucleus, R), (sds, T)), (perm,))
    triton = g.input("triton", "Triton X-100 (2.5 µl 20%)", MaterialKind.CONDITION)
    quenched = g.product("quenched", "SDS-quenched nuclei", M)
    quench_temp = g.input("quench_condition", "37 °C", MaterialKind.CONDITION)
    g.react("quench", "Quench SDS with Triton X-100", StepKind.QUENCHING,
            ((perm, R), (triton, T), (quench_temp, T)), (quenched,), changes_molecule=False)
    enzyme = g.input("restriction_enzyme", "AluI, or AluI + HpyCH4V (NEB)", MaterialKind.CATALYST)
    insert = Segment("Unassigned chromatin duplex interval", "XXXXXXXX", placeholder=True)
    blunt = Scene.duplex([insert], label="Selected blunt restriction fragment")
    digested = g.product("digested", "In-situ restricted chromatin", M, state=blunt)
    digest_condition = g.input("digest_condition", "CutSmart, 37 °C, ≥2 h or overnight",
                               MaterialKind.CONDITION)
    g.react("digest", "Digest chromatin in situ",
            StepKind.DIGESTION, ((quenched, R), (enzyme, C), (digest_condition, T)), (digested,))
    klenow = g.input("klenow", "Klenow fragment (3′→5′ exo−)", MaterialKind.CATALYST)
    datp = g.input("tail_datp", "dATP for tailing the restriction ends", MaterialKind.MOLECULAR)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphate=False),
                                 label="Selected dA-tailed chromatin fragment")
    tailed = g.product("a_tailed", "dA-tailed restriction ends", M, state=tailed_view)
    tail_condition = g.input("a_tail_condition", "37 °C, 1 h", MaterialKind.CONDITION)
    g.react("a_tail", "dA-tail restriction ends", StepKind.TAILING,
            ((digested, R), (klenow, C), (datp, S), (tail_condition, T)), (tailed,))
    stopped = g.product("a_tail_stopped", "Heat-stopped dA-tailed chromatin", M, state=tailed_view)
    heat = g.input("heat_65", "65 °C, 20 min", MaterialKind.CONDITION)
    g.react("heat_stop", "Heat-stop dA-tailing", StepKind.THERMAL_TREATMENT,
            ((tailed, R), (heat, T)), (stopped,), changes_molecule=False)

    top = g.input("bridge_top", "bridge linker top oligo (5′Phos, internal biotin-dT)",
                  MaterialKind.OLIGO, state=(Segment("bridge linker top", BRIDGE_TOP, "w1"),))
    bottom = g.input("bridge_bottom", "bridge linker bottom oligo (5′Phos)",
                     MaterialKind.OLIGO,
                     state=(Segment("bridge linker bottom", BRIDGE_BOTTOM, "w1"),))
    paired_length, top_tail, bottom_tail = bridge_linker_ends()
    top_core = Segment("bridge top paired core", BRIDGE_TOP[:paired_length], "w1")
    bottom_core = Segment("bridge bottom paired core", BRIDGE_BOTTOM[:paired_length], "w1")
    linker_view = Scene()
    linker_view.strand("bridge top", [top_core, Segment("top 3′ overhang", top_tail, "w1")],
                       label="Bridge top 5′ phosphate; internal biotin-dT")
    linker_view.anneal("bridge bottom",
                       [bottom_core, Segment("bottom 3′ overhang", bottom_tail, "w1")],
                       to="bridge top", pair=(bottom_core.name, top_core.name),
                       label="Bridge bottom 5′ phosphate")
    linker_view.ligation_end("bridge top", "top 3′ overhang", kind="cohesive",
                             polarity="3-prime", owner="adapter")
    linker_view.ligation_end("bridge bottom", "bottom 3′ overhang", kind="cohesive",
                             polarity="3-prime", owner="adapter")
    linker = g.product("bridge_linker",
                       f"annealed bridge linker, {paired_length} bp with 3′-T overhangs",
                       MaterialKind.ADAPTER, state=linker_view)
    anneal_program = g.input("linker_anneal_program", "95 °C, stepped ramp to 4 °C",
                             MaterialKind.CONDITION)
    g.react("anneal_linker", "Anneal bridge-linker strands",
            StepKind.HYBRIDIZATION, ((top, R), (bottom, S), (anneal_program, T)), (linker,))
    ligase = g.input("t4_ligase", "T4 DNA ligase, NEB Quick ligation buffer", MaterialKind.CATALYST)
    contacts = g.product("contacts", "bridge-linked chromatin-contact junctions retained with RNA",
                         M, state=contact_state())
    ligation_condition = g.input("proximity_ligation_condition", "RT ≥4 h or 16 °C overnight",
                                 MaterialKind.CONDITION)
    g.react("proximity_ligation", "Ligate the bridge linker in situ",
            StepKind.PROXIMITY_LIGATION, ((stopped, R), (linker, S), (ligase, C),
                                          (ligation_condition, T)), (contacts,))

    nuclei_wash_source = "Published ChAIR Methods, PMC12955729, post-ligation nuclei preparation"
    buffers = g.input("nuclei_buffer", "ATAC-RSB wash with RNase inhibitor",
                      MaterialKind.CONDITION, source=nuclei_wash_source)
    washed_nuclei = g.product("washed_nuclei", "Washed nuclei carrying ligated material", M)
    nuclei_wash_waste = g.product("nuclei_wash_waste", "Removed nuclei wash supernatant",
                                  MaterialKind.WASTE)
    g.react("wash_ligated_nuclei", "Wash the ligated nuclei and retain the pellet",
            StepKind.CLEANUP, ((contacts, R), (buffers, T)),
            (washed_nuclei, nuclei_wash_waste), changes_molecule=False,
            source=nuclei_wash_source)
    g.discard(nuclei_wash_waste, "The washed pellet feeds nuclei resuspension.")
    suspension_buffer = g.input("nuclei_suspension_buffer", "10x 1× resuspension buffer",
                                MaterialKind.CONDITION, source=nuclei_wash_source)
    dispersed = g.product("dispersed_nuclei", "Resuspended and declumped nuclei", M)
    g.react("declump_nuclei", "Resuspend and briefly sonicate the washed nuclei",
            StepKind.GENERIC, ((washed_nuclei, R), (suspension_buffer, T)), (dispersed,),
            changes_molecule=False, source=nuclei_wash_source)
    strainer = g.input("strainer", "20 µm strainer", MaterialKind.SELECTION)
    nuclei = g.product("filtered_nuclei", "Filtered, declumped ligated nuclei", M)
    clumps = g.product("aggregates", "Nuclear aggregates retained by the strainer",
                       MaterialKind.WASTE)
    g.react("wash_filter", "Collect nuclei passing through the strainer",
            StepKind.SELECTION, ((dispersed, R), (strainer, InputRole.SELECTION)),
            (nuclei, clumps), changes_molecule=False)
    g.discard(clumps, "Physically retained on the 20 µm strainer.")
    tn5_ends = g.input("atac_transposome_ends", "Tn5 adapter ends loaded in ATAC Enzyme B ("
                       + kit + ")", MaterialKind.ADAPTER)
    tn5 = g.input("atac_enzyme_b", "ATAC Enzyme B in ATAC Buffer B (" + kit + ")",
                  MaterialKind.CATALYST)
    tagged = g.product("tagged", "transposed nuclei carrying contact and accessible fragments", M)
    tagment_condition = g.input("tagment_condition", "12,000 nuclei, 37 °C, 1 h",
                                MaterialKind.CONDITION)
    g.react("tagment", "Tagment the nuclei", StepKind.TAGMENTATION,
            ((nuclei, R), (tn5_ends, S), (tn5, C), (tagment_condition, T)), (tagged,))
    beads = g.input("gel_beads", "Multiome Gel Beads (" + kit + ")", MaterialKind.ADAPTER)
    oil_stock = g.input("partitioning_oil_stock", "Chip J Partitioning Oil", MaterialKind.CONDITION)
    master_mix = g.input("gem_master_mix", "GEM master mix with copying enzymes (" + kit + ")",
                         MaterialKind.CATALYST)
    emulsion = g.product("gem_emulsion", "nuclei, gel beads and master mix in GEM emulsion", M)
    carried_enzymes = g.product("gem_copying_enzymes",
                                "Copying enzymes carried in the same GEM master mix",
                                MaterialKind.CATALYST)
    g.react("assemble_gems", "Generate and transfer the Chip J emulsion", StepKind.GENERIC,
            ((tagged, R), (beads, S), (oil_stock, T), (master_mix, C)),
            (emulsion, carried_enzymes),
            changes_molecule=False)
    gems = g.product("gems", "cell-barcoded DNA and cDNA in the same GEM preparation", M,
                     state=gem_state())
    g.react("gem_barcoding", "Incubate with the carried master mix to barcode ATAC DNA and reverse-transcribe mRNA",
            StepKind.EXTENSION, ((emulsion, R), (carried_enzymes, C)), (gems,),
            source="ChAIR Supplementary Information steps 36–41 and CG000338 Rev G introduction")
    recovery = g.input("recovery_agent", "Recovery Agent", MaterialKind.SELECTION)
    recovery_source = "Published ChAIR Supplementary Information steps 42–60"
    broken = g.product("recovered", "aqueous GEM products", M, state=gems.state)
    oil = g.product("partitioning_oil", "Recovery Agent/partitioning oil phase", MaterialKind.WASTE)
    g.react("break_emulsion", "Break emulsion; remove oil phase", StepKind.CLEANUP,
            ((gems, R), (recovery, InputRole.SELECTION)), (broken, oil), changes_molecule=False, source=recovery_source)
    g.discard(oil, "removed from the bottom of the tube")
    pk = g.input("proteinase_k", "Proteinase K", MaterialKind.CATALYST)
    decrosslinked = g.product("decrosslinked", "decrosslinked DNA and cDNA", M, state=broken.state)
    pk_condition = g.input("decrosslink_condition", "65 °C, 2 h", MaterialKind.CONDITION)
    g.react("decrosslink", "Reverse crosslinks with proteinase K",
            StepKind.DEPROTEINIZATION, ((broken, R), (pk, C), (pk_condition, T)), (decrosslinked,))
    dyna = g.input("dynabeads_cleanup", "Dynabeads Cleanup Mix (" + kit + ")", MaterialKind.SELECTION)
    cleaned = g.product("cleaned", "purified nucleic acids in Elution Solution I",
                        M, state=decrosslinked.state)
    sup1 = g.product("cleanup_supernatant", "Dynabeads cleanup supernatant and ethanol washes",
                     MaterialKind.WASTE)
    g.react("dynabeads_cleanup_step", "Dynabeads cleanup and elution", StepKind.CLEANUP,
            ((decrosslinked, R), (dyna, InputRole.SELECTION)), (cleaned, sup1),
            changes_molecule=False)
    g.discard(sup1, "removed on the magnet")
    m280 = g.input("m280", "Dynabeads M-280 streptavidin, iBlock- and genomic-DNA-blocked",
                   MaterialKind.SELECTION)
    dna = g.product("dna_component", "biotinylated DNA on M-280 beads (DNA component)", M,
                    state=molecule("Traced DNA class in the bead fraction",
                                   tuple(cleaned.state.strands["DNA"].segs)))
    cdna = g.product("cdna_component", "M-280 supernatant (cDNA component)", M,
                     state=molecule("Traced cDNA class in the supernatant",
                                    tuple(cleaned.state.strands["cDNA"].segs)))
    capture_condition = g.input("capture_condition", "RT, 45 min", MaterialKind.CONDITION)
    g.react("streptavidin_capture", "Capture biotinylated dsDNA on streptavidin beads",
            StepKind.AFFINITY_CAPTURE, ((cleaned, R), (m280, InputRole.SELECTION),
                                        (capture_condition, T)),
            (dna, cdna), changes_molecule=False, source=recovery_source)

    hifi = g.input("nebnext_hifi", "NEBNext High-Fidelity 2× PCR Master Mix", MaterialKind.CATALYST)
    dna_amp = g.product("dna_preamp", "pre-amplified ChAIR DNA", M, state=molecule("pre-amplified ChAIR DNA", (CELL, role("pre-amplified contact and accessible DNA"))))
    _pcr(g, "dna_preamp_pcr", "Pre-amplify on beads", dna,
         "Pre-Amp Primers", hifi, dna_amp, placement=PREAMP_EXCEPTION,
         program="72 °C 5 min, then 7 cycles")
    spri = g.input("spriselect", "SPRIselect beads", MaterialKind.SELECTION)
    lost_m280 = g.product("used_m280", "Removed M-280 bead fraction", MaterialKind.WASTE)
    dna_eluate = g.product("dna_preamp_supernatant", "DNA pre-amplicons recovered off M-280 beads",
                           M, state=dna_amp.state)
    g.react("remove_m280_after_preamp", "Remove the M-280 beads on the magnet",
            StepKind.CLEANUP, ((dna_amp, R),), (dna_eluate, lost_m280),
            changes_molecule=False)
    g.discard(lost_m280, "M-280 beads and any material still associated with them")

    def spri_recovery(key, label, material, recovered_label, setting=None):
        retained = g.product(key + "_retained", recovered_label, M, state=material.state)
        waste = g.product(key + "_waste", "SPRI supernatant and wash fractions",
                          MaterialKind.WASTE)
        conditions = ((g.input(key + "_setting", setting, MaterialKind.CONDITION), T),) if setting else ()
        g.react(key, label, StepKind.CLEANUP,
                ((material, R), (spri, InputRole.SELECTION), *conditions), (retained, waste),
                changes_molecule=False)
        g.discard(waste, "Excluded by the specified SPRI recovery")
        return retained

    dna_clean = spri_recovery("dna_preamp_cleanup", "Recover DNA pre-amplicons with SPRI beads",
                              dna_eluate, "Recovered DNA for sample-index PCR",
                              setting="1.6× SPRIselect; 40 µL eluate")
    dna_idx = g.product("dna_indexed", "sample-indexed ChAIR DNA", M)
    _pcr(g, "dna_index_pcr", "Sample-index PCR", dna_clean,
         ("SI-PCR Primer B", "Sample Index N"), hifi, dna_idx,
         primers=(SI_PCR_PRIMER_B, SAMPLE_INDEX_N_PRIMER), primer_source=ATAC_PRIMER_SOURCE,
         placement=("SI-PCR Primer B and the N Set A family are printed for these part numbers "
                    "in CG000496 Rev A. Here the pre-amplified DNA is traced only as cell-barcode "
                    "and insert roles, so their sites are not drawn; they create the P5 and "
                    "P7–i7–s7 ends of the Rev G ATAC library shown in the readout."),
         program="7 cycles")
    dna_lib = g.product("dna_library", "ChAIR-DNA library", MaterialKind.LIBRARY,
                        state=FINAL_LIBRARY)
    dna_rej = g.product("dna_size_rejects", "fragments outside the 0.55×/0.8× window",
                        MaterialKind.WASTE)
    dna_workup_source = "Published ChAIR Supplementary Information steps 69–71"
    purified_dna = g.product("dna_index_purified", "Purified indexed DNA", M)
    first_waste = g.product("dna_index_cleanup_waste", "1× SPRI excluded fractions", MaterialKind.WASTE)
    index_cleanup_setting = g.input("dna_index_cleanup_setting", "1× SPRIselect; 50 µL eluate",
                                    MaterialKind.CONDITION, source=dna_workup_source)
    g.react("dna_index_cleanup", "Purify indexed DNA with SPRI beads", StepKind.CLEANUP,
            ((dna_idx, R), (spri, InputRole.SELECTION), (index_cleanup_setting, T)), (purified_dna, first_waste),
            changes_molecule=False)
    g.discard(first_waste, "Excluded during initial indexed DNA cleanup")
    dna_size_aliquot = g.product("dna_size_aliquot", "Purified DNA for double-sided selection", M)
    dna_after_qc_balance = g.product("dna_after_qc_balance", "Purified DNA outside the size-selection allocation", M)
    allocation = g.input("dna_size_allocation", "48 µL of purified DNA", MaterialKind.CONDITION,
                         source=dna_workup_source)
    g.react("dna_allocate_after_qc", "Carry purified DNA into size selection after QC",
            StepKind.SPLIT, ((purified_dna, R), (allocation, T)), (dna_size_aliquot, dna_after_qc_balance),
            changes_molecule=False, source=dna_workup_source)
    g.mark_terminal(Terminal(
        dna_after_qc_balance.id, Disposition.UNRESOLVED,
        "Qubit and Bioanalyzer QC precede selection. ChAIR does not state the QC aliquot volumes or the fate of any reserve."
    ))
    size_buffer = g.input("dna_size_elution_buffer", "2 µL EB for DNA size selection",
                          MaterialKind.CONDITION, source=dna_workup_source)
    size_input = g.product("dna_size_supernatant", "Supernatant retained after the 0.55× cut", M)
    size_pellet = g.product("dna_size_first_pellet", "Excluded 0.55× bead fraction", MaterialKind.WASTE)
    g.react("dna_size_first", "Retain the supernatant from the 0.55× bead cut", StepKind.CLEANUP,
            ((dna_size_aliquot, R), (size_buffer, InputRole.CONDITION), (spri, InputRole.SELECTION)),
            (size_input, size_pellet), changes_molecule=False, source=dna_workup_source)
    g.discard(size_pellet, "Separated before adding the second bead aliquot")
    g.react("dna_size_select", "Recover the ChAIR-DNA library at 0.8× SPRI", StepKind.CLEANUP,
            ((size_input, R), (spri, InputRole.SELECTION)), (dna_lib, dna_rej),
            changes_molecule=False)
    g.discard(dna_rej, "excluded by double-sided SPRI selection")
    def reserve_final_qc(key, library, protocol_step):
        qc_source = f"Published ChAIR Supplementary Information Step {protocol_step}"
        concentration = g.product(key + "_final_qubit_sample", "Final library aliquot for Qubit",
                                  MaterialKind.QC, state=library.state)
        sizing = g.product(key + "_final_bioanalyzer_sample", "Final library aliquot for Bioanalyzer",
                           MaterialKind.QC, state=library.state)
        retained = g.product(key + "_sequencing_stock", library.label,
                             MaterialKind.LIBRARY, state=library.state)
        g.react(key + "_allocate_final_qc", "Withdraw separate aliquots for final library QC",
                StepKind.SPLIT, ((library, R),), (concentration, sizing, retained),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(concentration.id, Disposition.QC, "Independent Qubit concentration sample."))
        g.mark_terminal(Terminal(sizing.id, Disposition.QC, "Independent Bioanalyzer sizing sample."))
        return retained

    dna_stock = reserve_final_qc("dna", dna_lib, 73)
    g.sequence(dna_stock, SequencingPlan(library=dna_stock.state, acquisition="unspecified",
        limitation="ChAIR-DNA yields one sequencing library. ChAIR-PIPE separates ATAC and PET classes "
                   "after linker processing. The K562 replicate 1 pipeline example uses ATAC FASTQ "
                   "R1, R2 and R3. In the Cell Ranger ARC ATAC convention, R2 carries the cell "
                   "barcode and R3 is the second genomic mate. This is a FASTQ naming convention; "
                   "ChAIR does not report instrument cycles."))

    cdna_clean = g.product("cdna_clean", "1.8× SPRI-purified cDNA component", M, state=cdna.state)
    cdna_rej = g.product("cdna_sup_rejects", "1.8× SPRI supernatant", MaterialKind.WASTE)
    g.react("cdna_cleanup", "1.8× SPRI of the M-280 supernatant", StepKind.CLEANUP,
            ((cdna, R), (spri, InputRole.SELECTION)), (cdna_clean, cdna_rej),
            changes_molecule=False)
    g.discard(cdna_rej, "SPRI supernatant removed; non-biotinylated DNA fate not stated")
    cdna_amp = g.product("cdna_preamp", "pre-amplified cDNA", M, state=cdna_clean.state)
    _pcr(g, "cdna_preamp_pcr", "Pre-amplify cDNA",
         cdna_clean, "Pre-Amp Primers", hifi, cdna_amp, placement=PREAMP_EXCEPTION,
         program="72 °C 5 min, then 7 cycles")
    cdna_preamp_clean = spri_recovery(
        "cdna_preamp_cleanup", "Recover pre-amplified cDNA with SPRI beads",
        cdna_amp, "Recovered cDNA for amplification", setting="1.6× SPRIselect; 35 µL eluate")
    cdna_full = g.product("cdna_amplified", "amplified cDNA", M, state=cdna_preamp_clean.state)
    _pcr(g, "cdna_amplification", "Amplify cDNA", cdna_preamp_clean,
         "cDNA Primers", hifi, cdna_full, primers=(CDNA_FORWARD, CDNA_REVERSE),
         primer_source=CDNA_PRIMER_SOURCE,
         placement=("cDNA Primers PN-2000089 are printed in CG000331 Rev E. The cDNA is traced "
                    "here as barcode, UMI and insert roles, so the partial Read 1 and TSO-side "
                    "sites are not drawn."), program="7 cycles")
    cdna_full_clean = spri_recovery(
        "cdna_amplification_cleanup", "Recover amplified cDNA by 0.6× SPRI",
        cdna_full, "Recovered cDNA for GEX library construction", setting="0.6× SPRIselect; 42 µL eluate")
    gex_source = "Published ChAIR Supplementary Information steps 78–81; CG000338 Rev G §7"
    gex_input = g.product("gex_end_prep_input",
                          "Selected cDNA aliquot for fragmentation and end preparation",
                          M, state=cdna_full_clean.state, inferred=True)
    unused = g.product("gex_cdna_remainder", "Remaining amplified cDNA stock",
                       M, state=cdna_full_clean.state, inferred=True)
    g.react("gex_allocate_end_prep",
            "INFERRED — allocate cDNA for end preparation (10 µL in the Rev G guide)",
            StepKind.SPLIT, ((cdna_full_clean, R),), (gex_input, unused),
            changes_molecule=False, source=gex_source)
    g.mark_terminal(Terminal(unused.id, Disposition.UNRESOLVED,
                             "ChAIR reports recovery of 42 µL before QC. The study reaction "
                             "allocation and fate of the remainder are unassigned."))
    prep = g.input("gex_prep_mix", "GEX enzymatic fragmentation and end preparation mix",
                   MaterialKind.CATALYST, source=gex_source)
    dilution = g.input("gex_prep_elution_buffer", "Buffer EB in the Rev G end-preparation recipe",
                       MaterialKind.CONDITION, inferred=True, source=gex_source)
    cdna_insert = Construct([Segment("Fragmented cDNA insert", "X" * 24, placeholder=True)])
    end_prepared = EndPreparedDuplex(cdna_insert, five_prime_phosphates=(None, None), overhang_inferred=True)
    ready = g.product("gex_end_prepared", "Representative fragmented and end-prepared cDNA", M,
                      state=dA_tailed_scene(end_prepared,
                          label="Representative GEX cDNA ends; 5′ phosphate state not stated in CG000338"),
                      chemical_state=end_prepared, inferred=True)
    g.react("gex_end_prep", "INFERRED end geometry — fragment, end-repair and dA-tail the GEX cDNA",
            StepKind.END_REPAIR, ((gex_input, R), (prep, C), (dilution, InputRole.CONDITION)),
            (ready,), source=gex_source)

    def gex_cleanup(key, label, material, *, sequence_ready=False,
                    waste_label="Physically separated SPRI fractions"):
        retained = g.product(key + "_retained", label,
                             MaterialKind.LIBRARY if sequence_ready else M, state=material.state,
                             chemical_state=material.chemical_state)
        waste = g.product(key + "_waste", waste_label, MaterialKind.WASTE)
        g.react(key, label, StepKind.CLEANUP,
                ((material, R), (spri, InputRole.SELECTION)), (retained, waste),
                changes_molecule=False, source=gex_source)
        g.discard(waste, "Physical SPRI fractions with unassigned material composition.")
        return retained

    end_prep_sup = gex_cleanup("gex_end_prep_upper", "Retain the 0.6× SPRI supernatant after end prep",
                               ready, waste_label="Excluded first bead-bound fraction")
    selected = gex_cleanup("gex_end_prep_cleanup", "Elute the second bead-bound fraction at 0.8× SPRI",
                           end_prep_sup, waste_label="Second SPRI supernatant and bead washes")
    adaptor_head = Segment("PN-2000094 long strand, paired head", ADAPTOR_LONG[:12], "r2", inferred=True)
    adaptor_tail = Segment("PN-2000094 long strand, single-stranded tail", ADAPTOR_LONG[12:],
                           "r2", inferred=True)
    adaptor_core = Segment("PN-2000094 short strand core", ADAPTOR_SHORT[:-1], "r2", inferred=True)
    adaptor_tip = Segment("PN-2000094 short strand 3′ dT", ADAPTOR_SHORT[-1], inferred=True)
    adapter_stock = Scene()
    adapter_stock.strand("adaptor long", [adaptor_head, adaptor_tail],
                         label="Adaptor Oligos PN-2000094 long strand (CG000317 Rev C)")
    adapter_stock.anneal("adaptor short", [adaptor_core, adaptor_tip], to="adaptor long",
                         pair=(adaptor_core.name, adaptor_head.name), unpaired=(adaptor_tip.name,),
                         label="PN-2000094 short strand")
    adapter = g.input("gex_adapter", "GEX Adaptor Oligos PN-2000094", MaterialKind.ADAPTER,
                      state=adapter_stock, inferred=True, source=ADAPTOR_SOURCE)
    ligase = g.input("gex_ligase", "GEX DNA ligase PN-220110/220131", MaterialKind.CATALYST,
                     source=gex_source)
    ligation_buffer = g.input("gex_ligation_buffer", "Guide Ligation Buffer PN-2000092",
                              MaterialKind.CONDITION, source=gex_source)
    recipient = selected.state.strands["top"]
    insert = selected.chemical_state.insert.segments[0]
    retained_dA = recipient.segs[-1]
    read2_side = Segment("Ligated PN-2000094 long strand", ADAPTOR_LONG, "r2", inferred=True)
    adapted_view = Scene()
    adapted_view.strand("retained GEX strand", [
        role("opposite GEX adapter arm", inferred=True), *recipient.segs, read2_side,
    ], label="INFERRED — adaptor-ligated cDNA with the printed PN-2000094 strands")
    adapted_view.junction("retained GEX strand", retained_dA.name, read2_side.name,
                          "cDNA 3′ dA to adaptor long-strand 5′ G")
    genomic_complement = selected.state.strands["bottom"].segs
    matched_tip = Segment("Adaptor short-strand 3′ dT", "T", inferred=True)
    sealed_core = Segment("Adaptor short strand core", ADAPTOR_SHORT[:-1], "r2", inferred=True)
    adapted_view.anneal("retained GEX duplex interval", [sealed_core, matched_tip, *genomic_complement],
                        to="retained GEX strand", pair=(insert.name + "'", insert.name),
                        unpaired=(genomic_complement[-1].name,))
    adapted_view.junction("retained GEX duplex interval", matched_tip.name,
                          genomic_complement[0].name, "Adaptor 3′ dT to cDNA 5′ end")
    adapted_view.note("retained GEX strand", f"The end-prep-derived {retained_dA.top} pairs with the "
                      "printed short-strand dT. CG000317 Rev C prints no 5′ phosphate on either adaptor strand.")
    comparison = deepcopy(selected.state)
    comparison.anneal("adaptor short", [Segment(matched_tip.name, "T", inferred=True)],
                      to="top", pair=(matched_tip.name, "top 3-prime dA"),
                      label="PN-2000094 short-strand 3′ dT")
    donor_contact = comparison.ligation_end(
        "adaptor short", matched_tip.name, polarity="3-prime",
        kind="cohesive", owner="adapter",
    )
    recipient_contact = next(end for end in comparison.overhangs
                             if end.strand == "top" and end.owner == "substrate")
    ligation_geometry = AdapterLigationGeometry.known(
        "cohesive", comparison, adapter.state, contact_pairs=((donor_contact, recipient_contact),),
        statement="CG000317 Rev C §3.3 prints PN-2000094 as a 33-nt long strand and a 13-nt short "
                  "strand whose 3′ dT overhangs the paired head. That dT pairs with the end-prepared "
                  "cDNA 3′ dA. ChAIR names the Multiome kit reagent without reprinting the strands.",
    )
    adapted = g.product("gex_adapted", "Adapter-ligated cDNA preparation", M,
                        state=adapted_view, inferred=True, source=gex_source)
    g.react("gex_ligation", "Ligate GEX adapters", StepKind.LIGATION,
            ((selected, R), (adapter, InputRole.STRUCTURAL), (ligase, C),
             (ligation_buffer, InputRole.CONDITION)), (adapted,),
            geometry=ligation_geometry, source=gex_source)
    recovered = gex_cleanup(
        "gex_ligation_cleanup", "Recover the 0.8× SPRI bead-bound cDNA and transfer 30 µL of cleared eluate (Rev G reference)",
        adapted, waste_label="Post-ligation supernatant, washes and residual material after eluate transfer")
    indexed = g.product("gex_indexed", "ChAIR-RNA indexed PCR product", M, state=RNA_LIBRARY)
    gex_index_source = "ChAIR Supplementary Information, step 81; Multiome CG000338 Rev G §7.5"
    gex_polymerase = g.input("gex_index_polymerase", "Guide GEX Amp Mix PN-2000047/2000131",
                             MaterialKind.CATALYST, source=gex_index_source, inferred=True)
    # CG000317 Rev C Appendix §3.5 prints the matching TT Set A reverse primer family.
    gex_reverse = Construct((
        Segment("P7", il.P7, "p7", inferred=True),
        Segment("TT Set A i7 (well not reported by ChAIR)", "N" * 10, "cbc", placeholder=True,
                inferred=True, feature=feature("chair.gex.i7", "sample_index", "fixed")),
        Segment("TT Set A partial Read 2", GEX_I7_ARM, "r2", inferred=True),
    ), name="Dual Index Plate TT Set A i7 primer family")
    _pcr(g, "gex_index_pcr", "INFERRED — amplify with GEX sample-index primers", recovered,
         "one well of Dual Index Plate TT Set A (guide PN-3000431)", gex_polymerase,
         indexed, source=gex_index_source, primers=(GEX_I5_PRIMER, gex_reverse),
         primer_source=TT_PRIMER_SOURCE, reverse_contact=True)
    indexed_sup = gex_cleanup("gex_index_upper", "Retain the 0.6× SPRI supernatant after index PCR",
                              indexed, waste_label="Excluded first bead-bound fraction")
    rna_lib = gex_cleanup("gex_index_cleanup",
                          "Recover 32 µL of eluate from the second bead-bound fraction at 0.8× SPRI",
                          indexed_sup, sequence_ready=True,
                          waste_label="Second SPRI supernatant and bead washes")
    rna_stock = reserve_final_qc("rna", rna_lib, 82)
    g.sequence(rna_stock, SequencingPlan(library=rna_stock.state, acquisition="unspecified",
        limitation="ChAIR-RNA is the separately prepared gene expression library analyzed by Cell Ranger. "
                   "The defining Methods report conversion and demultiplexing with bcl2fastq. "
                   "The K562 replicate 1 pipeline example uses RNA FASTQ R1 and R2. "
                   "ChAIR does not report instrument cycles or index-read acquisition."))

    g.annotate(SourceDiscrepancy(
        "permeabilize", "Permeabilization time differs between Methods and protocol",
        (SourceClaim("Methods 'ChAIR' (PMC12955729 JATS line 179)",
                     "permeabilized by 10 µl 0.1% SDS at RT for 2 h"),
         SourceClaim("Supplementary Information steps 4–5",
                     "incubate at RT for 1.5 h (to be optimized per cell type)")),
        "The graph names the SDS permeabilization without a duration.",
        "Both values are in the published article and its Supplementary Information.",
        "The protocol says the time must be optimized per cell type; which value applied to each dataset is not stated."))
    g.annotate(SourceDiscrepancy(
        "quench", "SDS-quench time differs",
        (SourceClaim("Methods 'ChAIR' (JATS line 179)", "Triton X-100, 37 °C for 20 min"),
         SourceClaim("Supplementary Information step 7", "37 °C for 15 min with shaking")),
        "The graph records the quench without a duration.",
        "Both are published originals for the same assay.",
        "Not resolved by the inspected sources."))
    g.annotate(SourceDiscrepancy(
        "declump_nuclei", "Declumping sonication differs",
        (SourceClaim("Methods 'ChAIR' (JATS line 179)", "sonicated for 1 second"),
         SourceClaim("Supplementary Information step 27", "sonicate with 43% for 1.5 s")),
        "The graph records a brief sonication without a duration or power.",
        "Both are published originals for the same assay.",
        "Not resolved by the inspected sources; immaterial to the drawn molecules."))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), source)
    return g.require_publishable()
