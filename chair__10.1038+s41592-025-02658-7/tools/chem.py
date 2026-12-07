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
          "ATAC shell is from the CG000338 Rev G appendix and the sample-index and cell-barcode "
          "values stay unassigned. Read lengths are not stated (\"sequenced in accordance with "
          "the manufacturer's guidelines\").")

# Supplementary Information, Addendum "Bridge linker preparation" (MOESM1 lines 375-376)
# and the published Methods (JATS line 179): 5'-/5Phos/CGTGATATT/iBIOdT/CACGACTCT-3' and
# 5'-/5Phos/GAGTCGTGAAATATCACGT-3'. The biotin is carried on the T at position 10.
BRIDGE_TOP = "CGTGATATTTCACGACTCT"
BRIDGE_BOTTOM = "GAGTCGTGAAATATCACGT"
BRIDGE_BIOTIN_POS = 10   # 1-based position of /iBIOdT/ in BRIDGE_TOP
MULTIOME_SPACER = "CGCGTCTG"   # CG000338 Rev G appendix p. 80, ATAC library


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
SEQUENCING_UNAVAILABLE = "Native primer placement, instrument cycles and the ChAIR kit revision remain open."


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


def _pcr(g, ident, label, template, primer_supply, hifi, out, *, source=None, reverse=None):
    """Preserve the protocol's separate additions and its combined primer stocks."""
    source = source or "Published ChAIR Supplementary Information, DNA and RNA library construction"
    if isinstance(primer_supply, tuple):
        a, b = (
            g.input(f"{ident}_primer_{position}", name, MaterialKind.OLIGO, source=source)
            for position, name in enumerate(primer_supply, 1)
        )
        supply_description = " and ".join(primer_supply)
    else:
        stock = g.input(ident + "_primer_stock", primer_supply,
                        MaterialKind.MOLECULAR, source=source)
        a, b = (
            g.product(f"{ident}_primer_{position}", f"Primer component {position} of {primer_supply}",
                      MaterialKind.OLIGO, state=reverse if position == 2 else None)
            for position in (1, 2)
        )
        g.react(ident + "_primer_components", "Identify the components of the supplied primer stock",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (a, b),
                changes_molecule=False, source=source)
        supply_description = primer_supply
    if reverse is None:
        geometry = PCRGeometry.unavailable(template.state, reason=(
            supply_description + " comes from a 10x kit. The kit revision, ordered "
            "primer sequences and occupied precursor sites remain unassigned."))
    else:
        geometry = StrandPCRGeometry(
            template.state, (PCRStrandContact("retained GEX strand", b.id, reverse, 20),),
            "The TT Set A reverse arm pairs on the retained guide-reference Read 2 tract. "
            "The historical study revision, distal contact and well remain open.")
    g.react(ident, label, StepKind.PCR,
            ((template, InputRole.TEMPLATE), (a, InputRole.STRUCTURAL),
             (b, InputRole.STRUCTURAL), (hifi, InputRole.CATALYST)), (out,),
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
    g.react("quench", "Quench SDS with Triton X-100 at 37 °C", StepKind.QUENCHING,
            ((perm, R), (triton, T)), (quenched,), changes_molecule=False)
    enzyme = g.input("restriction_enzyme", "AluI, or AluI + HpyCH4V (NEB)", MaterialKind.CATALYST)
    insert = Segment("Unassigned chromatin duplex interval", "XXXXXXXX", placeholder=True)
    blunt = Scene.duplex([insert], label="Selected blunt restriction fragment")
    digested = g.product("digested", "In-situ restricted chromatin", M, state=blunt)
    g.react("digest", "Digest in situ (37 °C, ≥2 h or overnight, CutSmart)",
            StepKind.DIGESTION, ((quenched, R), (enzyme, C)), (digested,))
    klenow = g.input("klenow", "Klenow fragment (3′→5′ exo−)", MaterialKind.CATALYST)
    datp = g.input("tail_datp", "dATP for tailing the restriction ends", MaterialKind.MOLECULAR)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphate=False),
                                 label="Selected dA-tailed chromatin fragment")
    tailed = g.product("a_tailed", "dA-tailed restriction ends", M, state=tailed_view)
    g.react("a_tail", "dA-tail restriction ends (37 °C 1 h)", StepKind.TAILING,
            ((digested, R), (klenow, C), (datp, S)), (tailed,))
    stopped = g.product("a_tail_stopped", "Heat-stopped dA-tailed chromatin", M, state=tailed_view)
    heat = g.input("heat_65", "65 °C, 20 min", MaterialKind.CONDITION)
    g.react("heat_stop", "Stop dA-tailing at 65 °C for 20 min", StepKind.THERMAL_TREATMENT,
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
    g.react("anneal_linker", "Anneal bridge-linker strands (95 °C, stepped ramp to 4 °C)",
            StepKind.HYBRIDIZATION, ((top, R), (bottom, S)), (linker,))
    ligase = g.input("t4_ligase", "T4 DNA ligase, NEB Quick ligation buffer", MaterialKind.CATALYST)
    contacts = g.product("contacts", "bridge-linked chromatin-contact junctions retained with RNA",
                         M, state=contact_state())
    g.react("proximity_ligation", "Ligate the bridge linker in situ (RT ≥4 h or 16 °C overnight)",
            StepKind.PROXIMITY_LIGATION, ((stopped, R), (linker, S), (ligase, C)), (contacts,))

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
    g.react("wash_filter", "Collect nuclei passing through the 20 µm strainer",
            StepKind.SELECTION, ((dispersed, R), (strainer, InputRole.SELECTION)),
            (nuclei, clumps), changes_molecule=False)
    g.discard(clumps, "Physically retained on the 20 µm strainer.")
    tn5_ends = g.input("atac_transposome_ends", "Tn5 adapter ends loaded in ATAC Enzyme B ("
                       + kit + ")", MaterialKind.ADAPTER)
    tn5 = g.input("atac_enzyme_b", "ATAC Enzyme B in ATAC Buffer B (" + kit + ")",
                  MaterialKind.CATALYST)
    tagged = g.product("tagged", "transposed nuclei carrying contact and accessible fragments", M)
    g.react("tagment", "Tagment 12,000 nuclei, 37 °C 1 h", StepKind.TAGMENTATION,
            ((nuclei, R), (tn5_ends, S), (tn5, C)), (tagged,))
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
    g.react("decrosslink", "Proteinase K, 65 °C 2 h (reverse crosslinks)",
            StepKind.DEPROTEINIZATION, ((broken, R), (pk, C)), (decrosslinked,))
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
    g.react("streptavidin_capture", "Capture biotinylated dsDNA on M-280 beads (RT 45 min)",
            StepKind.AFFINITY_CAPTURE, ((cleaned, R), (m280, InputRole.SELECTION)),
            (dna, cdna), changes_molecule=False, source=recovery_source)

    hifi = g.input("nebnext_hifi", "NEBNext High-Fidelity 2× PCR Master Mix", MaterialKind.CATALYST)
    dna_amp = g.product("dna_preamp", "pre-amplified ChAIR DNA", M, state=molecule("pre-amplified ChAIR DNA", (CELL, role("pre-amplified contact and accessible DNA"))))
    _pcr(g, "dna_preamp_pcr", "Pre-amplify on beads (72 °C 5 min; 7 cycles)", dna,
         "Pre-Amp Primers", hifi, dna_amp)
    spri = g.input("spriselect", "SPRIselect beads", MaterialKind.SELECTION)
    lost_m280 = g.product("used_m280", "Removed M-280 bead fraction", MaterialKind.WASTE)
    dna_eluate = g.product("dna_preamp_supernatant", "DNA pre-amplicons recovered off M-280 beads",
                           M, state=dna_amp.state)
    g.react("remove_m280_after_preamp", "Remove the M-280 beads on the magnet",
            StepKind.CLEANUP, ((dna_amp, R),), (dna_eluate, lost_m280),
            changes_molecule=False)
    g.discard(lost_m280, "M-280 beads and any material still associated with them")

    def spri_recovery(key, label, material, recovered_label):
        retained = g.product(key + "_retained", recovered_label, M, state=material.state)
        waste = g.product(key + "_waste", "SPRI supernatant and wash fractions",
                          MaterialKind.WASTE)
        g.react(key, label, StepKind.CLEANUP,
                ((material, R), (spri, InputRole.SELECTION)), (retained, waste),
                changes_molecule=False)
        g.discard(waste, "Excluded by the specified SPRI recovery")
        return retained

    dna_clean = spri_recovery("dna_preamp_cleanup", "Recover DNA pre-amplicons by 1.6× SPRI",
                              dna_eluate, "40 µL recovered DNA for sample-index PCR")
    dna_idx = g.product("dna_indexed", "sample-indexed ChAIR DNA", M)
    _pcr(g, "dna_index_pcr", "Sample-index PCR (7 cycles)", dna_clean,
         ("SI-PCR Primer B", "Sample Index N"), hifi, dna_idx)
    dna_lib = g.product("dna_library", "ChAIR-DNA library", MaterialKind.LIBRARY,
                        state=FINAL_LIBRARY)
    dna_rej = g.product("dna_size_rejects", "fragments outside the 0.55×/0.8× window",
                        MaterialKind.WASTE)
    dna_workup_source = "Published ChAIR Supplementary Information steps 69–71"
    purified_dna = g.product("dna_index_purified", "50 µL recovered DNA after 1× SPRI", M)
    first_waste = g.product("dna_index_cleanup_waste", "1× SPRI excluded fractions", MaterialKind.WASTE)
    g.react("dna_index_cleanup", "Purify indexed DNA with 1× SPRI", StepKind.CLEANUP,
            ((dna_idx, R), (spri, InputRole.SELECTION)), (purified_dna, first_waste),
            changes_molecule=False)
    g.discard(first_waste, "Excluded during initial indexed DNA cleanup")
    dna_size_aliquot = g.product("dna_size_aliquot", "48 µL purified DNA for double-sided selection", M)
    dna_after_qc_balance = g.product("dna_after_qc_balance", "Purified DNA outside the 48 µL allocation", M)
    g.react("dna_allocate_after_qc", "Carry 48 µL purified DNA into size selection after QC",
            StepKind.SPLIT, ((purified_dna, R),), (dna_size_aliquot, dna_after_qc_balance),
            changes_molecule=False, source=dna_workup_source)
    g.mark_terminal(Terminal(
        dna_after_qc_balance.id, Disposition.UNRESOLVED,
        "Qubit and Bioanalyzer QC precede selection. The individual QC aliquots and any reserve are unassigned."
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
                   "instrument cycles remain open."))

    cdna_clean = g.product("cdna_clean", "1.8× SPRI-purified cDNA component", M, state=cdna.state)
    cdna_rej = g.product("cdna_sup_rejects", "1.8× SPRI supernatant", MaterialKind.WASTE)
    g.react("cdna_cleanup", "1.8× SPRI of the M-280 supernatant", StepKind.CLEANUP,
            ((cdna, R), (spri, InputRole.SELECTION)), (cdna_clean, cdna_rej),
            changes_molecule=False)
    g.discard(cdna_rej, "SPRI supernatant removed; non-biotinylated DNA fate not stated")
    cdna_amp = g.product("cdna_preamp", "pre-amplified cDNA", M, state=cdna_clean.state)
    _pcr(g, "cdna_preamp_pcr", "Pre-amplify cDNA (72 °C 5 min; 7 cycles)",
         cdna_clean, "Pre-Amp Primers", hifi, cdna_amp)
    cdna_preamp_clean = spri_recovery(
        "cdna_preamp_cleanup", "Recover pre-amplified cDNA by 1.6× SPRI",
        cdna_amp, "35 µL recovered cDNA for amplification")
    cdna_full = g.product("cdna_amplified", "amplified cDNA", M, state=cdna_preamp_clean.state)
    _pcr(g, "cdna_amplification", "Amplify cDNA (7 cycles)", cdna_preamp_clean,
         "cDNA Primers", hifi, cdna_full)
    cdna_full_clean = spri_recovery(
        "cdna_amplification_cleanup", "Recover amplified cDNA by 0.6× SPRI",
        cdna_full, "42 µL recovered cDNA for GEX library construction")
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
                          label="Representative GEX cDNA ends; 5′ modifications unassigned"),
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
    adapter_stock = Scene()
    adapter_stock.strand("Rev G adapter stock", (
        role("Ordered strands and termini unassigned"),
    ), label="Adaptor Oligos PN-2000094")
    adapter = g.input("gex_adapter", "GEX adaptor oligo stock", MaterialKind.ADAPTER,
                      state=adapter_stock, source=gex_source)
    ligase = g.input("gex_ligase", "GEX DNA ligase PN-220110/220131", MaterialKind.CATALYST,
                     source=gex_source)
    ligation_buffer = g.input("gex_ligation_buffer", "Guide Ligation Buffer PN-2000092",
                              MaterialKind.CONDITION, source=gex_source)
    recipient = selected.state.strands["top"]
    insert = selected.chemical_state.insert.segments[0]
    retained_dA = recipient.segs[-1]
    read2_side = Segment("Read 2-side tract", il.INDEX1_PRIMER, "r2", inferred=True)
    adapted_view = Scene()
    adapted_view.strand("retained GEX strand", [
        role("opposite GEX adapter arm", inferred=True), *recipient.segs,
        role("unresolved junction", inferred=True), read2_side,
    ], label="INFERRED — pre-indexing cDNA in the CG000338 Rev G reference")
    genomic_complement = selected.state.strands["bottom"].segs
    matched_tip = Segment("Reference adapter-derived dT", "T", inferred=True)
    adapted_view.anneal("retained GEX duplex interval", [matched_tip, *genomic_complement],
                        to="retained GEX strand", pair=(insert.name + "'", insert.name),
                        unpaired=(genomic_complement[-1].name,))
    adapted_view.junction("retained GEX duplex interval", matched_tip.name,
                          genomic_complement[0].name, "Conditional 3′ dT to cDNA 5′ end seal")
    read2_complement = Segment("Read 2-side tract complement", revcomp(read2_side.top), "r2", inferred=True)
    adapted_view.anneal("reference Read 2-side complement", [read2_complement],
                        to="retained GEX strand", pair=(read2_complement.name, read2_side.name))
    adapted_view.note("retained GEX strand", f"The end-prep-derived {retained_dA.top} carries into "
                      "this representative orientation. The complementary dT boundary illustrates one reference seal. "
                      "The complete donor and study-specific bond occupancy remain unresolved.")
    adapted = g.product("gex_adapted", "Adapter-ligated cDNA preparation", M,
                        state=adapted_view, inferred=True, source=gex_source)
    g.react("gex_ligation", "Ligate GEX adapters", StepKind.LIGATION,
            ((selected, R), (adapter, InputRole.STRUCTURAL), (ligase, C),
             (ligation_buffer, InputRole.CONDITION)), (adapted,),
            geometry=AdapterLigationGeometry.unavailable(
                "The Rev G p. 19 diagram places the Read 2-side tract before sample-index PCR. "
                "The separate CG000317 Rev B p. 70 reference supplies a conditional dT tip "
                "for the same part number. Study adapter strands and the sealed junction remain open.",
                selected.state, adapter.state), source=gex_source)
    comparison = deepcopy(selected.state)
    comparison.anneal("reference dT tip", [matched_tip],
                      to="top", pair=(matched_tip.name, "top 3-prime dA"), label="Conditional adapter tip")
    donor_contact = comparison.ligation_end(
        "reference dT tip", matched_tip.name, polarity="3-prime",
        kind="cohesive", owner="adapter",
    )
    recipient_contact = next(end for end in comparison.overhangs
                             if end.strand == "top" and end.owner == "substrate")
    reference = AdapterLigationGeometry.known(
        "cohesive", comparison, contact_pairs=((donor_contact, recipient_contact),),
        statement="CG000317 Rev B p. 70 prints a terminal dT for the same part number. "
                  "Its selected pairing with the retained top-strand dA is checked. "
                  "The actual ChAIR oligo and sealed junction remain open.",
    )
    g.annotate(DetailView("gex_ligation", "INFERRED — conditional PN-2000094 contact",
                          reference.statement, reference))
    recovered = gex_cleanup(
        "gex_ligation_cleanup", "Recover the 0.8× SPRI bead-bound cDNA and transfer 30 µL of cleared eluate (Rev G reference)",
        adapted, waste_label="Post-ligation supernatant, washes and residual material after eluate transfer")
    indexed = g.product("gex_indexed", "ChAIR-RNA indexed PCR product", M, state=RNA_LIBRARY)
    gex_index_source = "ChAIR Supplementary Information, step 81; Multiome CG000338 Rev G §7.5"
    gex_polymerase = g.input("gex_index_polymerase", "Guide GEX Amp Mix PN-2000047/2000131",
                             MaterialKind.CATALYST, source=gex_index_source, inferred=True)
    # CG000317 Rev C Appendix §3.5 prints the matching TT Set A reverse primer family.
    gex_reverse = Construct((
        Segment("P7", il.P7),
        Segment("Unassigned TT Set A i7", "N" * 10, placeholder=True,
                feature=feature("chair.gex.i7", "sample_index", "unknown")),
        Segment("TT Set A reverse 3′ arm", il.TRUSEQ_READ2[:20]),
    ))
    _pcr(g, "gex_index_pcr", "INFERRED — amplify with GEX sample-index primers", recovered,
         "one well of Dual Index Plate TT Set A (guide PN-3000431)", gex_polymerase,
         indexed, source=gex_index_source + "; CG000317 Rev C Appendix §3.5", reverse=gex_reverse)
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
                   "Instrument cycles and separate index acquisition remain open."))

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
