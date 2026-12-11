"""Protocol-owned source, molecular workflow and reaction graph.

Source scope (round 2026-10-17-breadth-first-11): published NAR article PMC11724362
Methods "Single-cell encapsulation and mRNA barcoding using inDrops platform",
"inDrops-2 (IVT) sequencing library preparation", "inDrops-2 (TS) sequencing library
preparation" and "Barcoded hydrogel bead synthesis" (JATS .txt lines 105-125), and the
corrected Supplementary Tables workbook, Table S1 (xlsx.txt lines 16-55), S2/S4 heads.
The two branches use different beads (v1 vs v2) and different library construction, so
they split before encapsulation rather than after a shared RT.
"""
import illumina as il
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import chain, molecule, role
from extended_protocols import Definition, CELL, UMI, ident

DEFINITION = Definition(
    'inDrops-2', '10.1093/nar/gkae1312',
    'Juzėnas et al., Nucleic Acids Research (2025)',
    'Open-source droplet capture with two separately validated library routes: v1 T7-promoter '
    'beads followed by IVT linear amplification, or v2 beads with in-droplet template switching '
    'followed by cDNA PCR, enzymatic fragmentation and adapter ligation.',
    'Read 1 reads the bead cell barcode and UMI; Read 2 reports the transcript insert; '
    'i7 reads the PE2 sample index.',
    '01_indrops_2.html')

SAMPLE = ident("sample index", "sample_index", "sample_index", length=6)
TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = (f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a>, '
          'Methods and corrected Supplementary Table S1.')
SUMMARY = DEFINITION.summary
CAVEAT = (
    'SOURCE DISCREPANCY — v1 (IVT) bead primer: the article Methods ("Synthesis of V1 beads") prints '
    'the full-length primer as /5Acryd/PC/CGATGACG…ATACCACCATGG…CCGATCT[11 positions]'
    'GAGTGATTGCTTGTGACGCCTT[8]NNNNNNNN(T)19, whereas corrected Table S1 prints '
    'CGATTGATCAACG…[10 positions]…[8]NNNNNN(T)19V; Table S2 bc2 primers carry an N8 window '
    'and (A)19, and Table S2 bc1 barcodes vary in length. The model draws only role-level '
    'barcode/UMI segments and does not choose a UMI length or 5′ stub. '
    'SOURCE DISCREPANCY — v2 (TS) bead stub: Methods prints /5Acryd/CGATGACG(PC)CTACACGACGCTCTTC-3′, '
    'while Table S1 lists a "V4 DNA stub" ending …CTCTTCCGATCT; the Methods full-length v2 primer '
    'ends in (T)18, Table S1 in (T)19. The differing stub and terminal poly(dT) extent remain unassigned. '
    'INFERRED — the TS adapter alignment and local 3′ dA-to-adapter bond are derived from '
    'the printed adapter strands and the reported dA-tailed substrate. The companion junction '
    'requires a fragment 5′ phosphate, which remains unassigned for this model.')

FINAL_LIBRARY = Construct((
    role("PE1 / Illumina Read 1 end"), CELL, UMI, role("oligo(dT)"),
    role("3-prime transcript insert"), role("PE2 / Illumina Read 2 site"), SAMPLE,
    role("P7 end")), name=TITLE + " final library roles")
SEQ_PRIMERS = ()
FINAL_CAPTION = DEFINITION.endpoint
SEQUENCING_INTRO = DEFINITION.endpoint
READ_LENGTHS = None
SEQUENCING_ENDING = (
    'Reported acquisition: IVT branch R1 54, i7 8, R2 ≥35 cycles (NextSeq550/HiSeq2500); '
    'TS branch R1 28, i7 8, R2 35–92 cycles (MiSeq/HiSeq2500/NextSeq550/NovaSeq6000). '
    'The printed PE2 indexes are 6 nt, so the 8-cycle i7 read extends past the index.')
SEQUENCING_UNAVAILABLE = (
    "The article does not print the sequencing primers; this role-level model does not place them "
    "on the PE1/PE2 sites.")

_IVT_SEQ = ("IVT branch: R1 54 cycles (cell barcode + UMI), i7 8 cycles, R2 ≥35 cycles "
            "(insert), per Methods 'inDrops-2 (IVT) sequencing library preparation'.")
_TS_SEQ = ("TS branch: R1 28 cycles (8+4+8 cell barcode/linker + 8 UMI), i7 8 cycles, R2 35–92 "
           "cycles (insert), per Methods 'inDrops-2 (TS) sequencing library preparation'.")


PE2_INDEX_TAIL = "GTGACTGGAGTTC"
TS_PE2_INDEX_TAIL = PE2_INDEX_TAIL + "AGACGTGT"


def pe2_index_primer(*, ts=False):
    """Common Table S1 order with the selected six-base member unresolved."""
    return Construct([
        Segment("P7", il.P7),
        Segment("Six-base i7 sample index", "N" * 6, placeholder=True,
                feature=SAMPLE.feature),
        Segment("PE2 primer 3′ arm", TS_PE2_INDEX_TAIL if ts else PE2_INDEX_TAIL,
                note="Terminal G*T phosphorothioate bond in Table S1" if ts else ""),
    ], name="PE2-ind family, selected member unassigned")


IVT_INDEX_FWD = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA"
TS_INDEX_FWD = IVT_INDEX_FWD + "CGCTCTTCCGATCT"
TS_CDNA_FWD = "CTACACGACGCTCTTCCGATCT"
TS_CDNA_REV = "AAGCAGTGGTATCAACGCAGAGT"
TS_TSO_DNA = TS_CDNA_REV + "ACAT"

TS_LIGATION_FWD = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
TS_LIGATION_REV = "GCTCTTCCGATCT"


def ts_adapter_parts():
    """Split Table S1's adapter at its checked terminal pairing."""
    span = len(TS_LIGATION_REV) - 1
    core = TS_LIGATION_FWD[:span]
    if revcomp(core) != TS_LIGATION_REV[:span]:
        raise ValueError("The published inDrops-2 ligation strands do not pair")
    return (
        [Segment("FWD paired core", core),
         Segment("FWD distal arm", TS_LIGATION_FWD[span:], "r2"),
         Segment("Terminal ddC", "C", note="Table S1 /3ddC terminator")],
        [Segment("REV paired core", TS_LIGATION_REV[:span]),
         Segment("REV terminal T", TS_LIGATION_REV[span:])],
    )


def ts_adapter_scene():
    forward, reverse = ts_adapter_parts()
    scene = Scene()
    scene.strand("FWD", forward, label="Table S1 Ligation FWD", mod5="/5Phos/", mod3="blocked")
    scene.anneal("REV", reverse, to="FWD", pair=("REV paired core", "FWD paired core"),
                 label="Table S1 Ligation REV", mod5="/5AmMC6/")
    scene.overhang("REV", "REV terminal T", polarity="3-prime", text="INFERRED — 3′ T ligating overhang")
    return scene


def ts_fragment_parts():
    body = [role("Read 1 site"), CELL, UMI, role("oligo(dT)"), role("3-prime transcript insert")]
    return body, [*body, Segment("3′ dA tail", "A", inferred=True)], complement_segments(body)


def ts_ligation_fragment():
    body, tailed, partner = ts_fragment_parts()
    scene = Scene()
    scene.strand("tailed", tailed, label="INFERRED — barcode-end fragment with a dA tail")
    scene.anneal("companion", partner, to="tailed", pair=(partner[0].name, body[-1].name),
                 unpaired=tuple(part.name for part in partner if part.placeholder))
    scene.overhang("tailed", "3′ dA tail", polarity="3-prime", owner="substrate",
                   text="source-reported A-tail")
    return scene


def ts_ligation_product():
    body, tailed, partner = ts_fragment_parts()
    forward, reverse = ts_adapter_parts()
    scene = Scene()
    scene.strand("joined", [*tailed, *forward],
                 label="INFERRED — fragment joined to adapter FWD", mod3="blocked")
    scene.anneal("companion", partner, to="joined", pair=(partner[0].name, body[-1].name),
                 unpaired=tuple(part.name for part in partner if part.placeholder))
    scene.anneal("REV", reverse, to="joined", pair=("REV paired core", "FWD paired core"),
                 label="paired adapter REV", mod5="/5AmMC6/")
    scene.junction("joined", "3′ dA tail", "FWD paired core", "fragment dA 3′OH → FWD 5′P")
    scene.note("joined", "Reciprocal sealing requires a fragment 5′ phosphate. Its occupancy is unassigned.")
    return scene


def oligos():
    """Table S1 (corrected workbook) strings, verbatim apart from removed spaces."""
    return (
        "<b>IVT branch</b>",
        "V1 DNA stub primer 5′-/5Acryd/PC/CGATTGATCAACGTAATACGACTCACTATAGGGATACCATCTACACTCTTTCCCTACACGACGCTCTTCCG-3′",
        "PE2-N6 (2nd step RT primer) 5′-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTNNNNNN-3′",
        f"PE1 (PCR primer) 5′-{IVT_INDEX_FWD}-3′",
        "PE2-Ind1 (indexing primer) 5′-CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTC-3′ (Ind2–6 differ in the 6-nt index)",
        "<b>Template-switching branch</b>",
        "Full length RT primer (v2 design) 5′-CTACACGACGCTCTTCCGATCT[12345678]CATG[12345678]NNNNNNNNTTTTTTTTTTTTTTTTTTT-3′",
        "TSO 5′-AAGCAGTGGTATCAACGCAGAGTACATrGrGrG-3′",
        "cDNA FWD primer 5′-CTACACGACGCTCTTCCGATCT-3′",
        "cDNA REV primer 5′-AAGCAGTGGTATCAACGCAGAGT-3′",
        f"Ligation FWD primer 5′-/5Phos/{TS_LIGATION_FWD}/3ddC/-3′",
        f"Ligation REV primer 5′-/5AmMC6/{TS_LIGATION_REV}-3′ (annealed with Ligation FWD)",
        f"Forward PCR index primer 5′-{TS_INDEX_FWD[:-1]}*{TS_INDEX_FWD[-1]}-3′",
        "PE2-ind1 5′-CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTG*T-3′ (* phosphorothioate; ind2–6 differ in the 6-nt index)",
    )


def workflow():
    return chain(molecule("cell and barcoded hydrogel bead in a droplet", (role("poly(A) RNA"), CELL, UMI)), (
        ("Photo-release the bead primer, lyse and reverse-transcribe (TSO present only in the TS branch)",
         molecule("barcoded first-strand cDNA", (CELL, UMI, role("oligo(dT)"), role("3-prime transcript cDNA"))),
         "Cell barcode and UMI are copied into every captured molecule."),
        ("IVT: second strand, T7 IVT, RNA fragmentation, PE2-N6 RT; TS: cDNA PCR, FS fragmentation, adapter ligation",
         molecule("adapter-bearing inDrops-2 fragment", (CELL, UMI, role("3-prime transcript insert"), role("PE2 site"))),
         "Two different routes reach the same read roles."),
        ("Index PCR",
         molecule("inDrops-2 library", (CELL, UMI, role("3-prime transcript insert"), SAMPLE)),
         "PE1/PE2-Ind (IVT) or Forward PCR index/PE2-ind (TS) primers."),
    ))


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    final = FINAL_LIBRARY
    source = f"{d.citation}; doi:{d.doi}; Methods and corrected Table S1"
    graph = ProtocolGraph(d.title, authority=source)
    reviewed: list[str] = []

    def inp(ident_, label, kind, **kw):
        reviewed.append(ident_)
        return graph.input(ident_, label, kind, **kw)

    def step(ident_, label, kind, inputs, outputs, **kw):
        reviewed.append(ident_)
        graph.react(ident_, label, kind, inputs, outputs, **kw)

    def prod(ident_, label, parts, kind=MaterialKind.MOLECULAR):
        return graph.product(ident_, label, kind, state=molecule(label, parts))

    def recover_droplet_cdna(prefix, emulsion):
        conditions = inp(prefix + "_rt_stop_conditions", "Source heat inactivation after droplet RT",
                         MaterialKind.CONDITION)
        stopped = graph.product(prefix + "_stopped_emulsion", "Post-RT emulsion after enzyme inactivation",
                                MaterialKind.MOLECULAR, state=emulsion.state,
                                chemical_state=emulsion.chemical_state)
        step(prefix + "_stop_droplet_rt", "Heat-inactivate the droplet RT reaction",
             StepKind.THERMAL_TREATMENT,
             ((emulsion, InputRole.TEMPLATE), (conditions, InputRole.CONDITION)), (stopped,))
        breaker = inp(prefix + "_emulsion_breaker", "Perfluorooctanol for emulsion breaking",
                      MaterialKind.CONDITION)
        aqueous = graph.product(prefix + "_aqueous_cdna", "Barcoded cDNA and hydrogel beads in the supernatant",
                                MaterialKind.MOLECULAR, state=emulsion.state,
                                chemical_state=emulsion.chemical_state)
        residual = graph.product(prefix + "_emulsion_residual", "Bottom phase after emulsion breaking",
                                 MaterialKind.WASTE)
        step(prefix + "_break_emulsion", "Break the emulsion and recover the cDNA-containing supernatant",
             StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (breaker, InputRole.CONDITION)),
             (aqueous, residual), changes_molecule=False)
        graph.discard(residual, "Bottom phase excluded before filtration.")
        column = inp(prefix + "_droplet_filter", "Centrifugal filter for removal of hydrogel beads",
                     MaterialKind.SELECTION)
        flowthrough = graph.product(prefix + "_droplet_flowthrough", "Filtered barcoded cDNA",
                                    MaterialKind.MOLECULAR, state=emulsion.state,
                                chemical_state=emulsion.chemical_state)
        retained_beads = graph.product(prefix + "_filtered_beads", "Hydrogel beads retained by the filter",
                                       MaterialKind.WASTE)
        step(prefix + "_filter_cdna", "Filter out the hydrogel beads and retain the cDNA flow-through",
             StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
             (flowthrough, retained_beads), changes_molecule=False)
        graph.discard(retained_beads, "Retained on the filter; cDNA recovery is unassigned.")
        return flowthrough

    def select_library(prefix, amplified):
        beads = inp(prefix + "_size_beads", "0.6–0.8× SPRIselect dual-size selection",
                    MaterialKind.SELECTION)
        library = graph.product(prefix + "_library", "Size-selected inDrops-2 library",
                                MaterialKind.LIBRARY, state=final)
        offsize = graph.product(prefix + "_offsize", "Nonretained size-selection fractions",
                                MaterialKind.WASTE)
        step(prefix + "_size_select", "Select the post-PCR library size window",
             StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
             (library, offsize))
        graph.discard(offsize, "Material outside the retained SPRI fraction.")
        return library

    def prepare_sequencing(prefix, library, protocol, qc_step, loading_step, concentration):
        qc_source = f"Published Supplementary Protocol {protocol}, step {qc_step}."
        qc = graph.product(prefix + "_final_dna_qc", "Diluted library aliquot for High Sensitivity DNA chip",
                           MaterialKind.QC)
        stock = graph.product(prefix + "_sequencing_stock", "Indexed library retained for sequencing",
                              MaterialKind.LIBRARY, state=library.state)
        step(prefix + "_allocate_final_qc", "Take a separate aliquot for final DNA size analysis",
             StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qc, stock),
             changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(qc.id, Disposition.QC, "After dilution, analyzed on a High Sensitivity DNA chip."))
        loading_source = f"Published Supplementary Protocol {protocol}, step {loading_step}."
        dilution = inp(prefix + "_loading_dilution", concentration, MaterialKind.CONDITION,
                       source=loading_source)
        prepared = graph.product(prefix + "_loading_prep", "Diluted sequencing library",
                                 MaterialKind.LIBRARY, state=stock.state)
        step(prefix + "_dilute_for_sequencing", "Dilute the retained library for sequencing",
             StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
             (prepared,), changes_molecule=False, source=loading_source)
        return prepared

    cells = graph.input(
        "cells", "single-cell suspension", MaterialKind.BIOLOGICAL,
        state=molecule("single-cell suspension", (role("poly(A) RNA"),)), primary=True)
    reviewed.append("cells")
    ivt_cells = graph.product("ivt_cells", "cells loaded with v1 beads (IVT branch)",
                              MaterialKind.BIOLOGICAL, state=cells.state)
    ts_cells = graph.product("ts_cells", "cells loaded with v2 beads (TS branch)",
                             MaterialKind.BIOLOGICAL, state=cells.state)
    step("choose_branch", "Choose the IVT (v1 beads) or TS (v2 beads + TSO) implementation",
         StepKind.SPLIT, ((cells, InputRole.TEMPLATE),), (ivt_cells, ts_cells),
         changes_molecule=False)

    first_parts = (CELL, UMI, role("oligo(dT)"), role("3-prime transcript cDNA"))

    # IVT branch -------------------------------------------------------------
    v1 = inp("v1_bead_primer", "photo-released v1 bead primer (T7 promoter, PE1 Read 1 site, "
             "two-part cell barcode, UMI, oligo(dT))", MaterialKind.OLIGO)
    maxima = inp("ivt_rt_enzyme", "Maxima H minus reverse transcriptase", MaterialKind.CATALYST)
    ivt_first = prod("ivt_first_strand", "v1-barcoded first-strand cDNA (T7 promoter 5′)",
                     (role("T7 promoter"), role("PE1 Read 1 site"), *first_parts))
    step("ivt_rt", "Encapsulate, photo-release (350 nm), lyse and reverse-transcribe in droplets",
         StepKind.REVERSE_TRANSCRIPTION,
         ((ivt_cells, InputRole.TEMPLATE), (v1, InputRole.STRUCTURAL),
          (maxima, InputRole.CATALYST)), (ivt_first,))
    recovered_ivt = recover_droplet_cdna("ivt", ivt_first)
    sss = inp("ivt_second_strand_module", "NEBNext Ultra II non-directional second strand synthesis module",
              MaterialKind.CATALYST)
    promoter = Segment("T7 promoter", "TAATACGACTCACTATAGGG")
    handle = Segment("middle and PE1", "ATACCACCATGGCTCTTTCCCTACACGACGCTCTTCCGATCT")
    coding = Construct((role("uncertain upstream stub"), promoter, handle, *first_parts),
                       name="Selected v1 cDNA with source-invariant promoter and PE1 regions")
    duplex = Scene.duplex(list(coding), label=coding.name,
                          unpaired=tuple(part.name + "'" for part in coding if part.is_role_token()))
    ivt_ds = graph.product("ivt_ds_cdna", "double-stranded T7-promoter cDNA",
                           MaterialKind.MOLECULAR, state=duplex)
    step("ivt_second_strand", "Second-strand synthesis (2.5 h 16 °C, 20 min 65 °C)",
         StepKind.EXTENSION, ((recovered_ivt, InputRole.TEMPLATE), (sss, InputRole.CATALYST)),
         (ivt_ds,))
    t7 = inp("ivt_t7_polymerase", "HiScribe T7 High Yield RNA synthesis kit", MaterialKind.CATALYST)
    retained_coding = Construct(ivt_ds.state.strands["top"].segs)
    retained_promoter = next(part for part in retained_coding if part.name == promoter.name)
    retained_handle = next(part for part in retained_coding if part.name == handle.name)
    start = retained_promoter.top[-3:]
    transcript = Scene()
    transcript.strand("aRNA", (
        Segment("Initial transcribed GGG", start),
        Segment(retained_handle.name, retained_handle.top.replace("T", "U")),
        CELL, UMI, role("copied poly(U)"), role("transcript RNA copy"),
    ), at=retained_coding.span(retained_promoter.name)[1] - len(start),
        label="Released antisense RNA in the transcribed register")
    arna = graph.product("ivt_rna", "amplified antisense RNA",
                         MaterialKind.MOLECULAR, state=transcript)
    template_carryover = graph.product("ivt_template_carryover", "Co-present IVT DNA templates",
                                       MaterialKind.MOLECULAR, state=ivt_ds.state)
    step("ivt", "Linearly amplify by T7 in vitro transcription (15 h, 37 °C)",
         StepKind.TRANSCRIPTION, ((ivt_ds, InputRole.TEMPLATE), (t7, InputRole.CATALYST)),
         (arna, template_carryover))
    ivt_beads = inp("ivt_recovery_beads", "SPRIselect for post-IVT RNA recovery", MaterialKind.SELECTION)
    purified = graph.product("ivt_purified_rna", "Purified amplified RNA", MaterialKind.MOLECULAR,
                             state=arna.state)
    removed = graph.product("ivt_recovery_waste", "Removed post-IVT bead cleanup fractions",
                            MaterialKind.WASTE)
    step("ivt_recovery", "Recover amplified RNA by SPRIselect", StepKind.CLEANUP,
         ((arna, InputRole.TEMPLATE), (template_carryover, InputRole.TEMPLATE),
          (ivt_beads, InputRole.SELECTION)), (purified, removed),
         changes_molecule=False)
    graph.discard(removed, "Excluded during RNA recovery; template DNA partition remains unassigned.")
    qc = graph.product("ivt_rna_qc", "RNA Pico sample for quality and yield", MaterialKind.QC)
    retained = graph.product("ivt_rna_for_fragmentation", "Amplified RNA retained for fragmentation",
                             MaterialKind.MOLECULAR, state=purified.state)
    step("allocate_ivt_qc", "Withdraw a BioAnalyzer RNA Pico aliquot", StepKind.SPLIT,
         ((purified, InputRole.TEMPLATE),), (qc, retained), changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Used for the post-IVT RNA Pico assay."))
    frag = inp("ivt_rna_fragmentation", "Ambion RNA fragmentation reagent (70 °C, 2.5 min)",
               MaterialKind.CONDITION)
    arna_frag = prod("ivt_rna_fragments", "barcode-bearing amplified RNA fragments",
                     (role("PE1 Read 1 site"), CELL, UMI, role("copied poly(U)"), role("3-prime transcript fragment")))
    other_frag = graph.product("ivt_internal_fragments", "internal RNA fragments lacking the barcode end",
                               MaterialKind.MOLECULAR,
                               state=molecule("internal RNA fragment", (role("transcript RNA fragment"),)))
    step("ivt_fragment", "Fragment the amplified RNA",
         StepKind.FRAGMENTATION, ((retained, InputRole.TEMPLATE), (frag, InputRole.CONDITION)),
         (arna_frag, other_frag))
    edta = inp("ivt_fragmentation_stop", "EDTA fragmentation stop", MaterialKind.CONDITION)
    fragment_mix = Scene()
    for name, material in (("barcode-bearing RNA", arna_frag), ("internal RNA", other_frag)):
        fragment_mix.strand(name, material.state.strands["molecule"].segs,
                            label="Independent " + name + " fragment class")
    stopped = graph.product("ivt_stopped_rna", "Stopped mixture of barcode-bearing and internal fragments",
                            MaterialKind.MOLECULAR, state=fragment_mix)
    step("stop_ivt_fragmentation", "Stop RNA fragmentation with EDTA", StepKind.QUENCHING,
         ((arna_frag, InputRole.TEMPLATE), (other_frag, InputRole.TEMPLATE), (edta, InputRole.CONDITION)),
         (stopped,), changes_molecule=False)
    fragment_beads = inp("ivt_fragment_recovery_beads", "SPRIselect for fragmented RNA recovery",
                         MaterialKind.SELECTION)
    recovered = graph.product("ivt_recovered_fragments", "Recovered RNA fragment mixture",
                              MaterialKind.MOLECULAR, state=stopped.state)
    fragment_waste = graph.product("ivt_fragment_recovery_waste", "Removed bead cleanup fractions",
                                   MaterialKind.WASTE)
    step("recover_ivt_fragments", "Purify fragmented RNA before random-primed RT", StepKind.CLEANUP,
         ((stopped, InputRole.TEMPLATE), (fragment_beads, InputRole.SELECTION)),
         (recovered, fragment_waste), changes_molecule=False)
    graph.discard(fragment_waste, "Removed during recovery; individual fragment-class recovery is unassigned.")
    pe2_arm = Segment("PE2 priming handle", "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT")
    random_arm = Segment("Random RT hexamer", "N" * 6, placeholder=True)
    pe2n6 = inp("pe2_n6", "PE2-N6 random-hexamer RT primer", MaterialKind.OLIGO,
                state=Construct([pe2_arm, random_arm]))
    primescript = inp("ivt_second_rt_enzyme", "PrimeScript reverse transcriptase", MaterialKind.CATALYST)
    second_rt_view = Scene()
    second_rt_view.strand(
        "barcode-bearing cDNA", [pe2_arm, random_arm, role("Copied transcript fragment"),
                                role("Copied poly(U) interval"),
                                *complement_segments([UMI, CELL]),
                                role("Copied PE1-side interval, extent unresolved")],
        label="Representative barcode-bearing second-step cDNA",
    )
    second_rt_view.strand(
        "internal cDNA", [pe2_arm, random_arm, role("Copied internal RNA fragment")],
        label="Independent candidate copy of an internal RNA fragment",
    )
    ivt_cdna = graph.product("ivt_cdna", "PE2-tagged second-step cDNA mixture",
                             MaterialKind.MOLECULAR, state=second_rt_view)
    step("ivt_second_rt", "Random-prime the RNA fragments with PE2-N6 and reverse-transcribe",
         StepKind.REVERSE_TRANSCRIPTION,
         ((recovered, InputRole.TEMPLATE), (pe2n6, InputRole.STRUCTURAL),
          (primescript, InputRole.CATALYST)), (ivt_cdna,))
    cdna_beads = inp("ivt_cdna_recovery_beads", "SPRIselect for second-step cDNA recovery",
                     MaterialKind.SELECTION)
    purified_cdna = graph.product("ivt_purified_cdna", "Purified second-step cDNA mixture",
                                   MaterialKind.MOLECULAR, state=ivt_cdna.state)
    cdna_waste = graph.product("ivt_cdna_recovery_waste", "Removed cDNA cleanup fractions",
                               MaterialKind.WASTE)
    step("recover_ivt_cdna", "Bead-purify the second-step cDNA before indexing", StepKind.CLEANUP,
         ((ivt_cdna, InputRole.TEMPLATE), (cdna_beads, InputRole.SELECTION)),
         (purified_cdna, cdna_waste), changes_molecule=False)
    graph.discard(cdna_waste, "Removed during cDNA cleanup; class-specific recovery is unassigned.")
    pe1 = inp("ivt_pe1", "PE1 PCR primer", MaterialKind.OLIGO,
              state=Construct([Segment("Published PE1 primer", IVT_INDEX_FWD)]))
    pe2ind = inp("ivt_pe2_ind", "PE2-Ind1–6 indexing primer", MaterialKind.OLIGO,
                 state=pe2_index_primer(), source="Published corrected Table S1, inDrops-2 (IVT).")
    kapa = inp("ivt_kapa", "KAPA HiFi HotStart PCR mix", MaterialKind.CATALYST)
    ivt_amp = graph.product("ivt_amplified", "inDrops-2 (IVT) sequencing library",
                            MaterialKind.LIBRARY, state=final)
    step("ivt_pcr", "Index PCR (12 cycles)",
         StepKind.PCR,
         ((purified_cdna, InputRole.TEMPLATE), (pe1, InputRole.STRUCTURAL),
          (pe2ind, InputRole.STRUCTURAL), (kapa, InputRole.CATALYST)), (ivt_amp,),
         geometry=PCRGeometry.unavailable(
             purified_cdna.state, reason="Table S1 prints PE1 and PE2-Ind sequences; this role-level model "
             "does not establish the PE1 footprint on the actual cleaned second-step cDNA; "
             "the selected PE2-Ind member and both occupied contacts remain unresolved."))
    ivt_lib = select_library("ivt", ivt_amp)
    ivt_prepared = prepare_sequencing("ivt", ivt_lib, 1, 10, 11, "10 pM for the HiSeq2500 reference setup")
    phix = inp("ivt_phix", "PhiX Control v3 loading library (FC-110-3001)", MaterialKind.MOLECULAR,
               source="Published Supplementary Protocol 1, step 11.")
    pooled_state = Scene.duplex(
        list(ivt_prepared.state), label="Indexed native IVT library component",
        unpaired=tuple(part.name + "'" for part in ivt_prepared.state if part.is_role_token()))
    pooled_state.strand("PhiX control", [Segment("Unassigned PhiX library interval", "N" * 8,
                                                placeholder=True)],
                        label="Separate PhiX control library component")
    ivt_loaded = graph.product("ivt_loaded", "IVT HiSeq2500 reference pool with 7.5% PhiX",
                               MaterialKind.LIBRARY, state=pooled_state)
    step("ivt_add_phix", "Add the PhiX control library for the IVT reference run",
         StepKind.GENERIC, ((ivt_prepared, InputRole.TEMPLATE), (phix, InputRole.SPIKE_IN)),
         (ivt_loaded,), changes_molecule=False, source="Published Supplementary Protocol 1, step 11.")
    graph.sequence(ivt_loaded, SequencingPlan(
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 54, "Index 1 (i7)": 8, "Read 2": 58},
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        limitation="Selected Supplementary Protocol 1 step 11 HiSeq 2500 reference uses "
                   "58 cycles for Read 2. " + _IVT_SEQ))
    reviewed.extend(("ivt_library", "ivt_loaded"))

    # Template-switching branch ---------------------------------------------
    v2 = inp("v2_bead_primer", "photo-released v2 bead primer (Read 1 site, 8+CATG+8 cell barcode, "
             "N8 UMI, oligo(dT))", MaterialKind.OLIGO)
    ts_rt_enzyme = inp("ts_rt_enzyme", "Maxima H minus reverse transcriptase", MaterialKind.CATALYST)
    ts_first = prod("ts_first_strand", "v2-barcoded first-strand cDNA",
                    (role("Read 1 site"), *first_parts))
    step("ts_rt", "Encapsulate, photo-release, lyse and reverse-transcribe in droplets",
         StepKind.REVERSE_TRANSCRIPTION,
         ((ts_cells, InputRole.TEMPLATE), (v2, InputRole.STRUCTURAL),
          (ts_rt_enzyme, InputRole.CATALYST)), (ts_first,))
    tso = inp("tso", "Table S1 TSO with terminal rGrGrG", MaterialKind.OLIGO,
              state=Construct([Segment("TSO DNA", TS_TSO_DNA),
                               Segment("RNA G tail", "GGG", note="Table S1 rGrGrG")]))
    switched_reference = Construct((
        Segment("retained Read 1 handle", TS_CDNA_FWD), *first_parts,
        role("native template-switch junction"),
        Segment("copied TSO DNA", revcomp(TS_TSO_DNA), inferred=True),
    ), name="Representative barcoded switched strand")
    switched = graph.product("ts_switched", "Template-switched barcoded cDNA",
                             MaterialKind.MOLECULAR,
                             state=molecule(switched_reference.name, tuple(switched_reference)),
                             chemical_state=switched_reference, inferred=True)
    step("ts_template_switch", "INFERRED — template-switched strand in the same droplet RT reaction",
         StepKind.TEMPLATE_SWITCHING,
         ((ts_first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
          (ts_rt_enzyme, InputRole.CATALYST)), (switched,))
    filtered_ts = recover_droplet_cdna("ts", switched)
    pre_pcr_beads = inp("ts_pre_pcr_beads", "0.8× SPRIselect for filtered TS cDNA",
                        MaterialKind.SELECTION)
    recovered_ts = graph.product("ts_purified_before_pcr", "Purified TS cDNA for amplification",
                                 MaterialKind.MOLECULAR, state=filtered_ts.state,
                                 chemical_state=filtered_ts.chemical_state)
    pre_pcr_waste = graph.product("ts_pre_pcr_excluded", "Unretained pre-PCR SPRI fractions",
                                  MaterialKind.WASTE)
    step("ts_pre_pcr_cleanup", "Purify filtered cDNA before amplification",
         StepKind.CLEANUP, ((filtered_ts, InputRole.TEMPLATE), (pre_pcr_beads, InputRole.SELECTION)),
         (recovered_ts, pre_pcr_waste), changes_molecule=False)
    graph.discard(pre_pcr_waste, "Excluded by the main Methods' pre-PCR bead cleanup.")
    fwd = inp("ts_cdna_fwd", "Table S1 cDNA FWD primer", MaterialKind.OLIGO,
              state=Construct([Segment("cDNA FWD", TS_CDNA_FWD)]))
    rev = inp("ts_cdna_rev", "Table S1 cDNA REV primer", MaterialKind.OLIGO,
              state=Construct([Segment("cDNA REV", TS_CDNA_REV)]))
    kapa2 = inp("ts_kapa", "2× KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST)
    founding = PrimerExtension(
        recovered_ts.chemical_state,
        rev.state, len(TS_CDNA_REV),
        "The Table S1 reverse primer uses the full copied TSO site on the represented cDNA.")
    first_copy = founding.product("First cDNA REV copy")
    copy_view = Scene()
    copy_view.strand("switched cDNA", list(switched_reference))
    copy_view.anneal("REV copy", list(first_copy), to="switched cDNA",
                     pair=("cDNA REV", "copied TSO DNA"),
                     shift=len(TS_TSO_DNA) - len(TS_CDNA_REV),
                     unpaired=tuple(part.name for part in first_copy if part.placeholder))
    copied = graph.product("ts_first_pcr_copy", "Representative first paired TS cDNA copy",
                           MaterialKind.MOLECULAR, state=copy_view, chemical_state=first_copy, inferred=True)
    ts_forward = graph.product("ts_cdna_fwd_carried",fwd.label,fwd.kind,state=fwd.state)
    ts_reverse = graph.product("ts_cdna_rev_carried",rev.label,rev.kind,state=rev.state)
    ts_enzyme = graph.product("ts_kapa_carried",kapa2.label,kapa2.kind)
    step("ts_first_pcr_extension", "INFERRED — first cDNA REV copy within amplification",
         StepKind.EXTENSION,
         ((recovered_ts, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
          (rev, InputRole.STRUCTURAL),(kapa2, InputRole.CATALYST)),
         (copied,ts_forward,ts_reverse,ts_enzyme),geometry=founding)
    pcr_geometry = PCRGeometry.exact(
        copied.chemical_state, PCRPrimer("cDNA REV", TS_CDNA_REV, len(TS_CDNA_REV)),
        PCRPrimer("cDNA FWD", TS_CDNA_FWD, len(TS_CDNA_FWD)),
        statement="The REV copy and its paired parent supply both inward Table S1 contacts.")
    pcr_reference = pcr_product(pcr_geometry, rev.state, fwd.state,
                                name="Representative TS cDNA amplicon", whole_placeholders=True)
    amplified = graph.product("ts_amplified_raw", "PCR-amplified barcoded cDNA",
                              MaterialKind.MOLECULAR,
                              state=Scene.duplex(list(pcr_reference), unpaired=tuple(
                                  part.name + "'" for part in pcr_reference if part.is_role_token())),
                              chemical_state=pcr_reference, inferred=True)
    step("ts_cdna_pcr", "Amplify the representative paired cDNA within the 14-cycle program",
         StepKind.PCR,
         ((copied, InputRole.TEMPLATE), (ts_forward, InputRole.STRUCTURAL),
          (ts_reverse, InputRole.STRUCTURAL), (ts_enzyme, InputRole.CATALYST)), (amplified,),
         geometry=pcr_geometry)
    cleanup_beads = inp("ts_cdna_cleanup_beads", "0.8× SPRIselect for amplified TS cDNA",
                        MaterialKind.SELECTION)
    purified = graph.product("ts_amplified", "SPRI-purified cDNA for fragmentation",
                             MaterialKind.MOLECULAR, state=amplified.state,
                             chemical_state=amplified.chemical_state)
    discarded = graph.product("ts_cdna_cleanup_excluded", "Unretained SPRI fractions",
                              MaterialKind.WASTE)
    step("ts_cdna_cleanup", "Purify amplified cDNA by 0.8× SPRI",
         StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
         (purified, discarded), changes_molecule=False)
    graph.discard(discarded, "Physically excluded by the source workup.")
    graph.annotate(SourceDiscrepancy(
        "ts_cdna_pcr", "TS cDNA amplification and cleanup differ between sources",
        (SourceClaim("Main Methods, inDrops-2 (TS) sequencing library preparation",
                     "14 cDNA amplification cycles and 0.8× SPRIselect after PCR."),
         SourceClaim("Supplementary Protocol 2, section 4",
                     "15 total cycles for primary cells or 12 for cell lines, then 0.6× SPRI.")),
        "The graph uses the main Methods conditions for the demonstrated representative product.",
        "The main text and the detailed supplement give different cycle counts and cleanup ratios.",
        "The modeled sequence comparison does not assign a program or bead ratio to each sample."))
    qc_sample = graph.product("ts_cdna_qc_sample", "1 µL amplified cDNA analytical aliquot",
                              MaterialKind.QC, state=purified.state)
    prep_stock = graph.product("ts_cdna_prep_stock", "Amplified cDNA remaining after QC sampling",
                               MaterialKind.MOLECULAR, state=purified.state,
                               chemical_state=purified.chemical_state)
    step("ts_allocate_cdna_qc", "Reserve a separate amplified cDNA aliquot for assessment",
         StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (qc_sample, prep_stock),
         changes_molecule=False)
    assay = inp("ts_cdna_hs_dna", "Agilent Bioanalyzer 2100 High Sensitivity DNA chip",
                MaterialKind.CONDITION)
    result = graph.product("ts_cdna_size_trace", "Amplified cDNA Bioanalyzer profile", MaterialKind.QC)
    step("ts_assess_cdna", "Dilute the analytical aliquot with 5 µL water and examine it on the chip",
         StepKind.GENERIC, ((qc_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
         (result,), changes_molecule=False)
    graph.mark_terminal(Terminal(result.id, Disposition.QC, "The sizing trace is an analytical result."))
    desired_mass = inp("ts_fragment_input_mass", "Approximately 50 ng amplified cDNA",
                       MaterialKind.CONDITION)
    amplified = graph.product("ts_fragment_input", "Selected cDNA for fragmentation",
                              MaterialKind.MOLECULAR, state=purified.state,
                              chemical_state=purified.chemical_state)
    remaining = graph.product("ts_cdna_untransferred", "Untransferred amplified cDNA",
                              MaterialKind.MOLECULAR, state=purified.state,
                              chemical_state=purified.chemical_state)
    step("ts_allocate_fragment_input", "Select the reported cDNA mass for fragmentation",
         StepKind.SAMPLING, ((prep_stock, InputRole.TEMPLATE), (desired_mass, InputRole.CONDITION)),
         (amplified, remaining), changes_molecule=False)
    graph.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                                 "The optional storage provision does not assign the actual fate."))
    fs = inp("ts_fs_enzyme", "NEB FS DNA Library Prep Kit enzymes for 50 ng cDNA. "
             "Fragmentation for 8 min at 37 °C, then end repair and dA-tailing for 30 min at 65 °C.",
             MaterialKind.CATALYST)
    fragments = graph.product("ts_fragments", "end-repaired, dA-tailed barcode-end fragment",
                              MaterialKind.MOLECULAR, state=ts_ligation_fragment())
    internal = graph.product("ts_internal_fragments", "internal or TSO-end fragments",
                             MaterialKind.MOLECULAR,
                             state=molecule("internal fragment", (role("cDNA fragment"),)))
    step("ts_fragment", "Fragment cDNA, repair the ends and add dA tails",
         StepKind.FRAGMENTATION, ((amplified, InputRole.TEMPLATE), (fs, InputRole.CATALYST)),
         (fragments, internal))
    adapter = inp("ts_ligation_adapter", "annealed Ligation FWD/REV adapter (55 nM)",
                  MaterialKind.ADAPTER, state=ts_adapter_scene())
    ligase = inp("ts_ligase", "NEB FS kit ligation reagents", MaterialKind.CATALYST)
    ligated = graph.product("ts_ligated", "Ligation mixture containing barcode-end and other fragments",
                            MaterialKind.MOLECULAR, state=ts_ligation_product())
    step("ts_ligate", "INFERRED — ligate the modified adapter at one dA-tailed end (15 min, 20 °C)",
         StepKind.LIGATION,
         ((fragments, InputRole.TEMPLATE), (internal, InputRole.TEMPLATE),
          (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (ligated,),
         geometry=AdapterLigationGeometry.known(
             "cohesive", fragments.state, adapter.state,
             statement="The selected barcode-end fragment pairs with the adapter’s 3′ T. "
                       "Other fragment classes remain present and can also ligate adapter."))
    ts_finish_source = "Published TS library Methods and Supplementary Protocol 2, steps 7–8"
    cleanup_beads = inp("ts_ligation_beads", "SPRIselect for the ligation cleanup",
                        MaterialKind.SELECTION)
    dilution = inp("ts_ligation_diluent", "Nuclease-free water for ligation cleanup",
                   MaterialKind.CONDITION)
    purified = graph.product("ts_ligated_cleaned", "Purified ligation mixture eluted in 40 µL",
                             MaterialKind.MOLECULAR, state=ligated.state)
    ligation_waste = graph.product("ts_ligation_waste", "Excluded ligation-cleanup fractions",
                                   MaterialKind.WASTE)
    step("ts_ligation_cleanup", "Dilute and purify the ligation mixture by 0.8× SPRIselect",
         StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION),
                            (dilution, InputRole.CONDITION)), (purified, ligation_waste),
         changes_molecule=False, source=ts_finish_source)
    graph.discard(ligation_waste, "Physical rejects from bead isolation and wash.")
    indexing_input = graph.product("ts_index_input", "20 µL aliquot of purified ligation products",
                                   MaterialKind.MOLECULAR, state=purified.state)
    remainder = graph.product("ts_index_remainder", "Remaining 20 µL of purified ligation stock",
                              MaterialKind.MOLECULAR, state=purified.state)
    step("ts_allocate_index", "Allocate half of the recovered ligation stock to indexing PCR",
         StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (indexing_input, remainder),
         changes_molecule=False, source=ts_finish_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The study assigns no further use to the remainder."))
    fidx = inp("ts_forward_index", "Forward PCR index primer", MaterialKind.OLIGO,
               state=Construct([Segment("Published forward index primer", TS_INDEX_FWD)]),
               chemical_state={"source_ordering": TS_INDEX_FWD[:-1] + "*" + TS_INDEX_FWD[-1]})
    ridx = inp("ts_pe2_ind", "PE2-ind1–6 indexing primer", MaterialKind.OLIGO,
               state=pe2_index_primer(ts=True), source="Published corrected Table S1, inDrops-2 (TS).")
    q5 = inp("ts_q5", "NEBNext Ultra II Q5 Master Mix", MaterialKind.CATALYST)
    ts_amp = graph.product("ts_indexed", "inDrops-2 (TS) sequencing library",
                           MaterialKind.LIBRARY, state=final)
    step("ts_pcr", "Index PCR (14 cycles)",
         StepKind.PCR,
         ((indexing_input, InputRole.TEMPLATE), (fidx, InputRole.STRUCTURAL),
          (ridx, InputRole.STRUCTURAL), (q5, InputRole.CATALYST)), (ts_amp,),
         geometry=PCRGeometry.unavailable(
             indexing_input.state, reason="The local adapter end is reconstructed. Only DNA with the "
             "necessary upstream and downstream primer sites can be amplified. Full fragment and "
             "index primer landing geometry remain unassigned."))
    ts_lib = select_library("ts", ts_amp)
    ts_prepared = prepare_sequencing("ts", ts_lib, 2, 9, 10,
                                     "Platform-dependent final concentration for the TS library")
    graph.sequence(ts_prepared, SequencingPlan(
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 28, "Index 1 (i7)": 8},
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        limitation=_TS_SEQ))
    reviewed.extend(("ts_library", "ts_loading_prep"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
