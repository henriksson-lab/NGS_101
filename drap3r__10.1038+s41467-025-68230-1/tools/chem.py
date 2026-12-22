"""DRAP3R: direct-RNA nanopore capture of endogenous poly(U) RNA 3′ ends.

Defining source: Nat Commun 2025, doi:10.1038/s41467-025-68230-1 (PMC12775064),
Methods "DRAP3R" and Supplementary Information Fig. S1a and Table 4.  The custom
RT adapter is the Oxford Nanopore sequence-specific RTA design (Oligo A plus an
Oligo B whose T10 is replaced by a target-specific end), here ending 5′-AAAANN-3′.
The RLA ligation is delegated to the ONT SQK-RNA004 protocol; the depletion kits
are the Dynabeads mRNA Purification Kit and the RiboMinus Transcriptome Isolation Kit.
"""
from __future__ import annotations

import dataclasses
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, revcomp
from protocol_graph import (Disposition, InputRole as R, MaterialKind as K, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy,
                            SourceItem, StepKind as S, Terminal)
from protocol_model import role as molecular_role

PAGE_FILE = "drap3r.html"
NOTES = "01_drap3r.html"
TITLE = "DRAP3R — direct RNA nanopore sequencing of poly(U) RNA"
ARTICLE = "https://doi.org/10.1038/s41467-025-68230-1"
PMC = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12775064/"
SUPPLEMENT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12775064.1/41467_2025_68230_MOESM1_ESM.pdf"
RNA004_GUIDE = "https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004"
RTA_GUIDE = "https://nanoporetech.com/document/direct-rna-sequencing-sequence-specific-sqk-rna004"
DYNABEADS = ("https://assets.fishersci.com/TFS-Assets/LSG/manuals/"
             "MAN0015808_Dynabeads_mRNA_Purification_UG.pdf")
RIBOMINUS = "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/ribominus_human_mouse_man.pdf"

METHODS = "Published DRAP3R Methods, PMC12775064"
TABLE4 = "Published Supplementary Information, Supplementary Table 4, p. 18 (Oligo A, Oligo B-TN)"
GUIDE_RTA = ("ONT Direct RNA sequencing (SQK-RNA004) DRS_9195_v4_revL, RT adapter ligation "
             "step; inferred for the study kit")
GUIDE_RLA = ("ONT Direct RNA sequencing (SQK-RNA004) DRS_9195_v4_revL, RNA Ligation Adapter "
             "step; the study delegates RLA ligation to the ONT protocol")
DYNABEADS_SOURCE = (METHODS + ", poly(A) removal; Dynabeads mRNA Purification Kit guide "
                    "MAN0015808 Rev. A.0, oligo(dT)25 capture of poly(A) RNA")
RIBOMINUS_SOURCE = (METHODS + ", rRNA depletion; RiboMinus Human/Mouse Transcriptome "
                    "Isolation Kit user guide MAN0000473 (20 July 2011), probe hybridization, "
                    "streptavidin bead removal and supernatant retention")
AUTHORITY = (METHODS + " and Results (Figure 1); Supplementary Information Fig. S1a and "
             "Supplementary Table 4.")

A = "GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC"
B_TN = "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCAAAANN"
STEM = A[:20]
B_END = B_TN[-6:]
B_STEM = B_TN[-26:-6]
B_TAIL = B_TN[:-26]
# ONT's sequence-specific RTA (DSS_9197): the same Oligo A, and Oligo B with a 3′ T10
# that the user replaces with a target-specific end.  DRAP3R's B-TN is that Oligo B
# with the T10 replaced by AAAANN.
ONT_OLIGO_B_BODY = "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCC"
if revcomp(B_STEM) != STEM or B_TN[:-6] != ONT_OLIGO_B_BODY:
    raise AssertionError("printed DRAP3R Oligo A / B-TN no longer form the ONT custom RTA")

INFERRED_END = ("INFERRED — the representative RNA ends in four uridines that pair with the "
                "B-TN AAAA tract; the two bases before them face the B-TN NN.")
RNA_BODY = dataclasses.replace(molecular_role("Native RNA toward its 5′ end"),
                               terminus="native-5prime")
RNA_ADJACENT = Segment("RNA interval copied first", "N" * 12, placeholder=True)
RNA_CONTEXT = Segment("RNA bases facing B-TN NN", "NN", placeholder=True, inferred=True,
                      note=INFERRED_END)
RNA_POLYU = Segment("RNA 3′ oligo(U) end", "UUUU", inferred=True, note=INFERRED_END)
A_STEM = Segment("Oligo A paired stem", STEM)
A_ARM = Segment("Oligo A 3′ arm (RLA contact)", A[len(STEM):])
# ONT does not publish RLA bases; declared undisclosed adapter terminus (2026-12-21).
RLA_END = dataclasses.replace(molecular_role("Motor-bearing RLA"), terminus="undisclosed-adapter")
COPIED = Segment("cDNA copied from the RNA", "N" * 12, placeholder=True, inferred=True)
CDNA_ONWARD = molecular_role("cDNA toward the RNA 5′ end; extent open", inferred=True)


def b_parts():
    return [Segment("B-TN 5′ arm", B_TAIL), Segment("B-TN paired stem", B_STEM),
            Segment("B-TN AAAA capture tract", B_END[:4]),
            Segment("B-TN terminal NN", B_END[4:], placeholder=True)]


def rna_parts():
    return [RNA_BODY, RNA_ADJACENT, RNA_CONTEXT, RNA_POLYU]


def rna_scene():
    sc = Scene()
    sc.strand("RNA", rna_parts(), mod3="OH",
              label="INFERRED — representative RNA with a 3′ oligo(U) end")
    return sc


def a_scene():
    sc = Scene()
    sc.strand("Oligo A", [A_STEM, A_ARM], mod5="P", label="Oligo A")
    return sc


def b_scene():
    sc = Scene()
    sc.strand("B-TN", b_parts(), label="Oligo B-TN")
    return sc


def adapter_scene():
    sc = Scene()
    sc.strand("Oligo A", [A_STEM, A_ARM], mod5="P", label="Oligo A")
    sc.anneal("B-TN", b_parts(), to="Oligo A", pair=("B-TN paired stem", "Oligo A paired stem"),
              unpaired=("B-TN 5′ arm",), label="Oligo B-TN")
    sc.ligation_end("Oligo A", "Oligo A paired stem", kind="splinted", polarity="5-prime",
                    owner="adapter", text="5′-phosphorylated Oligo A")
    return sc


def ligation_ready_scene():
    sc = adapter_scene()
    sc.anneal("RNA", rna_parts(), to="B-TN", pair=("RNA bases facing B-TN NN", "B-TN terminal NN"),
              mod3="OH", unpaired=(RNA_BODY.name, RNA_ADJACENT.name),
              label="INFERRED — RNA 3′ end on the B-TN capture tract")
    return sc


def captured_scene(*, copied=False, rla=False):
    sc = Scene()
    top = rna_parts() + [A_STEM, A_ARM] + ([RLA_END] if rla else [])
    sc.strand("RNA", top, label="INFERRED — RNA joined to Oligo A")
    lower = b_parts()
    unpaired = ["B-TN 5′ arm"]
    if copied:
        lower += [COPIED, CDNA_ONWARD]
        unpaired.append(CDNA_ONWARD.name)
    sc.anneal("B-TN", lower, to="RNA", pair=("B-TN paired stem", "Oligo A paired stem"),
              unpaired=tuple(unpaired),
              label="INFERRED — B-TN extended as protective cDNA" if copied else "Oligo B-TN")
    sc.junction("RNA", RNA_POLYU.name, A_STEM.name, "RNA 3′ end joined to Oligo A")
    if rla:
        sc.junction("RNA", A_ARM.name, RLA_END.name, "RLA joins the Oligo A arm; register open")
        sc.note("RNA", "ONT does not publish the RLA strands or the motor protein.")
    return sc


def protocol_graph():
    g = ProtocolGraph("DRAP3R endogenous poly(U) RNA direct-RNA library", authority=AUTHORITY,
                      representation="published_instance")
    rna_state = rna_scene()
    total = g.input("total_rna", "Total RNA from ARPE-19 cells", K.MOLECULAR,
                    state=rna_state, primary=True, source=METHODS)

    # Poly(A) removal: keep the first unbound fraction.
    total_amount = g.input("total_rna_amount", "20–25 µg total RNA", K.CONDITION, source=METHODS)
    beads = g.input("polya_beads", "Dynabeads Oligo(dT)25 from the mRNA Purification Kit",
                    K.SELECTION, source=DYNABEADS_SOURCE)
    bound = g.product("polya_bound", "Bead-bound poly(A) RNA", K.MOLECULAR)
    non = g.product("non_polya", "Non-poly(A) RNA in the first supernatant", K.MOLECULAR,
                    state=rna_state)
    g.react("polya_subtract", "Keep RNA that does not bind oligo(dT) beads",
            S.AFFINITY_CAPTURE, ((total, R.TEMPLATE), (beads, R.SELECTION), (total_amount, R.CONDITION)), (bound, non),
            source=DYNABEADS_SOURCE)
    g.mark_terminal(Terminal(bound.id, Disposition.UNRESOLVED,
                             "Poly(A) RNA bound to the beads stays outside this library."))

    def cleanup(key, label, condition, template, state):
        cond = g.input(key + "_condition", condition, K.CONDITION)
        kept = g.product(key + "_kept", "Recovered RNA", K.MOLECULAR, state=state)
        waste = g.product(key + "_waste", "Discarded supernatant", K.WASTE)
        g.react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (cond, R.CONDITION)), (kept, waste),
                changes_molecule=False)
        g.discard(waste, "Workup fraction removed during recovery.")
        return kept

    def allocate(key, label, template, kept_label, rest_label, *, conditions=()):
        kept = g.product(key + "_selected", kept_label, K.MOLECULAR, state=template.state)
        rest = g.product(key + "_remainder", rest_label, K.MOLECULAR, state=template.state)
        g.react(key, label, S.SPLIT, ((template, R.TEMPLATE), *conditions), (kept, rest))
        g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, "Unused stock."))
        return kept

    x = cleanup("non_polya_precip", "Recover the non-poly(A) RNA",
                "Ethanol precipitation", non, rna_state)
    x = allocate("ribominus_input", "Take RNA for rRNA depletion", x,
                 "Non-poly(A) RNA for depletion", "Remaining non-poly(A) RNA",
                 conditions=((g.input("ribominus_amount", "10 µg RNA", K.CONDITION), R.CONDITION),))
    probes = g.input("ribominus_kit", "RiboMinus Human/Mouse probe and streptavidin beads",
                     K.SELECTION, source=RIBOMINUS_SOURCE)
    depleted = g.product("ribominus_product", "Non-poly(A) RNA depleted of 18S and 28S rRNA",
                         K.MOLECULAR, state=rna_state)
    removed = g.product("ribominus_removed", "rRNA–probe complexes on the beads", K.WASTE)
    g.react("ribominus", "Remove large rRNA and keep the supernatant", S.SELECTION,
            ((x, R.TEMPLATE), (probes, R.SELECTION)), (depleted, removed),
            source=RIBOMINUS_SOURCE, changes_molecule=False)
    g.discard(removed, "The kit removes probe-bound 18S and 28S rRNA with the beads.")
    x = cleanup("depleted_precip", "Recover the depleted RNA", "Ethanol precipitation",
                depleted, rna_state)
    assay = g.product("qubit_selected", "RNA aliquot for Qubit", K.QC, state=rna_state)
    stock = g.product("qubit_remainder", "Depleted RNA stock", K.MOLECULAR, state=rna_state)
    g.react("qubit", "Take an aliquot for concentration measurement", S.SPLIT,
            ((x, R.TEMPLATE),), (assay, stock))
    fluorometer = g.input("qubit_instrument", "Qubit fluorometer", K.CONDITION)
    measured = g.product("qubit_measured", "Assayed RNA aliquot", K.QC)
    concentration = g.product("qubit_concentration", "Measured RNA concentration", K.CONDITION)
    g.react("qubit_measure", "Measure the depleted RNA concentration", S.GENERIC,
            ((assay, R.TEMPLATE), (fluorometer, R.CONDITION)), (measured, concentration),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical material."))
    rna = allocate("library_input", "Take depleted RNA for the DRAP3R library", stock,
                   "Depleted RNA for the library", "Remaining depleted RNA",
                   conditions=((concentration, R.CONDITION),
                               (g.input("library_amount", "500 ng RNA", K.CONDITION), R.CONDITION)))

    # Custom RTA: Oligo A + Oligo B-TN annealed.
    oligo_a = g.input("oligo_a", "Oligo A (5′ phosphate)", K.OLIGO, state=a_scene(),
                      chemical_state={"source_ordering": "/5PHOS/" + A}, source=TABLE4)
    oligo_b = g.input("oligo_b", "Oligo B-TN", K.OLIGO, state=b_scene(),
                      chemical_state={"source_ordering": B_TN}, source=TABLE4)
    anneal_buffer = g.input("anneal_buffer",
                            "1.4 µM each oligo in 10 mM Tris-HCl pH 7.5, 50 mM NaCl; "
                            "95 °C for 2 min, cool at 0.1 °C/s to 4 °C", K.CONDITION)
    adapter_stock = g.product("adapter_stock", "DRAP3R adapter (custom RTA)", K.ADAPTER,
                              state=adapter_scene())
    g.react("anneal", "Anneal Oligo A and Oligo B-TN into the DRAP3R adapter", S.HYBRIDIZATION,
            ((oligo_a, R.TEMPLATE), (oligo_b, R.STRUCTURAL), (anneal_buffer, R.CONDITION)),
            (adapter_stock,))
    adapter = g.product("adapter_input_selected", "DRAP3R adapter for the ligation", K.ADAPTER,
                        state=adapter_stock.state)
    adapter_rest = g.product("adapter_input_remainder", "Remaining DRAP3R adapter", K.ADAPTER,
                             state=adapter_stock.state)
    g.react("adapter_input", "Take DRAP3R adapter in place of the kit RTA", S.SPLIT,
            ((adapter_stock, R.TEMPLATE),), (adapter, adapter_rest))
    g.mark_terminal(Terminal(adapter_rest.id, Disposition.UNRESOLVED, "Unused adapter stock."))

    # First ligation (RNA004 RTA step with the DRAP3R adapter; RCS omitted).
    ligase = g.input("rta_ligase", "T4 DNA ligase", K.CATALYST, inferred=True, source=GUIDE_RTA)
    lig_buffer = g.input("rta_buffer", "NEBNext Quick Ligation Reaction Buffer", K.CONDITION,
                         inferred=True, source=GUIDE_RTA)
    inhibitor = g.input("rta_inhibitor", "Murine RNase inhibitor", K.CONDITION, inferred=True,
                        source=GUIDE_RTA)
    rcs_slot = g.input("rcs_slot_water", "Nuclease-free water in place of the omitted RCS",
                       K.CONDITION, source=METHODS + "; " + GUIDE_RTA)
    ligated = g.product("ligated", "RNA joined to Oligo A on the DRAP3R adapter", K.MOLECULAR,
                        state=captured_scene(), inferred=True)
    g.react("first_ligation", "Join the RNA 3′ end to Oligo A on the B-TN splint", S.LIGATION,
            ((rna, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (lig_buffer, R.CONDITION), (inhibitor, R.CONDITION), (rcs_slot, R.CONDITION)),
            (ligated,),
            geometry=AdapterLigationGeometry.known(
                "splinted", ligation_ready_scene(),
                statement="INFERRED — the B-TN AAAA tract holds an RNA oligo(U) 3′ end next "
                          "to the 5′ phosphate of Oligo A."))

    # Reverse transcription from the co-present B-TN 3′ end.
    template = g.product("rt_template", "RNA–adapter template in the ligation mixture",
                         K.MOLECULAR, state=ligated.state, inferred=True)
    primer = g.product("rt_primer", "B-TN strand of the joined adapter", K.OLIGO,
                       state=b_scene(), inferred=True)
    g.react("rt_substrate", "Identify the B-TN strand as the reverse-transcription primer",
            S.GENERIC, ((ligated, R.TEMPLATE),), (template, primer), changes_molecule=False)
    sscript = g.input("rt_enzyme", "SuperScript III reverse transcriptase", K.CATALYST,
                      source=METHODS)
    dntps = g.input("rt_dntps", "dNTPs", K.MOLECULAR, inferred=True, source=GUIDE_RTA)
    rt_buffer = g.input("rt_buffer", "SuperScript III reaction buffer; composition not stated",
                        K.CONDITION, inferred=True, source=METHODS)
    hybrid = g.product("rt_product", "RNA with protective cDNA", K.MOLECULAR,
                       state=captured_scene(copied=True), inferred=True)
    g.react("rt", "Extend B-TN along the RNA to make protective cDNA", S.REVERSE_TRANSCRIPTION,
            ((template, R.TEMPLATE), (primer, R.STRUCTURAL), (sscript, R.CATALYST),
             (dntps, R.NUCLEOTIDES), (rt_buffer, R.CONDITION)), (hybrid,))

    # RNase A removes RNA not protected by cDNA; proteinase K then inactivates it.
    rnase = g.input("rnase_a", "RNase A (43 µg/ml final)", K.CATALYST, source=METHODS)
    rnase_cond = g.input("rnase_conditions", "0.4 M NaCl; 37 °C for 15 min", K.CONDITION,
                         source=METHODS)
    protected = g.product("rnase_a_product", "RNA–cDNA hybrid after RNase A", K.MOLECULAR,
                          state=hybrid.state, inferred=True)
    digested = g.product("rnase_a_waste", "Digested single-stranded RNA", K.WASTE)
    g.react("rnase_a_digest", "Digest single-stranded RNA that the cDNA does not protect",
            S.DIGESTION, ((hybrid, R.TEMPLATE), (rnase, R.CATALYST), (rnase_cond, R.CONDITION)),
            (protected, digested), changes_molecule=False)
    g.discard(digested, "Unprotected RNA, including unligated RNA, is degraded.")
    pk = g.input("pk", "Proteinase K", K.CATALYST, source=METHODS)
    pk_program = g.input("pk_program", "37 °C for 15 min, then 70 °C for 15 min", K.CONDITION,
                         source=METHODS)
    deproteinized = g.product("pk_product", "RNA–cDNA hybrid after RNase A inactivation",
                              K.MOLECULAR, state=hybrid.state, inferred=True)
    g.react("pk_treat", "Inactivate RNase A with proteinase K", S.DEPROTEINIZATION,
            ((protected, R.TEMPLATE), (pk, R.CATALYST), (pk_program, R.CONDITION)),
            (deproteinized,), changes_molecule=False)
    rt_clean = cleanup("rt_cleanup", "Recover the RNA–cDNA hybrid on beads",
                       "AMPure XP beads at 2× (study substitution for the guide's RNAClean XP)",
                       deproteinized, hybrid.state)

    # RLA ligation per the ONT protocol, then the study's 2× AMPure cleanup.
    rla_state = Scene()
    rla_state.strand("RLA", [molecular_role("Motor-bearing RLA")], label="RNA Ligation Adapter (RLA)")
    rla_state.note("RLA", "ONT does not publish the RLA strands or the motor protein.")
    rla = g.input("rla", "RNA Ligation Adapter (RLA)", K.ADAPTER, state=rla_state,
                  source=GUIDE_RLA)
    rla_ligase = g.input("rla_ligase", "T4 DNA ligase", K.CATALYST, inferred=True,
                         source=GUIDE_RLA)
    rla_buffer = g.input("rla_buffer", "NEBNext Quick Ligation Reaction Buffer", K.CONDITION,
                         inferred=True, source=GUIDE_RLA)
    motor = g.product("rla_product", "RNA–cDNA hybrid with the motor-bearing RLA", K.MOLECULAR,
                      state=captured_scene(copied=True, rla=True), inferred=True)
    g.react("rla_ligation", "Join the motor-bearing RLA to the Oligo A arm", S.LIGATION,
            ((rt_clean, R.TEMPLATE), (rla, R.STRUCTURAL), (rla_ligase, R.CATALYST),
             (rla_buffer, R.CONDITION)), (motor,),
            geometry=AdapterLigationGeometry.unavailable(
                "ONT does not publish the RLA strands; the exact ligating ends and register "
                "on the Oligo A arm remain open.", rt_clean.state, rla.state))
    final = cleanup("final_cleanup", "Remove free RLA on beads", "AMPure XP beads at 2×",
                    motor, motor.state)
    flowcell = g.input("flowcell", "MinION Mk.1b with an RNA-specific (RA) flow cell; 24 h run",
                       K.CONDITION, source=METHODS)
    library = g.product("library", "DRAP3R poly(U) RNA library on the flow cell", K.LIBRARY,
                        state=motor.state, inferred=True)
    g.react("load", "Load the library onto the RA flow cell", S.GENERIC,
            ((final, R.TEMPLATE), (flowcell, R.CONDITION)), (library,), changes_molecule=False)
    g.sequence(library, SequencingPlan(
        acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "Native RNA read from its captured 3′ end toward its "
                                      "5′ end. Aligned reads identify the endogenous "
                                      "poly(U)-ending transcripts."},
        limitation=READ_LIMITATION))

    g.declare_reviewed_scope((
        "total_rna", "total_rna_amount", "ribominus_amount", "library_amount",
        "non_polya_precip_condition", "non_polya_precip", "ribominus_input",
        "depleted_precip_condition", "depleted_precip", "qubit", "qubit_instrument",
        "qubit_measure", "library_input",
    ), METHODS + ", RNA preparation: poly(A) removal, ethanol recovery, 10 µg for RiboMinus, "
       "ethanol recovery, Qubit and 500 ng library input.")
    g.declare_reviewed_scope((
        "oligo_a", "oligo_b", "anneal_buffer", "anneal", "adapter_input", "rcs_slot_water",
        "rt_substrate", "rt_enzyme", "rt_buffer", "rt", "rnase_a", "rnase_conditions",
        "rnase_a_digest", "pk", "pk_program", "pk_treat", "final_cleanup_condition",
        "final_cleanup", "flowcell", "load", "library",
    ), METHODS + " (adapter annealing, RTA substitution, RCS omission, SuperScript III, "
       "RNase A, proteinase K, 2× AMPure XP, RA flow cell) and " + TABLE4 + ".")
    g.declare_reviewed_scope((
        "rta_ligase", "rta_buffer", "rta_inhibitor", "rt_dntps", "first_ligation",
        "rt_cleanup_condition", "rt_cleanup", "rla", "rla_ligase", "rla_buffer", "rla_ligation",
    ), GUIDE_RTA + "; " + GUIDE_RLA + ". Standard vendor chemistry drawn from the current "
       "guide (user rule 2026-12-20); the study substitutes SuperScript III and AMPure XP.")
    g.declare_reviewed_scope(("polya_beads",), DYNABEADS_SOURCE)
    g.declare_reviewed_scope(("ribominus_kit",), RIBOMINUS_SOURCE)
    for item, target, title, source in (
        ("dynabeads_polya_depletion", "polya_subtract",
         "Dynabeads poly(A) removal", DYNABEADS_SOURCE),
        ("ribominus_rrna_depletion", "ribominus",
         "RiboMinus rRNA depletion", RIBOMINUS_SOURCE),
        ("rna004_rla_ligation", "rla_ligation",
         "RNA004 RLA ligation delegated to the ONT protocol", GUIDE_RLA),
    ):
        g.add_source_item(SourceItem(item, title, source))
        g.cover_source_item(SourceCoverage(item, "modelled", target=target))

    g.annotate(SourceDiscrepancy(
        "first_ligation", "Captured RNA described as poly(T)",
        (SourceClaim(METHODS + ", DRAP3R",
                     "The adapter end 3′ NNAAAA 5′ is described as being for specific "
                     "capture of “poly(T) RNAs”."),
         SourceClaim("Supplementary Information, Fig. S1 title and legend (a)",
                     "DRAP3R captures “poly(U) RNAs” with a poly(U) targeting adaptor.")),
        "The model draws the captured RNA end as oligo(U).",
        "RNA contains uridine, and the B-TN AAAA tract pairs with U in RNA.",
        "None for the drawn chemistry; the Methods wording uses the DNA letter."))
    g.annotate(SourceDiscrepancy(
        "first_ligation", "Kit name printed as RNA-SQK004",
        (SourceClaim(METHODS + ", DRAP3R",
                     "Library preparation used “the RNA-SQK004 chemistry”."),
         SourceClaim("ONT Direct RNA sequencing protocol DRS_9195",
                     "The direct RNA kit is SQK-RNA004.")),
        "The model follows the ONT SQK-RNA004 protocol.",
        "No ONT kit is named RNA-SQK004; the same Methods call the comparator library "
        "“the standard nanopore DRS RNA004 protocol”.",
        "The study-era revision of the RNA004 protocol is not stated."))
    return g.require_publishable()


READ_LIMITATION = (
    "MinKNOW kept reads of at least 20 nt with Q-score "
    "filtering disabled; read length otherwise varies with the RNA. ONT does not publish "
    "the RLA strands, so the first and last native nucleotides called for a molecule "
    "remain open.")
CAVEAT = (
    "INFERRED — the drawn RNA is a representative molecule with a 3′ oligo(U) end. The RNA "
    "bases opposite B-TN, the cDNA extent and the RLA are drawn as placeholders. The "
    "first-ligation and RLA reagents and the bead step before RLA ligation follow the ONT "
    "SQK-RNA004 guide; the study states only that RLA ligation followed the ONT protocol "
    "with 2× AMPure XP for all purifications.")


def render_page():
    from chemdraw import panel, protocol_graph_panels
    from page import caveat, head
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head(TITLE),
        '<main class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{TITLE}</h1>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        '<p>DRAP3R sequences native RNAs that end in uridines, such as RNA polymerase III '
        'transcripts, instead of polyadenylated mRNA. A custom RT adapter replaces the '
        'oligo(dT) of the Oxford Nanopore direct-RNA adapter with an AAAANN end that '
        'captures an oligo(U) 3′ end. Before library preparation, the RNA left unbound by '
        'oligo(dT) beads is depleted of 18S and 28S rRNA; the full preparation below shows '
        'both selections. '
        f'<a href="{ARTICLE}">Defining publication</a>.</p>',
        caveat(CAVEAT),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From depleted RNA to the motor-adapted library</h2>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("ligated", "library_input_selected"),
                                          ("rnase_a_product", "rt_template"),
                                          ("rla_product", "rt_cleanup_kept"),
                                          ("library", "final_cleanup_kept"))),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(graph.materials["library"].state.rows(),
              caption="INFERRED — DRAP3R library: the motor-bearing RLA leads the RNA into the "
                      "pore from its 3′ end; the cDNA is carried along"),
        read_spec_table((read_spec("Sequencing output", None, plan.read_uses["Nanopore strand"],
                                   "include"),), plan.limitation),
        '</section></main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c("Oligo A and B-TN form a 20-bp stem", revcomp(B_STEM), STEM)
    c("B-TN 3′ end is the AAAANN capture end", B_END, "AAAANN")
    c("Production continues from the first unbound fraction",
      g.steps["non_polya_precip"].inputs[0].material, "non_polya")
    c("Bead-bound poly(A) RNA is kept out", g.terminals["polya_bound"].disposition,
      Disposition.UNRESOLVED)
    c("No RCS in the production route", all("rcs" not in m or m == "rcs_slot_water"
                                            for m in g.materials), True)
    c("RT primer is the co-present B-TN strand", g.steps["rt"].inputs[1].material, "rt_primer")
    c("RNase A acts on the RT product", g.steps["rnase_a_digest"].inputs[0].material, "rt_product")
    c("Direct RNA route is PCR-free", [s.id for s in g.steps.values() if s.kind is S.PCR], [])
    rows = g.materials["library"].state
    c("Library RNA strand declares native 5′ end and undisclosed RLA",
      [k for _, k in rows.strands["RNA"].terminus_chunks()],
      ["native-5prime", "undisclosed-adapter"])
    p = sources_root() / Path(__file__).resolve().parents[1].name / "s41467-025-68230-1_PMC12775064.xml.txt"
    if have(c, Source(p, ARTICLE)):
        t = "".join(p.read_text().split()).replace("µ", "μ")
        c("Methods keep the first supernatant", "retainedthesupernatantafterthefirstpulldown" in t, True)
        c("Methods RNase A dose and salt", "43μg/mlfinalconcentration" in t and "0.4MNaCl" in t, True)
        c("Methods delegate RLA ligation", "RLAadapterwasperformedaccordingtotheONTprotocol" in t, True)
    table = p.with_name("s41467-025-68230-1_supp_41467_2025_68230_MOESM1_ESM.pdf.txt")
    if have(c, Source(table, SUPPLEMENT)):
        text = "".join(table.read_text().split())
        c("Oligo A matches Table 4", "OligoA/5PHOS/" + A in text, True)
        c("Oligo B-TN matches Table 4", "OligoB-TN" + B_TN in text, True)
    c.report()


if __name__ == "__main__":
    selftest()
