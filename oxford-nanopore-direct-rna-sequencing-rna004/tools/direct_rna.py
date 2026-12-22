"""Oxford Nanopore SQK-RNA004 direct-RNA library architecture."""
from __future__ import annotations
import dataclasses
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
import nanopore_library as ont
from nanopore_library import motor_library, motor_sequencing_plan, role
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal
from protocol_model import molecule, role as molecular_role

TITLE = "Oxford Nanopore Direct RNA Sequencing — SQK-RNA004"
NOTES = "01_direct-rna.html"
SOURCE = 'Commercial protocol: Oxford Nanopore <a href="https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004">Direct RNA sequencing (SQK-RNA004)</a>, DRS_9195_v4_revL_29June2026; the linked workflow figure shows the RNA004 adapter arrangement.'
SUMMARY = ("The RNA004 preparation attaches an RT adapter at the native RNA 3′ end, "
           "copies a stabilizing cDNA and adds the pore-entry adapter. "
           "The illustrated route uses water in the optional RNA control slot.")
RNA004_FIGURE = "https://nanoporetech.com/api/assets/f/196663/237x150/29836be2e2/direct-rna-workflow.svg"
DORADO_083_SIGNAL = "https://software-docs.nanoporetech.com/dorado/0.8.3/basecaller/basecall_overview/#signal-pre-processing"
XIE_SUPPLEMENT = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-68566-2/"
                  "MediaObjects/41467_2026_68566_MOESM1_ESM.pdf")
UHRR_BAM_DEPOSIT = "https://doi.org/10.5061/dryad.c59zw3rm7"
NEB_RNA004_FIGURE = "https://media.neb.com/asset/b94c1835-3085-45dd-aaae-054a8040aace/Webp/E3440_NEBNextONTDirectRNA_Workflow.webp"
# Direct RNA has no 5′ adapter by design: the strand ends at the transcript's own 5′ end.
# Declared as the native terminus for the narrow library-ends exception (2026-12-21).
RNA_BODY = dataclasses.replace(molecular_role("Native transcript toward its 5′ end"),
                               terminus="native-5prime")
POLY_A_EXTENSION = Segment("Poly(A) tail interval", "A" * 5)
POLY_A_CONTACT = Segment("Poly(A) capture interval", "A" * 5)
POLY_T_CONTACT = Segment("RTA oligo(dT) window", "T" * 5, inferred=True)
COPIED_T = Segment("Copied DNA thymidines", "T" * 5, inferred=True)
# INFERRED RTA strands (ref/concepts/ont_adapter_disclosure.md): ONT prints Oligo A and
# Oligo B with a 3' T10 in the RNA004 sequence-specific guide DSS_9197_v4_revK_29June2026,
# as the custom RTA that replaces the kit RTA (class a for the custom design; inferred for the
# kit stock).  The Oligo A 3' TAGTAGGTTC overhang is the sequencing-adapter ligation contact
# (Smith et al. 2019 PLoS ONE) and the Oligo B 5' tail matches the patent tether site (class d).
RTA_SOURCE = ("ONT DSS_9197_v4_revK_29June2026 oligo table (Oligo A; Oligo B with T10), "
              "inferred for the SQK-RNA004 kit RTA")
_A_PAIRED = ont.RTA_OLIGO_A[:-len(ont.RTA_LIGATION_OVERHANG)]
RTA_JOINED = Segment("RTA Oligo A paired arm", _A_PAIRED, "r2", inferred=True, note=RTA_SOURCE)
RTA_OVERHANG = Segment("RTA Oligo A 3′ overhang (RLA ligation contact)", ont.RTA_LIGATION_OVERHANG,
                       "r2", inferred=True, note=RTA_SOURCE)
RTA_TETHER_TAIL = Segment("RTA Oligo B 5′ tail (probable tether site)", ont.RTA_TETHER_SITE,
                          inferred=True, note=RTA_SOURCE)
RTA_PRIMER_ARM = Segment("RTA Oligo B paired arm", ont.RTA_OLIGO_B[len(ont.RTA_TETHER_SITE):-10],
                         inferred=True, note=RTA_SOURCE)
if RTA_PRIMER_ARM.top != revcomp(_A_PAIRED) or ont.RTA_OLIGO_B[-10:] != "T" * 10:
    raise AssertionError("printed RTA Oligo A/B no longer pair as drawn")
RLA_JOINED = molecular_role("Motor-bearing RLA")
# The same RLA once joined at the RNA strand's 3′ end: ONT does not publish its bases, so
# it is the declared undisclosed adapter terminus; the RTA bases before it are drawn.
RLA_LIBRARY_END = dataclasses.replace(RLA_JOINED, terminus="undisclosed-adapter")
MOTOR_ADAPTER_NAME = "motor-bearing RLA"
CAVEAT = (
    "The vendor workflow shows RTA oligo(dT) paired with the native RNA poly(A) tail, "
    "extension of the priming strand, and the motor-bearing RLA continuing from the "
    "RNA-linked RTA arm. The drawn A:T windows illustrate the contact without assigning "
    "stock oligo lengths, exact attachment positions or the transcript's terminal sequence. "
    "INFERRED — the RTA bases are the Oligo A and Oligo B (T10) orders ONT prints in the RNA004 "
    "sequence-specific guide for a custom RTA that replaces the kit RTA. ONT does not publish "
    "the RLA strands or motor."
)
FINAL_LIBRARY = motor_library([
    role("RT Adapter (RTA)", "[RTA]", "r2"),
    POLY_A_CONTACT, POLY_A_EXTENSION, RNA_BODY,
], adapter="RLA", name="SQK-RNA004 pore-entry order")
SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
SEQUENCING_ENDING = (
    "The motor-bearing arm reaches the pore first. The native RNA enters at its 3′ poly(A) "
    "end and travels toward its 5′ end. The stabilizing cDNA is carried to the flow cell with "
    "the RNA. The basecalled RNA is presented 5′→3′."
)
ATTACHMENT_LIMITATION = (
    "Dorado can trim the RNA adapter signal before basecalling. The diagram shows the physical "
    "loading construct. Dorado searches for GGTTGTTTCTGTTGGTGCTG at the 3′ end of RNA004 reads "
    "(read-level adapter template; most probably carried by RLA, inferred). ONT does not publish "
    "the RLA strands, motor or ligation register; the first and last native nucleotides called "
    "for an individual molecule remain open."
)
FINAL_CAPTION = "Loaded RNA–cDNA hybrid with the pore-entry arm on the right"


def rta_adapted_scene(*, copied=False, ligated=False):
    sc = Scene()
    upper = [RNA_BODY, POLY_A_EXTENSION, POLY_A_CONTACT, RTA_JOINED, RTA_OVERHANG]
    if ligated:
        upper.append(RLA_LIBRARY_END)
    sc.strand("molecule", upper, label="Native RNA and RNA-linked adapter arm")
    lower = [RTA_TETHER_TAIL, RTA_PRIMER_ARM, POLY_T_CONTACT]
    unpaired = [RTA_TETHER_TAIL.name]
    if copied:
        cdna_body = molecular_role("Stabilizing cDNA; copied span open")
        lower.extend((COPIED_T, cdna_body))
        unpaired.append(cdna_body.name)
    sc.anneal("primer strand", lower, to="molecule",
              pair=(RTA_PRIMER_ARM.name, RTA_JOINED.name), unpaired=tuple(unpaired),
              label="RTA priming strand and cDNA" if copied else "RTA priming strand")
    sc.junction("molecule", POLY_A_CONTACT.name, RTA_JOINED.name,
                "Native RNA 3′ end joins the RTA arm")
    if ligated:
        sc.junction("molecule", RTA_OVERHANG.name, RLA_LIBRARY_END.name,
                    "RLA joins the RTA overhang; exact register open")
        sc.note("molecule", "Dorado basecalls GGTTGTTTCTGTTGGTGCTG from the adapter after the RNA "
                "(read-level template, most probably in RLA); ONT does not publish RLA or the motor.")
    return sc


def final_rows():
    return protocol_graph().materials["loaded_library"].state.rows()


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna_view = molecule("native RNA", (RNA_BODY, POLY_A_EXTENSION, POLY_A_CONTACT))
    rna_view.strands["molecule"].mod3 = "OH"
    rna_view.ligation_end("molecule", POLY_A_CONTACT.name, kind="single-strand",
                          polarity="3-prime", owner="substrate",
                          text="Native RNA 3′ hydroxyl on the poly(A) tail")
    rna = g.input("rna", "Native poly(A) RNA from an endogenous mammalian transcript",
                  MaterialKind.MOLECULAR, state=rna_view, primary=True)
    rta_view = Scene()
    rta_view.strand("RNA-joining RTA arm", [RTA_JOINED, RTA_OVERHANG], mod5="P",
                    label="INFERRED — RTA Oligo A (printed custom-RTA order)")
    rta_view.anneal("RTA priming strand", [RTA_TETHER_TAIL, RTA_PRIMER_ARM, POLY_T_CONTACT],
                    to="RNA-joining RTA arm", pair=(RTA_PRIMER_ARM.name, RTA_JOINED.name),
                    unpaired=(RTA_TETHER_TAIL.name,),
                    label="INFERRED — RTA Oligo B; oligo(dT) window of its T10 shown")
    rta = g.input("rta", "RNA004 reverse-transcription adapter", MaterialKind.ADAPTER,
                  state=rta_view, source=RNA004_FIGURE + "; " + RTA_SOURCE, inferred=True)
    control_slot = g.input("rta_control_slot_water",
                           "Nuclease-free water in the optional RNA CS slot (0.5 µl)",
                           MaterialKind.CONDITION)
    ligase = g.input("ligase", "T4 DNA ligase (2M U/ml) for RTA ligation",
                     MaterialKind.CATALYST)
    rta_buffer = g.input("rta_ligation_buffer", "NEBNext Quick Ligation Reaction Buffer for RTA",
                         MaterialKind.CONDITION)
    inhibitor = g.input("rta_rnase_inhibitor", "Murine RNase inhibitor for RTA ligation",
                        MaterialKind.CONDITION)
    adapted = g.product("adapted", "RTA-ligated native RNA", MaterialKind.MOLECULAR,
                        state=rta_adapted_scene(), inferred=True, source=RNA004_FIGURE)
    g.react("ligate_rta", "Ligate RTA to the 3′ poly(A) end",
            StepKind.LIGATION,
            ((rna, InputRole.TEMPLATE), (rta, InputRole.STRUCTURAL),
             (control_slot, InputRole.CONDITION), (ligase, InputRole.CATALYST),
             (rta_buffer, InputRole.CONDITION), (inhibitor, InputRole.CONDITION)), (adapted,),
            geometry=AdapterLigationGeometry.unavailable(
                "The vendor shows the RTA oligo(dT) at the native poly(A) end. INFERRED RTA "
                "strands from the printed custom-RTA orders; the kit stock lengths and the "
                "ligation register remain open.", rna.state, rta.state))
    rt_template = g.product("rt_template", "RTA-ligated RNA template in the original ligation reaction",
                            MaterialKind.MOLECULAR, state=adapted.state, inferred=True, source=SOURCE)
    rt_primer = g.product("rt_primer", "Retained RTA priming strand in the same reaction",
                          MaterialKind.OLIGO, state=Construct([RTA_TETHER_TAIL, RTA_PRIMER_ARM, POLY_T_CONTACT]),
                          inferred=True, source=RNA004_FIGURE)
    g.react("rt_substrate", "Identify the template and retained RTA priming component in the same reaction",
            StepKind.GENERIC, ((adapted, InputRole.TEMPLATE),), (rt_template, rt_primer),
            changes_molecule=False)
    rt = g.input("rt", "Induro reverse transcriptase added separately", MaterialKind.CATALYST)
    dntps = g.input("rt_dntps", "dNTPs in the reverse-transcription mix", MaterialKind.MOLECULAR)
    rt_buffer = g.input("rt_buffer", "5× Induro RT reaction buffer", MaterialKind.CONDITION)
    rt_water = g.input("rt_water", "Nuclease-free water in the reverse-transcription mix",
                       MaterialKind.CONDITION)
    rt_incubation = g.input("rt_incubation", "60 °C for 30 min", MaterialKind.CONDITION)
    hybrid = g.product("hybrid", "Native RNA with stabilizing cDNA", MaterialKind.MOLECULAR,
                       state=rta_adapted_scene(copied=True), inferred=True, source=RNA004_FIGURE)
    g.react("reverse_transcribe", "Extend the RTA priming strand to stabilize the RNA",
            StepKind.REVERSE_TRANSCRIPTION,
            ((rt_template, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (dntps, InputRole.NUCLEOTIDES), (rt_buffer, InputRole.CONDITION),
             (rt_water, InputRole.CONDITION), (rt, InputRole.CATALYST),
             (rt_incubation, InputRole.CONDITION)), (hybrid,))
    rt_heat = g.input("rt_post_extension_heat", "70 °C for 10 min, then cool to 4 °C",
                      MaterialKind.CONDITION)
    cooled_hybrid = g.product("cooled_hybrid", "RNA–cDNA hybrid after heating and cooling",
                              MaterialKind.MOLECULAR, state=hybrid.state)
    g.react("heat_and_cool_rt", "Heat and cool the completed hybrid before bead recovery",
            StepKind.THERMAL_TREATMENT, ((hybrid, InputRole.TEMPLATE), (rt_heat, InputRole.CONDITION)),
            (cooled_hybrid,), changes_molecule=False, source=SOURCE)
    rt_beads = g.input("rt_beads", "RNAClean XP beads (72 µl)",
                       MaterialKind.SELECTION)
    rt_wash = g.input("rt_ethanol_wash", "One 70% ethanol wash", MaterialKind.SELECTION)
    rt_pellet = g.product("rt_pellet", "Washed beads carrying the RNA–cDNA hybrid",
                           MaterialKind.MOLECULAR, state=cooled_hybrid.state)
    rt_waste = g.product("rt_waste", "RT supernatant and ethanol wash",
                         MaterialKind.WASTE)
    g.react("rt_cleanup", "Retain the RNA–cDNA hybrid on washed RNAClean XP beads", StepKind.CLEANUP,
            ((cooled_hybrid, InputRole.TEMPLATE), (rt_beads, InputRole.SELECTION),
             (rt_wash, InputRole.SELECTION)), (rt_pellet, rt_waste), changes_molecule=False)
    g.discard(rt_waste, "unbound RT reaction components removed with the bead supernatant")
    rt_elution_water = g.input("rt_elution_water", "23 µl nuclease-free water", MaterialKind.CONDITION)
    rt_clean = g.product("rt_clean", "Bead-cleared RNA–cDNA eluate in a fresh tube",
                         MaterialKind.MOLECULAR, state=rt_pellet.state)
    rt_spent_beads = g.product("rt_spent_beads", "Beads left after collecting the RT eluate",
                               MaterialKind.WASTE)
    g.react("recover_rt_eluate", "Transfer the cleared RNA–cDNA eluate for RLA ligation", StepKind.CLEANUP,
            ((rt_pellet, InputRole.TEMPLATE), (rt_elution_water, InputRole.CONDITION)),
            (rt_clean, rt_spent_beads), changes_molecule=False)
    g.discard(rt_spent_beads, "The guide retains the cleared eluate for the next ligation.")
    rla_view = molecule("RNA004 RLA stock", (RLA_JOINED,))
    rla_view.note("molecule", "ONT does not publish the RLA strands or motor. Dorado's RNA004 adapter "
                  "template GGTTGTTTCTGTTGGTGCTG is basecalled from this stretch (inferred).")
    rla_view.strand("opposing RLA arm", [molecular_role("Opposing RLA arm, order unresolved")],
                    rev=True, label="Opposing RLA arm in the NEB workflow figure")
    adapter = g.input("sequencing_adapter", "RNA Ligation Adapter (RLA) sequencing adapter",
                      MaterialKind.ADAPTER, state=rla_view, source=NEB_RNA004_FIGURE)
    ligase2 = g.input("rla_ligase", "Fresh T4 DNA ligase (2M U/ml) for RLA ligation",
                      MaterialKind.CATALYST)
    rla_buffer = g.input("rla_ligation_buffer", "Fresh NEBNext Quick Ligation Reaction Buffer for RLA",
                         MaterialKind.CONDITION)
    ligated = g.product("ligated", "Motor-bearing RLA joined to the RNA-linked RTA arm",
                        MaterialKind.MOLECULAR, state=rta_adapted_scene(copied=True, ligated=True),
                        inferred=True, source=RNA004_FIGURE)
    g.react("ligate_rla", "Join the motor-bearing RLA to the RNA-linked RTA arm",
            StepKind.LIGATION,
            ((rt_clean, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase2, InputRole.CATALYST), (rla_buffer, InputRole.CONDITION)),
            (ligated,), geometry=AdapterLigationGeometry.unavailable(
                 "The vendor depicts the motor-bearing RLA extending the same RTA arm joined to RNA. "
                 "The exact ligating ends and base register remain open.", rt_clean.state, adapter.state))
    beads = g.input("rla_beads", "RNAClean XP beads (16 µl), two 150 µl WSB washes, 13 µl REB elution",
                    MaterialKind.SELECTION)
    library = g.product("library", "motor-adapted native RNA library",
                        MaterialKind.LIBRARY, state=ligated.state, inferred=True, source=SOURCE)
    waste = g.product("rla_waste", "supernatant and WSB washes with free adapter",
                      MaterialKind.WASTE)
    g.react("rla_cleanup", "Remove free adapter on RNAClean XP beads with WSB washes",
            StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (library, waste), changes_molecule=False)
    g.discard(waste, "free RLA and ligation components removed in the WSB washes")
    quant_source = "ONT DRS_9195_v4_revL, §3 final library quantification"
    quant_sample = g.product("library_quant_sample", "1 µL RNA–cDNA library aliquot for Qubit",
                             MaterialKind.QC, state=library.state)
    retained = g.product("retained_library", "12 µL adapted RNA library retained for loading",
                         MaterialKind.LIBRARY, state=library.state)
    g.react("allocate_library_quantification", "Withdraw a Qubit aliquot from the 13 µL final eluate",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (quant_sample, retained),
            source=quant_source, changes_molecule=False)
    assay = g.input("library_quant_assay", "Qubit dsDNA HS analytical assay",
                    MaterialKind.CONDITION, source=quant_source)
    measured = g.product("library_quantified_sample", "Assayed RNA–cDNA library aliquot",
                         MaterialKind.QC)
    g.react("measure_library", "Measure the adapted RNA library on a separate aliquot",
            StepKind.GENERIC, ((quant_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
            (measured,), source=quant_source, changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical sample."))
    g.declare_reviewed_scope(("allocate_library_quantification", assay.id, "measure_library"),
                             quant_source)
    loading_source = "ONT DRS_9195_v4_revL, §4 Priming and loading the MinION/GridION Flow Cell"
    sequencing_buffer = g.input("sequencing_buffer", "Sequencing Buffer",
                                MaterialKind.CONDITION, source=loading_source)
    library_solution = g.input("library_solution", "Library Solution",
                               MaterialKind.CONDITION, source=loading_source)
    loading_mix = g.product("loading_mix", "Native RNA library in loading solution",
                            MaterialKind.MOLECULAR, state=library.state)
    g.react("mix_for_loading", "Prepare the RNA library with Sequencing Buffer and Library Solution",
            StepKind.GENERIC, ((retained, InputRole.TEMPLATE),
                               (sequencing_buffer, InputRole.CONDITION),
                               (library_solution, InputRole.CONDITION)),
            (loading_mix,), source=loading_source, changes_molecule=False)
    flowcell = g.input("flowcell", "MinION or GridION flow cell with its priming port open",
                       MaterialKind.CONDITION, source=loading_source)
    priming_mix = g.input("rna_priming_mix", "Flow Cell Flush with RNA Flush Tether",
                          MaterialKind.MOLECULAR, source=loading_source)
    first_flush = g.product("first_rna_flush", "800 µL first priming-port addition", MaterialKind.CONDITION)
    second_flush = g.product("second_rna_flush", "200 µL second priming-port addition", MaterialKind.CONDITION)
    flush_remainder = g.product("rna_flush_remainder", "Remaining priming mixture", MaterialKind.MOLECULAR)
    g.react("allocate_rna_flush", "Allocate two portions from the same priming mix", StepKind.SPLIT,
            ((priming_mix, InputRole.TEMPLATE),), (first_flush, second_flush, flush_remainder),
            changes_molecule=False, source=loading_source)
    g.mark_terminal(Terminal(flush_remainder.id, Disposition.UNRESOLVED,
                             "The guide leaves the leftover priming mixture outside the loaded route."))
    first_primed = g.product("rna_flowcell_first_primed", "Flow cell after the first priming-port addition",
                             MaterialKind.CONDITION)
    g.react("first_prime_rna_flowcell", "Make the first addition through the priming port", StepKind.GENERIC,
            ((flowcell, InputRole.CONDITION), (first_flush, InputRole.CONDITION)), (first_primed,),
            changes_molecule=False, source=loading_source)
    primed = g.product("primed_flowcell", "Flow cell ready for SpotON sample loading", MaterialKind.CONDITION)
    g.react("second_prime_rna_flowcell", "Complete the second addition through the priming port",
            StepKind.GENERIC, ((first_primed, InputRole.CONDITION), (second_flush, InputRole.CONDITION)),
            (primed,), changes_molecule=False, source=loading_source)
    loaded = g.product("loaded_library", "Native RNA library applied to the flow cell",
                       MaterialKind.LIBRARY, state=loading_mix.state)
    g.react("load_flowcell", "Load the prepared library through the SpotON sample port",
            StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE), (primed, InputRole.CONDITION)),
            (loaded,), source=loading_source, changes_molecule=False)
    g.declare_reviewed_scope(("sequencing_buffer", "library_solution", "mix_for_loading",
                              flowcell.id, priming_mix.id, "allocate_rna_flush",
                              "first_prime_rna_flowcell", "second_prime_rna_flowcell",
                              "primed_flowcell", "load_flowcell", "loaded_library"), loading_source)
    g.sequence(loaded, motor_sequencing_plan(
        FINAL_LIBRARY, limitation=ATTACHMENT_LIMITATION,
        read_uses={"Nanopore strand": "include"}))
    g.declare_reviewed_scope(("rna", "rta", control_slot.id, "ligase", "rta_ligation_buffer", "rta_rnase_inhibitor",
                              "ligate_rta", "rt_substrate", "rt", "rt_dntps", rt_buffer.id, rt_water.id,
                              rt_incubation.id, "reverse_transcribe", rt_heat.id, "heat_and_cool_rt",
                              "rt_beads", rt_wash.id, "rt_cleanup", rt_elution_water.id, "recover_rt_eluate",
                              "sequencing_adapter", "rla_ligase", "rla_ligation_buffer", "ligate_rla",
                              "rla_beads", "rla_cleanup", "library"), SOURCE)
    return g.require_publishable()
