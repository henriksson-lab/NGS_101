"""Oxford Nanopore SQK-RNA004 direct-RNA library architecture."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry
from copy import deepcopy
from chemdraw import Scene, Segment
from nanopore_library import motor_library, motor_sequencing_plan, role
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal
from protocol_model import molecule, role as molecular_role

TITLE = "Oxford Nanopore Direct RNA Sequencing — SQK-RNA004"
NOTES = "01_direct-rna.html"
SOURCE = 'Commercial protocol: Oxford Nanopore <a href="https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004">Direct RNA sequencing (SQK-RNA004)</a>, DRS_9195_v4_revL_29June2026; architecture paper: <a href="https://doi.org/10.1038/nmeth.4577">Garalde et al. (2018)</a>.'
SUMMARY = "The RT Adapter (RTA) is ligated to the RNA 3′ end with T4 DNA ligase. The route shown uses water in the optional RNA CS control slot. Induro reverse transcriptase then makes a stabilizing cDNA, and the hybrid is cleaned up on RNAClean XP beads. A second T4 DNA ligase step attaches the RNA Ligation Adapter (RLA) sequencing adapter, and the library is washed with WSB and eluted in REB. The nanopore reads the native RNA strand from its 3′ end toward 5′."
RTA_TARGET_SOURCE = "https://nanoporetech.com/resources/document-repository/document/direct-rna-sequencing-sequence-specific-sqk-rna004"
POLY_A_WINDOW = Segment("representative poly(A) interval", "A" * 10)
CAVEAT = (f'The supplied RNA004 RTA targets the 3′ poly(A) tail, as documented in the '
          f'<a href="{RTA_TARGET_SOURCE}">same-kit ONT guide</a>. '
          'The drawing shows ten RNA adenines as a representative interval of an unknown-length tail. '
          'Commercial RTA/RLA bases and their ligating-end details remain unresolved.')
FINAL_LIBRARY = motor_library([
    role("RLA/RTA boundary", "[RLA attachment register unassigned]", "me"),
    role("RT Adapter (RTA)", "[RTA]", "r2"),
    role("native RNA:cDNA hybrid", "[native RNA with stabilizing cDNA]"),
], adapter="sequencing adapter", name="SQK-RNA004 pore-entry complex")
SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
MOTOR_ADAPTER_NAME = "RNA sequencing adapter"
SEQUENCING_ENDING = "No sequencing primer extends this library. The motor-loaded sequencing adapter captures the RNA–cDNA hybrid at the pore and controls passage of the native RNA strand, beginning at its poly(A)/3′ end and proceeding toward the RNA 5′ end. The cDNA stabilizes the RNA but is not the strand base-called in direct-RNA mode."
SEQUENCING_UNAVAILABLE = ("Direct RNA sequencing is motor-driven; current RTA and "
                          "sequencing-adapter sequences are proprietary.")
FINAL_CAPTION = "The motor presents native RNA from its poly(A)/3-prime end; cDNA is stabilizing material."
def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna_view = molecule("native RNA", (molecular_role("RNA body"), POLY_A_WINDOW))
    rna_view.strands["molecule"].mod3 = "OH"
    rna_view.ligation_end("molecule", POLY_A_WINDOW.name, kind="single-strand",
                          polarity="3-prime", owner="substrate",
                          text="Native RNA 3′ hydroxyl on the poly(A) tail")
    rna = g.input("rna", "native poly(A) RNA (endogenous mammalian transcript example)", MaterialKind.MOLECULAR,
                  state=rna_view, primary=True)
    rta_view = molecule("RNA004 RTA stock", (molecular_role("ordered strands and ends unassigned"),))
    rta_view.note("molecule", "The supplied native RTA attaches to a poly(A) target. "
                  "Its commercial strands and pairing register remain unresolved.")
    rta = g.input("rta", "reverse-transcription adapter", MaterialKind.ADAPTER,
                  state=rta_view, source=SOURCE)
    control_slot = g.input("rta_control_slot_water",
                           "Nuclease-free water in the optional RNA CS slot (0.5 µl)",
                           MaterialKind.CONDITION)
    ligase = g.input("ligase", "T4 DNA ligase (2M U/ml) for RTA ligation",
                     MaterialKind.CATALYST)
    rta_buffer = g.input("rta_ligation_buffer", "NEBNext Quick Ligation Reaction Buffer for RTA",
                         MaterialKind.CONDITION)
    inhibitor = g.input("rta_rnase_inhibitor", "Murine RNase inhibitor for RTA ligation",
                        MaterialKind.CONDITION)
    rta_region = molecular_role("RTA; commercial bases and junction details unresolved")
    adapted_view = molecule(
        "regional native RNA–RTA product",
        (*rna.state.strands["molecule"].segs, rta_region),
        junctions=((POLY_A_WINDOW.name, rta_region.name, "Reported native RNA 3′–RTA attachment"),),
    )
    adapted = g.product("adapted", "RTA-ligated native RNA", MaterialKind.MOLECULAR,
                        state=adapted_view, inferred=True, source=RTA_TARGET_SOURCE)
    g.react("ligate_rta", "Ligate RTA to the 3′ poly(A) end",
            StepKind.LIGATION,
            ((rna, InputRole.TEMPLATE), (rta, InputRole.STRUCTURAL),
             (control_slot, InputRole.CONDITION), (ligase, InputRole.CATALYST),
             (rta_buffer, InputRole.CONDITION), (inhibitor, InputRole.CONDITION)), (adapted,),
            geometry=AdapterLigationGeometry.unavailable(
                "The vendor identifies the 3′ poly(A) target and supplied RTA. "
                "The stock strands and occupied splint register remain open.", rna.state, rta.state))
    rt_template = g.product("rt_template", "RTA-ligated RNA template in the original ligation reaction",
                            MaterialKind.MOLECULAR, state=adapted.state, inferred=True, source=SOURCE)
    rt_primer = g.product("rt_primer", "Retained RTA priming component in the same ligation reaction",
                          MaterialKind.OLIGO, inferred=True, source=SOURCE)
    g.react("rt_substrate", "Identify the template and retained RTA priming component in the same reaction",
            StepKind.GENERIC, ((adapted, InputRole.TEMPLATE),), (rt_template, rt_primer),
            changes_molecule=False)
    rt = g.input("rt", "Induro reverse transcriptase added separately", MaterialKind.CATALYST)
    dntps = g.input("rt_dntps", "dNTPs in the reverse-transcription mix", MaterialKind.MOLECULAR)
    rt_buffer = g.input("rt_buffer", "5× Induro RT reaction buffer", MaterialKind.CONDITION)
    rt_water = g.input("rt_water", "Nuclease-free water in the reverse-transcription mix",
                       MaterialKind.CONDITION)
    hybrid_view = deepcopy(rt_template.state)
    hybrid_view.strand("stabilizing cDNA", [molecular_role("cDNA; copied span unassigned")], rev=True)
    hybrid = g.product("hybrid", "native RNA with stabilizing cDNA",
                       MaterialKind.MOLECULAR, state=hybrid_view)
    g.react("reverse_transcribe", "Synthesize the stabilizing cDNA, 60 °C 30 min then 70 °C 10 min",
            StepKind.REVERSE_TRANSCRIPTION,
            ((rt_template, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (dntps, InputRole.STRUCTURAL), (rt_buffer, InputRole.CONDITION),
             (rt_water, InputRole.CONDITION), (rt, InputRole.CATALYST)), (hybrid,))
    rt_beads = g.input("rt_beads", "RNAClean XP beads (72 µl), 70% ethanol washes",
                       MaterialKind.SELECTION)
    rt_clean = g.product("rt_clean", "bead-purified RNA–cDNA hybrid in 23 µl water",
                         MaterialKind.MOLECULAR, state=hybrid.state)
    rt_waste = g.product("rt_waste", "RT supernatant and ethanol washes",
                         MaterialKind.WASTE)
    g.react("rt_cleanup", "Purify the RT reaction on RNAClean XP beads", StepKind.CLEANUP,
            ((hybrid, InputRole.TEMPLATE), (rt_beads, InputRole.SELECTION)),
            (rt_clean, rt_waste), changes_molecule=False)
    g.discard(rt_waste, "unbound RT reaction components removed with the bead supernatant")
    rla_view = molecule("RNA004 RLA stock", (molecular_role("ordered strands and ends unassigned"),))
    adapter = g.input("sequencing_adapter", "RNA Ligation Adapter (RLA) sequencing adapter",
                      MaterialKind.ADAPTER, state=rla_view, source=SOURCE)
    ligase2 = g.input("rla_ligase", "Fresh T4 DNA ligase (2M U/ml) for RLA ligation",
                      MaterialKind.CATALYST)
    rla_buffer = g.input("rla_ligation_buffer", "Fresh NEBNext Quick Ligation Reaction Buffer for RLA",
                         MaterialKind.CONDITION)
    ligation_view = deepcopy(rt_clean.state)
    ligation_view.note("molecule", "RLA is ligated to the recovered hybrid. "
                       "The receiving strand and exact junction are unassigned.")
    ligated = g.product("ligated", "RLA-ligated RNA–cDNA hybrid", MaterialKind.MOLECULAR,
                        state=ligation_view, inferred=True, source=SOURCE)
    g.react("ligate_rla", "Ligate RLA to the RNA–cDNA hybrid, 10 min room temperature",
            StepKind.LIGATION,
            ((rt_clean, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase2, InputRole.CATALYST), (rla_buffer, InputRole.CONDITION)),
            (ligated,), geometry=AdapterLigationGeometry.unavailable(
                 "The vendor adds RLA to the bead-purified RNA–cDNA preparation at the separate "
                 "sequencing-adapter stage. The RLA receiving strand, contact and sealed junction remain open.", rt_clean.state, adapter.state))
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
    flowcell = g.input("primed_flowcell", "Primed MinION or GridION flow cell",
                       MaterialKind.CONDITION, source=loading_source)
    loaded = g.product("loaded_library", "Native RNA library applied to the flow cell",
                       MaterialKind.LIBRARY, state=loading_mix.state)
    g.react("load_flowcell", "Load the prepared library through the SpotON sample port",
            StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE), (flowcell, InputRole.CONDITION)),
            (loaded,), source=loading_source, changes_molecule=False)
    g.declare_reviewed_scope(("sequencing_buffer", "library_solution", "mix_for_loading",
                              "primed_flowcell", "load_flowcell", "loaded_library"), loading_source)
    g.sequence(loaded, motor_sequencing_plan(
        FINAL_LIBRARY, limitation=SEQUENCING_UNAVAILABLE,
        read_uses={"Nanopore strand": "include native RNA; stabilizing cDNA is not base-called"}))
    g.declare_reviewed_scope(("rna", "rta", control_slot.id, "ligase", "rta_ligation_buffer", "rta_rnase_inhibitor",
                              "ligate_rta", "rt_substrate", "rt", "rt_dntps", rt_buffer.id, rt_water.id,
                              "reverse_transcribe", "rt_beads", "rt_cleanup",
                              "sequencing_adapter", "rla_ligase", "rla_ligation_buffer", "ligate_rla",
                              "rla_beads", "rla_cleanup", "library"), SOURCE)
    return g.require_publishable()
