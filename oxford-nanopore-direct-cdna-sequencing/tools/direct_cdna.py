"""Oxford Nanopore SQK-DCS109 direct-cDNA workflow."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import reported_adapter_end
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, oligo
from endprep import EndPreparedDuplex, dA_tailed_scene
from nanopore_library import motor_library, motor_sequencing_plan, role, single_strand_rows
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal
from protocol_model import molecule, role as molecular_role

TITLE = "Oxford Nanopore Direct cDNA Sequencing — SQK-DCS109"
NOTES = "01_direct-cdna.html"
VENDOR_PROTOCOL = ('Oxford Nanopore <a href="https://content.protocols.io/files/c2egbafcf.pdf">Direct cDNA Sequencing</a> '
                   '(DCS_9090_v109_revL_14Aug2019, last update 22 December 2020).')
VNP_EVIDENCE = ('<a href="https://doi.org/10.1038/s41592-022-01714-w">Begik et al., Nature Methods</a>, '
                'Methods “Annealing-based dcDNA-seq library preparation with TGIRT”; printed DCS109-derived VNP.')
SOURCE = ('Commercial protocol: Oxford Nanopore <a href="https://nanoporetech.com/document/chemistry-technical-document">Chemistry Technical Document</a> '
          '(CHTD_500_v1_revAV_24July2026, historical "Direct cDNA Sequencing Kit" SQK-DCS109 section) and kit comparison in the Oxford Nanopore '
          '<a href="https://store.nanoporetech.jp/sites/default/files/s3/literature/product-brochure.pdf">product brochure</a> (BR_1009(EN)_V5_30Nov2020, "Which RNA kit?"). ' + VENDOR_PROTOCOL)
SUMMARY = ("The nanopore reads one cDNA strand, starting from the motor-bearing adapter end. "
           "The opening cDNA comes from poly(A)-primed reverse transcription and strand switching, "
           "followed by removal of the RNA template.")
CAVEAT = ("INFERRED — the historical manual names VNP. The drawn VNP sequence is the one Begik et al. report in their "
          "SQK-DCS109-derived annealing method, which changes the reverse transcriptase and adds a complementary oligo. "
          "The correspondence of its sequence to the packaged Rev L primer is inferred. The workflow follows the vendor "
          "manual for the unbarcoded route, with no PCR. Exact SSP, PR2 and sequencing-adapter bases remain unassigned. "
          "The RNA input route shown starts from 100 ng poly(A) RNA. The manual also allows 70–200 ng prepared cDNA to enter at end preparation. "
          "The diagram leaves phosphate status and individual insert length unassigned.")
FINAL_LIBRARY = motor_library([
    role("dT sequencing-adapter end", "[dT sequencing-adapter end]", "r2"),
    Segment("dT:dA ligation junction", "T", bottom="A"),
    role("PCR-free duplex cDNA", "[full-length duplex cDNA]"),
], adapter="sequencing adapter", name="SQK-DCS109 pore-entry strand")
SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
SEQUENCING_ENDING = "There is no synthesis sequencing primer. A motor in the ligated sequencing adapter presents one strand of the PCR-free duplex cDNA to the pore. The adapter-ligated end enters first."
SEQUENCING_LIMITATION = ("The historical brochure describes a variable-length, PCR-free cDNA "
                          "read. A pore measures one DNA strand at a time. SQK-DCS109 adapter bases "
                          "and the complete motor-bearing assembly remain unassigned. "
                          "The kit brochure does not specify a fixed cycle count or an instance run.")
FINAL_CAPTION = "Pore-entry path through one strand of the adapter-ligated duplex cDNA."
# Begik et al. report these bases in an adaptation of SQK-DCS109. The
# vendor manual documents the component name, but does not print its bases.
VNP_HANDLE = Segment("VNP 5′ handle", "ACTTGCCTGTCGCTCTATCTTC", "r1", inferred=True)
VNP_DT = Segment("VNP dT tract", "T" * 20, "r1", inferred=True)
VNP_ANCHOR = Segment("VNP degenerate VN anchor", "VN", "r1", placeholder=True, inferred=True)
VNP_PARTS = (VNP_HANDLE, VNP_DT, VNP_ANCHOR)
RNA_BODY = molecular_role("transcript and variable 3′ anchoring context")
RNA_TAIL = Segment("paired region of RNA poly(A) tail", "A" * len(VNP_DT.top), "r1", inferred=True)
CDNA_PARTS = (*VNP_PARTS, molecular_role("first-strand cDNA"),
              molecular_role("copied SSP region; sequence unassigned"))
CDNA = Construct(CDNA_PARTS, name="strand-switched first-strand sequence")


def vnp_sequence():
    return "".join(part.top for part in VNP_PARTS)


def oligos():
    return (oligo("INFERRED — Rev L VNP assignment", VNP_PARTS, mods="/5Phos/"),)


def final_rows():
    return single_strand_rows(FINAL_LIBRARY)


def _hybrid(*, extended):
    scene = Scene()
    scene.strand("poly(A) RNA", (RNA_BODY, RNA_TAIL))
    # Draw only the known A:T duplex; transcript and VN anchor pairing
    # depend on the input transcript and are left schematic.
    parts = CDNA_PARTS if extended else VNP_PARTS
    scene.anneal("cDNA" if extended else "VNP", parts,
                 to="poly(A) RNA", pair=(VNP_DT.name, RNA_TAIL.name), mod5="P",
                 unpaired=tuple(part.name for part in parts if part != VNP_DT))
    return scene


def _cleanup(g, key, template, beads, wash, elution, *, source, state=None):
    selection = g.input(key + "_beads", beads + " AMPure XP; " + wash, MaterialKind.SELECTION, source=source)
    kept = g.product(key + "_cleaned", template.label + "; purified in " + elution,
                     template.kind, state=template.state if state is None else state)
    waste = g.product(key + "_waste", "AMPure supernatant and washes", MaterialKind.WASTE)
    g.react(key, "AMPure XP cleanup; elute in " + elution, StepKind.CLEANUP,
            ((template, InputRole.TEMPLATE), (selection, InputRole.SELECTION)), (kept, waste),
            changes_molecule=False, source=source)
    g.discard(waste, "Discarded during bead purification.")
    return kept


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna = g.input("rna", "100 ng poly(A) RNA", MaterialKind.MOLECULAR,
                  state=molecule("poly(A) RNA", (RNA_BODY, molecular_role("poly(A) tail"))),
                  primary=True)
    primer = g.input("rt_primer", "VNP reverse transcription primer",
                     MaterialKind.OLIGO, state=vnp_sequence(),
                     inferred=True, source=VNP_EVIDENCE)
    dntps = g.input("dntps", "dNTPs", MaterialKind.MOLECULAR)
    annealed = g.product("annealed", "RNA with annealed VNP", MaterialKind.MOLECULAR,
                         state=_hybrid(extended=False), inferred=True)
    g.react("anneal_vnp", "INFERRED — VNP annealing geometry (65 °C, 5 min, then snap-cool)",
            StepKind.HYBRIDIZATION, ((rna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                                     (dntps, InputRole.STRUCTURAL)),
            (annealed,), source=VENDOR_PROTOCOL)
    ssp = g.input("strand_switch_primer", "SSP strand-switching primer; exact bases unassigned",
                  MaterialKind.OLIGO, source=VENDOR_PROTOCOL)
    rt = g.input("rt", "Maxima H Minus Reverse Transcriptase", MaterialKind.CATALYST)
    strand_switch_buffer = g.input("strand_switch_buffer", "RT buffer and RNaseOUT; pre-incubate with SSP at 42 °C for 2 min",
                                   MaterialKind.CONDITION)
    hybrid = g.product("hybrid", "strand-switched RNA:cDNA hybrid", MaterialKind.MOLECULAR,
                       state=_hybrid(extended=True), inferred=True)
    g.react("reverse_transcribe",
            "INFERRED — show the VNP region after strand-switching RT (42 °C, 90 min; 85 °C, 5 min)",
            StepKind.REVERSE_TRANSCRIPTION,
            ((annealed, InputRole.TEMPLATE), (ssp, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST), (strand_switch_buffer, InputRole.CONDITION),
             (dntps, InputRole.STRUCTURAL)),
            (hybrid,), source=VENDOR_PROTOCOL)
    rnase = g.input("rnase", "RiboShredder or RNase Cocktail Enzyme Mix", MaterialKind.CATALYST)
    first_strand = Scene()
    first_strand.strand("first strand", CDNA_PARTS, mod5="P")
    digest = deepcopy(first_strand)
    digest.strand("RNA-derived material", [molecular_role("RNA digestion products and possible residual template")],
                  label="Separate RNA lineage before AMPure recovery")
    single = g.product("single_cdna", "single-stranded cDNA and RNA digestion products",
                       MaterialKind.MOLECULAR, state=digest, inferred=True)
    g.react("remove_rna", "INFERRED — cDNA after RNA digestion (37 °C, 10 min)",
            StepKind.DIGESTION, ((hybrid, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
            (single,), source=VENDOR_PROTOCOL)
    clean_first = _cleanup(g, "clean_first", single, "17 µL", "two 70% ethanol washes",
                           "20 µL water", source=VENDOR_PROTOCOL, state=first_strand)

    pr2 = g.input("pr2", "PR2 second-strand primer; exact bases unassigned", MaterialKind.OLIGO)
    second_pol = g.input("second_strand_polymerase", "LongAmp Taq 2× Master Mix",
                         MaterialKind.CATALYST)
    primed = g.product("second_strand_prepared",
                       "Recovered first cDNA with PR2 from the second-strand reaction",
                       MaterialKind.MOLECULAR, state=clean_first.state, inferred=True)
    carried_pr2 = g.product("carried_pr2", "PR2 carried into extension",
                            MaterialKind.OLIGO, inferred=True)
    carried_pol = g.product("carried_second_strand_mix", "LongAmp mix already in the tube",
                            MaterialKind.CATALYST)
    g.react("anneal_pr2", "Denature and anneal PR2 (94 °C, 1 min; 50 °C, 1 min)",
            StepKind.HYBRIDIZATION,
            ((clean_first, InputRole.TEMPLATE), (pr2, InputRole.STRUCTURAL),
             (second_pol, InputRole.CATALYST)),
            (primed, carried_pr2, carried_pol), source=VENDOR_PROTOCOL,
            reason="The manual identifies PR2. No native primer footprint is assigned.")
    duplex = g.product("duplex", "duplex cDNA", MaterialKind.MOLECULAR, state=CDNA, inferred=True)
    g.react("second_strand",
            "INFERRED — show VNP region after PR2-directed second-strand synthesis (65 °C, 15 min)",
            StepKind.EXTENSION, ((primed, InputRole.TEMPLATE), (carried_pr2, InputRole.STRUCTURAL),
                                (carried_pol, InputRole.CATALYST)), (duplex,), source=VENDOR_PROTOCOL)
    clean_duplex = _cleanup(g, "clean_duplex", duplex, "40 µL", "two 70% ethanol washes",
                            "21 µL water", source=VENDOR_PROTOCOL)

    qc_source = VENDOR_PROTOCOL + " Strand-switched DNA recovery and End-prep, p. 4."
    cdna_sample = g.product("cdna_qc_sample", "1 µL strand-switched cDNA for analytical QC",
                            MaterialKind.QC, state=clean_duplex.state)
    prep_cdna = g.product("cdna_for_end_prep", "20 µL retained duplex cDNA for end preparation",
                          MaterialKind.MOLECULAR, state=clean_duplex.state)
    g.react("sample_duplex_cdna", "Separate the size, quantity and quality assay sample",
            StepKind.SPLIT, ((clean_duplex, InputRole.TEMPLATE),), (cdna_sample, prep_cdna),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(cdna_sample.id, Disposition.QC,
                             "Source analytical aliquot outside end preparation."))

    end_mix = g.input("end_prep_mix", "NEBNext Ultra II End Prep enzyme mix and buffer",
                      MaterialKind.CATALYST)
    end_prep_molecule = EndPreparedDuplex(
        Construct([Segment("Native duplex cDNA; exact ends and length unassigned",
                           "XXXXXXXX", placeholder=True)]),
        five_prime_phosphate=None, three_prime_overhang="A", overhang_inferred=False,
    )
    tailed = g.product("tailed", "End-repaired dA-tailed duplex cDNA", MaterialKind.MOLECULAR,
                       state=dA_tailed_scene(end_prep_molecule,label="End-prepared native cDNA"))
    g.react("end_prep",
            "End repair and dA-tail recovered cDNA (20 °C, 5 min; 65 °C, 5 min)",
            StepKind.END_REPAIR,
            ((prep_cdna, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
            (tailed,), source=VENDOR_PROTOCOL)
    vnp_reference = EndPreparedDuplex(CDNA, five_prime_phosphate=None, three_prime_overhang="A",
                                      overhang_inferred=False)
    g.annotate(DetailView(tailed.id, "INFERRED — end-prepared cDNA with the adapted VNP region",
                          "This reference assumes the historical kit used the VNP order printed for "
                          "the separate adapted protocol.",
                          state=dA_tailed_scene(vnp_reference,label="Conditional VNP reference")))
    clean_tailed = _cleanup(g, "clean_end", tailed, "60 µL", "two 70% ethanol washes",
                            "30 µL water", source=VENDOR_PROTOCOL)
    adapter = g.input("adapter", "SQK-DCS109 Adapter Mix; motor-loaded dT end",
                      MaterialKind.ADAPTER, source=VENDOR_PROTOCOL)
    ligase = g.input("ligase", "NEB Blunt/TA Ligase Master Mix", MaterialKind.CATALYST)
    library = g.product("library", "motor-adapted PCR-free cDNA library",
                        MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True,
                        source=SOURCE + " (complete adapter bases unassigned)")
    adapter_end = reported_adapter_end(
        "SQK-DCS109 sequencing adapter", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", substrate_scenes=(clean_tailed.state,),
        statement="Historical DCS109 section of CHTD_500 Rev AV documents cDNA dA and adapter dT. "
                  "VNP identity remains conditional, and insert length and complete adapter structure remain open.")
    g.react("ligate", "Ligate the motor-loaded dT adapter (room temperature, 10 min)",
            StepKind.LIGATION,
            ((clean_tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (library,), geometry=adapter_end,
            source=VENDOR_PROTOCOL)
    clean_library = _cleanup(g, "clean_library", library, "40 µL", "two Wash Buffer washes",
                             "25 µL Elution Buffer", source=VENDOR_PROTOCOL)
    load_source = VENDOR_PROTOCOL + " PromethION priming and loading, p. 6."
    aliquot = g.product("promethion_aliquot", "24 µL of cleaned cDNA for loading",
                        MaterialKind.MOLECULAR,state=clean_library.state)
    quant = g.product("library_quant_sample", "1 µL final library for Qubit quantification",
                      MaterialKind.QC, state=clean_library.state)
    g.react("select_cdna_for_load", "Separate Qubit sample and retained loading stock",
            StepKind.SPLIT, ((clean_library,InputRole.TEMPLATE),), (aliquot,quant),
            changes_molecule=False,source=VENDOR_PROTOCOL + " Final library recovery and loading, pp. 5–6.")
    g.mark_terminal(Terminal(quant.id,Disposition.QC, "Independent analytical aliquot."))
    sqb = g.input("sequencing_buffer", "75 µL Sequencing Buffer", MaterialKind.CONDITION,
                  source=load_source)
    lb = g.input("loading_beads", "51 µL Loading Beads", MaterialKind.CONDITION, source=load_source)
    load_mix = g.product("promethion_load_mix", "150 µL prepared library loading mixture",
                         MaterialKind.MOLECULAR,state=aliquot.state)
    g.react("prepare_load", "Mix selected cDNA with Sequencing Buffer and Loading Beads",
            StepKind.GENERIC, ((aliquot,InputRole.TEMPLATE),(sqb,InputRole.CONDITION),(lb,InputRole.CONDITION)),
            (load_mix,),changes_molecule=False,source=load_source)
    flow_cell = g.input("promethion_flow_cell", "Primed PromethION flow cell", MaterialKind.CONDITION,
                        source=load_source)
    loaded = g.product("loaded_cdna_library", "PCR-free cDNA loaded on PromethION", MaterialKind.LIBRARY,
                       state=load_mix.state)
    g.react("load_promethion", "Apply the prepared library through the inlet port", StepKind.GENERIC,
            ((load_mix,InputRole.TEMPLATE),(flow_cell,InputRole.CONDITION)), (loaded,),
            changes_molecule=False,source=load_source)
    g.sequence(loaded, motor_sequencing_plan(
        loaded.state, limitation=SEQUENCING_LIMITATION))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    return g.require_publishable()
