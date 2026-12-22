"""FLEP-seq: the source-defined RNA linker, cDNA handoff and MinION library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
import nanopore_library as ont
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from page import head, info
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, StepKind, Terminal
from protocol_model import role
from protocol_views import render_annotations
from rt import SMART_HANDLE
from seqprimers import ReadContent, read_spec_table

PAGE_FILE = "flep-seq.html"
SOURCE = "Jia et al., Nature Plants (2020), doi:10.1038/s41477-020-0688-1, Methods, Adapter ligation and cDNA synthesis"
LINKER = Segment("RNA 3′ linker body", "CTGTAGGCACCATCAAT")
RT_PRIMER = Construct([
    Segment("Replacement RT primer 5′ tail", SMART_HANDLE + "AC"),
    Segment("Replacement RT primer linker-binding end", "ATTGATGGTGCCTACAG"),
], name="Replacement SMART CDS Primer II A")
AMPLIFICATION_SOURCE = "Jia et al., Nature Plants (2020), Methods, Library construction and sequencing using Nanopore and PacBio"
SMARTER_REFERENCE = "Clontech SMARTer PCR cDNA Synthesis Kit 634926, PT4097-1 v040114, pp. 3, 5–6 and 10–12"
PCR_COMPARATOR = "Clontech Super SMART PCR cDNA Synthesis Kit, PT3656-1 PR762285, p. 9"
PCR_COMPARATOR_URL = "https://www.takara.co.kr/file/manual/pdf/PT3656-1.pdf"
ONT_REFERENCE = "Oxford Nanopore SQK-LSK109 Lambda checklist, CDE_9062_v109_revA_23May2018, pp. 2–5"
MINION_DEPOSIT = "https://www.ncbi.nlm.nih.gov/sra/SRR10538401"
NEB_LIGASE = "https://www.neb.com/en/products/m0242-t4-rna-ligase-2-truncated"
NEB_LINKER = "https://www.neb.com/en-us/products/s1315-universal-mirna-cloning-linker"
SWITCH_HANDLE = Segment("SMARTer II A disclosed handle", SMART_HANDLE + "AC", inferred=True)

OBLIGATIONS = (
    SourceItem("smarter", "Study-specific switch junction and cDNA amplification",
               SMARTER_REFERENCE + "; study kit revision, switch terminal bases and PCR geometry unresolved"),
    SourceItem("isoseq", "Delegated pilot PCR cycle optimization",
               "Jia et al. Methods identify PacBio Iso-Seq PN 101-070-200 Version 05 "
               "for the pilot. Pilot products proceed to gel recovery, TA cloning "
               "and Sanger QC. The production library uses the independently retained "
               "cDNA and the selected cycle count. Exact guide revision remains unread."),
    SourceItem("nanopore", "MinION library assembly", "Oxford Nanopore SQK-LSK109 1D Lambda Control Experiment protocol"),
    SourceItem("pacbio", "Sequel II library assembly", "PacBio SMRTbell Template Prep Kit 1.0-SPv3 protocol"),
)


def strand(construct, *, mod5="", mod3=""):
    sc = Scene()
    sc.strand("strand", list(construct), label=construct.name, mod5=mod5, mod3=mod3)
    return sc


def protocol_graph():
    graph = ProtocolGraph("FLEP-seq", authority=SOURCE, representation="published_instance")
    # This token includes any native poly(A) when present. Its length and bases
    # are unspecified, and the same linker geometry applies without a tail.
    rna_region = role("captured RNA to its native 3′ end")
    template = Construct([rna_region], name="Compatible chromatin-bound RNA")
    plant_source = SOURCE + ", Removal of rRNA"
    collected = graph.input("chromatin_rna", "6 µg Arabidopsis chromatin-bound RNA",
                            MaterialKind.MOLECULAR, primary=True, source=plant_source)
    column = graph.input("plant_rna_cleanup_kit", "Zymo RNA Clean & Concentrator-5 R1013",
                         MaterialKind.SELECTION, source=plant_source)
    concentrated = graph.product("concentrated_plant_rna", "Concentrated input RNA",
                                 MaterialKind.MOLECULAR)
    excluded = graph.product("plant_concentration_remainder", "Excluded concentration fraction",
                             MaterialKind.WASTE)
    graph.react("concentrate_plant_rna", "Concentrate chromatin-bound RNA before depletion",
                StepKind.CLEANUP, ((collected,InputRole.TEMPLATE),(column,InputRole.SELECTION)),
                (concentrated,excluded), source=plant_source)
    graph.discard(excluded, "Only the recovered RNA continues into depletion.")
    current = concentrated
    for number in (1, 2):
        key = f"plant_rrna_depletion_{number}"
        kit = graph.input(key + "_kit", "RiboMinus Plant Kit A10838-08",
                          MaterialKind.SELECTION, source=plant_source)
        retained = graph.product(key + "_retained", f"RNA after depletion pass {number}",
                                 MaterialKind.MOLECULAR)
        remainder = graph.product(key + "_remainder", "Material outside the retained RNA fraction",
                                  MaterialKind.MOLECULAR)
        graph.react(key, f"Deplete plant rRNA, pass {number}",
                    StepKind.CLEANUP, ((current,InputRole.TEMPLATE),(kit,InputRole.SELECTION)),
                    (retained,remainder), source=plant_source)
        graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                                     "Detailed kit partition and remainder handling remain open."))
        graph.declare_reviewed_scope((kit.id,key),plant_source)
        current = retained
    qa = graph.product("plant_rna_qc_aliquot", "RNA BR assay aliquot", MaterialKind.QC)
    rna = graph.product("rna", "Retained rRNA-depleted RNA",
                        MaterialKind.MOLECULAR, state=strand(template, mod3="OH"))
    graph.react("allocate_plant_rna_qc", "Reserve a separate RNA quantitation aliquot",
                StepKind.SPLIT, ((current,InputRole.TEMPLATE),), (rna,qa), source=plant_source)
    instrument = graph.input("plant_rna_qc_assay", "Qubit 3.0 with RNA BR Assay Kit",
                             MaterialKind.CONDITION, source=plant_source)
    measured = graph.product("plant_rna_qc_measured", "Measured RNA concentration", MaterialKind.QC)
    graph.react("measure_plant_rna", "Quantify the rRNA-depleted RNA",
                StepKind.GENERIC, ((qa,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=plant_source)
    graph.mark_terminal(Terminal(measured.id,Disposition.QC,"Separate analytical material."))
    graph.declare_reviewed_scope((collected.id,column.id,"concentrate_plant_rna",
                                  "allocate_plant_rna_qc",instrument.id,"measure_plant_rna"),plant_source)
    linker = Construct([LINKER], name="Activated 3′ linker")
    adapter = graph.input("linker", linker.name, MaterialKind.ADAPTER,
                          state=strand(linker, mod5="rApp", mod3="NH2"), source=SOURCE)
    ligase = graph.input("ligase", "Truncated T4 RNA ligase 2; Methods name K227Q and list M0242",
                         MaterialKind.CATALYST, source=SOURCE)
    ready = Scene()
    ready.strand("rna", list(template), label=template.name, mod3="OH")
    ready.strand("linker", [LINKER], label=linker.name, mod5="rApp", mod3="NH2")
    ready.ligation_end("rna", rna_region.name, kind="single-strand", polarity="3-prime", owner="substrate")
    ready.ligation_end("linker", LINKER.name, kind="single-strand", polarity="5-prime", owner="adapter")
    heat = graph.input("ligation_preheat", "65 °C for 5 minutes, then cool on ice", MaterialKind.CONDITION)
    prepared = graph.product("heated_rna", "RNA carried forward from joint preheating",
                             MaterialKind.MOLECULAR, state=rna.state)
    heated_linker = graph.product("heated_linker", "Same activated linker carried through preheating",
                                  MaterialKind.ADAPTER, state=adapter.state)
    graph.react("preheat_ligation", "Heat RNA with linker before adding ligase",
                StepKind.THERMAL_TREATMENT,
                ((rna, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (heat, InputRole.CONDITION)),
                (prepared, heated_linker), source=SOURCE)
    ligation = AdapterLigationGeometry.known(
        "single-strand", prepared.state, ready, statement="Join the compatible RNA 3′-OH to the activated linker 5′ end.")
    ligated = Construct([*template, LINKER], name="RNA with covalently attached 3′ linker")
    joined = strand(ligated, mod3="NH2")
    joined.junction("strand", rna_region.name, LINKER.name, text="sealed RNA–linker junction")
    linked = graph.product("linked_rna", ligated.name, MaterialKind.MOLECULAR,
                           state=joined, chemical_state=ligated)
    excess = graph.product("ligation_remainders", "Free linker and other components of the same mixture",
                           MaterialKind.MOLECULAR)
    ligation_buffer = graph.input("ligation_buffer", "T4 RNA ligase reaction buffer",
                                  MaterialKind.CONDITION)
    peg = graph.input("ligation_peg", "PEG 8000 crowding reagent", MaterialKind.CONDITION)
    protectant = graph.input("ligation_rnaseout", "RNaseOUT", MaterialKind.MOLECULAR)
    incubation = graph.input("ligation_incubation", "16 °C for 10 hours", MaterialKind.CONDITION)
    graph.react("ligate", "Ligate the preheated, preadenylated linker to the RNA 3′ end", StepKind.LIGATION,
                ((prepared, InputRole.TEMPLATE), (heated_linker, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION),
                 (peg, InputRole.CONDITION), (protectant, InputRole.STRUCTURAL),
                 (incubation, InputRole.CONDITION)), (linked, excess), geometry=ligation,
                source=SOURCE)
    cleanup = graph.input("zymo", "Zymo RNA Clean & Concentrator-5 (R1013)", MaterialKind.SELECTION)
    elution = graph.input("ligated_rna_elution", "6 µL RNase-free water for the linker-bearing RNA",
                          MaterialKind.CONDITION, source=SOURCE)
    purified = graph.product("purified_rna", "Recovered linker-bearing RNA", MaterialKind.MOLECULAR,
                             state=joined, chemical_state=ligated)
    removed = graph.product("cleanup_waste", "Physically separated cleanup fraction", MaterialKind.WASTE)
    graph.react("cleanup", "Recover linker-bearing RNA after ligation", StepKind.CLEANUP,
                ((linked, InputRole.TEMPLATE), (excess, InputRole.TEMPLATE),
                 (cleanup, InputRole.SELECTION), (elution, InputRole.CONDITION)),
                (purified, removed))
    graph.discard(removed, "Source purification separates the recovered eluate; partition is unquantified.")

    primer = graph.input("rt_primer", RT_PRIMER.name, MaterialKind.OLIGO, state=RT_PRIMER, source=SOURCE)
    rt = graph.input("rt", "Reverse transcriptase from the named SMARTer kit", MaterialKind.CATALYST)
    switch_order = Construct([SWITCH_HANDLE, Segment("Undisclosed switching end in PT4097-1", "N" * 5,
                                                    placeholder=True)],
                             name="Inferred SMARTer II A reference")
    switch = graph.input("switch_oligo", switch_order.name, MaterialKind.OLIGO,
                         state=strand(switch_order), source=SMARTER_REFERENCE, inferred=True)
    extension = PrimerExtension(ligated, RT_PRIMER, len(LINKER),
                                "The exact primer 3′ footprint covers the linker body.", template_mod3="NH2")
    copied = extension.product("Primer-derived first-strand DNA, before modelling the switch")
    def rt_preparation(copied_strand):
        mixture = strand(copied_strand)
        mixture.strand("retained linker-bearing RNA", ligated.segments,
                       label="Co-carried RNA after copying. Hybrid register and release remain unassigned.")
        return mixture

    cdna = graph.product("first_strand", copied.name, MaterialKind.MOLECULAR,
                         state=rt_preparation(copied), chemical_state=copied)
    graph.react("rt_copy", "Extend the linker-bound primer during reverse transcription", StepKind.EXTENSION,
                ((purified, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (cdna,), geometry=extension)
    switched = Construct([
        *copied, role("Switch junction and additional bases unresolved"),
        Segment("Copied SMARTer reference handle", revcomp(SWITCH_HANDLE.top), inferred=True),
    ], name="Inferred switched first-strand cDNA")
    switched_cdna = graph.product("switched_cdna", switched.name, MaterialKind.MOLECULAR,
                                  state=rt_preparation(switched), chemical_state=switched, inferred=True)
    # This stage references the catalyst already present during RT.
    graph.react("switch_copy", "INFERRED — template-switch and copy the SMARTer handle within the same RT reaction",
                StepKind.TEMPLATE_SWITCHING,
                ((cdna, InputRole.TEMPLATE), (switch, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (switched_cdna,), reason="Kit reference supports the switched class; the switch "
                                         "junction and study kit revision remain unresolved.")
    pilot = graph.product("pilot_cdna", "cDNA aliquot for PCR cycle optimization",
                          MaterialKind.MOLECULAR, state=switched_cdna.state,
                          chemical_state=switched_cdna.chemical_state, inferred=True)
    production = graph.product("production_cdna", "Remaining cDNA for production PCR",
                                MaterialKind.MOLECULAR, state=switched_cdna.state,
                                chemical_state=switched_cdna.chemical_state, inferred=True)
    graph.react("allocate_cdna", "Separate cycle-optimization cDNA from the remaining stock",
                StepKind.SPLIT, ((switched_cdna, InputRole.TEMPLATE),), (pilot, production),
                changes_molecule=False, source=AMPLIFICATION_SOURCE)

    reference_primer = Construct(
        [Segment("PCR Primer II A reference body", SMART_HANDLE, inferred=True)],
        name="Historical PCR Primer II A comparator")
    contact = PrimerExtension(
        switched, reference_primer, len(SMART_HANDLE),
        "The 23-base comparator pairs to the copied SMARTer handle. "
        "The two preceding template bases lie outside this contact. The named-kit "
        "PT4097-1 guide confirms the common handle but does not print the complete PCR primer.")
    graph.annotate(DetailView(
        production.id, "INFERRED — PCR primer on the copied switch handle",
        contact.statement + " The sequence comes from the earlier Super SMART manual "
        "PT3656-1. The FLEP-seq study kit revision and primer stock remain unassigned.",
        state=contact.rows()))
    reciprocal = PrimerExtension(
        contact.product("Conditional first PCR copy"), reference_primer, len(SMART_HANDLE),
        "The same comparator matches the copy of the linker-binding RT primer's 5′ handle. "
        "Both contacts are compatible with symmetric use in this reference; the study order "
        "and switch junction remain unresolved.",
    )
    graph.annotate(DetailView(
        production.id, "INFERRED — same primer reference on the opposite first copy",
        reciprocal.statement, state=reciprocal,
    ))
    primer = graph.input("cdna_pcr_primer", "Inferred SMARTer PCR Primer II A species",
                         MaterialKind.OLIGO, state=reference_primer, inferred=True,
                         source=PCR_COMPARATOR)
    founding_contact = StrandPCRGeometry(
        switched_cdna.state,
        (PCRStrandContact("strand", primer.id, reference_primer, len(SMART_HANDLE)),),
        "INFERRED — the historical comparator pairs to the copied switch handle on the represented cDNA. "
        "The study kit revision, primer order, full switch junction and occupied native template remain open.",
        symmetric_species=True)
    pilot_polymerase = graph.input("pilot_polymerase", "Pilot PCR polymerase; formulation unassigned",
                                    MaterialKind.CATALYST)
    pilot_insert = Scene.duplex([Segment("Pilot cDNA amplicon with unassigned ends", "X" * 24,
                                         placeholder=True)], label="Representative pilot cDNA duplex")
    pilot_product = graph.product("pilot_pcr_product", "Cycle-optimization PCR products",
                                  MaterialKind.MOLECULAR, state=pilot_insert)
    graph.react("pilot_pcr", "Amplify the cycle-optimization aliquot", StepKind.PCR,
                ((pilot, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (pilot_polymerase, InputRole.CATALYST)), (pilot_product,),
                geometry=founding_contact,
                reason="The original cites PacBio PN 101-070-200 Version 05 for pilot cycle selection. "
                       "The separate production PCR uses the selected setting.",
                source=AMPLIFICATION_SOURCE)
    pilot_recovery_input = graph.product("pilot_recovery_input", "Pilot PCR products for gel recovery",
                                         MaterialKind.MOLECULAR, state=pilot_product.state)
    optimized_cycles = graph.product("optimized_cycles", "Cycle count selected from the pilot PCR",
                                     MaterialKind.CONDITION)
    graph.react("choose_pcr_cycles", "Use the pilot PCR to choose the production cycle count",
                StepKind.GENERIC, ((pilot_product, InputRole.TEMPLATE),),
                (pilot_recovery_input, optimized_cycles), changes_molecule=False,
                source=AMPLIFICATION_SOURCE)
    pilot_gel = graph.input("pilot_gel", "Pilot amplicon gel purification", MaterialKind.SELECTION)
    pilot_recovered = graph.product("pilot_amplicons_recovered", "Gel-purified pilot amplicons",
                                    MaterialKind.MOLECULAR, state=pilot_recovery_input.state)
    pilot_waste = graph.product("pilot_gel_waste", "Material outside the recovered pilot gel fraction",
                                MaterialKind.WASTE)
    graph.react("pilot_gel_recovery", "Recover the pilot PCR products from the gel",
                StepKind.CLEANUP, ((pilot_recovery_input, InputRole.TEMPLATE), (pilot_gel, InputRole.SELECTION)),
                (pilot_recovered, pilot_waste), source=AMPLIFICATION_SOURCE)
    graph.discard(pilot_waste, "Outside the selected pilot PCR fraction.")
    vector_stock = Scene()
    vector_stock.strand("C601 vector", [Segment("Unassigned stock", "[kit vector ends and formulation unassigned]",
                                               placeholder=True)])
    cloning_kit = graph.input("pilot_cloning_kit", "Vazyme C601 cloning supplies",
                              MaterialKind.ADAPTER, state=vector_stock, source=AMPLIFICATION_SOURCE)
    pilot_clones = graph.product("pilot_clones", "Pilot amplicons represented in the TA cloning preparation",
                                 MaterialKind.MOLECULAR)
    graph.react("pilot_cloning", "TA clone the recovered pilot amplicons",
                StepKind.LIGATION, ((pilot_recovered, InputRole.TEMPLATE),
                                    (cloning_kit, InputRole.STRUCTURAL)), (pilot_clones,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The study names C601 and the QC route. The historical vector reaction "
                    "formulation and the pilot amplicon end geometry remain open.",
                    pilot_recovered.state, cloning_kit.state),
                source=AMPLIFICATION_SOURCE)
    sanger = graph.input("pilot_sanger_assay", "Sanger sequencing of the pilot clones",
                         MaterialKind.CONDITION, source=AMPLIFICATION_SOURCE)
    pilot_qc = graph.product("pilot_qc", "Sanger quality-control result from pilot clones",
                             MaterialKind.QC)
    clone_material = graph.product("assayed_pilot_clones", "Analytical clone preparation",
                                   MaterialKind.QC, state=pilot_clones.state)
    graph.react("pilot_sanger", "Check the pilot clones by Sanger sequencing",
                StepKind.GENERIC, ((pilot_clones, InputRole.TEMPLATE), (sanger, InputRole.CONDITION)),
                (pilot_qc, clone_material), changes_molecule=False, source=AMPLIFICATION_SOURCE)
    graph.mark_terminal(Terminal(pilot_qc.id, Disposition.QC, "Analytical check of the pilot preparation."))
    graph.mark_terminal(Terminal(clone_material.id, Disposition.QC,
                                 "Physical pilot clone material stays in the analytical branch."))
    polymerase = graph.input("production_polymerase", "Production PCR polymerase",
                             MaterialKind.CATALYST)
    # Both platform preparations consume the reported duplex cDNA. Their
    # library-specific end manipulations are downstream of these allocations.
    rt_binding_region = production.chemical_state.segments[1]
    duplex_input = Scene.duplex(
        [Segment("Copied replacement RT primer's linker-binding interval",
                 rt_binding_region.top, inferred=True),
         Segment("Amplified plant cDNA toward the RNA 5′ end", "N" * 24,
                 placeholder=True,
                 note="The linker-derived interval lies next to the RNA 3′ boundary. "
                      "For a tailed molecule, the poly(A)/poly(T) interval lies between that marker and the mapped body.")],
        label="INFERRED — cDNA duplex with the copied RT primer-derived internal region",
    )
    duplex_input.note("top", "The represented family preserves the published linker-binding interval. "
                      "The complete historical PCR primer and both outer ends remain open.")
    amplified = graph.product("amplified_cdna", "Amplified double-stranded cDNA",
                              MaterialKind.MOLECULAR, state=duplex_input)
    graph.react("cdna_pcr", "Amplify the remaining cDNA using the optimized cycle count",
                StepKind.PCR,
                ((production, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (optimized_cycles, InputRole.CONDITION)),
                (amplified,),
                geometry=founding_contact,
                source=AMPLIFICATION_SOURCE)
    for i in (1, 2):
        cleanup = graph.input(f"cdna_beads_{i}", "VAHTS DNA Clean Beads (N411)",
                              MaterialKind.CONDITION)
        recovered = graph.product(f"recovered_cdna_{i}", "Recovered double-stranded cDNA",
                                  MaterialKind.MOLECULAR, state=amplified.state)
        excluded = graph.product(f"excluded_cdna_{i}", "Excluded cleanup fraction",
                                 MaterialKind.WASTE)
        graph.react(f"cdna_cleanup_{i}", f"Purify double-stranded cDNA with beads, pass {i}",
                    StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                       (cleanup, InputRole.CONDITION)),
                    (recovered, excluded), source=AMPLIFICATION_SOURCE)
        graph.discard(excluded, "Excluded in source bead cleanup.")
        amplified = recovered
    nanopore = graph.product("minion_cdna", "100–200 fmol purified double-stranded cDNA for MinION library preparation",
                             MaterialKind.MOLECULAR, state=amplified.state)
    remainder = graph.product("unallocated_cdna", "Purified cDNA outside the selected allocation",
                              MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("minion_allocation", "Select purified cDNA for MinION library preparation",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (nanopore, remainder),
                source=AMPLIFICATION_SOURCE)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "No assignment of this stock to the distinct Sequel II route."))
    repair = graph.input("minion_ffpe_repair_mix", "NEBNext FFPE DNA Repair Mix",
                         MaterialKind.CATALYST, source=ONT_REFERENCE, inferred=True)
    repair_buffer = graph.input("minion_ffpe_repair_buffer", "NEBNext FFPE DNA Repair Buffer",
                                MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    enzymes = graph.input("minion_end_prep_mix", "NEBNext Ultra II End-prep enzyme mix",
                          MaterialKind.CATALYST, source=ONT_REFERENCE, inferred=True)
    end_prep_buffer = graph.input("minion_end_prep_buffer", "Ultra II End-prep reaction buffer",
                                  MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    duplex = Construct(nanopore.state.strands["top"].segs)
    ends = dA_tailed_scene(EndPreparedDuplex(
        duplex, five_prime_phosphates=(None, None), overhang_inferred=True), label="End-prepared cDNA")
    prepared = graph.product("minion_prepared", "Representative MinION end-prepared cDNA",
                             MaterialKind.MOLECULAR, state=ends, inferred=True, source=ONT_REFERENCE)
    graph.react("minion_end_prep", "INFERRED — repair and dA-tail MinION cDNA",
                StepKind.END_REPAIR,
                ((nanopore, InputRole.TEMPLATE), (repair, InputRole.CATALYST),
                 (repair_buffer, InputRole.CONDITION), (enzymes, InputRole.CATALYST),
                 (end_prep_buffer, InputRole.CONDITION)),
                (prepared,), source=ONT_REFERENCE)
    beads = graph.input("minion_end_cleanup_beads", "AMPure XP cleanup stock",
                        MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    ready = graph.product("minion_ligation_input", "Recovered MinION cDNA for adaptor ligation",
                          MaterialKind.MOLECULAR, state=ends, inferred=True, source=ONT_REFERENCE)
    excluded = graph.product("minion_cleanup_excluded", "Excluded MinION cleanup fraction",
                             MaterialKind.WASTE)
    graph.react("minion_end_cleanup", "INFERRED — recover end-prepared cDNA after bead cleanup",
                StepKind.CLEANUP, ((prepared, InputRole.TEMPLATE), (beads, InputRole.CONDITION)),
                (ready, excluded), source=ONT_REFERENCE)
    graph.discard(excluded, "Excluded by the reference bead cleanup.")
    amx = graph.input("minion_amx", "SQK-LSK109 Adapter Mix (AMX)",
                      MaterialKind.ADAPTER, source=ONT_REFERENCE, inferred=True)
    ligase = graph.input("minion_quick_ligase", "Quick T4 DNA Ligase",
                         MaterialKind.CATALYST, source=ONT_REFERENCE, inferred=True)
    buffer = graph.input("minion_ligation_buffer", "SQK-LSK109 ligation buffer (LNB)",
                         MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    ready_top = ready.state.strands["top"].segs
    ready_bottom = ready.state.strands["bottom"].segs
    tail = ready_top[-1]
    adapter_end = Segment("Compatible AMX terminal dT", revcomp(tail.top), inferred=True)
    # INFERRED SQK-LSK109 AMX strands from ONT's Dorado templates (class b,
    # ref/concepts/ont_adapter_disclosure.md): the 22-nt partner continues the cDNA strand
    # and the AATGT start + arm precede the dT; motor and leader are not published.
    amx_strands = ont.ligation_adapter("SQK-LSK109")
    adapter_body = ont.adapter_bottom_segments(amx_strands, prefix="AMX")[0]
    paired = Scene()
    paired.strand("cDNA", [*ready_top, adapter_body],
                  label="Selected AMX-linked cDNA end, with other contacts unassigned")
    paired.anneal("opposite", [*ont.adapter_top_segments(amx_strands, prefix="AMX", dT=False),
                               adapter_end, *ready_bottom], to="cDNA",
                  pair=(adapter_end.name, tail.name), mod5=ont.MOTOR_NOT_PUBLISHED,
                  label="Local complementary interval with the AMX top strand")
    paired.junction("cDNA", tail.name, adapter_body.name, text="Inferred covalent join")
    paired.overhang("opposite", ready_bottom[-1].name, polarity="3-prime", owner="substrate",
                   text="Opposite 3′ dA in this one-junction view")
    paired.note("cDNA", "Selected compatible junction only. Other strand joins, "
                "terminal occupancies and motor structure remain open.")
    ligated = graph.product("minion_ligated", "Selected AMX-linked cDNA in the ligation mixture",
                            MaterialKind.MOLECULAR, state=paired, inferred=True, source=ONT_REFERENCE)
    graph.react("minion_adapter_ligation", "INFERRED — attach AMX to end-prepared cDNA",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (amx, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (buffer, InputRole.CONDITION)), (ligated,),
                geometry=reported_adapter_end(
                    "SQK-LSK109 AMX", kind="cohesive", polarity="3-prime",
                    terminal_sequence=adapter_end.top, inferred=True, substrate_scenes=(ready.state,),
                    statement="The named checklist couples this AMX stock to dA-tailed DNA. "
                              "A compatible dT is inferred for the selected end."),
                source=ONT_REFERENCE)
    beads = graph.input("minion_library_beads", "AMPure XP post-ligation cleanup stock",
                        MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    library = graph.product("minion_library", "Recovered MinION cDNA library",
                            MaterialKind.LIBRARY, state=ligated.state, inferred=True, source=ONT_REFERENCE)
    waste = graph.product("minion_library_waste", "Physically excluded bead and wash fractions",
                          MaterialKind.WASTE)
    graph.react("minion_library_cleanup", "INFERRED — recover the ligated MinION library",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (beads, InputRole.CONDITION)),
                (library, waste), reason="The checklist permits two wash buffers. The selected "
                                         "study alternative and product distribution remain open.",
                source=ONT_REFERENCE)
    graph.discard(waste, "Physical separation in the reference cleanup.")
    contribution = graph.product("minion_loading_contribution", "Reference 12 µL DNA library contribution",
                                 MaterialKind.LIBRARY, state=library.state, inferred=True, source=ONT_REFERENCE)
    untransferred = graph.product("minion_untransferred_library", "Library outside the loading allocation",
                                  MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("minion_allocate_loading", "INFERRED — select 12 µL from the 15 µL reference eluate",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (contribution, untransferred),
                changes_molecule=False, source=ONT_REFERENCE)
    graph.mark_terminal(Terminal(untransferred.id, Disposition.UNRESOLVED,
                                 "The untransferred library's study-specific fate remains open."))
    sequencing_buffer = graph.input("minion_sequencing_buffer", "SQK-LSK109 Sequencing Buffer (SQB)",
                                    MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    loading_beads = graph.input("minion_loading_beads", "SQK-LSK109 Loading Beads (LB)",
                                MaterialKind.CONDITION, source=ONT_REFERENCE, inferred=True)
    loading_mix = graph.product("minion_loading_mix", "Selected cDNA library in the MinION loading mixture",
                                MaterialKind.LIBRARY, state=contribution.state, inferred=True, source=ONT_REFERENCE)
    graph.react("minion_prepare_loading", "INFERRED — mix the recovered cDNA library with loading reagents",
                StepKind.GENERIC, ((contribution, InputRole.TEMPLATE), (sequencing_buffer, InputRole.CONDITION),
                                   (loading_beads, InputRole.CONDITION)), (loading_mix,),
                changes_molecule=False, source=ONT_REFERENCE)
    flow_cell = graph.input("minion_flow_cell", "MinION flow cell before buffer priming",
                            MaterialKind.CONDITION, source=ONT_REFERENCE)
    flush = graph.input("minion_flush", "Reference Flush Buffer with Flush Tether",
                        MaterialKind.MOLECULAR, inferred=True, source=ONT_REFERENCE)
    first_flush = graph.product("minion_first_flush", "First 800 µL reference flush aliquot",
                                MaterialKind.CONDITION, inferred=True)
    second_flush = graph.product("minion_second_flush", "Second 200 µL reference flush aliquot",
                                 MaterialKind.CONDITION, inferred=True)
    graph.react("minion_flush_allocation", "INFERRED — allocate two portions of the same flush stock",
                StepKind.SPLIT, ((flush, InputRole.TEMPLATE),), (first_flush, second_flush),
                changes_molecule=False, source=ONT_REFERENCE)
    first_primed = graph.product("minion_after_first_prime", "Flow cell after the first priming addition",
                                 MaterialKind.CONDITION, inferred=True)
    graph.react("minion_prime_first", "INFERRED — add the first flush through the priming port",
                StepKind.GENERIC, ((flow_cell, InputRole.CONDITION), (first_flush, InputRole.CONDITION)),
                (first_primed,), changes_molecule=False, source=ONT_REFERENCE)
    primed = graph.product("minion_primed", "Flow cell after both additions through the priming port",
                           MaterialKind.CONDITION, inferred=True, source=ONT_REFERENCE)
    graph.react("minion_prime", "INFERRED — add the second flush before SpotON library loading",
                StepKind.GENERIC, ((first_primed, InputRole.CONDITION), (second_flush, InputRole.CONDITION)),
                (primed,), changes_molecule=False, source=ONT_REFERENCE)
    graph.declare_reviewed_scope(("minion_flush_allocation", "minion_prime_first"), ONT_REFERENCE)
    loaded = graph.product("minion_loaded", "cDNA library on the MinION flow cell",
                           MaterialKind.LIBRARY, state=loading_mix.state, inferred=True, source=ONT_REFERENCE)
    graph.react("minion_load", "INFERRED — transfer the cDNA library through the SpotON sample port",
                StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE), (primed, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=ONT_REFERENCE)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "Map splicing and use the RNA 3′ linker to orient the cDNA read. "
                   "The library can be read from either end. PolyAcaller estimates native poly(A) "
                   "from the raw signal at the corresponding poly(A) or poly(T) interval."},
        limitation="SRX7222211/SRR10538401 is the single-read chromatin-bound cb-nanopore1 MinION deposit. "
                   "Its deposited reads vary in length and average 786.58 bases. Full motor-adapter geometry, "
                   "study-specific loading conditions and flow-cell model remain open."))
    graph.declare_reviewed_scope((repair.id, repair_buffer.id, enzymes.id, end_prep_buffer.id,
                                 "minion_end_prep", "minion_end_cleanup_beads",
                                 "minion_end_cleanup", "minion_amx", "minion_quick_ligase",
                                 "minion_ligation_buffer", "minion_adapter_ligation", "minion_library_beads",
                                 "minion_library_cleanup", "minion_allocate_loading", "minion_sequencing_buffer", "minion_loading_beads",
                                 "minion_prepare_loading", "minion_flow_cell", "minion_flush", "minion_prime",
                                 "minion_load", "minion_loaded"),
                                ONT_REFERENCE)
    graph.declare_reviewed_scope(
        ("allocate_cdna", "pilot_polymerase", "pilot_pcr", "choose_pcr_cycles", "pilot_gel", "pilot_gel_recovery",
         "pilot_cloning_kit", "pilot_cloning", "pilot_sanger_assay", "pilot_sanger",
         "production_polymerase", "cdna_pcr", "cdna_beads_1", "cdna_cleanup_1",
         "cdna_beads_2", "cdna_cleanup_2", "minion_allocation"), AMPLIFICATION_SOURCE,
    )
    graph.declare_reviewed_scope(("switch_oligo", "switch_copy"), SMARTER_REFERENCE)
    graph.declare_reviewed_scope(("cdna_pcr_primer",), PCR_COMPARATOR)
    graph.declare_reviewed_scope(
        ("rna", "linker", "ligation_preheat", "preheat_ligation", "heated_rna", "heated_linker",
         "ligase", "ligation_buffer", "ligation_peg", "ligation_rnaseout", "ligation_incubation",
         "ligate", "zymo", elution.id, "cleanup", "rt_primer", "rt", "rt_copy"), SOURCE,
    )
    for item in OBLIGATIONS:
        graph.add_source_item(item)
    graph.cover_source_item(SourceCoverage(
        "nanopore", "modelled", "minion_loaded",
        "The named 2018 Lambda checklist supports end preparation, AMX ligation, cleanup and loading. "
        "The published study supplies cDNA input. Lot, exact wash alternative, and motor structure remain open."))
    graph.annotate(SourceDiscrepancy(
        "ligase", "Ligase variant and catalogue number",
        (SourceClaim("Jia et al. 2020, Methods, Adapter ligation and cDNA synthesis",
                     "T4 RNA ligase 2, truncated K227Q (NEB, M0242)."),
         SourceClaim(f"NEB M0242 product specification ({NEB_LIGASE})",
                     "M0242 is T4 RNA Ligase 2, truncated; the K227Q variant is a separate NEB product.")),
        "The model uses a truncated T4 RNA ligase 2 on the preadenylated linker, which both "
        "products support. The joined RNA–linker product is the same.",
        "NEB lists the two enzymes separately. The NEB S1315 specification confirms the linker "
        "order and its 5′ rApp and 3′ amine.",
        "Which enzyme the study used remains open."))
    graph.cover_source_item(SourceCoverage(
        "smarter", "modelled", "amplified_cdna",
        "Standard Clontech SMART chemistry (user rule 2026-12-20: no exact kit revision needed). "
        "The study replaces only the CDS primer, which carries the same AAGCAGTGGTATCAACGCAGAGTAC "
        "handle as the switch oligo. The 5′ PCR Primer II A sequence is drawn as inferred from "
        "Clontech PT3656-1 p. 9. The switch oligo's 3′ terminal bases are an undisclosed vendor "
        "formulation and stay a labelled open component."))
    graph.cover_source_item(SourceCoverage(
        "isoseq", "not applicable",
        reason="The cited PacBio checklist only selects the PCR cycle count, a condition that does "
               "not change the drawn molecule. The study modifies no chemistry here, so the exact "
               "Version 05 revision (manufacturer URL HTTP 404) is not needed under the 2026-12-20 "
               "vendor-chemistry rule. The selected cycle count is unreported."))
    graph.cover_source_item(SourceCoverage(
        "pacbio", "not applicable",
        reason="The represented route ends at MinION loading. The study's separate "
               "Sequel II library preparation is recorded in the research notes."))
    return graph


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing["minion_loaded"]
    start = graph.materials["rna"]
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ("linked_rna", "Attach a linker to the native RNA 3′ end",
         "The junction marks the end of the RNA, including the end of its tail when present."),
        ("first_strand", "Copy the linker-bearing RNA into cDNA",
         "The printed primer binds the linker. The new strand retains the linker-derived interval."),
        ("switched_cdna", "INFERRED — add the switched cDNA handle",
         "The comparator supports the common handle. The study switch junction remains open."),
        ("amplified_cdna", "Amplify the double-stranded cDNA",
         "The production library retains the linker-derived interval and the native RNA end it marks."),
        ("minion_prepared", "INFERRED — prepare the cDNA ends for AMX",
         "The named kit checklist supports the preparation of dA-tailed cDNA."),
        ("minion_loaded", "INFERRED — attach AMX and recover the MinION library",
         "Follow one compatible AMX junction. The study motor structure and other junctions remain open."),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    readout = "\n".join([
        '<section id="sequencing-readout" class="sequencing-run"><h2>MinION sequencing readout</h2>',
        panel(graph.materials["minion_loaded"].state.rows(),
              caption="INFERRED — final MinION cDNA with the linker-derived RNA end marker and one compatible AMX end"),
        read_spec_table((ReadContent("Nanopore strand", "Variable",
                                     "One strand of the cDNA. The linker identifies the native RNA 3′ end "
                                     "and orients reads from either direction.",
                                     "Map splicing and use raw current to estimate the poly(A) or poly(T) interval."),),
                        "A motor feeds one strand into the pore."),
        info(plan.limitation + f' <a href="{MINION_DEPOSIT}">MinION archive run SRR10538401</a>'),
        info("The study uses the 3′ adapter to orient a read. PolyAcaller then estimates tail length "
             "from raw signal between that marker and the mapped transcript, looking for A or T "
             "according to orientation. For elongating transcripts the mapped native RNA 3′ end "
             "helps locate RNA polymerase II."),
        "</section>",
    ])
    return "\n".join([
        head("FLEP-seq"), '<main class="wrap" data-protocol-complete="true"><h1>FLEP-seq</h1>',
        '<p><a href="01_flep_seq.html">Research notes</a></p>',
        info(SOURCE),
        info("FLEP-seq marks the native RNA 3′ end with a ligated linker, copies the RNA into "
             "full-length cDNA and reads it on a MinION. "
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info("INFERRED — the representative AMX adapter end derives from the named SQK-LSK109 checklist. "
             "The switch handle and PCR primer come from Clontech SMART kit documentation; the study "
             "kit revision is unassigned and the switch oligo's 3′ terminal bases are undisclosed. "
             "The RNA body, any native poly(A) and the switch junction are symbolic."),
        render_annotations(graph, AnnotationSlot.INTRO),
        "<h2>Preserve and copy the native RNA 3′ end</h2>",
        workflow_panel(retained),
        "<details><summary>Full cDNA preparation and MinION library assembly</summary>",
        workflow_panel(workflow_from_protocol_graph(graph, "minion_loaded")),
        "</details>",
        readout,
        "<details><summary>Reference primer contacts on the two cDNA strands</summary>",
        f'<p><a href="{PCR_COMPARATOR_URL}">Clontech PCR Primer II A reference</a></p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        "</details>",
        "<details><summary>Independent RNA and pilot cDNA quality checks</summary>",
        "<h3>RNA quantification before library construction</h3>",
        workflow_panel(workflow_from_protocol_graph(graph, "plant_rna_qc_measured",
                                                    stop_steps={"allocate_plant_rna_qc"}), reference=True),
        "<h3>Pilot PCR and quality control</h3>",
        workflow_panel(workflow_from_protocol_graph(graph, "pilot_qc", stop_steps={"allocate_cdna"}),
                       reference=True),
        "</details>",
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Ligation uses the linker carried through joint preheating",
          graph.steps["ligate"].inputs[1].material, "heated_linker")
    check("Ligation cleanup supplies the RT template", graph.steps["rt_copy"].inputs[0].material, "purified_rna")
    check("MinION sequencing follows physical loading",
          graph.terminals["minion_loaded"].disposition, Disposition.SEQUENCING)
    page = render_page()
    check("Publishable endpoint marker", 'data-protocol-complete="true"' in page, True)
    check("Readout follows the open workflow",
          page.index('id="sequencing-readout"') > page.index("Preserve and copy the native RNA"), True)
    check("The compatible founding contact uses the retained production first strand",
          graph.steps["cdna_pcr"].geometry.template is graph.materials["production_cdna"].state, True)
    check("Every delegated source obligation is accounted for",
          set(graph.source_items) - set(graph.source_coverage), set())
    check.report()
