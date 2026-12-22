"""Private LAF-Seq preview of the source A primer's first extension."""
from copy import deepcopy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (
    Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_model import role
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal

PAGE_FILE = "laf-seq.html"
SOURCE = "Li, Ko and Li, doi:10.1074/jbc.M115.676296, Table 1, Methods and Fig. 3"
P1 = "CCTCTCTATGGGCAGTCGGTGAT"
A = "CCATCTCATCCCTGCGTGTCTC"
BARCODE_1 = "CTAAGGTAAC"
RC_A1 = "ATCGTTACCTTAGCTGAGTCGGAGACACGCAGGGATGAGATGG"


def strand(construct, *, mod3=""):
    sc = Scene()
    sc.strand("dna", list(construct), label=construct.name, mod3=mod3)
    return sc


def rc_a1_regions():
    barcode = revcomp(BARCODE_1)
    first, after = RC_A1.split(barcode)
    if not after.endswith(revcomp(A)):
        raise ValueError("The RC-A1 body must end in the exact A-primer binding site.")
    return (
        Segment("RC-A1 5′ flank", first),
        Segment("RC-A1 sample barcode 1", barcode, "cbc",
                feature=feature("laf_sample", "sample_index", "fixed")),
        Segment("RC-A1 intervening adapter bases", after[:-len(A)]),
        Segment("RC-A1 A-primer binding site", after[-len(A):]),
    )


def protocol_graph():
    graph = ProtocolGraph("LAF-Seq: first copy of the adapter-ligated DNA", authority=SOURCE,
                          representation="published_instance")
    braf_splint = "GAGTTTAGGTAAGAGATCTAATTTCTATAATTCTGTAATATAATATTCTTTAATCACCGACTGCCCATAGAGAGG"
    splint_contact = braf_splint[-len(P1):]
    if splint_contact != revcomp(P1):
        raise ValueError("The published BRAF15-1 terminal interval does not match P1.")
    braf_contact = braf_splint[:-len(P1)]
    insert = Segment("INFERRED — BRAF exon 15 5′ contact", revcomp(braf_contact), inferred=True)
    remainder = Segment("Remaining lesion-adjoining DNA", "N" * 8, placeholder=True)
    rc_a1 = rc_a1_regions()
    original = Construct([Segment("5′ adapter P1", P1), insert, remainder, *rc_a1],
                         name="Recovered P1/RC-A1 single strand")
    rc_only = Construct([insert, remainder, *rc_a1], name="RC-A1-ligated human DNA")
    selected = Construct([insert, remainder], name="Selected single-stranded BRAF DNA")
    selected_state = strand(selected, mod3="OH (inferred)")
    selected_state.ligation_end("dna", remainder.name, kind="single-strand",
                                polarity="3-prime", owner="substrate")
    dna = graph.input("selected_braf_dna", selected.name, MaterialKind.MOLECULAR,
                      state=selected_state, chemical_state=selected, primary=True, source=SOURCE)
    rc_stock = Scene()
    rc_stock.strand("RC-A1", rc_a1, mod5="P", mod3="inverted dT")
    rc_stock.ligation_end("RC-A1", rc_a1[0].name, kind="single-strand",
                         polarity="5-prime", owner="adapter")
    rc_adapter = graph.input("rc_a1_adapter", "Phosphorylated RC-A1 adapter",
                             MaterialKind.ADAPTER, state=rc_stock, source=SOURCE)
    circ_ligase = graph.input("circ_ligase", "CircLigase", MaterialKind.CATALYST, source=SOURCE)
    rc_join = strand(rc_only, mod3="inverted dT")
    rc_join.junction("dna", remainder.name, rc_a1[0].name, "RC-A1 ligation junction")
    tagged = graph.product("rc_a1_ligated_dna", "Bead-associated RC-A1-ligated DNA",
                           MaterialKind.MOLECULAR, state=rc_join, chemical_state=rc_only,
                           inferred=True)
    graph.react("ligate_rc_a1", "Join the barcoded RC-A1 adapter to the DNA 3′ end",
                StepKind.LIGATION, ((dna, InputRole.TEMPLATE), (rc_adapter, InputRole.STRUCTURAL),
                                    (circ_ligase, InputRole.CATALYST)),
                (tagged,), source=SOURCE, geometry=AdapterLigationGeometry.known(
                    "single-strand", selected_state, rc_stock,
                    statement="The published Methods specify 3′ single-stranded DNA ligation. "
                              "Table 1 specifies the RC-A1 5′ phosphate and 3′ inverted dT. "
                              "A substrate 3′ hydroxyl is inferred for the ligatable fraction."))
    release = graph.input("release_buffer", "25% ammonium hydroxide for alkaline elution",
                          MaterialKind.CONDITION, source=SOURCE)
    incoming = graph.product("rc_a1_recovered", "Recovered RC-A1 DNA for the second ligation",
                             MaterialKind.MOLECULAR, state=tagged.state,
                             chemical_state=tagged.chemical_state)
    first_waste = graph.product("rc_a1_wash_and_beads", "Separated first wash and bead fractions",
                                MaterialKind.WASTE)
    graph.react("recover_rc_a1", "Wash, elute and recover the RC-A1 fragments from the first bead capture",
                StepKind.CLEANUP, ((tagged, InputRole.TEMPLATE), (release, InputRole.CONDITION)),
                (incoming, first_waste), source=SOURCE)
    graph.discard(first_waste, "Outside the selected RC-A1 eluate.")
    adapter_segment = Segment("P1 adapter", P1)
    rest = Segment("BRAF15-1 genomic capture interval", braf_contact)
    contact = Segment("BRAF15-1 P1-complementary interval", splint_contact)
    ready = Scene()
    ready.strand("P1", [adapter_segment], mod3="OH")
    ready.anneal("BRAF15-1", [rest, contact], to="P1",
                 pair=(contact.name, adapter_segment.name), mod3="biotin")
    ready.anneal("BRAF acceptor", [insert, remainder, *rc_a1], to="BRAF15-1",
                 pair=(insert.name, rest.name),
                 unpaired=(remainder.name, *(segment.name for segment in rc_a1)),
                 mod5="P (inferred)", mod3="inverted dT")
    ready.ligation_end("P1", adapter_segment.name, kind="splinted",
                        polarity="3-prime", owner="adapter")
    ready.ligation_end("BRAF acceptor", insert.name, kind="splinted",
                        polarity="5-prime", owner="substrate")
    table_source = "Li, Ko and Li, published LAF-Seq Methods, Figure 1 and Table 1, PMC4645595."
    adapter = graph.input("p1_adapter", "P1 adapter for the 5′ end ligation",
                          MaterialKind.ADAPTER, state=Construct([adapter_segment]), source=table_source)
    splint_state = Scene()
    splint_state.strand("BRAF15-1", [rest, contact], mod3="biotin")
    splint = graph.input("p1_splint", "Representative Table 1 BRAF15-1 in the biotinylated splint mixture",
                         MaterialKind.OLIGO, state=splint_state, source=table_source)
    annealing_conditions = graph.input(
        "p1_annealing_conditions", "Source T7 DNA ligation buffer and pre-ligation heat/cool program",
        MaterialKind.CONDITION, source=table_source)
    annealed = graph.product("p1_annealed_stock", "Redissolved RC-A1 DNA with P1 and splint mixture",
                             MaterialKind.MOLECULAR, state=incoming.state)
    graph.react("anneal_p1_stock", "Redissolve the first eluate with P1 and the splint mixture, then heat and cool",
                StepKind.THERMAL_TREATMENT,
                ((incoming, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (splint, InputRole.STRUCTURAL), (annealing_conditions, InputRole.CONDITION)),
                (annealed,), source=table_source,
                reason="The pre-ligase mixture receives both oligonucleotide contributions. "
                       "The ligase step references these same stocks. The occupied splints and recipient contact remain open.")
    graph.declare_reviewed_scope((annealing_conditions.id, "anneal_p1_stock"), table_source)
    ligase = graph.input("t7_ligase", "T7 DNA ligase", MaterialKind.CATALYST)
    ligated = graph.product("p1_ligated_dna", "Representative P1/RC-A1 joined preparation",
                            MaterialKind.MOLECULAR, state=strand(original, mod3="inverted dT"),
                            chemical_state=original, inferred=True)
    ligated.state.junction("dna", "5′ adapter P1", insert.name, "P1 ligation junction")
    ligated.state.anneal("BRAF15-1", [rest, contact], to="dna",
                         pair=(contact.name, original.segments[0].name), mod3="biotin")
    ligated.state.note("BRAF15-1", "The two intervals pair to P1 and the inferred BRAF 5′ interval.")
    graph.react("ligate_p1", "INFERRED — join P1 to the 5′ end using a biotinylated splint",
                StepKind.LIGATION,
                ((annealed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (splint, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (ligated,), geometry=AdapterLigationGeometry.known(
                    "splinted", ready,
                    statement="Figure 1 identifies consecutive P1- and genomic-contact regions "
                              "on the Table 1 splint. Compute both local pairs for the selected "
                              "BRAF nontranscribed strand. Actual occupancy remains open."))
    capture = graph.input("second_capture_beads", "Streptavidin magnetic beads",
                          MaterialKind.SELECTION)
    bound = graph.product("bead_bound_reporter", "Washed capture beads bearing selected dual-adapter DNA",
                          MaterialKind.MOLECULAR, state=ligated.state, chemical_state=original)
    capture_waste = graph.product("second_capture_waste", "Separated unbound and wash fractions",
                                  MaterialKind.WASTE)
    graph.react("capture_and_wash", "Capture the biotinylated splint complexes and wash the beads",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (capture, InputRole.SELECTION)),
                (bound, capture_waste))
    graph.discard(capture_waste, "Outside the selected bead preparation.")
    eluted = strand(original, mod3="inverted dT")
    eluted.junction("dna", "5′ adapter P1", insert.name, "Retained P1 ligation junction")
    eluate = graph.product("eluted_ssdna", "Alkaline eluate of dual-adapter single-stranded DNA",
                              MaterialKind.MOLECULAR, state=eluted, chemical_state=original)
    residual_beads = graph.product("release_beads", "Separated bead-bound fraction with the affinity-splint class",
                                  MaterialKind.MOLECULAR, state=splint.state)
    graph.react("recover_ligated_dna", "Elute the dual-adapter fragments from capture beads",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (release, InputRole.CONDITION)),
                (eluate, residual_beads), source=SOURCE)
    graph.mark_terminal(Terminal(residual_beads.id, Disposition.UNRESOLVED,
                                 "Residual bead-associated material is outside the recovered PCR input."))
    vacuum = graph.input("vacuum_drying", "Vacuum drying after alkaline elution",
                         MaterialKind.CONDITION, source=SOURCE)
    recovered = graph.product("recovered_ssdna", "Vacuum-dried dual-adapter single-stranded DNA",
                              MaterialKind.MOLECULAR, state=eluate.state, chemical_state=eluate.chemical_state)
    graph.react("dry_eluate", "Vacuum-dry the eluted DNA before taking a qPCR aliquot",
                StepKind.GENERIC, ((eluate, InputRole.TEMPLATE), (vacuum, InputRole.CONDITION)),
                (recovered,), source=SOURCE, changes_molecule=False)
    template = graph.product("dual_adapter_ssdna", original.name, MaterialKind.MOLECULAR,
                             state=recovered.state, chemical_state=original)
    ligation_qc = graph.product("ligation_qpcr_aliquot", "Small aliquot for ligation-efficiency qPCR",
                               MaterialKind.QC, state=recovered.state, chemical_state=recovered.chemical_state)
    graph.react("sample_ligation_qc", "Take a small fraction of the recovered material for ligation-efficiency qPCR",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (template, ligation_qc), source=SOURCE)
    estimate = graph.product("ligation_qpcr_result", "Ligation assessment by real-time PCR",
                             MaterialKind.QC)
    graph.react("read_ligation_qpcr", "Record the separate ligation-efficiency estimate",
                StepKind.GENERIC, ((ligation_qc, InputRole.TEMPLATE),), (estimate,),
                source=SOURCE, changes_molecule=False)
    graph.mark_terminal(Terminal(estimate.id, Disposition.QC,
                                 "Analytical readout. Exact assay reagents and results are unassigned."))
    primer_sequence = Construct([Segment("Adapter A PCR primer", A)], name="Adapter A PCR primer")
    primer = graph.input("primer_a", primer_sequence.name, MaterialKind.OLIGO,
                         state=primer_sequence, source=SOURCE)
    enzyme = graph.input("polymerase", "Herculase II fusion DNA polymerase", MaterialKind.CATALYST)
    extension = PrimerExtension(template.chemical_state, primer_sequence, len(A),
                                "Table 1 places the full A binding site at the RC-A1 end.",
                                template_mod3="inverted dT")
    copied = extension.product("Adapter A-initiated complement")
    product = graph.product("a_primed_copy", "First complement from the original strand in library PCR",
                            MaterialKind.MOLECULAR, state=strand(copied), chemical_state=copied)
    graph.react("first_copy", "Extend primer A from RC-A1 during library PCR", StepKind.EXTENSION,
                ((template, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)),
                (product,), geometry=extension)
    p1_order = Construct([Segment("P1 PCR primer", P1)], name="P1 PCR primer")
    p1_primer = graph.input("primer_p1", p1_order.name, MaterialKind.OLIGO,
                            state=p1_order, source=SOURCE)
    opposite_extension = PrimerExtension(
        product.chemical_state, p1_order, len(P1),
        "The first A-primed copy creates the full complementary P1 site.",
    )
    daughter = opposite_extension.product("Selected P1-initiated daughter")
    duplex = Scene.duplex(daughter.segments, on="P1 PCR primer",
                          label="Selected ordinary DNA PCR duplex")
    copied_pair = graph.product("copied_pair", "Representative DNA duplex in the library PCR",
                                MaterialKind.MOLECULAR, state=duplex, chemical_state=daughter, inferred=True)
    graph.react("opposite_copy", "INFERRED — extend P1 on the complementary copy",
                StepKind.EXTENSION,
                ((product, InputRole.TEMPLATE), (p1_primer, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (copied_pair,), geometry=opposite_extension)
    pcr_geometry = PCRGeometry.exact(
        copied_pair.chemical_state, PCRPrimer("P1", P1, len(P1)), PCRPrimer("Adapter A", A, len(A)),
        statement="The two verified first-copy operations define the selected daughter duplex.",
    )
    amplified = graph.product("amplified", "Amplified barcoded preparation", MaterialKind.LIBRARY,
                              state=copied_pair.state, chemical_state=copied_pair.chemical_state, inferred=True)
    graph.react("amplify", "Continue the reported 10–14-cycle library PCR",
                StepKind.PCR, ((copied_pair, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                               (p1_primer, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)),
                (amplified,), geometry=pcr_geometry)
    qc = graph.product("bioanalyzer_aliquot", "Library aliquot for Bioanalyzer QC",
                       MaterialKind.QC, state=amplified.state, chemical_state=amplified.chemical_state)
    production = graph.product("retained_library", "Library retained for pooling", MaterialKind.LIBRARY,
                               state=amplified.state, chemical_state=amplified.chemical_state)
    qc_source = "Published LAF-Seq Methods, PMC4645595, Library Construction"
    graph.react("allocate_qc", "Separate a library sample for analytical assessment",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (qc, production),
                changes_molecule=False, source=qc_source)
    analyzer = graph.input("bioanalyzer", "Agilent Bioanalyzer", MaterialKind.CONDITION,
                           source=qc_source)
    measured = graph.product("bioanalyzer_measured", "Assayed library sample",
                             MaterialKind.QC, state=qc.state)
    profile = graph.product("bioanalyzer_profile", "Library quality and quantity assessment",
                            MaterialKind.QC)
    graph.react("assess_library", "Assess library size and quantity",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (measured, profile), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical sample."))
    graph.mark_terminal(Terminal(profile.id, Disposition.QC, "Analytical measurement."))
    other_libraries = graph.input("other_barcoded_libraries", "Other independently barcoded libraries",
                                  MaterialKind.LIBRARY, primary=True)
    pool_state = deepcopy(production.state)
    pool_state.strand(
        "other barcoded libraries",
        [role("Independently barcoded libraries; source barcode assignments unassigned")],
        label="Other library contributions in the same pool",
    )
    pool = graph.product("pool", "Pool of separately barcoded libraries", MaterialKind.LIBRARY,
                         state=pool_state)
    graph.react("pool_libraries", "Pool the barcoded libraries", StepKind.POOL,
                ((production, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)), (pool,))
    graph.declare_reviewed_scope(
        (dna.id, rc_adapter.id, circ_ligase.id, "ligate_rc_a1", "recover_rc_a1", incoming.id),
        "Li, Ko and Li, published PMC4645595, Library Construction, Table 1 and Figure 3. "
        "The RC-A1 ligation is drawn for the representative BRAF recipient.",
    )
    graph.declare_reviewed_scope(
        ("p1_adapter", "p1_splint", "t7_ligase", "ligate_p1", "second_capture_beads",
         "capture_and_wash", "release_buffer", "recover_ligated_dna", vacuum.id, "dry_eluate",
         "sample_ligation_qc", "read_ligation_qpcr"),
        "Published PMC4645595, Library Construction, line 1268, Table 1 and Figure 3. "
        "Native occupied splint contact and recovery distributions remain open.",
    )
    graph.declare_reviewed_scope(
        ("primer_a", "primer_p1", "polymerase", "first_copy", "opposite_copy", "amplify"),
        "Published PMC4645595, Library Construction, line 1270 and Table 1. The source defines "
        "the PCR stocks and cycle range. The modeled first two copies are representative.",
    )
    graph.declare_reviewed_scope(
        ("allocate_qc", "bioanalyzer", "assess_library", "other_barcoded_libraries", "pool_libraries"),
        "Published PMC4645595, Library Construction, line 1270. Bioanalyzer precedes pooling. "
        "The aliquot and individual pool contributions remain unassigned.",
    )
    particle_guide = "Ion PGM Template OT2 200 guide MAN0007220 Rev. B.0 (November 2015), cat. 4480974, chapters 3–4 comparator"
    particle_stock = graph.input("one_touch", "Reference Ion Sphere particle stock",
                                 MaterialKind.SELECTION, inferred=True, source=particle_guide)
    reaction_oil = graph.input("ion_reaction_oil", "Reference OneTouch reaction oil",
                               MaterialKind.CONDITION, inferred=True, source=particle_guide)
    emulsion = graph.product("ion_emulsion", "Selected aqueous library and particle compartments in oil",
                             MaterialKind.MOLECULAR, state=pool.state, inferred=True)
    graph.react("emulsify_ion_templates", "INFERRED — partition library and particles in an emulsion",
                StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (particle_stock, InputRole.SELECTION),
                                   (reaction_oil, InputRole.CONDITION)), (emulsion,),
                changes_molecule=False, source=particle_guide)
    amplification_mix = graph.input("ion_amplification_mix", "Reference OneTouch amplification mix",
                                     MaterialKind.CATALYST, inferred=True, source=particle_guide)
    particle_view = Scene()
    particle_view.strand('particle-bound template', [
        role('Particle-associated DNA copy; molecular attachment and occupied strand unassigned'),
    ], label='INFERRED — template-bearing particle class')
    amplified_emulsion = graph.product("ion_amplified_emulsion",
                                       "Emulsion containing template-bearing and other particles",
                                       MaterialKind.MOLECULAR, state=particle_view, inferred=True)
    graph.react("prepare_ion_templates", "INFERRED — copy library templates onto particles within the emulsion",
                StepKind.EXTENSION, ((emulsion, InputRole.TEMPLATE),
                                     (amplification_mix, InputRole.CATALYST)),
                (amplified_emulsion,), source=particle_guide,
                reason="The guide describes emulsion PCR. Exact primer products, contacts and the "
                       "study's particle-bound strand remain open.")
    recovery_solution = graph.input("ion_recovery_solution", "Reference OneTouch recovery and wash solutions",
                                    MaterialKind.CONDITION, inferred=True, source=particle_guide)
    recovered_tubes = []
    for number in (1, 2):
        recovered_tubes.append(graph.product(
            f"ion_recovery_tube_{number}", f"Resuspended particle pellet in reference recovery tube {number}",
            MaterialKind.LIBRARY, state=amplified_emulsion.state, inferred=True,
        ))
    recovery_waste = graph.product("ion_recovery_waste", "Removed emulsion and recovery supernatants",
                                   MaterialKind.WASTE, inferred=True)
    graph.react("recover_ion_particles", "INFERRED — pellet particles in both reference recovery tubes",
                StepKind.EXTRACTION, ((amplified_emulsion, InputRole.TEMPLATE),
                                      (recovery_solution, InputRole.CONDITION)),
                (*recovered_tubes, recovery_waste), changes_molecule=False, source=particle_guide)
    graph.discard(recovery_waste, "Reference supernatant withdrawal leaves each pellet for resuspension.")
    particles = graph.product("templated_particles", "Combined particle suspensions in well 1",
                              MaterialKind.LIBRARY, state=amplified_emulsion.state, inferred=True)
    graph.react("pool_ion_particles", "INFERRED — combine the two suspensions in the enrichment strip",
                StepKind.POOL, tuple((tube, InputRole.TEMPLATE) for tube in recovered_tubes),
                (particles,), changes_molecule=False, source=particle_guide)
    enrichment = graph.input("ion_particle_enrichment", "Reference OneTouch ES particle enrichment",
                             MaterialKind.SELECTION, inferred=True, source=particle_guide)
    selected_particles = graph.product("enriched_particles", "Reference template-positive particle fraction",
                                       MaterialKind.LIBRARY, state=particles.state, inferred=True)
    excluded_particles = graph.product("excluded_particles", "Particles outside the retained fraction",
                                       MaterialKind.WASTE, inferred=True)
    graph.react("enrich_ion_particles", "INFERRED — enrich template-positive particles before chip loading",
                StepKind.AFFINITY_CAPTURE,
                ((particles, InputRole.TEMPLATE), (enrichment, InputRole.SELECTION)),
                (selected_particles, excluded_particles), source=particle_guide)
    graph.discard(excluded_particles, "Outside the manufacturer-reference enriched fraction.")
    graph.declare_reviewed_scope(
        ("one_touch", "ion_reaction_oil", "emulsify_ion_templates",
         "ion_amplification_mix", "prepare_ion_templates", "ion_recovery_solution",
         "recover_ion_particles", "pool_ion_particles", "ion_particle_enrichment", "enrich_ion_particles"),
        "Ion PGM Template OT2 200 User Guide MAN0007220 Rev. B.0, chapters 3–4. "
        "Manufacturer reference only; study-specific occupied strand remains unresolved.",
    )
    run_source = "Published PMC4645595, Experimental Procedures, sequencing library preparation"
    chip = graph.input("ion_318_chip", "Ion 318 chip", MaterialKind.MOLECULAR,
                       source=run_source)
    device = graph.input("ion_pgm", "Ion Torrent Personal Genome Machine",
                         MaterialKind.CONDITION, source=run_source)
    loaded = graph.product("loaded", "Template-bearing Ion Sphere particles on the Ion 318 chip",
                           MaterialKind.LIBRARY, state=selected_particles.state)
    graph.react("load", "Load the template-bearing particles onto the Ion 318 chip",
                StepKind.GENERIC, ((selected_particles, InputRole.TEMPLATE),
                                   (chip, InputRole.STRUCTURAL), (device, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((chip.id, device.id, "load", loaded.id), run_source)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=("Read 1",),
        read_uses={"Read 1": "Extract the inline sample barcode, then align the trimmed "
                            "insert. Count internal 5′ starts on the complementary strand."},
        limitation="Ion PGM reads from the RC-Ai-ligated end in the 5′ to 3′ direction. "
                   "Figure 4B and D show variable read spans in the alignment summaries. "
                   "The instrument primer contacts and acquired length remain open."))
    graph.add_source_item(SourceItem(
        "native_ligation_occupancy", "Native RC-Ai and P1 ligation occupancy",
        "Published Methods and Table 1 establish the RC-Ai end roles. Figure 1 and Table 1 "
        "support the representative P1 splint contacts. Direct native occupancies remain open."))
    graph.add_source_item(SourceItem(
        "ion_acquisition", "Actual Ion particle template and acquisition geometry",
        "The paper names OneTouch 2 and the Ion 318 chip. MAN0007220 Rev. A.0 is a "
        "2014 reference for OT2 200 kit 4480974. Rev. B.0 is a later comparator. "
        "The study kit, loaded strand, physical read primer and acquired length remain open."))
    # Reviewed 2026-12-20. Direct native ligation occupancy is a quantity no source
    # reports; it stays an open question on the page, not a source obligation.
    graph.cover_source_item(SourceCoverage(
        "native_ligation_occupancy", "not applicable",
        reason="No LAF-Seq source reports per-molecule ligation occupancy; Figure 3 gives "
               "only aggregate ligation efficiency (over 90%). The contacts are drawn as "
               "representative inferred states and the occupancy is an open question."))
    # Ion OneTouch 2 templating, primer annealing and PGM loading are standard vendor
    # chemistry (user decision 2026-12-20). The reviewed OT2 200 (MAN0007220) and PGM
    # Sequencing 200 v2 (MAN0007273) guides supply the inferred route; the paper fixes
    # the read direction from the RC-Ai end. Read length was not reported.
    graph.cover_source_item(SourceCoverage("ion_acquisition", "modelled", "load"))
    return graph


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["loaded"]
    start = graph.materials["selected_braf_dna"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for material_id, caption in (
        ("rc_a1_ligated_dna", "RC-A1 adds the sample barcode at the fragment’s 3′ end."),
        ("p1_ligated_dna", "After the DNA is eluted, the BRAF15-1 splint brings P1 to the opposite end."),
        ("eluted_ssdna", "Affinity capture selects the joined molecules, then elution releases the DNA from the splint."),
        ("a_primed_copy", "Primer A copies the barcoded end into the strand shown in read orientation."),
        ("amplified", "Primer P1 copies the opposite end and library PCR amplifies the duplex."),
    ):
        material = graph.materials[material_id]
        route.react(caption, material.state.rows(), name=material.label)
    return "\n".join([
        head("LAF-Seq"), '<main class="wrap" data-protocol-complete="true"><h1>LAF-Seq</h1>',
        '<p>LAF-Seq maps DNA lesions by sequencing the ends of selected human DNA fragments. '
        'This view follows a representative barcode-1 library from the BRAF exon 15 region.</p>',
        '<p><a href="https://doi.org/10.1074/jbc.M115.676296">Li, Ko and Li (2015)</a> · '
        '<a href="01_laf-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the recovered DNA to the barcode-1 library</h2>',
        workflow_panel(route),
        '<details><summary>Full ligation, amplification and particle handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "loaded")),
        '</details>',
        '<details><summary>Ligation assessment</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "ligation_qpcr_result",
                                                    stop_steps={"sample_ligation_qc"}),
                       reference=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(graph.materials["a_primed_copy"].state.rows(),
              caption="INFERRED — library copy in the reported 5′ to 3′ read direction, "
                      "from the barcode-bearing end into the human DNA interval"),
        info("The barcode is part of the DNA read. The internal 5′ start of the trimmed "
             "alignment locates the end next to a potential lesion on the corresponding strand. "
             "Untreated controls estimate background at the same sites."),
        read_spec_table((read_spec("Read 1", None, plan.read_uses["Read 1"],
                                   "extract_then_include"),), plan.limitation),
        info("INFERRED — particle templating and loading follow the standard Ion OneTouch 2 "
             "and PGM workflow; the paper names OneTouch 2 and the Ion 318 chip but not the "
             "template or sequencing kit. The Ion sequencing primer sequence is not disclosed, "
             "and the read length was not reported."),
        '</section>',
        "</main>",
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("The first adapter follows the selected insert in the reported 3′ ligation",
          graph.materials["rc_a1_ligated_dna"].chemical_state.top(),
          graph.materials["selected_braf_dna"].chemical_state.top() + RC_A1)
    check("The A-initiated complement contains the inline barcode in read orientation",
          graph.materials["a_primed_copy"].chemical_state.top().startswith(
              revcomp(RC_A1)) and BARCODE_1 in revcomp(RC_A1), True)
    check("The adapter A primer lands on the original RC-A1-bearing strand",
          graph.steps["first_copy"].inputs[0].material, "dual_adapter_ssdna")
    check("The first copy ends with the copied P1 arm",
          graph.materials["a_primed_copy"].chemical_state.top().endswith(revcomp(P1)), True)
    check("The A-initiated copy feeds P1 extension",
          graph.steps["opposite_copy"].inputs[0].material, "a_primed_copy")
    check("Page carries the publication marker", "data-protocol-complete=" in render_page(), True)
    check("Graph is publishable", graph.publication_problems(), [])
    src = Source(sources_root() / HERE.parent.name / "PMC4645595.html.txt",
                 "https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/")
    if have(check, src):
        main = src.path.read_text()
        check("All selected adapter orderings match published Table 1",
              all(oligo in main for oligo in (P1, A, "Phosphate-" + RC_A1 + "-inverted T")), True)
        splint = graph.materials['p1_splint'].state.strands['BRAF15-1']
        ordering = ''.join(part.top for part in splint.segs) + '-biotin'
        check('The selected BRAF affinity and P1 splint matches the published order',
              ordering in main, True)
    check.report()
