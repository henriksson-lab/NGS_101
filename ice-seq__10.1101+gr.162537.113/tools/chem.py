"""Private human-brain ICE-seq preview of the two library gel recoveries."""
from copy import deepcopy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import Construct, MolecularState, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
import seqprimers as sp
from page import head, info
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole,
                            MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, Terminal, StepKind,
                            SourceCoverage, SourceClaim, SourceDiscrepancy)
from protocol_model import molecule, role
from protocol_views import SequencingReadout, deposited_read_layouts, render_annotations

PAGE_FILE = "ice-seq.html"
SOURCE = "Sakurai et al., doi:10.1101/gr.162537.113, Methods: ICE-seq, Fig. 1B and Supplementary Methods"
PE_PREP = "Illumina RNA-Seq PE Sample Prep Protocol v3.6, §§4–7; conditional kit-reference steps"


def recover_gel(graph, ident, template, label, material_kind=MaterialKind.MOLECULAR, *, state=None):
    gel = graph.input(ident + "_gel", "2% agarose gel selection", MaterialKind.SELECTION)
    gel_source = "Published ICE-seq Supplementary Methods, Preparation of cDNA for RNA-seq"
    if ident == "before_pcr":
        conditions = "Run in 1× TAE at 100 V for 100 minutes at 4 °C, then stain with SYBR Gold"
    else:
        conditions = "Repeat 2% agarose separation and recover the band as in the first workup"
    gel_run = graph.input(ident + "_gel_conditions", conditions, MaterialKind.CONDITION,
                          source=gel_source)
    graph.declare_reviewed_scope((gel_run.id,), gel_source)
    band = graph.product(ident + "_slice", "Excised 300-bp cDNA band in agarose",
                         MaterialKind.MOLECULAR, state=template.state if state is None else state)
    separated = graph.product(ident + "_remainder", "Other gel fractions", MaterialKind.WASTE)
    graph.react(ident, "Excise the 300-bp cDNA band", StepKind.SELECTION,
                ((template, InputRole.TEMPLATE), (gel, InputRole.SELECTION),
                 (gel_run, InputRole.CONDITION)), (band, separated), source=gel_source)
    graph.discard(separated, "Outside the selected gel band.")
    extraction = graph.input(ident + "_gel_kit", "QIAquick gel extraction",
                             MaterialKind.SELECTION, source=SOURCE)
    elution_label = ("50 µL Buffer EB for the reported first gel extraction"
                     if ident == "before_pcr" else "Buffer EB in the referenced second gel workup")
    elution = graph.input(ident + "_eb", elution_label, MaterialKind.CONDITION, source=SOURCE)
    selected = graph.product(ident + "_eluate", label, material_kind, state=band.state)
    waste = graph.product(ident + "_gel_extraction_waste", "Excluded gel extraction fractions",
                          MaterialKind.WASTE)
    graph.react(ident + "_gel_recovery", label, StepKind.CLEANUP,
                ((band, InputRole.TEMPLATE), (extraction, InputRole.SELECTION), (elution, InputRole.CONDITION)),
                (selected, waste), source=SOURCE)
    graph.discard(waste, "Fractions excluded by the source gel extraction.")
    graph.declare_reviewed_scope((extraction.id, elution.id, ident + "_gel_recovery"), SOURCE)
    return selected


LEGACY_PE_ADAPTER_DONOR = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"


def legacy_pe_adapter_reference():
    """Compute the overlap of the two ordered legacy PE adapter oligos."""
    arm, overhang = TRUSEQ_READ1[:-1], TRUSEQ_READ1[-1:]
    donor = LEGACY_PE_ADAPTER_DONOR
    opposite = revcomp(donor)
    overlap = max(n for n in range(1, len(arm) + 1) if arm[-n:] == opposite[-n:])
    core = Segment("PE adapter paired stem", arm[-overlap:], inferred=True)
    paired = Segment("PE adapter opposite stem", donor[:overlap], inferred=True)
    tip = Segment("Legacy PE terminal dT", overhang, inferred=True)
    scene = Scene()
    scene.strand("top", [Segment("PE adapter arm", arm[:-overlap], inferred=True), core, tip],
                 label="INFERRED — legacy PE adapter with a 3′ dT")
    scene.anneal("bottom", [paired, Segment("Opposite PE arm", donor[overlap:], inferred=True)],
                 to="top", pair=(paired.name, core.name), label="Legacy PE phosphorylated donor",
                 mod5="phosphate", unpaired=("Opposite PE arm",))
    scene.overhang("top", tip.name, polarity="3-prime", owner="adapter",
                   text="Guide-compatible terminal dT")
    scene.note("top", "The terminal dT is unpaired in this legacy adapter reference.")
    return scene


def pe_reference_contacts(retained_ligation=None):
    """Two successive copies of a selected legacy PE adapter library strand."""
    donor = LEGACY_PE_ADAPTER_DONOR
    if retained_ligation is None:
        retained_insert = Segment("Transcript-derived insert", "X" * 24, placeholder=True)
        retained_dA = Segment("Ligation-side dA", "A", inferred=True)
    else:
        retained_insert, retained_dA, _ = retained_ligation.strands["ligated"].segs
    template = Construct([
        Segment("Legacy PE adapter arm", TRUSEQ_READ1, inferred=True),
        retained_insert,
        retained_dA,
        Segment("Opposite legacy PE adapter arm", donor, inferred=True),
    ], name="Conditional ICE-seq ligation product")
    reverse = Construct([Segment("PE PCR Primer 2.0", PE_PCR_PRIMER_2, inferred=True)])
    as_first = PrimerExtension(template, reverse, 1 + len(donor),
                               "Primer 2.0 pairs to the legacy adapter arm and junction dA.")
    forward = Construct([Segment("PE PCR Primer 1.0", TRUSEQ_P5_FULL, inferred=True)])
    as_second = PrimerExtension(as_first.product(), forward, len(TRUSEQ_READ1),
                                "Primer 1.0 pairs to the newly copied adapter arm.")
    return as_first, as_second


def protocol_graph():
    graph = ProtocolGraph("ICE-seq human-brain library workup", authority=SOURCE,
                          representation="published_instance")
    rna = graph.input("control_rna", "Poly(A) RNA from the human-brain CE− control",
                      MaterialKind.MOLECULAR, primary=True)
    prep_scope = ["control_rna"]

    def prep_step(key, label, material, kind, reagents, *, state=None, authority=SOURCE, **options):
        inputs = [(material, InputRole.TEMPLATE)]
        for suffix, name, reagent_kind, role_name in reagents:
            reagent = graph.input(key + "_" + suffix, name, reagent_kind, source=authority)
            inputs.append((reagent, role_name))
            prep_scope.append(reagent.id)
        kept = graph.product(key + "_product", label, MaterialKind.MOLECULAR, state=state)
        outputs = (kept,)
        if kind == StepKind.CLEANUP:
            removed = graph.product(key + "_removed", "Separated cleanup fraction", MaterialKind.WASTE)
            outputs += (removed,)
        graph.react(key, label, kind, tuple(inputs), outputs, source=authority, **options)
        if kind == StepKind.CLEANUP:
            graph.discard(removed, "Excluded by the recovery step.")
        prep_scope.append(key)
        return kept

    fragmented = prep_step("fragment_rna", "Fragment control RNA", rna, StepKind.FRAGMENTATION,
                            (("buffer", "Fragmentation buffer", MaterialKind.CONDITION, InputRole.CONDITION),))
    stop_source = SOURCE + "; Supplementary Methods, ICE-seq fragmentation and first-strand preparation"
    stopped = prep_step("stop_fragmentation", "Stop RNA fragmentation",
                        fragmented, StepKind.QUENCHING,
                        (("solution", "Fragmentation stop solution from the published recipe",
                          MaterialKind.CONDITION, InputRole.CONDITION),), authority=stop_source)
    recovered = prep_step("recover_rna", "Recover RNA by ethanol precipitation", stopped, StepKind.CLEANUP,
                           (("ethanol", "Ethanol precipitation conditions", MaterialKind.CONDITION, InputRole.CONDITION),))
    primed = prep_step("anneal_random_primer", "Anneal the random primer to the RNA fragments",
                       recovered, StepKind.HYBRIDIZATION, (
                           ("primer", "Random primer", MaterialKind.OLIGO, InputRole.STRUCTURAL),
                           ("program", "65 °C incubation and ice chill", MaterialKind.CONDITION, InputRole.CONDITION)),
                       authority=stop_source)
    prepared = prep_step("prepare_first_strand", "Add first-strand reagents before the enzyme",
                         primed, StepKind.GENERIC, (
                             ("buffer", "First-strand buffer and DTT", MaterialKind.CONDITION, InputRole.CONDITION),
                             ("dntp", "dNTPs for first-strand synthesis", MaterialKind.MOLECULAR, InputRole.STRUCTURAL),
                             ("inhibitor", "RNaseOUT", MaterialKind.CONDITION, InputRole.CONDITION)),
                         authority=stop_source, changes_molecule=False)
    rna_template = graph.product("first_strand_template", "Primed RNA component of the reaction",
                                 MaterialKind.MOLECULAR)
    retained_primer = graph.product("retained_random_primer", "Previously added random primer",
                                    MaterialKind.OLIGO)
    graph.react("first_strand_inventory", "Track the RNA and primer in the same reaction",
                StepKind.GENERIC, ((prepared, InputRole.TEMPLATE),),
                (rna_template, retained_primer), changes_molecule=False, source=stop_source)
    enzyme = graph.input("first_strand_enzyme", "SuperScript III", MaterialKind.CATALYST,
                         source=stop_source)
    first = graph.product("first_strand_product", "First-strand cDNA reaction",
                          MaterialKind.MOLECULAR)
    graph.react("first_strand", "Reverse-transcribe the primed RNA with SuperScript III",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna_template, InputRole.TEMPLATE), (retained_primer, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (first,), source=stop_source)
    prep_scope.extend(("first_strand_inventory", enzyme.id, "first_strand"))
    heated = prep_step("finish_first_strand", "Heat-inactivate the first-strand reaction before second-strand synthesis",
                       first, StepKind.THERMAL_TREATMENT,
                       (("heat", "70 °C for 15 minutes followed by 4 °C hold",
                         MaterialKind.CONDITION,InputRole.CONDITION),), authority=stop_source)
    second = prep_step("second_strand", "Synthesize second-strand cDNA", heated, StepKind.EXTENSION, (
        ("rnase_h", "RNase H", MaterialKind.CATALYST, InputRole.CATALYST),
        ("pol_i", "DNA polymerase I", MaterialKind.CATALYST, InputRole.CATALYST)))
    insert = Segment("Transcript-derived cDNA", "X" * 24, placeholder=True)
    duplex = blunt_duplex_scene(
        Construct([insert]), label="INFERRED — repaired cDNA duplex",
        five_prime_phosphates=(True, True),
    )
    cleaned = prep_step("clean_cdna", "Purify duplex cDNA", second, StepKind.CLEANUP,
                        (("column", "QIAquick reference column", MaterialKind.SELECTION, InputRole.SELECTION),),
                        authority=PE_PREP)
    recovery_source = SOURCE + "; Supplemental Methods, ICE-seq cDNA preparation"
    repaired = prep_step("repair_cdna", "End-repair the purified duplex", cleaned, StepKind.END_REPAIR, (
        ("t4_pol", "T4 DNA polymerase", MaterialKind.CATALYST, InputRole.CATALYST),
        ("klenow", "Klenow DNA polymerase", MaterialKind.CATALYST, InputRole.CATALYST),
        ("kinase", "OPTIkinase", MaterialKind.CATALYST, InputRole.CATALYST),
        ("dntp", "End-repair dNTP mix", MaterialKind.MOLECULAR, InputRole.STRUCTURAL),
        ("buffer", "End-repair buffer and 20 °C incubation",
         MaterialKind.CONDITION, InputRole.CONDITION)),
        state=duplex, authority=recovery_source)

    def redissolve(key, eluate, volume):
        dry = prep_step("dry_" + key, "Dry the recovered cDNA eluate", eluate,
                        StepKind.GENERIC, (), state=eluate.state,
                        authority=recovery_source, changes_molecule=False)
        return prep_step("redissolve_" + key, "Redissolve the dried cDNA in water",
                         dry, StepKind.GENERIC,
                         (("water", f"{volume} µL water", MaterialKind.CONDITION, InputRole.CONDITION),),
                         state=dry.state, authority=recovery_source, changes_molecule=False)

    repaired_clean = prep_step("clean_repaired", "Recover the end-repaired duplex", repaired, StepKind.CLEANUP,
                               (("column", "QIAquick reference column", MaterialKind.SELECTION, InputRole.SELECTION),),
                               state=repaired.state, authority=PE_PREP)
    tail_input = redissolve("repaired_cdna", repaired_clean, 32)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), overhang_inferred=True))
    tailed = prep_step("tail_cdna", "INFERRED — add opposing 3′ dA overhangs", tail_input, StepKind.TAILING, (
        ("enzyme", "Klenow exo-minus", MaterialKind.CATALYST, InputRole.CATALYST),
        ("datp", "dATP", MaterialKind.MOLECULAR, InputRole.STRUCTURAL)),
        state=tailed_view, authority=PE_PREP)
    tailed_clean = prep_step("clean_tailed", "Recover dA-tailed cDNA before ligation", tailed, StepKind.CLEANUP,
                             (("column", "QIAquick reference column", MaterialKind.SELECTION, InputRole.SELECTION),),
                             state=tailed.state, authority=PE_PREP)
    ligation_input = redissolve("tailed_cdna", tailed_clean, 23)
    adapter_reference = legacy_pe_adapter_reference()
    adapter = graph.input("ligate_adaptors_adapter", "Legacy PE adaptor mix",
                          MaterialKind.ADAPTER, state=adapter_reference, inferred=True, source=PE_PREP)
    ligase = graph.input("ligate_adaptors_ligase", "DNA ligase", MaterialKind.CATALYST, source=PE_PREP)
    ligation_buffer = graph.input("ligate_adaptors_buffer", "Reference DNA ligase buffer",
                                  MaterialKind.CONDITION, source=PE_PREP)
    hold = graph.input("ligate_adaptors_hold", "Study ligation at 25 °C for 15 minutes",
                       MaterialKind.CONDITION, source=SOURCE)
    insert_end, junction_base = ligation_input.state.strands["top"].segs
    adapter_arm = Segment("legacy PE donor arm in the conditional ligated class",
                          LEGACY_PE_ADAPTER_DONOR, inferred=True)
    product_view = Scene()
    product_view.strand("ligated", [insert_end, junction_base, adapter_arm],
                        label="INFERRED — cDNA-to-adapter strand in the named legacy PE reference")
    partner = ligation_input.state.strands["bottom"].segs
    product_view.anneal("retained cDNA partner", partner, to="ligated",
                        pair=(partner[0].name, insert_end.name),
                        unpaired=(partner[-1].name,),
                        label="INFERRED — paired genomic cDNA context of the selected junction")
    product_view.overhang("retained cDNA partner", partner[-1].name,
                          polarity="3-prime", owner="substrate",
                          text="Opposite cDNA 3′ dA in this one-junction view")
    product_view.junction("ligated", junction_base.name, adapter_arm.name,
                          "Conditional cDNA-to-adapter junction")
    adapted = graph.product(
        "ligate_adaptors_product", "Adapter-ligated cDNA", MaterialKind.MOLECULAR,
        state=product_view, inferred=True,
    )
    graph.react(
        "ligate_adaptors", "INFERRED end view — ligate the paired-end adapters",
        StepKind.LIGATION,
        ((ligation_input, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
         (ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION),
         (hold, InputRole.CONDITION)), (adapted,),
        geometry=AdapterLigationGeometry.known(
            "cohesive", ligation_input.state, adapter.state,
            contact_pairs=((adapter.state.overhangs[0], ligation_input.state.overhangs[0]),),
            statement="The ordered PE reference has a 3′ dT compatible with the shown "
                      "3′ dA on the recovered cDNA. Native stock and the full sealed "
                      "junction remain open."),
        source=PE_PREP,
    )
    conditional_contact = deepcopy(ligation_input.state)
    donor_tip = adapter_reference.strands["top"].segs[-1]
    conditional_contact.anneal(
        "legacy adapter tip", [donor_tip], to="top",
        pair=(donor_tip.name, junction_base.name),
        label="INFERRED — legacy PE 3′ dT at the recovered cDNA end",
    )
    conditional_contact.ligation_end(
        "legacy adapter tip", donor_tip.name, kind="cohesive", polarity="3-prime", owner="adapter")
    graph.annotate(DetailView(
        "ligate_adaptors", "INFERRED — legacy PE adapter end on the retained cDNA",
        "This conditional contact pairs the reference dT with the dA on the recovered "
        "cDNA. Exact study stock and native sealing geometry remain unresolved.",
        state=conditional_contact,
    ))
    prep_scope.extend((adapter.id, ligase.id, ligation_buffer.id, hold.id, "ligate_adaptors"))
    dna = prep_step("clean_adaptor_ligation", "Recover adapter-ligated cDNA before the first gel cut",
                    adapted, StepKind.CLEANUP,
                    (("column", "MinElute reference column", MaterialKind.SELECTION, InputRole.SELECTION),
                     ("eb", "Recovery in 50 µL of 0.2× EB in the study",
                      MaterialKind.CONDITION, InputRole.CONDITION)),
                    state=adapted.state, authority=SOURCE + "; " + PE_PREP)
    concentrated_ligation = prep_step(
        "concentrate_ligation", "Concentrate the adapter-ligated cDNA before the first gel",
        dna, StepKind.GENERIC, (), state=dna.state, changes_molecule=False)
    graph.declare_reviewed_scope(prep_scope, SOURCE + "; " + PE_PREP)
    first_eluate = recover_gel(graph, "before_pcr", concentrated_ligation,
                               "Recover the 300-bp cDNA fraction for PCR")
    pcr_resuspension = graph.input("before_pcr_water", "Water for the reported 37 µL resuspension",
                                   MaterialKind.CONDITION, source=SOURCE)
    template = graph.product("before_pcr_resuspended", "Gel-recovered cDNA dried and resuspended for PCR",
                             MaterialKind.MOLECULAR, state=first_eluate.state)
    graph.react("resuspend_before_pcr", "Dry and resuspend the selected cDNA before PCR",
                StepKind.GENERIC, ((first_eluate, InputRole.TEMPLATE),
                                   (pcr_resuspension, InputRole.CONDITION)), (template,),
                changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope((pcr_resuspension.id, "resuspend_before_pcr"), SOURCE)
    first_copy, second_copy = pe_reference_contacts(template.state)
    forward = graph.input("forward", "1 µL Illumina paired-end PCR primer 1.0", MaterialKind.OLIGO,
                          state=second_copy.primer)
    reverse = graph.input("reverse", "1 µL Illumina paired-end PCR primer 2.0", MaterialKind.OLIGO,
                          state=first_copy.primer)
    catalyst = graph.input("pcr_polymerase", "Phu polymerase from the study Supplementary Methods", MaterialKind.CATALYST)
    pcr_source = "Published ICE-seq Supplementary Methods, Preparation of cDNA for RNA-seq"
    pcr_buffer = graph.input("cloned_phu_buffer", "Cloned Phu PCR buffer", MaterialKind.CONDITION,
                             source=pcr_source)
    pcr_nucleotides = graph.input("library_pcr_nucleotides", "0.5 µL separately added 25 mM dNTPs",
                                  MaterialKind.MOLECULAR, source=pcr_source)
    pcr_program = graph.input("library_pcr_program", "98 °C for 30 s; 20 cycles at 98 °C for 10 s, 65 °C for 30 s and 72 °C for 30 s; 72 °C for 5 min",
                              MaterialKind.CONDITION, source=pcr_source)
    graph.declare_reviewed_scope((pcr_buffer.id, pcr_nucleotides.id, pcr_program.id), pcr_source)
    reference = second_copy.product("INFERRED — legacy PE reference amplicon")
    reference_duplex = Scene.duplex(
        reference.segments, label='INFERRED — legacy PE PCR duplex from successive copies',
        unpaired=tuple(part.name + "'" for part in reference if part.is_role_token()),
    )
    pcr_mixture = MolecularState(
        'Primer-bounded comparator duplex and possible original ligation products',
        tuple(reference_duplex.rows()) + tuple(template.state.rows()),
    )
    amplified = graph.product("pcr_product", "Amplified cDNA library mixture",
                              MaterialKind.MOLECULAR, state=pcr_mixture, inferred=True)
    geometry = StrandPCRGeometry(
        template.state, (PCRStrandContact(
            "ligated", reverse.id, reverse.state, first_copy.anneal_nt,
        ),),
        "The named legacy Primer 2.0 matches the compatible ligation-side dA and PE donor "
        "on the selected regional template. The Primer 1.0 contact follows a conditional "
        "complete daughter. Native occupancy and full PCR assembly remain open.",
    )
    graph.react("amplify", "INFERRED — legacy PE reference product after the study’s 20-cycle PCR",
                StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (catalyst, InputRole.CATALYST),
                 (pcr_buffer, InputRole.CONDITION), (pcr_nucleotides, InputRole.STRUCTURAL),
                 (pcr_program, InputRole.CONDITION)),
                (amplified,), geometry=geometry, source=pcr_source)
    graph.annotate(DetailView(
        "amplify", "INFERRED — legacy PE Primer 1.0 on a complete daughter",
        second_copy.statement + " This view assumes the published legacy PE adapter order.",
        state=second_copy,
    ))
    post_pcr_recovery = graph.input("post_pcr_recovery_settings", "Recovery into 50 µL of 0.2× EB",
                                    MaterialKind.SELECTION, source=pcr_source)
    recovered = graph.product("recovered_pcr_product", "Amplified cDNA recovered in 0.2× EB",
                              MaterialKind.MOLECULAR, state=amplified.state)
    excluded = graph.product("post_pcr_excluded", "Material outside the recovered cDNA fraction",
                             MaterialKind.WASTE)
    graph.react("recover_pcr", "Recover the amplified cDNA", StepKind.CLEANUP,
                ((amplified,InputRole.TEMPLATE),(post_pcr_recovery,InputRole.SELECTION)),
                (recovered,excluded), changes_molecule=False,source=pcr_source)
    graph.discard(excluded, "Only the source recovered fraction is carried into concentration.")
    concentration = graph.input("post_pcr_concentration", "Reduce eluate volume to 10 µL",
                                 MaterialKind.CONDITION, source=pcr_source)
    concentrated = graph.product("concentrated_pcr_product", "Concentrated amplified cDNA entering the second gel",
                                 MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("recover_and_concentrate_pcr", "Concentrate the recovered cDNA for the second gel",
                StepKind.GENERIC, ((recovered, InputRole.TEMPLATE),
                                   (concentration, InputRole.CONDITION)), (concentrated,),
                changes_molecule=False, source=pcr_source)
    graph.declare_reviewed_scope((post_pcr_recovery.id, concentration.id,
                                  "recover_pcr", "recover_and_concentrate_pcr"), pcr_source)
    library = recover_gel(graph, "after_pcr", concentrated, "Recover the amplified 300-bp library band",
                          MaterialKind.LIBRARY, state=reference)
    qc_aliquot = graph.product("bioanalyzer_aliquot", "Analytical aliquot from the recovered 300-bp band",
                               MaterialKind.QC, state=library.state)
    sequencing_stock = graph.product("sequencing_stock", "Retained 300-bp library for Genome Analyzer II",
                                     MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_bioanalyzer", "Allocate a separate aliquot for library quality assessment",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qc_aliquot, sequencing_stock))
    dna_1000 = graph.input("dna_1000", "Agilent Bioanalyzer DNA 1000 assay",
                           MaterialKind.CONDITION)
    qc_checked = graph.product("bioanalyzer_checked", "Analyzed aliquot used to measure library size and quality",
                               MaterialKind.QC, state=qc_aliquot.state)
    qc_report = graph.product("bioanalyzer_report", "Measured library size and quality",
                              MaterialKind.QC)
    graph.react("measure_bioanalyzer", "Measure size and quality of the library aliquot",
                StepKind.GENERIC, ((qc_aliquot, InputRole.TEMPLATE), (dna_1000, InputRole.CONDITION)),
                (qc_checked, qc_report), changes_molecule=False)
    graph.mark_terminal(Terminal(qc_checked.id, Disposition.QC, "Material allocated to library assessment."))
    graph.mark_terminal(Terminal(qc_report.id, Disposition.QC, "Source library quality record."))
    acquisition_source = "Published ICE-seq Methods, PMC3941116 JATS line 162"
    sequencer = graph.input("genome_analyzer_ii", "Illumina Genome Analyzer II",
                            MaterialKind.CONDITION, source=acquisition_source)
    lane_source = "Published ICE-seq Supplemental Methods, Read mapping and data processing"
    lanes = graph.input("control_lane_allocation", "11 Genome Analyzer II lanes for CE−",
                        MaterialKind.CONDITION, source=lane_source)
    allocated = graph.product("ce_minus_lane_allocations", "The selected library allocated across 11 CE− lanes",
                              MaterialKind.LIBRARY, state=sequencing_stock.state)
    graph.react("allocate_control_lanes", "Allocate the recovered untreated library across the reported lanes",
                StepKind.GENERIC, ((sequencing_stock, InputRole.TEMPLATE), (lanes, InputRole.CONDITION)),
                (allocated,), changes_molecule=False, source=lane_source)
    graph.declare_reviewed_scope((lanes.id, "allocate_control_lanes", allocated.id), lane_source)
    sequenced = graph.product("acquisition_input", "Selected library for paired Genome Analyzer II sequencing",
                              MaterialKind.LIBRARY, state=sequencing_stock.state)
    graph.react("acquisition", "Submit the selected library for paired-end Genome Analyzer II sequencing",
                StepKind.GENERIC, ((allocated, InputRole.TEMPLATE),
                                   (sequencer, InputRole.CONDITION)), (sequenced,),
                changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((sequencer.id,), acquisition_source)
    graph.sequence(sequenced, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 75, "Read 2": 75},
        library=sequencing_stock.state,
        primers=(
            sp.SeqPrimer("Read 1", "Legacy PE Read 1", TRUSEQ_READ1, "Illumina legacy PE oligo table"),
            sp.SeqPrimer("Read 2", "Legacy PE Read 2", PE_READ2_PRIMER, "Illumina legacy PE oligo table"),
        ),
        read_uses={"Read 1": "include", "Read 2": "include"},
        deposited_reads=(DepositedReadLayout(
            "DRR001622", (("Read 1", 76), ("Read 2", 76)),
            "https://www.ncbi.nlm.nih.gov/sra/DRR001622",
        ),),
        limitation="Published Supplemental Methods report 11 paired 75-nt Genome Analyzer II "
                   "lanes for the untreated library. The 65- and 60-nt lanes described there "
                   "reflect trimming after acquisition. The archive identifies the untreated run "
                   "DRR001622 on Genome Analyzer IIx and records 76 bases for each deposited mate. "
                   "The deposited lengths leave programmed cycles and the exact correspondence "
                   "between deposited runs and analyzed lanes. Study adapter and primer contacts remain open.",
    ))
    graph.declare_reviewed_scope(
        ("before_pcr_gel", "before_pcr", "forward", "reverse", "pcr_polymerase",
         "amplify", "after_pcr_gel", "after_pcr", "after_pcr_eluate", "allocate_bioanalyzer", "dna_1000", "measure_bioanalyzer",
         "sequencing_stock", "acquisition", "acquisition_input"),
        SOURCE,
    )
    graph.add_source_item(SourceItem(
        "geometry", "Native adapter orders and occupied library contacts",
        "The study identifies the PE mix and PCR Primers 1.0 and 2.0. The legacy orders "
        "support the depicted conditional contact. Native adapter stock and sealed geometry remain open."))
    graph.add_source_item(SourceItem(
        "sequencing_geometry", "Historical Genome Analyzer II loading and read template",
        "The selected untreated library has 11 lanes of paired 75-base reads. The "
        "run-specific template and primer contacts remain unassigned."))
    # 2026-12-20 user rule: standard Illumina PE adapter, PCR Primer 1.0/2.0 and
    # PE sequencing primers may be drawn from an authoritative vendor document,
    # marked inferred, with the study's kit named. The study changes only the PCR
    # cycle number, which does not change the drawn geometry.
    graph.cover_source_item(SourceCoverage(
        "geometry", "modelled", "ligate_adaptors",
        "Study-named Illumina PE adapter mix and PCR Primers 1.0/2.0 are standard vendor "
        "chemistry. The legacy Illumina PE oligo table supplies the inferred adapter and "
        "primer orders; the study modifies only cycle number."))
    graph.cover_source_item(SourceCoverage(
        "sequencing_geometry", "modelled", "acquisition_input",
        "Genome Analyzer II paired-end reads use the standard Illumina PE Read 1 and Read 2 "
        "sequencing primers on the PE adapter arms; drawn as inferred vendor chemistry."))
    graph.annotate(SourceDiscrepancy(
        "acquisition_input", "Reported read length versus archived mates",
        (SourceClaim("Published Supplemental Methods, Read mapping and data processing; "
                     "Methods, Illumina sequencing",
                     "Paired 75-nt reads from each end on Genome Analyzer II."),
         SourceClaim("DDBJ/SRA DRR001622 run XML (submission DRA000478)",
                     "Both deposited mates are 76 bases on Genome Analyzer IIx.")),
        "The read table uses the published 75-base analysis length and lists the archived "
        "76-base mates separately.",
        "A 76-cycle run with a final base dropped before analysis would explain both values, "
        "but neither source states the cycle program.",
        "The programmed cycle count and the run-to-lane crosswalk remain open.",
        slot=AnnotationSlot.AFTER_WORKFLOW))
    return graph


def render_page():
    graph = protocol_graph()
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return "\n".join([
        head("ICE-seq"), f'<main class="wrap"{complete}><h1>ICE-seq</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>',
        info("Untreated human-brain RNA (CE−) is fragmented, copied into double-stranded cDNA "
             "and made into a paired-end Illumina library. Mismatches between the untreated "
             "library and the separately prepared cyanoethylated libraries locate inosine. "
             "INFERRED — adapter, PCR primer and sequencing primer bases come from Illumina's "
             "legacy PE oligo table for the study-named PE adapter mix and PCR Primers 1.0 and 2.0. "
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<h2>From adapter ligation to the sequenced library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "acquisition_input", stop_steps={"ligate_adaptors"},
            omit_unchanged={"concentrate_ligation", "resuspend_before_pcr", "recover_pcr",
                            "recover_and_concentrate_pcr", "allocate_control_lanes"}),
            caption="Untreated CE− library: dA-tailed cDNA through adapter ligation, two 300-bp "
                    "selections and PCR"),
        '<details><summary>RNA fragmentation, cDNA synthesis and end preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "acquisition_input"),
                       caption="Full untreated library preparation from control RNA"),
        '</details>',
        '<details><summary>Independent size and quality assessment</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "bioanalyzer_checked", stop_steps={"allocate_bioanalyzer"}), reference=True),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        SequencingReadout(
            "acquisition_input",
            note="Read 1 and Read 2 map opposite ends of one human-brain cDNA fragment. The "
                 "untreated library supplies the A-to-G mismatch signal; the treated libraries "
                 "show whether cyanoethylation suppresses it at candidate editing sites.",
            caption="INFERRED — legacy PE primers on opposite ends of the representative library",
        ).render(graph),
        '<details><summary>Source scope</summary>', info(SOURCE), '</details>',
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The first gel supplies the PCR template",
          graph.steps["amplify"].inputs[0].material, "before_pcr_resuspended")
    check("The second gel selects PCR product",
          graph.steps["after_pcr"].inputs[0].material, "concentrated_pcr_product")
    check("The recovered band is physically separate from gel remainder",
          graph.terminals["after_pcr_remainder"].disposition, Disposition.DISCARD)
    check("Publishable graph carries the completion marker", "data-protocol-complete=" in render_page(), True)
    check.report()
