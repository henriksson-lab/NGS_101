"""Local source and reaction model for miracl-seq."""
from chemdraw import Construct, Scene, Segment, Workflow, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
import rt
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import seqprimers as sp
from rare_cell_and_affinity import _scene, _workflow
from types import SimpleNamespace

TRANSCRIPT = role("transcript-derived insert")
CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x GemCode v2")
UMI = feature("umi", "umi", "random")
SAMPLE_INDEX = feature("sample_index_i7", "sample_index", "unknown")

from dataclasses import dataclass

@dataclass(frozen=True)
class MiraclLoading:
    coefficient: int

    def __post_init__(self) -> None:
        if self.coefficient < 2:
            raise ValueError("MIRACL-seq is defined by deliberate droplet overloading")

    def partition(self) -> Scene:
        return _scene(f"{self.coefficient}× overloaded GEM",
                      role("one 10x gel bead"), role("multiple RAISIN nuclei"),
                      role("oil-emulsion partition"))

def raisin_particle() -> Scene:
    sc = Scene()
    sc.strand("nucleus", [role("intact nucleus")], label="RAISIN")
    sc.strand("ribosome", [role("rough ER / attached ribosomes"),
                            role("ribosome-bound poly(A) RNA")], label="retained exterior RNA")
    sc.note("ribosome", "CHAPS/salt extraction retains nucleus-associated ribosomes and mRNA")
    return sc

V2_GUIDE = (
    "CG00052 Rev D Steps 1.5, 2.2, and 3.1–3.5; CG000108 Rev A Fig. 4. "
    "PN-120237 matches study Key Resources; its working guide revision is unassigned."
)


def v2_adapter_geometry(substrate):
    scene = Scene()
    scene.strand("long", [Segment("Read 2 adapter", il.INDEX1_PRIMER, "r2")])
    scene.anneal("short", [Segment("stem complement", il.STEM_COMPLEMENT),
                            Segment("3′ dT", "T")], to="long",
                 pair=("stem complement", "Read 2 adapter"))
    scene.ligation_end("short", "3′ dT", kind="cohesive", polarity="3-prime")
    return AdapterLigationGeometry.known(
        "cohesive", scene, substrate,
        statement="CG000108 Rev A Fig. 4 shows PN-220026 with 12 paired bases and a 3′ dT tip.")

def gemcode_v2_library() -> tuple[Construct, tuple]:
    """The standard 10x v2 endpoint used by droplet RAISIN and MIRACL-seq."""
    lib = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("Read 1 arm", il.TRUSEQ_READ1[4:], "r1"),
        Segment("cell barcode", "B" * 16, "cbc", placeholder=True,
                feature=CELL_BARCODE),
        Segment("UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
        Segment("poly(dT)30", "T" * 30),
        Segment("V", "V", placeholder=True), Segment("N", "N", placeholder=True),
        Segment("RAISIN transcript-derived insert", "X" * 36, placeholder=True),
        Segment("dA junction", "A"),
        Segment("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        Segment("i7 reverse complement", "I" * 8, "cbc", placeholder=True,
                feature=SAMPLE_INDEX),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="GemCode v2 RAISIN library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("invalid GemCode v2 endpoint: " + "; ".join(problems))
    return lib, primers

def miracl_workflow(coefficient: int = 2) -> Workflow:
    loading = MiraclLoading(coefficient)
    final, _ = gemcode_v2_library()
    barcoded = _scene("barcoded first strand", role("10x Read 1 handle"),
                      role("16-nt cell barcode", molecular_feature=CELL_BARCODE),
                      role("10-nt UMI", molecular_feature=UMI), TRANSCRIPT)
    return _workflow(raisin_particle(), (
        (f"Overload the GemCode v2 channel ({coefficient}× shown)", loading.partition(),
         "The defining experiments tested 2×–8× loading; rare-cell homotypic multiplets remain unlikely."),
        ("Lyse in GEMs and perform barcoded reverse transcription", barcoded,
         "One bead barcode labels cDNA from every nucleus sharing that partition."),
        ("Amplify, shear, attach the 5′ adapter and sample index",
         Scene.duplex(list(final), label="MIRACL-seq library"),
         "This is the standard GemCode v2 molecular endpoint; heterotypic multiplets are removed computationally."),
    ))

final, primers = gemcode_v2_library()
SPEC = SimpleNamespace(
    TITLE="MIRACL-seq — droplet overloading for rare-cell RNA-seq",
    NOTES="01_miracl_seq.html",
    SOURCE='Defining source: <a href="https://doi.org/10.1016/j.cell.2020.08.003">Drokhlyansky et al., Cell (2020)</a>.',
    SUMMARY=("The view starts with recovered GemCode v2 cDNA after GEM reverse transcription. "
             "Earlier bead-primed synthesis provides the bead barcode and UMI. One bead "
             "barcode can label cDNA from several RAISIN nuclei in an overloaded droplet."),
    CAVEAT=("INFERRED — the catalog-linked CG00052 Rev D stages and CG000108 Rev A layouts "
            "illustrate the reported v2 kit handoff. The working revision, selected sample-index "
            "members and acquired read lengths remain unassigned."),
    FINAL_LIBRARY=final,
    SEQ_PRIMERS=primers,
    # The defining paper prints NextSeq 500 and Cell Ranger v2.0 for the droplet arm but
    # no acquired read configuration, so no cycle counts are declared here.
    READ_LENGTHS=None,
    FINAL_CAPTION="GemCode v2 3′ gene-expression library from overloaded RAISIN partitions.",
    SEQUENCING_INTRO="Compatible GemCode v2 primer positions for the displayed reference library.",
    SHOW_READ_CONTENT=False,
    READ_SPECS=(
        sp.read_spec("Read 1", "unassigned", "Compatible 16-base bead barcode and 10-base UMI", "extract"),
        sp.read_spec("Index 1 (i7)", "unassigned", "Compatible sample-index role; actual member unassigned",
                     "undetermined"),
        sp.read_spec("Read 2", "unassigned", "Compatible transcript-derived insert", "include"),
    ),
    READ_SPECS_NOTE=("The study reports NextSeq 500. The available record leaves actual mate cycles "
                     "and index acquisition unassigned. The read roles follow the GemCode v2 reference."),
    SEQUENCING_ENDING="",
    SEQUENCING_UNAVAILABLE="",
    workflow=miracl_workflow,
    oligos=lambda: (),
)

def _miracl_graph(spec):
    source = spec.SOURCE
    graph = ProtocolGraph(spec.TITLE, authority=source)
    particles = graph.input("raisin_particles", "unsorted RAISIN nuclei",
                            MaterialKind.BIOLOGICAL, state=raisin_particle(), primary=True)
    droplets = graph.input("overload_condition", "deliberately overloaded GemCode-v2 partition condition",
                           MaterialKind.CONDITION)
    occupied = graph.product("occupied_gems", "overloaded GEMs containing one bead and multiple RAISIN nuclei",
                             MaterialKind.MOLECULAR, state=MiraclLoading(2).partition())
    unresolved = graph.product("unresolved_gems", "empty or uninterpretable GEMs",
                               MaterialKind.WASTE)
    graph.react("partition", "Overload RAISIN nuclei into GemCode-v2 partitions",
                StepKind.PARTITION,
                ((particles, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)),
                (occupied, unresolved), changes_molecule=False)
    graph.discard(unresolved, "does not yield a usable gel-bead barcode partition")
    partial_r1 = Segment("partial Read 1 handle", il.TRUSEQ_READ1[-22:], "r1")
    bead_parts = [partial_r1, Segment("16-nt cell barcode", "B" * 16, "cbc", placeholder=True,
                                     feature=CELL_BARCODE),
                  Segment("10-nt UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
                  Segment("poly(dT)30", "T" * 30), Segment("V", "V", placeholder=True),
                  Segment("N", "N", placeholder=True)]
    bead_primer = graph.input("bead_primer", "v2 barcode/UMI oligo(dT) bead primer",
                              MaterialKind.OLIGO, state=Construct(bead_parts), inferred=True, source=V2_GUIDE)
    rtase = graph.input("reverse_transcriptase", "droplet reverse transcriptase",
                        MaterialKind.CATALYST)
    fragment_parts = [*bead_parts, Segment("transcript-derived insert", "X" * 36, placeholder=True)]
    first_parts = [*fragment_parts, Segment("terminal C tract", "CCC", inferred=True)]
    cdna = graph.product("barcoded_cdna", "representative partition-barcoded first strand",
                         MaterialKind.MOLECULAR, state=_scene("first strand", *first_parts), inferred=True)
    graph.react("reverse_transcribe", "Lyse in GEMs and perform barcoded reverse transcription",
                StepKind.REVERSE_TRANSCRIPTION,
                ((occupied, InputRole.TEMPLATE), (bead_primer, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (cdna,))
    switch_dna = rt.SMART_HANDLE + "ACAT"
    tso = graph.input("template_switch_oligo", "TSO PN-310354", MaterialKind.OLIGO,
                      state=Construct([Segment("TSO", switch_dna + "GGG")]),
                      inferred=True, source=V2_GUIDE)
    switched_parts = [*first_parts, Segment("copied TSO", revcomp(switch_dna), inferred=True)]
    switched = graph.product("switched_cdna", "representative switched first strand",
                             MaterialKind.MOLECULAR, state=_scene("switched strand", *switched_parts),
                             inferred=True)
    graph.react("template_switch", "INFERRED — copy the opposite handle during GEM-RT",
                StepKind.TEMPLATE_SWITCHING,
                ((cdna, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (switched,), source=V2_GUIDE)
    gem_recovery = graph.input("gem_recovery", "GEM break and post-GEM-RT recovery",
                               MaterialKind.CONDITION, source=V2_GUIDE)
    cleanup_source = "10x CG00052 Rev D, §2.1, matched PN-120237 kit reference; study revision unassigned"
    aqueous = graph.product("barcoded_aqueous", "Reference aqueous fraction from broken GEMs",
                            MaterialKind.MOLECULAR, state=switched.state)
    separated = graph.product("gem_oil", "Separated Recovery Agent and oil", MaterialKind.WASTE)
    graph.react("recover_cdna", "Recover the aqueous fraction from broken GEMs",
                StepKind.EXTRACTION,
                ((switched, InputRole.TEMPLATE), (gem_recovery, InputRole.CONDITION)),
                (aqueous, separated), changes_molecule=False, source=cleanup_source)
    graph.discard(separated, "Excluded oil-rich fraction in the guide; residual carryover may remain.")
    silane = graph.input("silane", "Reference MyOne Silane DNA cleanup beads",
                         MaterialKind.SELECTION, source=cleanup_source)
    recovered = graph.product("recovered_cdna", "Reference Silane eluate of barcoded first strands",
                              MaterialKind.MOLECULAR, state=aqueous.state,
                              chemical_state=Construct(switched_parts, name="Recovered switched cDNA"))
    depleted = graph.product("silane_washes", "Excluded bead workup fractions", MaterialKind.WASTE)
    graph.react("purify_gem_cdna", "INFERRED matched-kit workup — recover the first-strand DNA eluate",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
                (recovered, depleted), changes_molecule=False, source=cleanup_source)
    graph.discard(depleted, "Reference workup fractions with unassigned molecular composition.")
    graph.declare_reviewed_scope((silane.id, "purify_gem_cdna"), cleanup_source)
    recovered_strand = recovered.chemical_state
    cdna_f = graph.input("cdna_forward", "v2 cDNA forward primer", MaterialKind.OLIGO,
                         state=Construct([partial_r1]), inferred=True, source=V2_GUIDE)
    cdna_r = graph.input("cdna_reverse", "v2 cDNA reverse primer", MaterialKind.OLIGO,
                         state=Construct([Segment("cDNA reverse", switch_dna)]), inferred=True, source=V2_GUIDE)
    cdna_pol = graph.input("cdna_polymerase", "v2 cDNA amplification mix", MaterialKind.CATALYST)
    first_extension = PrimerExtension(
        recovered_strand, cdna_r.state, len(switch_dna),
        statement="CG000108 Rev A step 2.2 prints the reverse primer and its "
                  "fully complementary copied TSO on the recovered first strand.")
    copied = first_extension.product("Selected reverse-primer first copy")
    expected_copy = Construct(complement_segments(list(recovered_strand)))
    if not first_extension.matches_reference(copied, expected_copy):
        raise ValueError("the displayed duplex must preserve the first copy and its identifiers")
    additive = graph.input("cdna_additive", "v2 cDNA Additive (PN-220067)",
                           MaterialKind.CONDITION, source=V2_GUIDE)
    cdna_reagents = (
        (cdna_f, InputRole.STRUCTURAL), (cdna_r, InputRole.STRUCTURAL),
        (cdna_pol, InputRole.CATALYST), (additive, InputRole.CONDITION),
    )
    paired_view = Scene()
    paired_view.strand("recovered template", list(recovered_strand))
    paired_view.anneal("first reverse-primer copy", list(copied), to="recovered template",
                       pair=("cDNA reverse", "copied TSO"),
                       unpaired=tuple(part.name for part in copied if part.placeholder))
    paired = graph.product(
        "paired_cdna", "Representative cDNA duplex when the first copy reaches the bead-derived end",
        MaterialKind.MOLECULAR, state=paired_view, chemical_state=copied, inferred=True)
    graph.react("first_cdna_copy", "INFERRED — make the first copy within cDNA amplification",
                StepKind.EXTENSION,
                ((recovered, InputRole.TEMPLATE), *cdna_reagents), (paired,), geometry=first_extension,
                source=V2_GUIDE)
    geometry = PCRGeometry.exact(
        paired.chemical_state, PCRPrimer("v2 reverse", cdna_r.state.top(), len(cdna_r.state)),
        PCRPrimer("v2 forward", cdna_f.state.top(), len(cdna_f.state)),
        statement="Both primer footprints on the representative duplex whose first copy "
                  "reached the bead-derived end. Occupancy of the study's cDNA pool remains open.")
    amplified_copy = pcr_product(
        geometry, cdna_r.state, cdna_f.state, name="Representative paired cDNA amplicon",
        whole_placeholders=True)
    bead_oriented = Construct(complement_segments(amplified_copy.segments),
                             name="Representative bead-oriented cDNA amplicon")
    if not PrimerExtension.matches_reference(bead_oriented, recovered_strand):
        raise ValueError("The derived v2 PCR product must retain the bead barcode and UMI")
    amplified = graph.product("amplified_cdna", "Representative duplex after cDNA amplification",
                              MaterialKind.MOLECULAR,
                              state=Scene.duplex(switched_parts, label="Amplified barcoded cDNA"),
                              chemical_state=bead_oriented, inferred=True)
    graph.react("amplify_cdna", "INFERRED — amplify the representative full-length barcoded duplex",
                StepKind.PCR,
                ((paired, InputRole.TEMPLATE), *cdna_reagents),
                (amplified,), geometry=geometry, source=V2_GUIDE)
    end_mix = graph.input("end_prep_mix", "v2 Fragmentation Mix with enzyme blend and buffer",
                          MaterialKind.CATALYST, source=V2_GUIDE)
    prepared_state = dA_tailed_scene(
        EndPreparedDuplex(Construct(fragment_parts), five_prime_phosphate=False, overhang_inferred=True),
        label="End-prepared fragment retaining bead identifiers")
    tailed = graph.product("tailed_cdna", "representative end-prepared fragment",
                           MaterialKind.MOLECULAR, state=prepared_state, inferred=True)
    graph.react("prepare_ends", "INFERRED — fragment, end-repair and dA-tail in one reaction",
                StepKind.FRAGMENTATION,
                ((amplified, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (tailed,), source=V2_GUIDE)
    beads = graph.input("size_selection_beads", "guide double-sided SPRIselect size selection",
                        MaterialKind.SELECTION, source=V2_GUIDE)
    selected = graph.product("selected_cdna", "size-selected ligation substrate", MaterialKind.MOLECULAR,
                             state=tailed.state)
    rejected = graph.product("size_selection_rejects", "fragment classes outside the guide selection",
                             MaterialKind.WASTE)
    graph.react("select_cdna", "Size-select end-prepared fragments", StepKind.SELECTION,
                ((tailed, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (selected, rejected), changes_molecule=False, source=V2_GUIDE)
    graph.discard(rejected, "Excluded by the reference SPRIselect workflow.")
    ligation = v2_adapter_geometry(selected.state)
    adapter = graph.input("read2_adapter", "v2 Read 2 adapter PN-220026",
                          MaterialKind.ADAPTER, state=ligation.scenes[0], inferred=True, source=V2_GUIDE)
    ligase = graph.input("adapter_ligase", "v2 ligation mix", MaterialKind.CATALYST)
    ready = Scene()
    dA = prepared_state.strands["top"].segs[-1]
    adapter_arm = Segment("Read 2 adapter", il.INDEX1_PRIMER, "r2")
    ready.strand("barcode-bearing strand", [*fragment_parts, dA, adapter_arm],
                 label="Representative adaptor-ligated barcode-bearing strand")
    ready.junction("barcode-bearing strand", dA.name, adapter_arm.name, "reported ligation junction")
    ligated = graph.product("adapter_ligated", "representative adapter-ligated cDNA before indexing",
                            MaterialKind.MOLECULAR, state=ready, inferred=True)
    graph.react("ligate_read2", "INFERRED — ligate the dT Read 2 adaptor to dA-tailed cDNA",
                StepKind.LIGATION, ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)),
                (ligated,), geometry=ligation, source=V2_GUIDE)
    cleanup_source = "10x CG00052 Rev D, Step 3.4, Post Ligation Cleanup — SPRIselect"
    post_ligation_beads = graph.input("post_ligation_beads", "post-ligation SPRIselect",
                                      MaterialKind.SELECTION, source=cleanup_source)
    recovered = graph.product("recovered_ligated_cdna", "post-ligation SPRIselect eluate",
                              MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    cleanup_waste = graph.product("post_ligation_cleanup_waste", "discarded supernatant and washes",
                                  MaterialKind.WASTE)
    graph.react("recover_ligated_cdna", "INFERRED — recover post-ligation SPRIselect eluate",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE),
                                   (post_ligation_beads, InputRole.SELECTION)),
                (recovered, cleanup_waste), changes_molecule=False, source=cleanup_source)
    graph.discard(cleanup_waste, "The guide recovers the bead eluate for sample-index PCR.")
    graph.declare_reviewed_scope(("post_ligation_beads", "recover_ligated_cdna"), cleanup_source)
    index_source = "10x CG00052 Rev D, Step 3.5, and CG000108 Rev A Fig. 4, Sample Index PCR"
    si_forward = Construct([
        Segment("P5 region", il.P5[:20], inferred=True),
        Segment("PN-220111 remaining bases", "GATCTACACTCTTTCCCTACACGACGCTC", inferred=True),
    ], name="Guide PN-220111 SI-PCR primer")
    read2_contact = il.TRUSEQ_READ2[:21]
    si_reverse = Construct([
        Segment("P7 region", il.P7, inferred=True),
        Segment("Sample index (member unassigned)", "N" * 8, placeholder=True,
                inferred=True, feature=SAMPLE_INDEX),
        Segment("Read 2 contact", read2_contact, inferred=True),
    ], name="Guide PN-220103 sample-index primer class")
    si_primer = graph.input("si_primer_stock", "Guide SI-PCR Primer PN 220111",
                            MaterialKind.OLIGO, state=si_forward, inferred=True, source=index_source)
    amplification_mix = graph.input("index_amplification_stock", "Guide Amplification Master Mix",
                                    MaterialKind.MOLECULAR, source=index_source)
    water = graph.input("index_water", "Guide nuclease-free water",
                        MaterialKind.CONDITION, source=index_source)
    prepared_mix = graph.product("index_prepared_mix", "Guide 60 µL Sample Index PCR Mix",
                                 MaterialKind.MOLECULAR, inferred=True)
    graph.react("prepare_index_mix", "INFERRED — prepare Sample Index PCR Mix",
                StepKind.GENERIC, ((amplification_mix, InputRole.TEMPLATE),
                                   (si_primer, InputRole.STRUCTURAL),
                                   (water, InputRole.CONDITION)), (prepared_mix,),
                changes_molecule=False, source=index_source)
    forward = graph.product("library_forward", "SI-PCR forward-primer contribution",
                            MaterialKind.OLIGO, state=si_primer.state, inferred=True)
    reverse = graph.input("library_reverse", "Separately added sample-index primer; study member open",
                          MaterialKind.OLIGO, state=si_reverse, inferred=True, source=index_source)
    polymerase = graph.product("library_polymerase", "Polymerase contribution in the prepared mix",
                               MaterialKind.CATALYST, inferred=True)
    mix_components = graph.product("index_mix_components", "Other components of the prepared mix",
                                   MaterialKind.MOLECULAR, inferred=True)
    graph.react("index_mix_inventory", "Identify co-present Sample Index PCR Mix components",
                StepKind.GENERIC, ((prepared_mix, InputRole.TEMPLATE),),
                (forward, polymerase, mix_components), changes_molecule=False,
                source=index_source)
    graph.declare_reviewed_scope(("si_primer_stock", "index_amplification_stock", "index_water",
                                  "prepare_index_mix", "index_mix_inventory"), index_source)
    library = graph.product("library_library", "MIRACL-seq GemCode-v2 sequencing library",
                            MaterialKind.LIBRARY, state=spec.FINAL_LIBRARY)
    graph.react("library_pcr", "Sample-index PCR adds P5, P7 and the i7 sample index", StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (mix_components, InputRole.STRUCTURAL)),
                (library,), source=index_source, geometry=StrandPCRGeometry(
                    recovered.state,
                    (PCRStrandContact("barcode-bearing strand", reverse.id, si_reverse, len(read2_contact)),),
                    "CG000108 Rev A Fig. 4 gives the PN-220103 3′ arm, which lands on "
                    "the retained ligated Read 2 adapter. The opposite founder contact "
                    "and the study-specific index member remain open."))
    qc_source = "10x CG00052 Rev D, §§3.7–3.8, post-library QC and quantification"
    retained = graph.product("retained_library", "Library stock retained outside QC",
                             MaterialKind.LIBRARY, state=library.state, inferred=True)
    sizing = graph.product("library_size_aliquot", "Separate library sizing aliquot",
                           MaterialKind.QC, state=library.state, inferred=True)
    quant = graph.product("library_quant_aliquot", "Separate library quantification aliquot",
                          MaterialKind.QC, state=library.state, inferred=True)
    graph.react("allocate_library_qc", "INFERRED — reserve separate sizing and qPCR aliquots",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, sizing, quant),
                changes_molecule=False, source=qc_source)
    size_instrument = graph.input("size_instrument", "Bioanalyzer or TapeStation in the guide",
                                  MaterialKind.CONDITION, source=qc_source)
    size_result = graph.product("library_size_result", "Measured mean fragment size",
                                MaterialKind.CONDITION, inferred=True)
    sizing_used = graph.product("assayed_size_aliquot", "Consumed sizing aliquot", MaterialKind.QC)
    graph.react("measure_library_size", "INFERRED — measure the library size distribution",
                StepKind.GENERIC, ((sizing, InputRole.TEMPLATE), (size_instrument, InputRole.CONDITION)),
                (sizing_used, size_result), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(sizing_used.id, Disposition.QC, "Qualitative size assay."))
    quant_forward = graph.input("quant_forward", "Guide-reference qPCR forward-primer role",
                                MaterialKind.OLIGO, source=qc_source)
    quant_reverse = graph.input("quant_reverse", "Guide-reference qPCR reverse-primer role",
                                MaterialKind.OLIGO, source=qc_source)
    quant_polymerase = graph.input("quant_polymerase", "Guide-reference qPCR catalyst",
                                   MaterialKind.CATALYST, source=qc_source)
    quant_used = graph.product("assayed_quant_aliquot", "Spent library qPCR sample", MaterialKind.QC)
    graph.react("quantify_library", "INFERRED — quantify a separate library aliquot by qPCR",
                StepKind.PCR, ((quant, InputRole.TEMPLATE), (size_result, InputRole.CONDITION),
                               (quant_forward, InputRole.STRUCTURAL),
                               (quant_reverse, InputRole.STRUCTURAL),
                               (quant_polymerase, InputRole.CATALYST)), (quant_used,),
                geometry=PCRGeometry.unavailable(
                    quant.state, reason="The guide gives the library quantification workflow. "
                    "The experiment's actual analytical oligo stock and binding sites are open."),
                source=qc_source)
    graph.mark_terminal(Terminal(quant_used.id, Disposition.QC, "Guide-reference quantification."))
    graph.declare_reviewed_scope(("allocate_library_qc", size_instrument.id, "measure_library_size",
                                  quant_forward.id, quant_reverse.id, quant_polymerase.id,
                                  "quantify_library", retained.id), qc_source)
    graph.sequence(retained, SequencingPlan(library=spec.FINAL_LIBRARY, primers=tuple(spec.SEQ_PRIMERS)))
    reviewed = ["raisin_particles", "overload_condition", "partition", "bead_primer",
                "reverse_transcriptase", "reverse_transcribe", "template_switch_oligo", "template_switch",
                "gem_recovery", "recover_cdna", "cdna_forward", "cdna_reverse", "cdna_polymerase",
                "cdna_additive", "first_cdna_copy", "amplify_cdna", "end_prep_mix", "prepare_ends",
                "size_selection_beads", "select_cdna", "read2_adapter", "adapter_ligase", "ligate_read2",
                "library_forward", "library_reverse", "library_polymerase", "library_pcr",
                "library_library"]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()

def protocol_graph():
    return _miracl_graph(SPEC)

SPEC.protocol_graph = protocol_graph
