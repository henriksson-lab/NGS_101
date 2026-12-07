"""sf4sU-Seq source definition and size-selection route."""
from types import SimpleNamespace
import illumina as il
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PrimerExtension
import seqprimers as sp
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, Disposition, Highlight, SourceClaim, SourceDiscrepancy, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import Drawing, molecule, role

# Supplementary Methods, "Kits and Reagents", identifies E7300S. The official
# NEB E7300 manual v9.0_07/25 prints these molecules on page 16.
# Study-specific index/revision assignment remains an open source question.
KIT_SOURCE = "NEBNext Small RNA Library Prep Kit E7300S; NEB manual v9.0_07/25, p. 16"
ADAPTER_3P = "AGATCGGAAGAGCACACGTCT"      # 5′-rApp…-NH2-3′
ADAPTER_5P = "GUUCAGAGUUCUACAGUCCGACGAUC"  # RNA, 5′→3′
RT_PRIMER = "AGACGTGTGCTCTTCCGATCT"
PCR_FORWARD = "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA"
PCR_REVERSE_5P = "CAAGCAGAAGACGGCATACGAGAT"
PCR_REVERSE_3P = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"


def kit_oligos():
    return (
        "NEBNext E7300 3′ SR adapter — 5′-rApp" + ADAPTER_3P + "-NH2-3′",
        "NEBNext E7300 5′ SR adapter — 5′-" + "".join("r" + base for base in ADAPTER_5P) + "-3′",
        "NEBNext E7300 SR RT primer — 5′-" + RT_PRIMER + "-3′",
        "NEBNext E7300 SR PCR primer — 5′-" + PCR_FORWARD[:-1] + "*" + PCR_FORWARD[-1] + "-3′",
        "NEBNext E7300 index PCR primer family — 5′-" + PCR_REVERSE_5P +
        "[six-base index]" + PCR_REVERSE_3P[:-1] + "*" + PCR_REVERSE_3P[-1] +
        "-3′; study-specific index/revision assignment remains open",
    )

DEPOSITED_READ_LENGTH = 75

DEFINITION = SimpleNamespace(
    title="sf4sU-Seq — size-fractionated 4sU sequencing", doi="10.1093/nar/gkag652",
    citation="Gerlevik et al., Nucleic Acids Research (2026)", notes="01_sf4su_seq.html",
    summary="Intact thio-labelled RNA is affinity-enriched, size-selected by denaturing gel and dialysis, decapped, and processed with the source-named small-RNA kit.",
    endpoint=f"For deposited HEK293 library GSM5452295 (SRX11439177), original SRA metadata declares SINGLE on NextSeq 500; all four archived lane runs contain {DEPOSITED_READ_LENGTH}-base R1 reads. Instrument cycles and index acquisition remain unassigned. Alignment endpoints are computed from the reads with bedtools -5 and -3.")
FINAL_LIBRARY = Construct([role("unassembled small-RNA-library end"), role("size-selected RNA-derived cDNA"),
                           role("unassembled opposite library end")], name="sf4sU library roles")
SPEC = SimpleNamespace(TITLE=DEFINITION.title, NOTES=DEFINITION.notes,
    SOURCE='<a href="https://doi.org/10.1093/nar/gkag652">Gerlevik et al., NAR (2026)</a>; original Supplementary Methods and NEB E7300 manual Version9.0_07/25.',
    SUMMARY=DEFINITION.summary, FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=(), READ_LENGTHS=None,
    FINAL_CAPTION="Source-established library roles; the kit-guide oligos below are version-qualified, not an assigned study index or complete final assembly.",
    SEQUENCING_INTRO="", SEQUENCING_ENDING=DEFINITION.endpoint,
    SEQUENCING_UNAVAILABLE="Exact index member, technical/index-cycle acquisition and complete primer geometry remain open model questions; the represented deposited genomic read length is known.",
    READ_SPECS=(
        sp.read_spec("Read 1", f"{DEPOSITED_READ_LENGTH} bases deposited",
                     "Size-selected RNA-derived cDNA. Alignment locates the RNA endpoints.",
                     "include"),
    ),
    READ_SPECS_NOTE=("GSM5452295 has a single deposited read. Instrument cycles, "
                     "index acquisition and exact primer placement remain unassigned."),
    oligos=kit_oligos,
    CAVEAT="The 2026 supplement names E7300S. The available official manual is Version9.0_07/25; its positive adapter/primer family is shown without claiming verified study revision or index member. This is an INFERRED study mapping of a source-positive dated kit reference, not proof that every enriched RNA has compatible ends or is recovered. The sf4sU branch does not inherit SNU bPAP/QuantSeq or TT sonication/directional-library choices. Intact label-containing RNA may contain pre-existing sequence; capture does not establish that every base was synthesized during the pulse.")


def rna_pool(mark):
    sc = Scene()
    sc.strand("label_containing", [role("RNA flank"), role(mark), role("RNA flank after incorporated site")], label="RNA with pulse-incorporated 4sU")
    sc.strand("unlabelled", [role("RNA without pulse-installed label")], label="RNA without pulse-installed label")
    sc.note("label_containing", "A label-containing molecule can include pre-existing RNA sequence; no whole-transcript age or complete incorporation is asserted.")
    return sc


def _recover(graph, prefix, template, condition_name, *, label="recovered RNA fraction"):

    condition = graph.input(prefix + "_condition", condition_name, MaterialKind.CONDITION)
    recovered = graph.product(prefix + "_rna", label, MaterialKind.MOLECULAR, state=template.state)
    removed = graph.product(prefix + "_removed", "RNA recovery removed fraction", MaterialKind.WASTE)
    graph.react(prefix, condition_name, StepKind.EXTRACTION,
                ((template, InputRole.TEMPLATE), (condition, InputRole.CONDITION)), (recovered, removed))
    graph.discard(removed, "is separated from recovered RNA during source purification")
    return recovered


def blocked_adapter_scene(*, inferred=True):
    sc = Scene()
    sc.strand("free_adapter", [Segment("3′ adapter", ADAPTER_3P, inferred=inferred)], label="free 3′ adapter", mod5="rApp", mod3="NH2")
    sc.anneal("rt_primer", [Segment("RT primer", RT_PRIMER, inferred=inferred)], to="free_adapter", pair=("RT primer", "3′ adapter"), label="SR RT primer")
    return sc


def primed_rna_scene(rna: Construct):
    scene = Scene()
    scene.strand("ligated RNA", list(rna), mod3="NH2", label=rna.name)
    scene.anneal("bound primer", [Segment("SR RT primer", RT_PRIMER, inferred=True)],
                 to="ligated RNA", pair=("SR RT primer", "3-prime SR adapter"))
    return scene


def _rna_ligation_geometry(adapter: str, substrate: Construct, *,
                           adapter_end: str, substrate_end: str,
                           statement: str, inferred: bool = True) -> AdapterLigationGeometry:
    scene = Scene()
    scene.strand("substrate", list(substrate), label="selected 4sU RNA")
    scene.strand("adapter", [Segment("kit adapter", adapter, inferred=inferred)],
                 label="NEBNext E7300 adapter",
                 mod5="rApp" if adapter_end == "5-prime" else "",
                 mod3="NH2" if adapter_end == "5-prime" else "")
    scene.ligation_end("substrate", substrate_end, kind="single-strand",
                       polarity="3-prime" if adapter_end == "5-prime" else "5-prime",
                       owner="substrate")
    scene.ligation_end("adapter", "kit adapter", kind="single-strand",
                       polarity=adapter_end, owner="adapter")
    return AdapterLigationGeometry.known("single-strand", scene, statement=statement)


def protocol_graph():
    source = f"{DEFINITION.citation}; doi:{DEFINITION.doi}"
    graph = ProtocolGraph(DEFINITION.title, authority=source)
    cells = graph.input(
        "cells", "HEK293 cells during the 4sU pulse (deposited readout GSM5452295)", MaterialKind.BIOLOGICAL,
        state=molecule("living cells", (role("RNA synthesis during pulse"),)),
        primary=True)
    four_su = graph.input("four_su", "Culture medium with 4-thiouridine",
                          MaterialKind.CONDITION)
    polymerase = graph.input("cellular_rna_polymerase", "cellular RNA polymerases",
                             MaterialKind.CATALYST)
    labelled = graph.product("labelled_rna", "Pulsed HEK293 cells containing labelled and unlabelled RNA",
                             MaterialKind.BIOLOGICAL, state=rna_pool("representative pulse-incorporated 4sU"))
    graph.react("pulse_label", "Pulse-label newly synthesized RNA with 4sU",
                StepKind.TRANSCRIPTION,
                ((cells, InputRole.TEMPLATE), (four_su, InputRole.CONDITION),
                 (polymerase, InputRole.CATALYST)), (labelled,))
    reviewed = ["cells", "four_su", "cellular_rna_polymerase", "pulse_label"]

    extracted = _recover(graph, "extract_total_rna", labelled, "QIAzol/chloroform extraction and isopropanol precipitation, without SNU sonication")
    reviewed.extend(("extract_total_rna", "extract_total_rna_condition"))
    biotin = graph.input("thiol_biotin", "EZ-link HPDP-Biotin",
                         MaterialKind.MOLECULAR)
    condition = graph.input("biotinylation_condition", "HPDP-biotinylation in dimethylformamide",
                            MaterialKind.CONDITION)
    biotinylated = graph.product("biotinylated_rna", "biotinylated 4sU RNA",
                                MaterialKind.MOLECULAR, state=rna_pool("4sU conjugated to biotin through the reducible HPDP linkage"))
    graph.react("biotinylate", "Thiol-biotinylate incorporated 4sU",
                StepKind.CHEMICAL_CONVERSION,
                ((extracted, InputRole.TEMPLATE), (biotin, InputRole.STRUCTURAL),
                 (condition, InputRole.CONDITION)), (biotinylated,))
    cleaned_biotin = _recover(graph, "biotin_cleanup", biotinylated, "Phase-Lock/chloroform cleanup and isopropanol precipitation")
    reviewed.extend(("biotin_cleanup", "biotin_cleanup_condition"))
    streptavidin = graph.input("streptavidin", "µMACS streptavidin RNA-capture reagent",
                              MaterialKind.SELECTION)
    enriched = graph.product("enriched_rna", "streptavidin-bound label-containing RNA",
                             MaterialKind.MOLECULAR, state=molecule("bound RNA", (role("RNA retained through biotin-streptavidin binding"),)))
    unlabelled = graph.product("unlabelled_rna", "unbound capture/wash fraction",
                               MaterialKind.WASTE)
    graph.react("enrich", "Affinity-purify biotinylated 4sU RNA",
                StepKind.AFFINITY_CAPTURE,
                ((cleaned_biotin, InputRole.TEMPLATE),
                 (streptavidin, InputRole.SELECTION)), (enriched, unlabelled))
    graph.discard(unlabelled, "is removed during source binding and washes; no perfect biochemical separation is claimed")
    reviewed.extend(("thiol_biotin", "biotinylation_condition", "biotinylate",
                     "streptavidin", "enrich"))

    release_source = "Published sf4sU-Seq Supplementary Methods pp. 18–19 and 22."
    dtt = graph.input("dtt", "DTT reductive elution", MaterialKind.CONDITION,
                      source=release_source)
    released_state = molecule("released RNA", (role("RNA containing incorporated 4sU sites"),))
    first = graph.product("first_capture_eluate", "RNA released in the first DTT eluate",
                          MaterialKind.MOLECULAR, state=released_state)
    support = graph.product("capture_support_after_first", "Column retained for the second elution",
                            MaterialKind.MOLECULAR, state=enriched.state)
    graph.react("first_release", "Collect the first reductive RNA eluate",
                StepKind.CHEMICAL_CONVERSION, ((enriched, InputRole.TEMPLATE),
                                               (dtt, InputRole.CONDITION)), (first, support),
                source=release_source)
    second = graph.product("second_capture_eluate", "RNA released in the second DTT eluate",
                           MaterialKind.MOLECULAR, state=released_state)
    beads_removed = graph.product("capture_beads_removed", "Support separated from both eluates",
                                  MaterialKind.WASTE)
    graph.react("release", "Collect the second reductive RNA eluate from the same column",
                StepKind.CHEMICAL_CONVERSION, ((support, InputRole.TEMPLATE),
                                               (dtt, InputRole.CONDITION)), (second, beads_removed),
                source=release_source)
    graph.discard(beads_removed, "Separated from the collected DTT eluates.")
    released = graph.product("released_rna", "Collected label-containing RNA eluates",
                             MaterialKind.MOLECULAR, state=released_state)
    graph.react("collect_capture_eluates", "Collect both eluates for immediate RNA purification",
                StepKind.POOL, ((first, InputRole.TEMPLATE), (second, InputRole.TEMPLATE)),
                (released,), changes_molecule=False, source=release_source)
    recovered = _recover(graph, "post_capture", released, "miRNeasy column binding/washes before on-column DNase", label="column-bound RNA")
    dnase = graph.input("capture_dnase_enzyme", "on-column DNase I in source miRNeasy recovery", MaterialKind.CATALYST)
    cleaned = graph.product("cleaned_thio_rna", "DNA-digested recovered thio-RNA", MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("capture_dnase", "Digest DNA on the source recovery column", StepKind.DIGESTION,
                ((recovered, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (cleaned,))
    reviewed.extend(("dtt", "first_release", "release", "collect_capture_eluates", "post_capture", "post_capture_condition", "capture_dnase", "capture_dnase_enzyme"))
    cleaned = _recover(graph, "column_elution", cleaned, "Elute RNA after miRNeasy on-column DNA digestion")
    reviewed.extend(("column_elution", "column_elution_condition"))

    size_rule = graph.input("size_selection", "source 3.5% TBE-urea gel small-RNA selection",
                            MaterialKind.SELECTION)
    selected_rna = Construct((Segment("selected short RNA", "[size-selected 4sU RNA]",
                                      placeholder=True),), name="size-selected 4sU RNA")
    selected = graph.product("selected_rna", "gel-selected short enriched 4sU RNA",
                             MaterialKind.MOLECULAR, state=cleaned.state,
                             chemical_state=selected_rna)
    rejected = graph.product("rejected_sizes", "enriched RNA outside the selected size",
                             MaterialKind.WASTE)
    graph.react("select_size", "Gel-select short thio-labelled RNA",
                StepKind.SELECTION,
                ((cleaned, InputRole.TEMPLATE), (size_rule, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "falls outside the size-resolved endpoint population")
    reviewed.extend(("size_selection", "select_size"))

    gel_recovered = _recover(graph, "gel_recovery", selected, "Dialyse RNA from excised gel and precipitate with isopropanol")
    reviewed.extend(("gel_recovery", "gel_recovery_condition"))
    gel_qc_source = "Published sf4sU-Seq Supplementary Methods p. 22."
    qc_rna = graph.product("size_selected_qc", "Bioanalyzer RNA Pico QC material",
                           MaterialKind.QC, state=gel_recovered.state)
    retained_rna = graph.product("size_selected_retained", "Size-selected RNA retained for decapping",
                                 MaterialKind.MOLECULAR, state=gel_recovered.state)
    graph.react("allocate_size_qc", "Check RNA quality and size distribution on an RNA Pico chip",
                StepKind.SPLIT, ((gel_recovered, InputRole.TEMPLATE),), (retained_rna, qc_rna),
                changes_molecule=False, source=gel_qc_source)
    graph.mark_terminal(Terminal(qc_rna.id, Disposition.QC, "Source assay amount is unassigned."))
    reviewed.append("allocate_size_qc")
    rpph = graph.input("rpph", "RNA 5-prime pyrophosphohydrolase", MaterialKind.CATALYST)
    decapped = graph.product("decapped_rna", "RppH-treated short-RNA pool; compatible 5′-phosphate class represented",
                            MaterialKind.MOLECULAR, state=selected_rna, chemical_state=selected_rna)
    graph.react("decap", "Remove the RNA 5-prime cap with RppH", StepKind.DEPHOSPHORYLATION,
                ((retained_rna, InputRole.TEMPLATE), (rpph, InputRole.CATALYST)), (decapped,))
    reviewed.extend(("rpph", "decap"))

    decap_stop = graph.input("decap_stop", "EDTA and heat inactivation after RppH", MaterialKind.CONDITION)
    stopped = graph.product("stopped_decap", "stopped decapping reaction", MaterialKind.MOLECULAR, state=selected_rna)
    graph.react("stop_decap", "Stop RppH with EDTA and heat", StepKind.QUENCHING,
                ((decapped, InputRole.TEMPLATE), (decap_stop, InputRole.CONDITION)), (stopped,))
    ready = _recover(graph, "decap_recovery", stopped, "Isopropanol recovery after decapping")
    reviewed.extend(("decap_stop", "stop_decap", "decap_recovery", "decap_recovery_condition"))
    adapter3 = graph.input("adapter_3p", "NEBNext E7300 preadenylated, 3-prime-blocked SR adapter",
                           MaterialKind.ADAPTER,
                           state=Construct((Segment("3-prime SR adapter", ADAPTER_3P, inferred=True),)),
                           source=KIT_SOURCE, inferred=True)
    ligase3 = graph.input("ligase_3p", "NEBNext 3-prime RNA-adapter ligase",
                          MaterialKind.CATALYST)
    three_prime = Construct((*selected_rna, Segment("3-prime SR adapter", ADAPTER_3P, inferred=True)),
                            name="3-prime-adapter-ligated short RNA")
    sealed3 = Scene()
    sealed3.strand("ligated RNA", list(three_prime), mod3="NH2",
                   label="INFERRED — selected RNA carrying the reference SR adapter")
    sealed3.junction("ligated RNA", three_prime.segments[-2].name, three_prime.segments[-1].name,
                     "RNA–SR adapter bond")
    three_ligated = graph.product("three_prime_ligated", "3-prime-adapter-ligated RNA",
                                  MaterialKind.MOLECULAR, state=sealed3, chemical_state=three_prime)
    geometry3 = _rna_ligation_geometry(
        adapter3.state.top(), ready.state, adapter_end="5-prime", substrate_end="selected short RNA",
        statement=("NEB E7300 manual p. 16 prints the 5′-rApp and 3′-NH2 adapter; "
                   "its activated 5′ end joins compatible RNA 3′-OH; this does not establish recovery or compatibility of every source RNA."))
    free3 = graph.product("free_adapter3", "excess unligated 3′ adapter", MaterialKind.MOLECULAR,
                          state=Construct([Segment("free 3′ adapter", ADAPTER_3P, inferred=True)]), source=KIT_SOURCE, inferred=True)
    graph.react("ligate_3p", "INFERRED kit reference — ligate compatible 3′-OH RNA to the 3′ SR adapter",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
                 (ligase3, InputRole.CATALYST)), (three_ligated, free3), geometry=geometry3)
    reviewed.extend(("adapter_3p", "ligase_3p", "ligate_3p"))

    rt_primer = graph.input("library_rt_primer", "NEBNext E7300 SR RT primer",
                            MaterialKind.OLIGO,
                            state=Construct((Segment("SR RT primer", RT_PRIMER, inferred=True),)),
                            source=KIT_SOURCE, inferred=True)
    blocked = graph.product("blocked_adapter3", "RT-primer-blocked free 3′ adapter duplex", MaterialKind.MOLECULAR,
                            state=blocked_adapter_scene(), source=KIT_SOURCE, inferred=True)
    primed = graph.product("primed_rna_3p", "RNA-linked adapter class after RT-primer annealing",
                           MaterialKind.MOLECULAR, state=primed_rna_scene(three_prime),
                           chemical_state=three_prime)
    retained_primer = graph.product("retained_rt_primer", "Co-present RT primer from the annealing addition",
                                    MaterialKind.OLIGO, state=rt_primer.state)
    graph.react("block_adapter", "INFERRED kit reference — anneal RT primer in the 3′ ligation mixture",
                StepKind.HYBRIDIZATION,
                ((three_ligated, InputRole.TEMPLATE), (free3, InputRole.TEMPLATE),
                 (rt_primer, InputRole.STRUCTURAL)),
                (primed, blocked, retained_primer))
    reviewed.extend(("block_adapter", "blocked_adapter3"))

    adapter5 = graph.input("adapter_5p", "NEBNext E7300 5-prime RNA SR adapter",
                           MaterialKind.ADAPTER,
                           state=Construct((Segment("5-prime SR adapter", ADAPTER_5P, inferred=True),)),
                           source=KIT_SOURCE, inferred=True)
    ligase5 = graph.input("ligase_5p", "NEBNext 5-prime RNA-adapter ligase",
                          MaterialKind.CATALYST)
    doubly_adapted = Construct((Segment("5-prime SR adapter", ADAPTER_5P, inferred=True),
                               *selected_rna, Segment("3-prime SR adapter", ADAPTER_3P, inferred=True)),
                              name="doubly-adapter-ligated short RNA")
    adapted_view = primed_rna_scene(doubly_adapted)
    ligated = graph.product(
        "library_adapter_product", "Doubly adapted RNA and co-present blocked free adapter",
        MaterialKind.MOLECULAR, chemical_state=doubly_adapted,
        state=Drawing(tuple(adapted_view.rows() + blocked.state.rows())))
    geometry5 = _rna_ligation_geometry(
        adapter5.state.top(), primed.chemical_state, adapter_end="3-prime", substrate_end="selected short RNA",
        statement=("NEB E7300 manual p. 16 prints the 5′ RNA adapter; "
                   "its 3′ end joins compatible monophosphorylated RNA 5′ ends; total recovery is not asserted."))
    graph.react("ligate_5p", "INFERRED kit reference — ligate the 5′ adapter to compatible 5′-phosphate RNA",
                StepKind.LIGATION,
                ((primed, InputRole.TEMPLATE), (blocked, InputRole.TEMPLATE),
                 (adapter5, InputRole.STRUCTURAL),
                 (ligase5, InputRole.CATALYST)), (ligated,), geometry=geometry5)
    reviewed.extend(("adapter_5p", "ligase_5p", "ligate_5p"))

    rt = graph.input("library_reverse_transcriptase", "reverse transcriptase",
                     MaterialKind.CATALYST)
    rt_geometry = PrimerExtension(
        doubly_adapted, rt_primer.state, len(RT_PRIMER), template_mod3="NH2",
        statement="NEB E7300 guide pp. 9 and 16: the SR RT primer pairs to the full 3′ adapter.")
    cdna_reference = rt_geometry.product("SR RT primer-derived first-strand cDNA")
    cdna_scene = Scene()
    cdna_scene.strand("cdna", list(cdna_reference), label=cdna_reference.name)
    cdna = graph.product("library_cdna", "Adapter-primed first-strand cDNA with co-present reaction material",
                         MaterialKind.MOLECULAR, state=cdna_scene,
                         chemical_state=cdna_reference, inferred=True)
    graph.react("library_rt", "INFERRED kit reference — reverse-transcribe doubly-adapted RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((ligated, InputRole.TEMPLATE), (retained_primer, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna,))
    graph.annotate(DetailView("library_rt", "INFERRED kit reference — RT primer binding",
                              "The SR RT primer covers the 3′ adapter and copies toward the RNA 5′ end.",
                              state=rt_geometry.rows()))
    reviewed.extend(("library_rt_primer", "library_reverse_transcriptase", "library_rt"))

    forward = graph.input("library_pcr_forward", "NEBNext E7300 SR PCR primer",
                          MaterialKind.OLIGO,
                          state=Construct((Segment("SR PCR primer", PCR_FORWARD, inferred=True),)),
                          source=KIT_SOURCE, inferred=True)
    reverse = graph.input("library_pcr_reverse", "NEBNext E7300 indexed PCR primer family",
                          MaterialKind.OLIGO,
                          state=Construct((Segment("P7 and index landing", PCR_REVERSE_5P, inferred=True),
                                           Segment("unassigned six-base index of this manual family", "N" * 6,
                                                   placeholder=True, inferred=True, feature=feature("e7300_family_index", "sample_index", "unknown")),
                                           Segment("SR reverse annealing arm", PCR_REVERSE_3P, inferred=True))),
                          source=KIT_SOURCE, inferred=True)
    pcr_mix = graph.input("library_pcr_mix", "Guide LongAmp Taq 2× Master Mix",
                          MaterialKind.MOLECULAR, source=KIT_SOURCE, inferred=True)
    pcr_polymerase = graph.product("library_pcr_polymerase", "Polymerase in the guide master mix",
                                   MaterialKind.CATALYST, inferred=True)
    components = graph.product("library_pcr_components", "Other components of that same master mix",
                               MaterialKind.MOLECULAR, inferred=True)
    graph.react("library_pcr_inventory", "INFERRED — identify guide master mix contributions",
                StepKind.GENERIC, ((pcr_mix, InputRole.TEMPLATE),), (pcr_polymerase, components),
                changes_molecule=False, source=KIT_SOURCE)
    water = graph.input("library_pcr_water", "Guide nuclease-free water addition",
                        MaterialKind.MOLECULAR, source=KIT_SOURCE, inferred=True)
    sr_forward = graph.product("sr_forward", "Free SR primer co-carried in the PCR well",
                               MaterialKind.OLIGO, state=forward.state, inferred=True)
    sr_reverse = graph.product("sr_reverse", "Index primer co-carried in the PCR well",
                               MaterialKind.OLIGO, state=reverse.state, inferred=True)
    sr_enzyme = graph.product("sr_enzyme", "Polymerase co-carried in the PCR well",
                              MaterialKind.CATALYST, inferred=True)
    sr_mix = graph.product("sr_mix", "Other co-carried master mix components and water",
                           MaterialKind.MOLECULAR, inferred=True)
    sr_footprint = len(PCR_FORWARD) - len(il.P5)
    sr_extension = PrimerExtension(
        cdna_reference, forward.state, sr_footprint,
        statement="The SR PCR primer anneals to the copied 5′ SR adapter with its P5 tail free.")
    sr_copy = sr_extension.product("first SR PCR primer-derived strand")
    sr_scene = Scene()
    sr_scene.strand("sr_copy", list(sr_copy), label=sr_copy.name)
    sr_product = graph.product("sr_first_copy", sr_copy.name, MaterialKind.MOLECULAR,
                               state=sr_scene, chemical_state=sr_copy, inferred=True)
    graph.react("sr_pcr_extension", "INFERRED within kit PCR — SR primer copies first-strand cDNA",
                StepKind.EXTENSION, ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                     (reverse, InputRole.STRUCTURAL), (pcr_polymerase, InputRole.CATALYST),
                                     (components, InputRole.STRUCTURAL), (water, InputRole.STRUCTURAL)),
                (sr_product, sr_forward, sr_reverse, sr_enzyme, sr_mix), geometry=sr_extension)
    indexed_docking = PrimerExtension(
        sr_copy, reverse.state, len(RT_PRIMER),
        statement="The common 3′ end of the guide's indexed primer anneals to the copied RT-primer region.")
    indexed_copy = indexed_docking.product("Selected indexed first copy")
    parent_arm = next(iter(sr_copy))
    copied_arm = tuple(indexed_copy)[-1]
    if revcomp(parent_arm.top) != copied_arm.top:
        raise ValueError("the indexed strand must retain the complement of the SR PCR primer")
    founding_duplex = Scene()
    founding_duplex.strand("SR strand", sr_copy, label=sr_copy.name)
    founding_duplex.anneal(
        "indexed strand", indexed_copy, to="SR strand",
        pair=(copied_arm.name, parent_arm.name), label=indexed_copy.name,
        unpaired=tuple(part.name for part in indexed_copy if part.is_role_token()))
    founding_duplex.note(
        "indexed strand", "The 5′ P7, index and upstream portion of the reverse arm are unpaired. "
        "The insert sequence "
        "and its length are schematic; the study's index member is unassigned.")
    indexed_product = graph.product(
        "indexed_first_duplex", "Conditional founding PCR duplex with one unpaired index tail",
        MaterialKind.MOLECULAR, state=founding_duplex,
        chemical_state=indexed_copy, inferred=True)
    indexed_forward = graph.product("indexed_forward", "SR primer remaining for cycling",
                                    MaterialKind.OLIGO, state=forward.state, inferred=True)
    indexed_reverse = graph.product("indexed_reverse", "Indexed primer remaining for cycling",
                                    MaterialKind.OLIGO, state=reverse.state, inferred=True)
    indexed_enzyme = graph.product("indexed_enzyme", "Polymerase remaining for cycling",
                                   MaterialKind.CATALYST, inferred=True)
    indexed_mix = graph.product("indexed_mix", "Other reaction components remaining for cycling",
                                MaterialKind.MOLECULAR, inferred=True)
    graph.react(
        "indexed_pcr_extension", "INFERRED within the same kit PCR — copy the SR-primer strand",
        StepKind.EXTENSION,
        ((sr_product, InputRole.TEMPLATE), (sr_reverse, InputRole.STRUCTURAL),
         (sr_forward, InputRole.STRUCTURAL), (sr_enzyme, InputRole.CATALYST),
         (sr_mix, InputRole.STRUCTURAL)),
        (indexed_product, indexed_forward, indexed_reverse, indexed_enzyme, indexed_mix),
        geometry=indexed_docking)

    finishing_extension = PrimerExtension(
        indexed_copy, indexed_forward.state, len(PCR_FORWARD),
        statement="The indexed daughter has copied the full SR primer. The next SR-primed "
                  "copy can retain the opposite index arm.")
    completed_copy = finishing_extension.product("Complement of the indexed daughter")
    completed_view = Scene()
    completed_view.strand("indexed daughter", indexed_copy,
                          label="INFERRED — indexed strand in the dated kit reference")
    completed_view.anneal(
        "complement", completed_copy, to="indexed daughter",
        pair=(next(iter(completed_copy)).name, copied_arm.name),
        unpaired=tuple(part.name for part in completed_copy if part.is_role_token()))
    completed_view.note("indexed daughter",
                        "The reference preserves the index position. The study index "
                        "and native insert are unassigned.")

    amplified = graph.product("library_amplified", "indexed library preparation after PCR",
                              MaterialKind.MOLECULAR, state=completed_view, inferred=True)
    dimer = graph.product("adapter_dimer", "source-observed adapter-dimer product class", MaterialKind.MOLECULAR, state=molecule("adapter dimer", (role("adapter-derived short DNA product"),)))
    graph.react("library_pcr", "INFERRED kit reference — continue library amplification", StepKind.PCR,
                ((indexed_product, InputRole.TEMPLATE), (indexed_forward, InputRole.STRUCTURAL),
                 (indexed_reverse, InputRole.STRUCTURAL), (indexed_enzyme, InputRole.CATALYST),
                 (indexed_mix, InputRole.STRUCTURAL)),
                (amplified, dimer), geometry=PCRGeometry.unavailable(
                    founding_duplex, reason="The founding reference retains the unpaired indexed tail. "
                    "The published Methods identify the NEBNext Small RNA Library kit family without specifying an index stock or guide revision. The product view is derived from the manual-supported next SR extension. Actual later-cycle occupancy remains open."))
    graph.mark_terminal(Terminal(dimer.id, Disposition.UNRESOLVED, "Supplementary Figure4C shows an adapter-dimer band; its experiment-specific removal or carryover is not assigned by the inspected source."))
    library = graph.product("library_library", "indexed sequencing library retained after QC allocation",
                            MaterialKind.LIBRARY, state=amplified.state, inferred=True)
    qc = graph.product("library_quality_check", "Bioanalyzer DNA High Sensitivity analytical allocation",
                       MaterialKind.QC)
    graph.react("allocate_library_qc", "Allocate a separate DNA High Sensitivity chip QC sample",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (library, qc),
                changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Source library quality assessment. "
                                 "Assay amount and sampled species proportions remain unassigned."))
    archive_runs = ("SRR15130590", "SRR15130591", "SRR15130592", "SRR15130593")
    acquisition_source = "Original SRX11439177 experiment XML and GSM5452295 size-selected sample"
    sequencer = graph.input("selected_nextseq", "Illumina NextSeq 500 for the selected size-fractionated sample",
                            MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "Retained size-fractionated library at acquisition",
                           MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("load_library", "Submit the retained size-selected library for acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (sequencer, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((sequencer.id, "load_library", loaded.id), acquisition_source)
    retained_indexed_strand = Construct(loaded.state.strands["indexed daughter"].segs,
                                        name="Retained indexed strand in the dated kit reference")
    graph.sequence(loaded, SequencingPlan(
        library=retained_indexed_strand,
        acquisition="unspecified",
        limitation=SPEC.SEQUENCING_UNAVAILABLE,
        deposited_reads=tuple(
            DepositedReadLayout(run, (("Read 1", DEPOSITED_READ_LENGTH),),
                                f"https://www.ncbi.nlm.nih.gov/sra/{run}")
            for run in archive_runs
        ),
    ))
    reviewed.extend(("library_pcr_forward", "library_pcr_reverse", "library_pcr_mix",
                     "library_pcr_inventory", "library_pcr_water", "library_pcr_polymerase",
                     "sr_pcr_extension", "indexed_pcr_extension", "library_pcr", "library_amplified",
                     "allocate_library_qc", "library_quality_check", "library_library", "adapter_dimer"))
    graph.annotate(Highlight("library_pcr", "Source-observed adapter dimers",
                            "Supplementary Figure 4C shows a separate adapter-dimer band. The graph retains that product class with an unresolved study-specific fate, rather than inventing complete removal."))
    graph.annotate(Highlight("ligate_3p", "Conditional dated kit-guide implementation",
                            "The 2025 guide defines compatible 5′-phosphate/3′-OH substrates and anti-dimer handling. Its oligos are published; study lot/revision, exact index and quantitative recovery remain unassigned."))
    graph.annotate(SourceDiscrepancy("enrich", "Published wash-buffer difference",
                    (SourceClaim("2026 Supplementary Methods p.18, text338", "1 mM NaCl in the capture wash buffer"),
                     SourceClaim("Dölken et al.2008 original Methods p.1970/PDFp13, text966–967", "1 M NaCl in the earlier capture wash buffer")),
                    "Leave the numerical wash salt unassigned in this model.",
                    "Both readers inspected the actual original PDFs; each value is visibly printed, not a text-extraction substitution.",
                    "The 2026 method explicitly uses modifications. Whether the difference is intentional or a transcription error is unresolved; other ancestor conditions are not transferred."))
    graph.annotate(SourceDiscrepancy("select_size", "Size-selection windows differ across source records",
                    (SourceClaim("2026 article Fig.2D legend (JATS line168); Methods and Supplementary Methods p.21", "size-fractionated (≈ 100 nt) RNA; the methods name only the small thio-labelled RNA gel region"),
                     SourceClaim("GSE179306 series Overall Design, line11", "50–100 bp"),
                     SourceClaim("GSM5452295 extraction protocol, line70; SRX11439177 construction protocol", "70–100 bp")),
                    "Keep the exact excision interval unassigned; the 2026 method describes the small-RNA region.",
                    "The published article and the deposited series/sample records contain these distinct statements; superseded bioRxiv versions are not used as competing authorities.",
                    "Whether the deposited records reflect specific-library choices or a transcription difference remains unresolved; no typo or universal interval is assumed."))
    graph.annotate(SourceDiscrepancy("library_pcr", "Read-end wording versus deposited layout",
                    (SourceClaim("2026 article Results, JATS line178", "short transcripts were \"sequenced from both ends (Supplementary Fig. S4C)\""),
                     SourceClaim("SRX11439177 ENA/NCBI SRA metadata; runs SRR15130590–SRR15130593 read statistics", "LIBRARY_LAYOUT SINGLE; read index 0 average 75 nt, read index 1 count 0")),
                    "Model one 75-nt deposited read for GSM5452295. The Supplementary Methods derive both transcript ends computationally.",
                    "Both original records were inspected; the SRA statistics explicitly show an empty second read slot.",
                    "The article phrase may describe recovery of both transcript ends from one read after adapter trimming rather than paired-end acquisition; other undeposited sf4sU runs are not assigned."))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


SPEC.protocol_graph = protocol_graph
