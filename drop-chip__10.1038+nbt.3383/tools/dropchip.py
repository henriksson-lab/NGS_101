"""Molecular construct model for Drop-ChIP (Rotem et al., 2015)."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import blunt_duplex_scene
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

# Representative row 1 from Supplementary Table 2.  Every other barcode adaptor has
# the same core and replaces the eight-base barcode and its reversed copy.
REPRESENTATIVE_ADAPTOR = (
    "TTAAGGGCTTTCGTATCCGGGGGACCTTAATTAAGGTGGGGGGGATACCTTTCGGGTTAA"
)
REPRESENTATIVE_BARCODE = "GGGCTTTC"
ADAPTOR_CORE = "GTATCCGGGGGACCTTAATTAAGGTGGGGGGGATAC"
END = "TTAA"

SC_PCR1 = "TAAGGTGGGGGGGATAC"
SC_PCR2 = "TAAGGTCCCCCGGATAC"
PACI = "TTAATTAA"
BCIVI = "GTATCC"


def _seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def barcode_adaptor(barcode: str = REPRESENTATIVE_BARCODE) -> Construct:
    """One published 60-nt adaptor strand, with symmetry enforced by construction."""
    if len(barcode) != 8 or any(b not in "ACGT" for b in barcode):
        raise ValueError("Drop-ChIP barcode must be eight DNA bases")
    return Construct([
        _seg("left blunt end", END),
        _seg("barcode", barcode, "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("symmetric adaptor core", ADAPTOR_CORE),
        _seg("reversed barcode", barcode[::-1], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("right blunt end", END),
    ], name="Drop-ChIP barcode adaptor")


def adaptor_scene(barcode: str = REPRESENTATIVE_BARCODE) -> Scene:
    return Scene.duplex(list(barcode_adaptor(barcode)))


def repaired_nucleosomal_end() -> Scene:
    insert = Construct([_seg("repaired blunt nucleosomal end", "X" * 18, placeholder=True)])
    scene = blunt_duplex_scene(insert, label="End-repaired nucleosomal DNA")
    scene.ligation_end("top", insert.segments[0].name, kind="blunt",
                       owner="substrate", text="blunt repaired DNA end")
    return scene


def blunt_ligation_geometry(substrate: Scene, adapter: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "blunt", substrate, adapter,
        statement="The source specifies blunt ligation of the paired barcode adapter to "
                  "end-repaired nucleosomal DNA in the same droplet preparation.")


def blunt_ligated_fragment(barcode: str = REPRESENTATIVE_BARCODE) -> Construct:
    """Representative one of four ligation orientations: same top-strand orientation.

    Both adaptor/insert junctions are TTAA-to-genome blunt junctions.  The duplex itself
    is derived by Scene at render time rather than independently entered.
    """
    left = barcode_adaptor(barcode)
    right = barcode_adaptor(barcode)
    return Construct([
        *[_seg("left " + s.name, s.top, s.tag, placeholder=s.placeholder, feature=s.feature) for s in left],
        _seg("nucleosomal DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        *[_seg("right " + s.name, s.top, s.tag, placeholder=s.placeholder, feature=s.feature) for s in right],
    ], name="blunt-ligated Drop-ChIP fragment")


def paci_product(barcode: str = REPRESENTATIVE_BARCODE) -> Construct:
    """Adaptor-labelled fragment after PacI removes the outer adaptor halves."""
    full = barcode_adaptor(barcode).top()
    site = full.index(PACI)
    # PacI cuts TTAAT^TAA.  The left molecule retains sequence after that top-strand cut;
    # at the right junction it retains the reciprocal prefix.
    left = full[site + 5:]
    right = full[:site + 3]
    if not left.startswith(SC_PCR1) or revcomp(SC_PCR2) not in right:
        raise ValueError("PacI product no longer exposes both published SC-PCR sites")
    if left != SC_PCR1 + barcode[::-1] + END \
            or right != END + barcode + revcomp(SC_PCR2):
        raise ValueError("PacI product no longer preserves the symmetric barcode junctions")
    return Construct([
        _seg("SC-PCR1 site", SC_PCR1),
        _seg("left barcode", barcode[::-1], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("left PacI half", END),
        _seg("nucleosomal DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("right PacI half", END),
        _seg("right barcode", barcode, "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("SC-PCR2 site'", revcomp(SC_PCR2)),
    ], name="PacI-trimmed Drop-ChIP fragment")


def sc_pcr_scene(barcode: str = REPRESENTATIVE_BARCODE) -> Scene:
    """PacI product with both SC-PCR primers placed on their derived sites."""
    top = list(paci_product(barcode))
    bottom = complement_segments(top)
    sc = Scene()
    sc.strand("top", top, label="template")
    sc.anneal("bottom", bottom, to="top", pair=(top[0].name + "'", top[0].name),
              label="template")
    sc.anneal("SC-PCR1", [_seg("SC-PCR1 primer", SC_PCR1)], to="bottom",
              pair=("SC-PCR1 primer", "SC-PCR1 site'"), label="SC-PCR1")
    sc.anneal("SC-PCR2", [_seg("SC-PCR2 primer", SC_PCR2)], to="top",
              pair=("SC-PCR2 primer", "SC-PCR2 site'"), label="SC-PCR2", above=True)
    sc.arrow("SC-PCR1", "")
    sc.arrow("SC-PCR2", "")
    sc.stack("SC-PCR2", "top", "bottom", "SC-PCR1")
    return sc


def bcivi_product(barcode: str = REPRESENTATIVE_BARCODE) -> tuple[Scene, Construct]:
    """BciVI-cut insert, with a single 3'-A overhang at each end.

    The exact retained sequence is sliced from the symmetric adaptor constructor.  The
    right terminal A is explicit; the reciprocal bottom-strand A is derived as its own
    unpaired segment in the Scene.
    """
    full = barcode_adaptor(barcode).top()
    left_site = full.index(BCIVI)
    right_site = full.index(revcomp(BCIVI))
    left = full[right_site - 5:]       # GGGGGGGATAC · reversed barcode · TTAA
    right = full[:left_site + 12]      # TTAA · barcode · GTATCCGGGGGA
    if not right.endswith("A"):
        raise ValueError("BciVI right product must end in the published single-A overhang")
    paired = [
        _seg("left 11-nt constant", left[:11]),
        _seg("left barcode", left[11:19], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("left PacI half", left[19:]),
        _seg("nucleosomal DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("right PacI half", right[:4]),
        _seg("right barcode", right[4:12], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("right 11-nt constant", right[12:-1]),
    ]
    product = Construct([*paired, _seg("right 3' A", right[-1])],
                        name="BciVI-cut Drop-ChIP insert")
    sc = Scene()
    sc.strand("top", list(product), label="BciVI product")
    sc.anneal("bottom", [*complement_segments(paired), _seg("left 3' A", "A")],
              to="top", pair=(paired[0].name + "'", paired[0].name),
              label="BciVI product", unpaired=("left 3' A",))
    sc.mark("top", "right 3' A", "3'-A")
    sc.mark("bottom", "left 3' A", "3'-A")
    return sc, product


def adapted_bcivi_scene(product):
    paired = list(product)[:-1]
    opposite = complement_segments(paired)
    tail = _seg("insert-derived dA", "A")
    donor = _seg("inferred adapter dT", "T", inferred=True)
    left = _seg("unknown adapter arm 1", "[adapter arm]", placeholder=True)
    right = _seg("unknown adapter arm 2", "[adapter arm]", placeholder=True)
    scene = Scene()
    scene.strand("top", [left, donor, *paired, tail, right], label="Adapter-ligated product")
    scene.anneal("bottom", [left, donor, *opposite, tail, right], to="top",
                 pair=(opposite[-1].name, paired[0].name), label="",
                 unpaired=(left.name, right.name))
    for name, first in (("top", paired[0]), ("bottom", opposite[0])):
        scene.junction(name, donor.name, first.name, "ligation")
        scene.junction(name, tail.name, right.name, "ligation")
    return scene


def inferred_final_library(barcode: str = REPRESENTATIVE_BARCODE, *,
                           retained_insert: Construct | None = None) -> Construct:
    """Only the supported inner architecture; outer Illumina identity is unresolved."""
    if retained_insert is None:
        _, retained_insert = bcivi_product(barcode)
    return Construct([
        _seg("left unresolved Illumina arm", "[ILLUMINA ARM]", inferred=True,
             placeholder=True),
        *retained_insert,
        _seg("right unresolved Illumina arm", "[ILLUMINA ARM]", inferred=True,
             placeholder=True),
    ], name="Drop-ChIP final library, authoritative boundary")


def _validate_source_transcription() -> None:
    if barcode_adaptor().top() != REPRESENTATIVE_ADAPTOR:
        raise ValueError("representative adaptor no longer matches Supplementary Table 2")
    if barcode_adaptor().top().count(PACI) != 1:
        raise ValueError("barcode adaptor must contain one central PacI site")
    if barcode_adaptor().top().count(BCIVI) != 1 \
            or barcode_adaptor().top().count(revcomp(BCIVI)) != 1:
        raise ValueError("barcode adaptor must expose reciprocal BciVI sites")
    adaptor_scene().rows()
    sc_pcr_scene().rows()
    bcivi_product()[0].rows()


_validate_source_transcription()


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/nbt.3383"
    inferred_source = source + "; downstream Illumina adapter and library primers unresolved from checked article and supplements"
    graph = ProtocolGraph("Drop-ChIP", authority=source)
    dna = graph.input("nucleosomal_dna", "nucleosomal DNA fragments",
                      MaterialKind.BIOLOGICAL, primary=True)
    repair = graph.input("repair_enzymes", "DNA end-repair enzymes", MaterialKind.CATALYST)
    repaired = graph.product("repaired_dna", "blunt end-repaired nucleosomal DNA",
                             MaterialKind.MOLECULAR, state=repaired_nucleosomal_end())
    graph.react("end_repair", "End-repair nucleosomal DNA", StepKind.END_REPAIR,
                ((dna, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,))
    adapter_end = adaptor_scene()
    adapter_end.ligation_end("top", "left blunt end", kind="blunt", owner="adapter",
                             text="published TTAA blunt adapter end")
    adapter = graph.input("barcode_adapter", "published symmetric barcode adapter",
                          MaterialKind.ADAPTER, state=adapter_end)
    ligase = graph.input("ligase", "DNA ligase", MaterialKind.CATALYST)
    ligated_construct = blunt_ligated_fragment()
    ligated = graph.product("barcoded_fragments", ligated_construct.name,
                            MaterialKind.MOLECULAR, state=ligated_construct)
    graph.react("barcode_ligation", "Blunt-ligate barcode adapters to both fragment ends",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=blunt_ligation_geometry(repaired.state, adapter.state))
    paci = graph.input("paci", "PacI restriction enzyme", MaterialKind.CATALYST)
    trimmed_construct = paci_product()
    trimmed = graph.product("paci_trimmed", trimmed_construct.name, MaterialKind.MOLECULAR,
                            state=trimmed_construct)
    graph.react("paci_digest", "Remove concatemers and outer adapter halves with PacI",
                StepKind.DIGESTION,
                ((ligated, InputRole.TEMPLATE), (paci, InputRole.CATALYST)), (trimmed,))
    proteinase = graph.input("proteinase_k", "Proteinase K after elution and RNase treatment (recovery summarized)", MaterialKind.CATALYST)
    recovered = graph.product("recovered_dna", "purified deproteinized barcoded DNA", MaterialKind.MOLECULAR, state=trimmed.state)
    graph.react("deproteinize", "Elute, remove nucleosomes and recover DNA before SC-PCR", StepKind.DEPROTEINIZATION,
                ((trimmed, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)), (recovered,))
    sc1 = graph.input("sc_pcr1", "published SC-PCR1 primer", MaterialKind.OLIGO)
    sc2 = graph.input("sc_pcr2", "published SC-PCR2 primer", MaterialKind.OLIGO)
    polymerase = graph.input("polymerase", "Polymerase for barcode-fragment SC-PCR",
                             MaterialKind.CATALYST)
    amplified = graph.product("sc_amplicon", "SC-PCR-amplified barcode-labelled fragment",
                              MaterialKind.MOLECULAR, state=sc_pcr_scene())
    graph.react("sc_pcr", "Amplify the PacI-trimmed barcode-labelled fragment: 14 SC-PCR cycles", StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (sc1, InputRole.STRUCTURAL),
                 (sc2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.exact(
                    trimmed_construct, PCRPrimer("SC-PCR1", SC_PCR1, 17),
                    PCRPrimer("SC-PCR2", SC_PCR2, 17),
                    statement="The defining source prints both 17-nt SC-PCR primers and the adapter sequence from which their inward landing sites are derived."))
    sc_pcr_beads = graph.input("sc_pcr_ampure", "AMPure XP for the 1.1× post-SC-PCR recovery",
                               MaterialKind.SELECTION, source=source)
    clean_amplicon = graph.product("clean_sc_amplicon", "Purified SC-PCR barcode-labelled fragment",
                                   MaterialKind.MOLECULAR, state=amplified.state)
    sc_pcr_cleanup_loss = graph.product("sc_pcr_cleanup_loss", "Excluded post-SC-PCR cleanup fraction",
                                        MaterialKind.WASTE)
    graph.react("clean_sc_pcr", "Recover the SC-PCR product with 1.1× AMPure XP",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (sc_pcr_beads, InputRole.SELECTION)),
                (clean_amplicon, sc_pcr_cleanup_loss), changes_molecule=False, source=source)
    graph.discard(sc_pcr_cleanup_loss, "Excluded by the published post-SC-PCR cleanup.")
    phosphatase = graph.input("phosphatase", "Antarctic Phosphatase", MaterialKind.CATALYST)
    dephosphorylated = graph.product("dephosphorylated", "SC-PCR DNA with background 5-prime phosphates removed", MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("dephosphorylate", "Dephosphorylate SC-PCR products before BciVI", StepKind.DEPHOSPHORYLATION,
                ((clean_amplicon, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (dephosphorylated,))
    bcivi = graph.input("bcivi", "BciVI type-IIS restriction enzyme", MaterialKind.CATALYST)
    bcivi_scene, bcivi_construct = bcivi_product()
    da_insert = graph.product("da_insert", bcivi_construct.name, MaterialKind.MOLECULAR,
                              state=bcivi_scene)
    graph.react("bcivi_digest", "Remove SC-PCR ends and expose 3′-A overhangs with BciVI",
                StepKind.DIGESTION,
                ((dephosphorylated, InputRole.TEMPLATE), (bcivi, InputRole.CATALYST)), (da_insert,))
    bcivi_beads = graph.input("bcivi_ampure", "1.1× AMPure XP for BciVI-treated DNA",
                             MaterialKind.SELECTION, source=source)
    recovered_bcivi = graph.product("recovered_bcivi", "Recovered BciVI-treated barcode-bearing DNA",
                                    MaterialKind.MOLECULAR, state=da_insert.state)
    bcivi_waste = graph.product("bcivi_cleanup_waste", "Excluded BciVI cleanup fraction",
                                 MaterialKind.WASTE)
    graph.react("clean_bcivi", "Bead-purify the BciVI-treated DNA before adapter ligation",
                StepKind.CLEANUP, ((da_insert, InputRole.TEMPLATE), (bcivi_beads, InputRole.SELECTION)),
                (recovered_bcivi, bcivi_waste), changes_molecule=False, source=source)
    graph.discard(bcivi_waste, "The excluded fraction is removed during AMPure cleanup.")
    evaporation = graph.input("ligation_concentration", "Evaporate to the reported 4 µL DNA volume",
                              MaterialKind.CONDITION, source=source)
    concentrated = graph.product("concentrated_bcivi", "Concentrated BciVI-treated ligation input",
                                 MaterialKind.MOLECULAR, state=recovered_bcivi.state)
    graph.react("concentrate_bcivi", "Concentrate the recovered DNA by evaporation",
                StepKind.GENERIC, ((recovered_bcivi, InputRole.TEMPLATE),
                                   (evaporation, InputRole.CONDITION)),
                (concentrated,), changes_molecule=False, source=source)
    quick_ligase = graph.input("illumina_quick_ligase", "NEB Quick Ligase for Illumina adapter ligation",
                               MaterialKind.CATALYST, source=source)
    graph.declare_reviewed_scope(
        (bcivi_beads.id, "clean_bcivi", evaporation.id, "concentrate_bcivi", quick_ligase.id),
        source)
    illumina_adapter = graph.input("illumina_adapter", "unresolved Illumina adapter",
                                   MaterialKind.ADAPTER, inferred=True,
                                   source=inferred_source)
    precursor = graph.product("adapter_ligated", "Illumina-adapter-ligated Drop-ChIP insert",
                              MaterialKind.MOLECULAR, state=adapted_bcivi_scene(bcivi_construct),
                              inferred=True, source=inferred_source)
    graph.react("illumina_ligation", "INFERRED — ligate compatible Illumina adapters to the BciVI product",
                StepKind.LIGATION,
                ((concentrated, InputRole.TEMPLATE), (illumina_adapter, InputRole.STRUCTURAL),
                 (quick_ligase, InputRole.CATALYST)), (precursor,),
                geometry=reported_adapter_end(
                    "Illumina adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
                    substrate_scenes=(concentrated.state,), inferred=True,
                    statement="The published BciVI product has an opposed 3′ dA pair. "
                              "A compatible adapter 3′ dT is inferred; the exact arm sequences remain unresolved."),
                source=inferred_source)
    paci_cleanup = graph.input("paci_ampure", "0.7× AMPure XP cleanup around repeat PacI",
                               MaterialKind.SELECTION, source=source)
    prepared_for_paci = graph.product("prepared_for_repeat_paci", "Bead-cleaned ligation mixture",
                                      MaterialKind.MOLECULAR, state=precursor.state, inferred=True)
    pre_paci_waste = graph.product("pre_paci_cleanup_waste", "Excluded pre-PacI cleanup material",
                                   MaterialKind.WASTE)
    graph.react("cleanup_before_repeat_paci", "Bead-purify the adapter ligation before repeat PacI",
                StepKind.CLEANUP, ((precursor, InputRole.TEMPLATE), (paci_cleanup, InputRole.SELECTION)),
                (prepared_for_paci, pre_paci_waste), changes_molecule=False, source=source)
    graph.discard(pre_paci_waste, "Excluded by the first 0.7× cleanup.")
    possible_digest = Scene()
    possible_digest.strand("PacI cleavage products", [
        Segment("Unknown concatemer-derived material", "XXXXXXXX", placeholder=True)
    ], label="Possible cleaved concatemer population; overlap with the kept fraction is open")
    final_paci = graph.product(
        "final_paci", "Adapter-ligated DNA and possible concatemer fragments after repeat PacI",
        MaterialKind.MOLECULAR, state=(*prepared_for_paci.state.rows(), *possible_digest.rows()),
        chemical_state=Construct(prepared_for_paci.state.strands["top"].segs).slice(
            "left 11-nt constant", "insert-derived dA"),
        inferred=True, source=inferred_source,
    )
    graph.react("repeat_paci", "Repeat PacI digestion after Illumina adapter ligation", StepKind.DIGESTION,
                ((prepared_for_paci, InputRole.TEMPLATE), (paci, InputRole.CATALYST)), (final_paci,))
    cleaned_paci = graph.product("cleaned_post_paci", "Bead-cleaned repeat PacI eluate for final PCR",
                                 MaterialKind.MOLECULAR, state=final_paci.state,
                                 chemical_state=final_paci.chemical_state, inferred=True)
    post_paci_waste = graph.product("post_paci_cleanup_waste", "Excluded post-PacI cleanup material",
                                    MaterialKind.WASTE)
    graph.react("cleanup_after_repeat_paci", "Bead-purify the repeated PacI digest before final PCR",
                StepKind.CLEANUP, ((final_paci, InputRole.TEMPLATE), (paci_cleanup, InputRole.SELECTION)),
                (cleaned_paci, post_paci_waste), changes_molecule=False, source=source)
    graph.discard(post_paci_waste, "Excluded by the second 0.7× cleanup.")
    library_primers = graph.input("library_primers", "Source Illumina PCR primer supply; exact orders unassigned",
                                  MaterialKind.OLIGO, source=source,
                                  chemical_state={"input_class": "primer supply",
                                                  "scope": "The preserved post-PacI eluate supplies the DNA template."})
    library_forward = graph.product("library_forward", "Inferred forward primer contribution",
                                    MaterialKind.OLIGO, inferred=True, source=inferred_source)
    library_reverse = graph.product("library_reverse", "Inferred reverse primer contribution",
                                    MaterialKind.OLIGO, inferred=True, source=inferred_source)
    graph.react("library_primer_components", "Identify two inferred primer roles in the supplied preparation",
                StepKind.GENERIC, ((library_primers, InputRole.TEMPLATE),),
                (library_forward, library_reverse), changes_molecule=False, source=inferred_source)
    library_mix = graph.input("library_master_mix", "12.5 µL PfuUltra II Hotstart PCR Master Mix for library PCR",
                              MaterialKind.MOLECULAR, source=source)
    library_pol = graph.product("library_polymerase", "Polymerase in the supplied master mix",
                                MaterialKind.CATALYST)
    other_components = graph.product("library_mix_components", "Other components of the same master mix",
                                     MaterialKind.MOLECULAR)
    graph.react("library_mix_inventory", "Identify co-present library PCR mix contributions",
                StepKind.GENERIC, ((library_mix, InputRole.TEMPLATE),),
                (library_pol, other_components), changes_molecule=False, source=source)
    pcr_conditions = graph.input(
        "library_thermal_program", "25 µL PCR; 14 cycles after initial denaturation; 55 °C annealing",
        MaterialKind.CONDITION, source=source,
    )
    graph.declare_reviewed_scope(("library_master_mix", "library_mix_inventory", pcr_conditions.id), source)
    final = inferred_final_library(retained_insert=cleaned_paci.chemical_state)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            inferred=True, source=inferred_source)
    post_pcr = graph.product("completed_pcr", "Amplified Drop-ChIP library before final cleanup",
                             MaterialKind.MOLECULAR, state=final, inferred=True, source=inferred_source)
    graph.react("library_pcr", "PCR-complete the Illumina library: 14 cycles", StepKind.PCR,
                ((cleaned_paci, InputRole.TEMPLATE), (library_forward, InputRole.STRUCTURAL),
                 (library_reverse, InputRole.STRUCTURAL), (library_pol, InputRole.CATALYST),
                 (other_components, InputRole.STRUCTURAL), (pcr_conditions, InputRole.CONDITION)), (post_pcr,),
                geometry=PCRGeometry.unavailable(
                    cleaned_paci.state,
                    reason="PCR receives the retained eluate after repeat PacI and bead cleanup. The Methods "
                           "describe one 0.5 µL addition of 25 µM Illumina primers. "
                           "The retained inner DNA supplies the copied sequence. Its known junctions do not establish the Illumina primer orders or "
                           "sites, or the fraction of concatemer-derived DNA that remains."),
                source=inferred_source)
    final_beads = graph.input("final_ampure", "Final 0.7× AMPure XP cleanup", MaterialKind.SELECTION, source=source)
    eluate = graph.product("final_eluate", "Recovered Drop-ChIP library before measuring DNA content",
                           MaterialKind.MOLECULAR, state=final, inferred=True, source=inferred_source)
    removed = graph.product("final_cleanup_waste", "Final bead-cleanup excluded fraction", MaterialKind.WASTE)
    graph.react("clean_final_pcr", "Bead-purify the completed Drop-ChIP library", StepKind.CLEANUP,
                ((post_pcr, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)), (eluate, removed),
                changes_molecule=False, source=source)
    graph.discard(removed, "Excluded by the published final AMPure cleanup.")
    sample = graph.product("dna_content_sample", "Aliquot for final DNA content measurement", MaterialKind.QC)
    graph.react("allocate_dna_content_sample", "Measure DNA content using a sample of the eluate",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (sample, library),
                changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(sample.id, Disposition.QC, "The paper leaves the assay and sample amount open."))
    graph.sequence(library, SequencingPlan(
        limitation="Published Methods report paired-end 60-base reads and 11 initial dark cycles. "
                   "The source does not assign dark cycles separately to the mates. Barcode coordinates refer to the reported reads. Exact Illumina reagent sequences and "
                   "sample-index cycles remain open.",
        acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1":60,"Read 2":60},
        read_uses={"Read 1": "extract_then_include", "Read 2": "extract_then_include"}))
    graph.declare_reviewed_scope((
        "proteinase_k", "deproteinize", "phosphatase", "dephosphorylate", "paci_ampure", "cleanup_before_repeat_paci", "repeat_paci",
        "cleanup_after_repeat_paci", "nucleosomal_dna", "repair_enzymes", "end_repair", "barcode_adapter",
        "ligase", "barcode_ligation", "paci", "paci_digest", "sc_pcr1",
        "sc_pcr2", "polymerase", "sc_pcr", "sc_pcr_ampure", "clean_sc_pcr", "bcivi", "bcivi_digest",
        "illumina_adapter", "illumina_ligation", "library_primers", "library_primer_components",
        "library_forward", "library_reverse", "library_polymerase", "library_pcr",
        "final_ampure", "clean_final_pcr", "allocate_dna_content_sample", "library"), source)
    return graph.require_publishable()
