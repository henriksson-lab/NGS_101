"""Molecular construct model for the paper-described PIP-seq workflow."""
from __future__ import annotations

from copy import deepcopy

from assembly_geometry import pcr_product
import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind,
                            MolecularRelation, ProtocolGraph, SequencingPlan, StepKind)

CELL_CASSETTE = feature("cell_barcode_cassette", "cell_barcode", "combinatorial",
                        note="four barcode blocks; block sequences and boundaries not printed by Clark et al.")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed",
                     note="Vendor N701 example; the paper does not report the N70x member used per library")
FEATURES = {"ligated barcode/linker cassette": CELL_CASSETTE, "UMI": UMI_FEATURE,
            "i7 index read": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


BEAD_PREFIX = "T" * 7
BEAD_JUNCTION = "ACGACTC"
BEAD_READ1_PART = il.TRUSEQ_READ1[3:28]
P5_SPACER = "GCCTGTCCGCGG"
TSO = rt.SMART_HANDLE + "GAAT" + "GGG"
P5_LIBRARY = il.P5 + P5_SPACER + rt.SMART_HANDLE + "AC"
I7_INDEX_READ = "TAAGGCGA"


def inferred_barcode_cassette() -> Segment:
    """Unpublished split-pool block: keep it visibly unresolved for every caller."""
    return seg("ligated barcode/linker cassette", "X" * 36, "cbc",
               placeholder=True, inferred=True,
               note="The paper states four ligated barcodes but does not print their blocks or splints.")


def inferred_read1_completion() -> Segment:
    """Unprinted ligation bases needed to complete the named Read-1 primer site."""
    return seg("Read-1-site completion", il.TRUSEQ_READ1[28:], "r1", inferred=True,
               note="These five bases are absent from the printed bead primer.")


def bead_seed_segments() -> list[Segment]:
    return [
        seg("bead spacer", BEAD_PREFIX), seg("SMART handle", rt.SMART_HANDLE, "tso"),
        seg("bead junction", BEAD_JUNCTION),
        seg("partial TruSeq Read 1", BEAD_READ1_PART, "r1"),
    ]


def bead_ligation_inputs() -> tuple[Scene, Scene, Scene]:
    seed = Scene()
    seed.strand("bead primer seed", bead_seed_segments(), mod5="5Acryd")
    barcodes = Scene()
    barcodes.strand("barcode donor", [
        seg("round-specific barcode donor", "[sequence not printed by Clark et al.]", placeholder=True),
    ])
    splint = Scene()
    splint.strand("complementary oligo", [
        seg("round-specific splint", "[sequence not printed by Clark et al.]", placeholder=True),
    ])
    return seed, barcodes, splint


def capture_tail_segments() -> list[Segment]:
    return [
        seg("UMI", "N" * 12, "umi", placeholder=True),
        seg("poly(T)", "T" * 19), seg("V anchor", "V", placeholder=True),
    ]


def bead_oligo() -> Construct:
    return Construct([
        *bead_seed_segments(), inferred_read1_completion(), inferred_barcode_cassette(),
        *capture_tail_segments(),
    ], name="PIP-seq bead oligo")


def tso_oligo() -> list[Segment]:
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GAAT", "GAAT"),
            seg("rGrGrG", "rGrGrG", placeholder=True)]


def wta_template(first_strand: Construct) -> Construct:
    """Keep the original bead strand when adding the copied SMART end."""
    return Construct([
        *first_strand,
        seg("Template-switch junction", "X" * 8, placeholder=True),
        seg("Copied SMART handle", revcomp(rt.SMART_HANDLE), "tso"),
    ], name="PIP-seq handle-flanked cDNA")


def p5_library_primer():
    return Construct([
        seg("P5", il.P5, "p5"), seg("P5 custom spacer", P5_SPACER),
        seg("SMART handle", rt.SMART_HANDLE, "tso"),
        seg("Terminal AC", "AC", note="Table 1 prints the two terminal phosphorothioate bonds as T*A*C."),
    ], name="Supplementary Table 1 PIPs_P5library")


def tagged_pcr_reference():
    template = Construct([
        *list(bead_oligo())[1:],
        seg("Transcript-derived sequence", "X" * 24, placeholder=True),
        seg("Copied Nextera XT terminal window", nx.ME_RC + nx.S7_RC, inferred=True),
    ], name="Conditional bead-end duplex carrying a copied s7 end")
    return PCRGeometry.exact(
        template, PCRPrimer("PIPs_P5library", P5_LIBRARY, len(rt.SMART_HANDLE) + 2),
        PCRPrimer("Vendor N701 reference", nx.n7xx_primer(revcomp(I7_INDEX_READ)), len(nx.S7)),
        statement="The published P5 primer lands across the SMART handle and the first "
                  "two junction bases. The standard N701 annealing arm binds the copied "
                  "s7 end. The paper does not report the N70x member used per library.")



def rt_scene(insert_nt: int = 28, *, primer: Construct | None = None) -> Scene:
    mrna = [seg("transcript", "X" * (insert_nt - 1), placeholder=True),
            seg("anchor partner", "B", placeholder=True), seg("poly(A)", "A" * 19)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA", mod3="poly(A)")
    sc.anneal("bead", list(primer if primer is not None else bead_oligo()),
              to="mRNA", pair=("poly(T)", "poly(A)"), label="Bead-bound capture primer",
              mod5="bead")
    return sc


SEQ_PRIMERS = (
    sp.custom("Read 1", "TruSeq Read 1", il.TRUSEQ_READ1,
              "Illumina; the library omits the site's first three bases",
              "Its 5' three bases form an unpaired flap; the 3' 30 nt land exactly."),
    sp.NEXTERA["I1"], sp.NEXTERA["R2"],
)
RUN_ROLES = ("Read 1", "Index 1 (i7)", "Read 2")


def final_library(insert_nt: int = 28) -> Construct:
    bead = list(bead_oligo())
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("P5 custom spacer", P5_SPACER),
        *bead[1:], seg("cDNA", "X" * insert_nt, placeholder=True),
        seg("mosaic end reverse complement", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 index read", I7_INDEX_READ, "cbc"),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="paper-described PIP-seq library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid PIP-seq library: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/s41587-023-01685-z"
    unresolved = source + "; Clark et al. do not print the prototype barcode-block or splint sequences"
    graph = ProtocolGraph("PIP-seq", authority=source)
    seed_view, barcode_view, splint_view = bead_ligation_inputs()
    bead_seed = graph.input("bead_seed", "hydrogel bead primer seed",
                            MaterialKind.MOLECULAR, primary=True, state=seed_view)
    barcode_cassettes = graph.input("barcode_cassettes",
                                    "four split-pool barcode/linker cassette rounds",
                                    MaterialKind.ADAPTER, state=barcode_view, source=unresolved)
    splints = graph.input("barcode_splints", "complementary oligos for successive rounds",
                         MaterialKind.OLIGO, state=splint_view, source=unresolved)
    ligase = graph.input("ligase", "T4 DNA ligase for bead barcoding", MaterialKind.CATALYST)
    annealed_seed_view = deepcopy(bead_seed.state)
    first_splint = splints.state.strands["complementary oligo"]
    annealed_seed_view.strand("annealed complementary oligo", first_splint.segs,
                              label="Splint present after annealing; its sequence and pairing are not printed")
    annealed_seed = graph.product("annealed_bead_seed", "Prototype bead seed after first splint annealing",
                                 MaterialKind.MOLECULAR, state=annealed_seed_view)
    graph.react("bead_splint_annealing", "Anneal the complementary oligo to the bead seed",
                StepKind.BINDING, ((bead_seed, InputRole.TEMPLATE), (splints, InputRole.STRUCTURAL)),
                (annealed_seed,), source=unresolved)
    four_block_bead = Scene()
    seed_strand = annealed_seed.state.strands["bead primer seed"]
    four_block_bead.strand(
        "bead primer", [*seed_strand.segs, inferred_read1_completion(),
                        inferred_barcode_cassette()], mod5=seed_strand.mod5,
        label="Four-block bead before capture-tail attachment",
    )
    four_block_bead.note("bead primer", "The fourth block’s terminal sequence and splint contact remain open.")
    barcode_mix = graph.product(
        "barcoded_bead_ligation_mix", "Prototype beads bearing the four barcode blocks",
        MaterialKind.MOLECULAR, state=four_block_bead, inferred=True, source=unresolved,
    )
    graph.react("bead_ligation", "Build the bead barcode by repeated split-pool ligations",
                StepKind.LIGATION,
                ((annealed_seed, InputRole.TEMPLATE), (barcode_cassettes, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (barcode_mix,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The first splint is annealed before barcode ligation. Subsequent rounds "
                    "repeat the annealing and ligation with the next donor. Delley and Abate "
                    "used a different seed. Clark et al. do not print the prototype barcode "
                    "donors or splints, so the contacts and junctions are not drawn.",
                    annealed_seed.state, barcode_cassettes.state),
                source=unresolved)
    barcode_source = source + "; Methods, Synthesis of barcoded bead templates"
    heat = graph.input(
        "bead_ligation_inactivation", "Prototype ligation heat inactivation at 65 °C for 10 min",
        MaterialKind.CONDITION, source=barcode_source,
    )
    def after_heat(key, material):
        heated = graph.product(key + "_heated", "Heat-inactivated " + material.label,
                               MaterialKind.MOLECULAR, state=material.state)
        graph.react(key + "_heat_stop", "Heat-inactivate the prototype ligation before pooling",
                    StepKind.THERMAL_TREATMENT,
                    ((material, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                    (heated,), changes_molecule=False, source=barcode_source)
        graph.declare_reviewed_scope((key + "_heat_stop",), barcode_source)
        return heated
    stopped_barcode = after_heat("barcode", barcode_mix)
    graph.declare_reviewed_scope((heat.id,), barcode_source)
    intermediate_wash = graph.input(
        "intermediate_barcode_wash", "TET washes after pooling a barcode round",
        MaterialKind.CONDITION, source=barcode_source,
    )
    receiver = deepcopy(stopped_barcode.state)
    recipient_end = receiver.strands["bead primer"].segs[-1]
    receiver.ligation_end("bead primer", recipient_end.name, kind="splinted",
                          polarity="3-prime", owner="substrate",
                          text="3′ receiving end of the four-block bead primer")
    washed_barcode_beads = graph.product(
        "washed_four_block_beads", "Recovered four-block beads before capture-tail attachment",
        MaterialKind.MOLECULAR, state=receiver, inferred=True, source=barcode_source,
    )
    intermediate_waste = graph.product(
        "intermediate_barcode_waste", "Separated liquid from the last barcode round",
        MaterialKind.WASTE,
    )
    graph.react("recover_four_block_beads", "Recover the pooled and washed four-block beads",
                StepKind.CLEANUP,
                ((stopped_barcode, InputRole.TEMPLATE), (intermediate_wash, InputRole.CONDITION)),
                (washed_barcode_beads, intermediate_waste), changes_molecule=False, source=barcode_source)
    graph.discard(intermediate_waste, "Removed during recovery of the pooled bead preparation.")
    graph.declare_reviewed_scope(("intermediate_barcode_wash", "recover_four_block_beads"),
                                 barcode_source)
    junction_source = "Published PIP-seq Methods, Synthesis of barcoded bead templates, PMC10635830 line 255"
    tail_view = Scene()
    tail_junction = Segment("capture-tail donor 5′ bases",
                            "[donor 5′ bases not printed by Clark et al.]", placeholder=True, inferred=True)
    tail_view.strand("capture tail", [tail_junction, *capture_tail_segments()],
                     label="UMI and poly(T) donor region")
    tail_view.note("capture tail", "The 5′ end participates in attachment. Clark et al. print only the 3′ UMI–poly(T) region; they do not print the donor's 5′ bases, its 5′ phosphate or the splint for this round.")
    capture_tail = graph.input(
        "capture_tail", "Prototype capture-tail donor, known 3′ region",
        MaterialKind.ADAPTER, state=tail_view,
        source=source,
    )
    recipient = washed_barcode_beads.state.strands["bead primer"]
    donor = capture_tail.state.strands["capture tail"]
    completed_bead = Scene()
    completed_bead.strand("bead primer", [*recipient.segs, *donor.segs], mod5=recipient.mod5,
                          label="INFERRED — completed bead-bound capture primer")
    completed_bead.junction("bead primer", recipient.segs[-1].name, donor.segs[0].name,
                            "Reported bead-primer 3′ to capture-tail 5′ attachment; junction bases not printed")
    completed_bead.note("bead primer", "The 5′ bead attachment and the printed capture region "
                        "carry through the final ligation. The paper does not print the bases at this junction.")
    ligation_mix = graph.product(
        "functionalized_bead_ligation_mix", "Completed bead primers in the final ligation mixture",
        MaterialKind.MOLECULAR, state=completed_bead, inferred=True, source=unresolved,
    )
    graph.react("capture_tail_ligation", "Ligate the UMI–poly(T) capture tail",
                StepKind.LIGATION,
                ((washed_barcode_beads, InputRole.TEMPLATE), (capture_tail, InputRole.STRUCTURAL),
                 (splints, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (ligation_mix,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The recovered bead supplies the receiving 3′ end and the printed capture "
                    "region is on the donor’s 3′ side. Clark et al. do not print the donor’s "
                    "5′ bases or the splint for this round; their cited method (Delley and "
                    "Abate 2021) uses a different seed and end oligo.",
                    washed_barcode_beads.state, capture_tail.state, splints.state),
                source=junction_source)
    donor_reference = deepcopy(capture_tail.state)
    donor_reference.ligation_end(
        "capture tail", tail_junction.name, kind="splinted", polarity="5-prime", owner="adapter",
        text="Inferred donor polarity from the reported addition of a terminal UMI–poly(T) block")
    graph.annotate(DetailView(
        "capture_tail_ligation", "INFERRED — capture-tail donor polarity",
        "The terminal UMI–poly(T) block is appended by ligation. This view marks the "
        "inferred receiving-side end of its donor. The paper does not print the splint "
        "that positions this end.",
        state=donor_reference))
    stopped_tail = after_heat("capture_tail", ligation_mix)
    wash = graph.input("barcode_workup", "TET bead washes after heat inactivation and pooling",
                       MaterialKind.CONDITION)
    bead = graph.product("barcoded_bead", bead_oligo().name, MaterialKind.MOLECULAR,
                         state=stopped_tail.state, inferred=True, source=unresolved)
    bead_waste = graph.product("barcode_wash_liquids", "Separated bead wash liquids",
                             MaterialKind.WASTE)
    graph.react("barcode_cleanup", "Pool and wash the completed prototype beads",
                StepKind.CLEANUP, ((stopped_tail, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (bead, bead_waste), source=source + "; Synthesis of barcoded bead templates")
    graph.discard(bead_waste, "Removed during recovery of the pooled bead preparation.")
    cells = graph.input("cells", "single-cell suspension", MaterialKind.BIOLOGICAL,
                        primary=True)
    loaded = graph.product("loaded_droplets", "cell-and-bead particle-templated droplets",
                           MaterialKind.BIOLOGICAL)
    excluded = graph.product("partition_loss", "Empty or multiply loaded droplets",
                             MaterialKind.MOLECULAR)
    graph.react("partition", "Vortex cells and beads into particle-templated droplets",
                StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL)),
                (loaded, excluded), changes_molecule=False)
    graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                                 "Recovery of other occupancy classes is unassigned."))
    lysis = graph.input("lysis_condition", "droplet lysis and emulsion-break condition",
                        MaterialKind.CONDITION)
    capture_primer = Construct(bead.state.strands["bead primer"].segs,
                               name="Recovered bead-bound capture primer")
    rna = graph.product("released_rna", "Captured cellular mRNA on the recovered beads",
                        MaterialKind.MOLECULAR, state=rt_scene(primer=capture_primer))
    primer = graph.product("released_bead_primer", "Capture primer on the recovered bead",
                           MaterialKind.OLIGO, state=capture_primer, inferred=True,
                           source=unresolved)
    graph.react("lysis", "Lyse cells at65°C for35min, then break the emulsion", StepKind.EXTRACTION,
                ((loaded, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (rna, primer))
    reverse_transcriptase = graph.input("reverse_transcriptase",
                                       "template-switching reverse transcriptase",
                                       MaterialKind.CATALYST)
    tso = graph.input("tso", "PIPS template-switching oligo in the RT master mix",
                      MaterialKind.OLIGO, state=tuple(tso_oligo()))
    first_reference = Construct([*primer.state, seg("Transcript-derived sequence", "X" * 28,
                                                    placeholder=True)],
                                name="PIP-seq first-strand cDNA")
    first_view = Scene()
    first_view.strand("bead cDNA", first_reference.segments, mod5="bead",
                      label="Bead-bound first-strand cDNA")
    first_strand = graph.product("first_strand", "Bead-primed cDNA", MaterialKind.MOLECULAR,
                                 state=first_view, chemical_state=first_reference,
                                 inferred=True, source=unresolved)
    carried_tso = graph.product("carried_tso", "PIPS_TSO already present in the same reaction",
                                MaterialKind.OLIGO, state=tso.state)
    carried_rt = graph.product("carried_rt", "Reverse transcriptase in the same reaction",
                               MaterialKind.CATALYST)
    graph.react("reverse_transcription", "The bead primer is extended into cDNA in bulk",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (tso, InputRole.STRUCTURAL), (reverse_transcriptase, InputRole.CATALYST)),
                (first_strand, carried_tso, carried_rt))
    native_strand = wta_template(first_strand.chemical_state)
    switched_strand = Scene()
    switched_strand.strand("First-strand cDNA", list(native_strand), mod5="bead",
                           label="Template-switched first-strand cDNA")
    switched_strand.note("First-strand cDNA", "Original RNA may co-enter the direct WTA mixture; hybrid extent is unassigned.")
    switched = graph.product("switched_cdna", "SMART-handle-flanked first-strand cDNA",
                             MaterialKind.MOLECULAR, state=switched_strand, chemical_state=native_strand, inferred=True,
                             source=unresolved)
    graph.react("template_switch", "Template switching adds the distal SMART handle",
                StepKind.TEMPLATE_SWITCHING,
                ((first_strand, InputRole.TEMPLATE), (carried_tso, InputRole.STRUCTURAL),
                 (carried_rt, InputRole.CATALYST)), (switched,))
    wta_oligo = PCRPrimer("PIPS_WTA_primer", rt.SMART_HANDLE, anneal_nt=len(rt.SMART_HANDLE))
    wta_primer_body = Construct([seg("PIPS_WTA_primer", wta_oligo.sequence, "tso")])
    wta_primer = graph.input("wta_primer", "single PIPS WTA primer stock",
                             MaterialKind.OLIGO, state=wta_primer_body)
    polymerase = graph.input("polymerase", "Source KAPA HiFi WTA master mix",
                             MaterialKind.CATALYST)
    first_copy = PrimerExtension(
        native_strand, wta_primer_body, len(rt.SMART_HANDLE),
        "The first WTA primer binds the copied TSO SMART handle on the switched strand.")
    copied_strand = first_copy.product("WTA first complementary strand")
    paired_scene = Scene()
    paired_scene.strand("switched", list(native_strand), label=native_strand.name, mod5="bead")
    paired_scene.anneal(
        "copied", list(copied_strand), to="switched",
        pair=(wta_oligo.name, "Copied SMART handle"), label=copied_strand.name,
        unpaired=tuple(seg.name for seg in copied_strand if seg.is_role_token()))
    paired_scene.strand("original RNA", [Segment("Original RNA", "[original RNA]", placeholder=True)],
                        label="Possible independent RNA carried into WTA")
    paired = graph.product("wta_paired_intermediate", "Representative duplex after the first WTA copy",
                           MaterialKind.MOLECULAR, state=paired_scene,
                           chemical_state=copied_strand)
    carried_primer = graph.product("carried_wta_primer", "PIPS WTA primer remaining in this reaction",
                                   MaterialKind.OLIGO, state=wta_primer.state)
    carried_mix = graph.product("carried_wta_mix", "KAPA HiFi WTA mix remaining in this reaction",
                                MaterialKind.CATALYST)
    graph.react("wta_first_copy", "Extend the first primer within the WTA reaction",
                StepKind.EXTENSION,
                ((switched, InputRole.TEMPLATE), (wta_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (paired, carried_primer, carried_mix), geometry=first_copy)
    geometry = PCRGeometry.symmetric(
        paired.chemical_state, wta_oligo,
        statement="The source primer binds opposite SMART sites on the first paired WTA intermediate. "
                  "The bead spacer lies outside the amplified interval.")
    amplicon = pcr_product(geometry, wta_primer_body, wta_primer_body,
                           name="PIP-seq WTA amplicon", whole_placeholders=True)
    wta = graph.product("wta_cdna", "Whole-transcriptome-amplified cDNA",
                        MaterialKind.MOLECULAR, state=amplicon)
    graph.react("wta_pcr", "WTA copies the interval bounded by the two SMART sites", StepKind.PCR,
                ((paired, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL),
                 (carried_mix, InputRole.CATALYST)), (wta,),
                geometry=geometry, relations=(MolecularRelation.PCR_PRODUCT,))
    filter_stock = graph.input("wta_filter", "Source Spin-X filter", MaterialKind.SELECTION)
    filtered = graph.product("filtered_cdna", "Amplified cDNA after Spin-X filtration",
                             MaterialKind.MOLECULAR, state=wta.state)
    hydrogels = graph.product("retained_hydrogels", "Filter-retained hydrogel particles",
                              MaterialKind.WASTE)
    graph.react("filter_wta", "Remove barcoded hydrogel particles by Spin-X filtration",
                StepKind.CLEANUP, ((wta, InputRole.TEMPLATE), (filter_stock, InputRole.SELECTION)),
                (filtered, hydrogels))
    graph.discard(hydrogels, "Filter-retained material lies outside the cDNA preparation.")
    beads = graph.input("ampure_wta", "Source 0.6× AMPure XP purification", MaterialKind.SELECTION)
    purified = graph.product("purified_wta", "Purified amplified cDNA for Nextera XT",
                             MaterialKind.MOLECULAR, state=filtered.state)
    rejected = graph.product("ampure_rejects", "AMPure cleanup excluded material",
                             MaterialKind.WASTE)
    graph.react("clean_wta", "Recover amplified cDNA from 0.6× AMPure XP cleanup",
                StepKind.CLEANUP, ((filtered, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (purified, rejected))
    graph.discard(rejected, "Physical cleanup fractions outside recovered cDNA.")
    tn5_adapter = graph.input("tn5_adapter", "Nextera XT loaded adapter contribution",
                              MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Nextera XT transposase contribution", MaterialKind.CATALYST)
    bead_side = complement_segments(purified.state.segments)
    bead_region = bead_side[:len(primer.state.segments) - 1]
    tagged_preview = Scene.duplex(
        [*bead_region, seg("Transcript-derived sequence", "X" * 24, placeholder=True)],
        label="INFERRED — retained internal duplex interval of a bead-end fragment",
        unpaired=tuple(seg.name + "'" for seg in bead_region if seg.is_role_token()),
    )
    tagged_preview.note(
        "top", "The retained SMART handle and adjacent bead junction come from amplified cDNA. "
        "This regional view does not draw the distal Tn5 join; the N70x contact appears on the bead-end reference.")
    tagged = graph.product(
        "tagged_cdna", "Tagmented WTA mixture, including fragments lacking the selected end pair",
        MaterialKind.MOLECULAR, state=tagged_preview)
    graph.react("tagmentation", "Tagment the amplified cDNA", StepKind.TAGMENTATION,
                ((purified, InputRole.TEMPLATE), (tn5_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,))
    xt_source = "PIP-seq published Methods, PMC10635830 line 267; Illumina 15031942 v03, pp. 6–7 comparator"
    nt = graph.input("xt_neutralization", "Nextera XT tagmentation neutralization condition",
                     MaterialKind.CONDITION, source=xt_source, inferred=True)
    ready = graph.product("neutralized_tagged_cdna", "Conditionally neutralized tagged cDNA",
                          MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    graph.react("neutralize_tagged_cdna", "INFERRED — neutralize the tagged cDNA before indexing",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (nt, InputRole.CONDITION)),
                (ready,), changes_molecule=False, source=xt_source,
                reason="The historical XT guide supports direct PCR on the neutralized mixture. "
                       "The study used its own P5 primer and does not state its kit revision.")
    graph.declare_reviewed_scope((nt.id, "neutralize_tagged_cdna"), xt_source)
    p5 = graph.input("p5_primer", "Published bead-end-selective P5 primer",
                     MaterialKind.OLIGO, state=p5_library_primer())
    p7 = graph.input("p7_primer", "Standard Nextera N70x indexed P7 primer (member per library not reported)",
                     MaterialKind.OLIGO, inferred=True, state=Construct([
                         seg("P7", il.P7, "p7", inferred=True),
                         seg("N70x i7 index", "N" * 8, "cbc", placeholder=True, inferred=True,
                             feature=I7_FEATURE),
                         seg("s7", nx.S7, "s7", inferred=True),
                     ], name="Nextera N70x primer family"))
    xt_pcr_mix = graph.input("xt_pcr_mix", "Nextera XT library PCR catalyst contribution",
                             MaterialKind.CATALYST)
    final = final_library()
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            inferred=True, source=unresolved)
    graph.react("library_pcr", "Select the bead end and PCR-complete the library", StepKind.PCR,
                ((ready, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (xt_pcr_mix, InputRole.CATALYST)), (library,),
                geometry=StrandPCRGeometry(
                    ready.state,
                    (PCRStrandContact("bottom", p5.id, p5.state, len(rt.SMART_HANDLE) + 2),),
                    "The published P5 primer binds the copied SMART handle and the two adjacent "
                    "bead-junction bases on this retained regional strand. The N70x s7 contact "
                    "is shown on the copied bead-end reference; the Tn5 join on this "
                    "regional strand is not drawn."),
                source=unresolved)
    reference = tagged_pcr_reference()
    graph.annotate(DetailView(ready.id, "INFERRED — P5/N7xx contacts on a copied bead-end fragment",
                              reference.statement, state=reference.rows()))
    acquisition_source = "PIP-seq protocol, published Methods, PMC10635830 JATS line 267"
    other_libraries = graph.input("other_libraries", "Other independently indexed PIP-seq libraries",
                                  MaterialKind.LIBRARY, source=acquisition_source)
    pool = graph.product("library_pool", "Production sequencing library pool",
                         MaterialKind.LIBRARY, state=library.state)
    graph.react("pool_libraries", "Pool independently indexed libraries for sequencing",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=acquisition_source)
    phix = graph.input("phix_control", "Independent PhiX control library at the reported 15% spike-in",
                       MaterialKind.MOLECULAR, source=acquisition_source)
    instrument = graph.input("nextseq_2000", "Illumina NextSeq 2000",
                             MaterialKind.CONDITION, source=acquisition_source)
    mix = graph.product("pool_with_phix", "Pooled PIP-seq libraries with independent PhiX control",
                        MaterialKind.LIBRARY, state=pool.state)
    graph.react("add_phix", "Mix the selected library pool with the reported PhiX control",
                StepKind.POOL, ((pool, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE)),
                (mix,), changes_molecule=False, source=acquisition_source)
    loaded = graph.product("loaded_pool", "Library mixture submitted to NextSeq 2000",
                           MaterialKind.LIBRARY, state=mix.state)
    graph.react("load_library_pool", "Submit the mixed library pool for acquisition",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((other_libraries.id, "pool_libraries", pool.id, phix.id,
                                  "add_phix", mix.id, instrument.id, "load_library_pool",
                                  loaded.id), acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=loaded.state, primers=SEQ_PRIMERS, acquired_roles=RUN_ROLES,
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex",
                   "Read 2": "include"},
        limitation="Clark et al. do not print the prototype barcode blocks or splints, so the cell-barcode cycle boundaries are not drawn."))
    graph.declare_reviewed_scope((
        "bead_seed", "barcode_cassettes", "barcode_splints", "ligase",
        "bead_splint_annealing", "bead_ligation", "capture_tail", "capture_tail_ligation",
        "barcode_workup", "barcode_cleanup", "cells",
        "partition", "lysis_condition", "lysis", "reverse_transcriptase",
        "reverse_transcription", "tso", "template_switch", "wta_primer",
        "polymerase", "wta_first_copy", "wta_pcr",
        "wta_filter", "filter_wta", "ampure_wta", "clean_wta", "tn5_adapter", "tn5", "tagmentation",
        "p5_primer", "p7_primer", "xt_pcr_mix", "library_pcr", "library"), source)
    return graph.require_publishable()
