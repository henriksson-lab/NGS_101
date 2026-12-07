"""TrAC-looping molecular model (Lai et al. 2018)."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      annotation_rows, complement_segments, oligo)
from circular import CircularizationGeometry, ClosedCircle
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)
from protocol_model import molecule, role

BIO67F = "CTGTCTCTTATACACATCTCCGAGCCCACGAGACTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
BP67R = "CTGTCTCTTATACACATCTGACGCTGCCGACGAGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
SPACER = BIO67F[len(nx.ME_RC):-len(nx.ME)]
if BP67R != revcomp(BIO67F):
    raise ValueError("source Bio67F/67bpR duplex does not pair")
LINKER_SEGMENTS = (Segment("ME A", nx.ME_RC, "me"),
                   Segment("linker spacer", SPACER, "linker"),
                   Segment("ME B", nx.ME, "me"))
if "".join(s.top for s in LINKER_SEGMENTS) != BIO67F:
    raise ValueError("local linker differs from source Bio67F")
CONTACT_LINEAR = Construct([Segment("contact locus A", "X"*24, placeholder=True),
                            *LINKER_SEGMENTS,
                            Segment("contact locus B", "X"*24, placeholder=True)],
                           name="representative bivalent contact")


def linker_scene():
    sc = Scene()
    sc.strand("Bio67F", [Segment("source Bio67F", BIO67F)], mod5="phosphate")
    sc.anneal("67bpR", [Segment("source67bpR", BP67R)], to="Bio67F",
              pair=("source67bpR", "source Bio67F"), mod5="phosphate")
    sc.note("Bio67F", "Source internal biotin-dT at nucleotide 35 (one-based); not a terminal biotin.")
    return sc

CONTACT_CIRCLE = ClosedCircle(CONTACT_LINEAR,
                              CONTACT_LINEAR.segments[-1].name,
                              CONTACT_LINEAR.segments[0].name)


def rca_scene():
    """Representative full duplex traversal within the heterogeneous RCA material."""
    n701_site = revcomp(nx.READ2_PRIMER)
    if n701_site + nx.READ1_PRIMER != BIO67F:
        raise ValueError("the two indexing primer footprints must partition the source linker")
    repeat = (
        CONTACT_LINEAR.segments[0],
        Segment("N701 binding region", n701_site, inferred=True),
        Segment("N501 arm", nx.READ1_PRIMER, inferred=True),
        CONTACT_LINEAR.segments[-1],
    )
    repeats = [
        Segment(f"repeat {number}: {part.name}", part.top, part.tag,
                placeholder=part.placeholder, inferred=True, length_bp=part.length_bp)
        for number in range(1, 4)
        for part in repeat
    ]
    sc = Scene.duplex(repeats, label="INFERRED — representative TempliPhi concatemer duplex")
    sc.mark("bottom", "repeat 1: N501 arm'", "N501: extension toward the next repeat")
    sc.mark("top", "repeat 2: N701 binding region", "N701: extension toward the previous repeat")
    sc.junction("top", "repeat 1: contact locus B", "repeat 2: contact locus A",
                "copied circle closure")
    return sc


def bridge_scene():
    sc = Scene.duplex(list(CONTACT_LINEAR), label="two accessible loci")
    sc.junction("top", "contact locus A", "ME A", "Tn5 insertion")
    sc.junction("top", "ME B", "contact locus B", "Tn5 insertion")
    sc.note("top", "tetrameric Tn5 inserts the same short linker into two chromatin regions in trans")
    sc.labels("top")
    return sc



def local_transposition_gap(*, extended=False):
    """One local repair site in the orientation of a continuous template strand."""
    left = Segment("Genomic flank A", "X" * 8, placeholder=True)
    gap = Segment("Nine-base template interval", "X" * 9, placeholder=True)
    right = Segment("Genomic flank B", "X" * 8, placeholder=True)
    left_copy, gap_copy, right_copy = tuple(reversed(complement_segments((left, gap, right))))
    scene = Scene()
    scene.strand("template", [left, gap, right], label="Selected continuous genomic template")
    scene.anneal("left strand", [left_copy], to="template", pair=(left_copy.name, left.name),
                 label="Adjacent genomic strand")
    scene.anneal("extended strand", [right_copy, gap_copy] if extended else [right_copy],
                 to="template", pair=(right_copy.name, right.name), mod3="OH",
                 label="Gap-filled projection; adjacent nick state open" if extended
                 else "Recessed 3′ end before gap repair")
    scene.mark("template", gap.name, "Copied during gap repair" if extended else "Unpaired nine-base interval")
    return scene


N501 = il.P5 + "TAGATCGC" + nx.READ1_PRIMER
N701 = il.P7 + "TCGCCTTA" + nx.READ2_PRIMER
FINAL_LIBRARY = Construct([
    Segment("P5", il.P5, "p5"),
    Segment("N501 index", "TAGATCGC", "cbc", feature=feature("sample_i5", "sample_index", "whitelist", whitelist="TrAC Supplementary Table2")),
    Segment("Read1 site", nx.READ1_PRIMER, "r1"),
    Segment("RCA-derived contact insert", "X"*36, placeholder=True),
    Segment("Read2 site reverse complement", revcomp(nx.READ2_PRIMER), "r2"),
    Segment("N701 index reverse complement", revcomp("TCGCCTTA"), "cbc", feature=feature("sample_i7", "sample_index", "whitelist", whitelist="TrAC Supplementary Table2")),
    Segment("P7 reverse complement", il.P7_RC, "p7")], name="TrAC-looping N501/N701 library")
SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS)):
    raise ValueError("invalid TrAC endpoint: " + "; ".join(problems))


def final_rows():
    sc = Scene.duplex(list(FINAL_LIBRARY), label="paired-end library")
    sc.labels("top")
    return [*sc.rows(), *annotation_rows(FINAL_LIBRARY)]


def workflow():
    wf = Workflow(MolecularState("Bivalent transposition in intact chromatin", tuple(bridge_scene().rows())))
    wf.react("Digest genomic arms with a four-base cutter and capture biotinylated products",
             bridge_scene().rows(), note="The bridge, not proximity ligation, records the contact.")
    wf.react("Intramolecular circularization with T7 DNA ligase", bridge_scene().rows(),
             note="Dilute ligation closes each enriched contact molecule into a circle.")
    wf.react("Rolling-circle amplification", rca_scene().rows(),
             note="TempliPhi amplification copies the circle before indexed library PCR.")
    wf.react("N501/N701 indexed PCR", final_rows(),
             note="The printed primers complete canonical Nextera-compatible P5 and P7 ends.")
    return wf


TITLE = "TrAC-looping — contacts captured by bivalent Tn5 insertion"
NOTES = "01_trac-looping.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41592-018-0107-y">'
          'Lai et al., <i>Nature Methods</i> (2018)</a>.')
SUMMARY = ("A tetrameric Tn5 complex inserts a biotinylated two-ME linker across two nearby "
           "accessible chromatin regions. Restriction digestion, affinity capture, circle formation "
           "and rolling-circle amplification recover the linked pair without Hi-C proximity ligation.")
CAVEAT = ("The local linker duplex follows printed Bio67F/67bpR; the former repeated-ME orientation was a repository error. This graph traces the NlaIII aliquot; the source's parallel MluCI aliquot is not reconstructed. INFERRED — contact-circle flanks and RCA traversal represent a selected path through the heterogeneous experimental products.")
FINAL_CAPTION = "PCR-completed Nextera-compatible molecule copied from a circularized TrAC contact product."
SEQUENCING_INTRO = ("The reported HiSeq 2500 paired reads enter opposite genomic regions in the "
                    "selected library model. The printed N5xx/N7xx primers install two physical "
                    "indexes; the diagram shows compatible index primer sites.")


def oligos():
    yield oligo("ME3ddCTPtop", [Segment("modified ME top", "CTGTCTCTTATACACATCTCTGATGGCGCGAGGGA", "me")], mods="5′ phosphate; 3′ /3ddCTP/")
    yield oligo("5NH2MEbottom", [Segment("modified ME bottom", "TCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG", "me")], mods="5′ /5AmC6/")
    yield oligo("Bio67F", [Segment("bivalent top strand", BIO67F, "me")], mods="5′ phosphate; internal biotin-dT")
    yield oligo("67bpR", [Segment("bivalent bottom strand", BP67R, "me")], mods="5′ phosphate")
    yield oligo("N501, example i5 PCR primer", [Segment("indexed P5 primer", "AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG", "p5")])
    yield oligo("N701, example i7 PCR primer", [Segment("indexed P7 primer", "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG", "p7")])


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    chromatin = graph.input(
        "chromatin", "intact chromatin", MaterialKind.BIOLOGICAL,
        state=molecule("intact chromatin", (role("spatially proximal accessible loci"),)),
        primary=True)
    linker = graph.input("bivalent_linker", "published biotinylated bivalent-ME linker",
                         MaterialKind.ADAPTER, state=linker_scene())
    tn5 = graph.input("tetrameric_tn5", "tetrameric Tn5 transposase complex",
                      MaterialKind.CATALYST)
    bridged = graph.product("bridged_contacts", "bivalently tagmented chromatin contacts",
                            MaterialKind.MOLECULAR, state=bridge_scene())
    tn5_waste = graph.product("tn5_waste", "candidate non-contact or library-ineligible Tn5 products",
                              MaterialKind.MOLECULAR, inferred=True)
    graph.react("bivalent_tagmentation", "Insert one bivalent linker across nearby loci",
                StepKind.TAGMENTATION,
                ((chromatin, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (bridged, tn5_waste))
    graph.mark_terminal(Terminal(tn5_waste.id, Disposition.UNRESOLVED, "Candidate products, not an established measured population; loss of contact configuration or PCR eligibility does not prove physical removal."))
    stop = graph.input("transposition_stop", "EDTA and SDS transposition stop", MaterialKind.CONDITION)
    proteinase = graph.input("proteinase", "Proteinase K in the same stop addition", MaterialKind.CATALYST)
    quenched = graph.product("quenched_contacts", "Stopped transposition mixture",
                             MaterialKind.MOLECULAR,state=bridged.state)
    graph.react("stop_tagmentation","Stop transposition with the EDTA/SDS/Proteinase K addition",
                StepKind.QUENCHING,((bridged,InputRole.TEMPLATE),(stop,InputRole.CONDITION),
                                   (proteinase,InputRole.CATALYST)),(quenched,),changes_molecule=False)
    released = graph.product("released_contact_dna", "Deproteinized transposition mixture",
                             MaterialKind.MOLECULAR,state=bridged.state)
    graph.react("release_dna","Reverse crosslinks and digest protein with the carried Proteinase K",
                StepKind.DEPROTEINIZATION,((quenched,InputRole.TEMPLATE),(proteinase,InputRole.CATALYST)),
                (released,))
    solvent = graph.input("release_extraction_solvent","Phenol–chloroform",MaterialKind.CONDITION)
    aqueous = graph.product("release_aqueous_dna","Extracted aqueous DNA fraction",MaterialKind.MOLECULAR,
                            state=released.state)
    residue = graph.product("release_extraction_waste","Removed extraction fractions",MaterialKind.WASTE)
    graph.react("extract_released_dna","Extract the deproteinized DNA with phenol–chloroform",
                StepKind.EXTRACTION,((released,InputRole.TEMPLATE),(solvent,InputRole.CONDITION)),
                (aqueous,residue),changes_molecule=False)
    graph.discard(residue,"Excluded from aqueous DNA recovery.")
    ethanol = graph.input("release_precipitation_ethanol","Ethanol precipitation and EB recovery",
                          MaterialKind.SELECTION)
    purified = graph.product("purified","Purified transposition products recovered in EB",
                             MaterialKind.MOLECULAR,state=aqueous.state)
    waste = graph.product("release_precipitation_waste","Unretained precipitation fraction",MaterialKind.WASTE)
    graph.react("precipitate_released_dna","Precipitate extracted DNA and resuspend the pellet",
                StepKind.CLEANUP,((aqueous,InputRole.TEMPLATE),(ethanol,InputRole.SELECTION)),
                (purified,waste),changes_molecule=False)
    graph.discard(waste,"Outside the recovered DNA preparation.")
    repair = graph.input("gap_polymerase", "T4 DNA polymerase with dNTPs", MaterialKind.CATALYST)
    repair_source = "Lai et al. published PMC7212307 Methods line 157"
    repaired = graph.product("repaired", "gap-repaired transposition products",
                             MaterialKind.MOLECULAR, state=purified.state)
    graph.react("gap_repair", "Fill the transposition gaps with T4 DNA polymerase",
                StepKind.END_REPAIR, ((purified, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
                (repaired,), source=repair_source)
    graph.annotate(DetailView(purified.id, "INFERRED — local nine-base transposition gap",
                              "The publication specifies the gap length. The drawing selects one orientation "
                              "without assigning the genomic sequence or its exact register on the bivalent bridge.",
                              state=local_transposition_gap()))
    graph.annotate(DetailView(repaired.id, "INFERRED — local paired bases after gap repair",
                              "T4 DNA polymerase supplies the copied interval. A nick may remain at the adjacent "
                              "strand junction; the figure assigns no covalent seal there.",
                              state=local_transposition_gap(extended=True)))
    ampure = graph.input("ampure", "AMPure XP recovery of fragments greater than 300 bp", MaterialKind.SELECTION)
    selected = graph.product("selected", "size-retained gap-repaired DNA",
                             MaterialKind.MOLECULAR, state=repaired.state)
    short = graph.product("short", "unrecovered short DNA", MaterialKind.WASTE)
    graph.react("initial_size_selection", "Recover greater-than 300 bp DNA before restriction digestion", StepKind.SELECTION,
                ((repaired, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (selected, short))
    graph.discard(short, "not recovered in the selected DNA fraction")
    nla = graph.product("nla_aliquot", "NlaIII digestion aliquot",
                        MaterialKind.MOLECULAR, state=selected.state)
    mlu = graph.product("mlu_aliquot", "parallel MluCI aliquot",
                        MaterialKind.MOLECULAR, state=selected.state)
    graph.react("split_digests", "Split eluate into NlaIII and MluCI aliquots", StepKind.SPLIT,
                ((selected, InputRole.TEMPLATE),), (nla, mlu), changes_molecule=False)
    graph.mark_terminal(Terminal(mlu.id, Disposition.UNRESOLVED, "The source processes this parallel aliquot with MluCI; its full downstream molecular path is outside the selected NlaIII trace."))
    cutter = graph.input("four_base_cutter", "NlaIII restriction enzyme (selected aliquot)",
                         MaterialKind.CATALYST)
    digested = graph.product("digested_contacts", "restriction-trimmed bivalent contact products",
                             MaterialKind.MOLECULAR, state=bridged.state)
    graph.react("digest", "Digest the selected aliquot with NlaIII",
                StepKind.DIGESTION,
                ((nla, InputRole.TEMPLATE), (cutter, InputRole.CATALYST)),
                (digested,))
    streptavidin = graph.input("streptavidin", "streptavidin capture beads",
                               MaterialKind.SELECTION)
    captured = graph.product("captured_contacts", "biotinylated bivalent contact products",
                             MaterialKind.MOLECULAR, state=digested.state)
    unbound = graph.product("unbound_fragments", "Excluded streptavidin capture fraction",
                            MaterialKind.WASTE)
    graph.react("capture", "Capture the biotinylated bivalent products",
                StepKind.AFFINITY_CAPTURE,
                ((digested, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, unbound))
    graph.discard(unbound, "Excluded capture fraction; its composition remains open.")
    wash = graph.input("capture_wash_buffer", "Source B/W buffer with Triton X-100",
                       MaterialKind.CONDITION)
    washed = graph.product("washed_capture", "Beads retained through three washes",
                           MaterialKind.MOLECULAR, state=captured.state)
    wash_waste = graph.product("capture_washes", "Removed capture wash fractions", MaterialKind.WASTE)
    graph.react("wash_capture", "Wash captured DNA on the beads", StepKind.CLEANUP,
                ((captured, InputRole.TEMPLATE), (wash, InputRole.CONDITION)), (washed, wash_waste))
    graph.discard(wash_waste, "Removed physical wash fractions.")
    release = graph.input("capture_elution", "Source SDS elution buffer", MaterialKind.CONDITION)
    pk = graph.input("capture_proteinase", "Source Proteinase K", MaterialKind.CATALYST)
    released = graph.product("released_capture_dna", "Released DNA and associated material",
                             MaterialKind.MOLECULAR, state=washed.state)
    residual_beads = graph.product("capture_residual_beads", "Bead fraction after DNA elution",
                                   MaterialKind.MOLECULAR)
    graph.react("elute_capture", "Release captured DNA with SDS and Proteinase K", StepKind.EXTRACTION,
                ((washed, InputRole.TEMPLATE), (release, InputRole.CONDITION),
                 (pk, InputRole.CATALYST)), (released, residual_beads))
    graph.mark_terminal(Terminal(residual_beads.id, Disposition.UNRESOLVED,
                                 "Residual bead-associated material outside the recovered eluate."))
    solvent = graph.input("capture_extraction_solvent", "Source phenol-chloroform", MaterialKind.CONDITION)
    aqueous = graph.product("capture_aqueous_dna", "Aqueous DNA fraction",
                            MaterialKind.MOLECULAR, state=released.state)
    organic = graph.product("capture_extraction_waste", "Excluded extraction fraction", MaterialKind.WASTE)
    graph.react("extract_capture_dna", "Recover the aqueous DNA fraction", StepKind.CLEANUP,
                ((released, InputRole.TEMPLATE), (solvent, InputRole.CONDITION)), (aqueous, organic))
    graph.discard(organic, "Excluded organic and interphase material.")
    ethanol = graph.input("capture_precipitation_ethanol", "Source ethanol", MaterialKind.CONDITION)
    eluted = graph.product("eluted", "Recovered DNA for circularization",
                           MaterialKind.MOLECULAR, state=aqueous.state)
    precip_waste = graph.product("capture_precipitation_waste", "Excluded precipitation fraction",
                                 MaterialKind.WASTE)
    graph.react("recover_capture_dna", "Recover captured DNA by ethanol precipitation", StepKind.CLEANUP,
                ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)), (eluted, precip_waste))
    graph.discard(precip_waste, "Excluded precipitation supernatant.")
    t7_ligase = graph.input("t7_ligase", "T7 DNA ligase", MaterialKind.CATALYST)
    circles = graph.product(
        "contact_circles", "intramolecularly circularized TrAC contact molecules",
        MaterialKind.MOLECULAR, state=CONTACT_CIRCLE)
    graph.react("circularize", "Intramolecularly circularize captured products",
                StepKind.CIRCULARIZATION,
                ((eluted, InputRole.TEMPLATE), (t7_ligase, InputRole.CATALYST)),
                (circles,), geometry=CircularizationGeometry.known(
                    "double-strand intramolecular ligation",
                    statement="The defining protocol dilute-ligates captured contact molecules with T7 DNA ligase."))
    rca_source = "Published Lai et al., PMC7212307 Methods line 159, circle recovery and TempliPhi preparation"
    ethanol_rca = graph.input("circle_precipitation_ethanol", "Ethanol for recovery after circularization",
                              MaterialKind.CONDITION)
    recovered = graph.product("recovered_circles", "Recovered DNA fraction after circularization",
                              MaterialKind.MOLECULAR, state=circles.state)
    residual = graph.product("circle_precipitation_waste", "Excluded precipitation fraction", MaterialKind.WASTE)
    graph.react("recover_circularized_dna", "Recover the circularization products by ethanol precipitation",
                StepKind.CLEANUP, ((circles, InputRole.TEMPLATE),(ethanol_rca, InputRole.CONDITION)),
                (recovered, residual), changes_molecule=False, source=rca_source)
    graph.discard(residual, "Excluded precipitation fraction. The molecular composition is unassigned.")
    sampling_buffer = graph.input("templi_sampling_buffer", "TempliPhi sampling buffer",
                                  MaterialKind.CONDITION)
    heat = graph.input("templi_denaturation", "97 °C denaturation followed by cooling on ice",
                       MaterialKind.CONDITION)
    rca_prepared = graph.product("prepared_rca_template", "Recovered DNA resuspended and denatured for RCA",
                                 MaterialKind.MOLECULAR, state=molecule("RCA precursor",
                                     (role("Denatured circle-derived DNA; strand topology unassigned"),)))
    graph.react("prepare_rca_template", "Resuspend the recovered DNA and denature before RCA",
                StepKind.THERMAL_TREATMENT, ((recovered, InputRole.TEMPLATE),
                (sampling_buffer, InputRole.CONDITION), (heat, InputRole.CONDITION)),
                (rca_prepared,), changes_molecule=False, source=rca_source)
    graph.declare_reviewed_scope((ethanol_rca.id, "recover_circularized_dna", sampling_buffer.id,
                                  heat.id, "prepare_rca_template"), rca_source)
    phi29 = graph.input("phi29", "TempliPhi phi29 DNA polymerase",
                        MaterialKind.CATALYST)
    hexamers = graph.input("rca_hexamers", "TempliPhi kit random hexamer primer pool",
                           MaterialKind.OLIGO)
    rca = graph.product("rca_product", "rolling-circle-amplified TrAC contact DNA",
                        MaterialKind.MOLECULAR, state=rca_scene(), inferred=True)
    graph.react("rca", "Rolling-circle amplify the contact circles", StepKind.EXTENSION,
                ((rca_prepared, InputRole.TEMPLATE), (hexamers, InputRole.STRUCTURAL), (phi29, InputRole.CATALYST)), (rca,))
    n501 = graph.input("n501", "published N501 indexed PCR primer",
                       MaterialKind.OLIGO, state=Construct([Segment("N501", N501)]))
    n701 = graph.input("n701", "published N701 indexed PCR primer",
                       MaterialKind.OLIGO, state=Construct([Segment("N701", N701)]))
    pcr_source = "Published TrAC-looping Methods, PMC7212307 line 159"
    mix = graph.input("index_pcr_mix", "25 µL NEB Phusion HF master mix",
                      MaterialKind.MOLECULAR, source=pcr_source)
    polymerase = graph.product("pcr_polymerase", "Polymerase in the supplied Phusion HF mix",
                               MaterialKind.CATALYST)
    components = graph.product("pcr_mix_components", "Other Phusion HF mix components",
                               MaterialKind.MOLECULAR)
    graph.react("index_pcr_inventory", "Identify co-present Phusion HF mix contributions",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (polymerase, components),
                changes_molecule=False, source=pcr_source)
    water = graph.input("index_pcr_water", "23 µL water added separately",
                        MaterialKind.CONDITION, source=pcr_source)
    aliquot = graph.product("index_pcr_aliquot", "One microlitre of RCA material for indexing",
                            MaterialKind.MOLECULAR, state=rca.state)
    reserve = graph.product("index_pcr_reserve", "Remaining RCA stock",
                            MaterialKind.MOLECULAR, state=rca.state)
    graph.react("sample_rca", "Transfer the source RCA aliquot to PCR", StepKind.SPLIT,
                ((rca, InputRole.TEMPLATE),), (aliquot, reserve),
                changes_molecule=False, source=pcr_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Remaining stock outside the PCR aliquot."))
    # Crop from repeat 1's forward arm to repeat 2's reverse contact.
    rca_window = Construct(aliquot.state.strands["top"].segs[2:6],
                           name="One selected adjacent-repeat window on the RCA strand")
    window_pcr = PCRGeometry.exact(
        rca_window,
        PCRPrimer("N501", N501, len(nx.READ1_PRIMER)),
        PCRPrimer("N701", N701, len(nx.READ2_PRIMER)),
        statement="The source oligos face inward across the copied circle closure in "
                  "this selected window. Additional repeated sites occur on intact RCA strands.")
    graph.annotate(DetailView(aliquot.id, "INFERRED — N501 and N701 on one adjacent-repeat window",
                              window_pcr.statement, state=window_pcr.rows()))
    graph.declare_reviewed_scope((mix.id, water.id, "index_pcr_inventory", "sample_rca"), pcr_source)
    library = graph.product("amplified_library", FINAL_LIBRARY.name,
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("indexed_pcr", "Amplify RCA product with N501/N701 for 11 cycles",
                StepKind.PCR,
                ((aliquot, InputRole.TEMPLATE), (n501, InputRole.STRUCTURAL),
                 (n701, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (components, InputRole.STRUCTURAL), (water, InputRole.CONDITION)),
                (library,), geometry=PCRGeometry.unavailable(
                    aliquot.state,
                    reason="N501 and N701 face inward across the copied closure between adjacent linker repeats. The selected duplex represents one path through the heterogeneous RCA material."))
    gel = graph.input("size_gel", "E-gel 250–650 bp recovery interval", MaterialKind.SELECTION)
    final = graph.product("sequencing_library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    offsize = graph.product("offsize", "products outside recovered E-gel interval", MaterialKind.WASTE)
    graph.react("final_size_selection", "Recover 250–650 bp PCR products from E-gel", StepKind.SELECTION,
                ((library, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (final, offsize))
    graph.discard(offsize, "outside recovered E-gel size interval")
    graph.sequence(final, SequencingPlan(
        library=final.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="Published Methods report paired-end HiSeq 2500 sequencing after gel recovery. "
                   "The acquired read lengths and index-read settings remain unassigned."))
    graph.declare_reviewed_scope((
        "chromatin", "bivalent_linker", "tetrameric_tn5", "bivalent_tagmentation",
        "four_base_cutter", "digest", "streptavidin", "capture", "t7_ligase",
        "circularize", "phi29", "rca_hexamers", "rca", "n501", "n701", "pcr_polymerase",
        "indexed_pcr", "sequencing_library", "transposition_stop", "stop_tagmentation", "proteinase", "release_dna",
        "release_extraction_solvent", "extract_released_dna", "release_precipitation_ethanol",
        "precipitate_released_dna", "gap_polymerase", "gap_repair",
        "ampure", "initial_size_selection", "split_digests", "capture_wash_buffer", "wash_capture", "capture_elution", "capture_proteinase",
        "elute_capture", "capture_extraction_solvent", "extract_capture_dna",
        "capture_precipitation_ethanol", "recover_capture_dna", "size_gel", "final_size_selection"), SOURCE)
    return graph.require_publishable()
