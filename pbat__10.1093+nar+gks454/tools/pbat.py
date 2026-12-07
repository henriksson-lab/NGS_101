"""Miura et al. amplification-free PBAT model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Row, Scene, Segment, complement_segments
from chromatin_epigenetics import pbat_priming_scene
from pcr import PrimerExtension
from protocol_graph import (Disposition, Input, InputRole, Material, MaterialKind,
                            ProtocolGraph, SequencingPlan, Step, StepKind, Terminal)

TITLE = "PBAT — post-bisulfite adaptor tagging"
NOTES = "01_pbat.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1093/nar/gks454">Miura et al., <i>Nucleic Acids Research</i> (2012)</a>.'
CAVEAT = ("The original amplification-free route is shown. The opposite-strand reads "
          "reported by the article have a plausible mechanism in Supplementary Figure S3; "
          "this graph does not establish that mechanism or represent their molecular branch. "
          "Exact single-end cycle lengths vary across the published datasets.")
SUMMARY = "The walkthrough starts with fragmented single-stranded DNA from bisulfite conversion. Two successive random-primer extensions install the sequencing handles. Read 1 reports the strand complementary to the converted DNA and is generally G-poor. Table 1 lists 101-, 116-, or 121-base single-end reads across different libraries."
BIOPEA2 = il.TRUSEQ_READ1
PE_REVERSE = il.P7
PRIMER3 = il.P5 + il.TRUSEQ_READ1[4:]
FINAL_LIBRARY = Construct([
    Segment("P5", il.P5, "p5"), Segment("Read 1 arm remainder", BIOPEA2[4:], "r1"),
    Segment("first random N4", "N" * 4, placeholder=True),
    Segment("directional PBAT insert", "X" * 36, placeholder=True),
    Segment("second random N4 reverse complement", "N" * 4, placeholder=True),
    Segment("P7 reverse complement", il.P7_RC, "p7"),
], name="amplification-free PBAT sequencing template")
SEQ_PRIMERS = (sp.TRUSEQ["R1"],)
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=("Read 1",)):
    raise ValueError("invalid PBAT read layout: " + "; ".join(problems))
FINAL_CAPTION = "Amplification-free PBAT template after Primer-3 extension. The two N4 tracts record the random priming sites; the original protocol has no sample index."
SEQUENCING_INTRO = "The original GAIIx/HiSeq protocol produces a single Read 1 from the strand complementary to bisulfite-converted DNA; reads are consequently generally G-poor."

def primer3_template() -> Construct:
    """The completed PE-reverse strand after denaturation in the elution mix."""
    first_orientation = [
        Segment("BioPEA2 arm", BIOPEA2, "r1"),
        *FINAL_LIBRARY.segments[2:],
    ]
    return Construct(complement_segments(first_orientation),
                     name="INFERRED completed second strand before Primer-3")


def primer3_copy(template: Construct, primer: Construct) -> PrimerExtension:
    return PrimerExtension(
        template, primer, len(BIOPEA2),
        "INFERRED exact BioPEA2-derived site. The published elution and size-fractionation "
        "method uses Primer-3 to add the P5 tail and make the released DNA double-stranded.",
    )



def oligos():
    return [f"BioPEA2N4: 5′-biotin-{BIOPEA2}NNNN-3′",
            f"PE-reverse-N4: 5′-{PE_REVERSE}NNNN-3′",
            f"Primer-3: 5′-{PRIMER3}-3′"]


def primer_state(name, handle, *, random=False, biotin=False):
    scene = Scene()
    segments = [Segment(name + " handle", handle)]
    if random:
        segments.append(Segment(name + " random tetramer", "NNNN"))
    scene.strand(name, segments, mod5="biotin" if biotin else "")
    return scene


def sections():
    return [
        ("Bisulfite-convert untagged genomic DNA", [Row(chunks=[("genomic duplex → denature + bisulfite → fragmented C→U single strands", "w1", False)])],
         "Conversion precedes adapter tagging, the defining reversal relative to conventional WGBS."),
        ("First random-primer extension and capture", pbat_priming_scene("first-strand", "BioPEA2", BIOPEA2, mod5="biotin").rows(),
         "A 5′-biotinylated adapter primer ending in random N4 copies the converted strand; streptavidin immobilizes the product."),
        ("Second random-primer extension", pbat_priming_scene("second-strand", "PE-reverse", PE_REVERSE).rows(),
         "After alkaline denaturation, PE-reverse-N4 copies the bead-bound first strand; Primer-3 then adds P5 and completes the sequencing template."),
    ]


def protocol_graph() -> ProtocolGraph:
    """Amplification-free PBAT graph with explicit capture and strand fates."""
    source = "Miura et al. 2012, doi:10.1093/nar/gks454"
    graph = ProtocolGraph(TITLE, authority=source)

    def add_input(key, label, kind, *, state=None, primary=False):
        value = Material(key, label, kind, state=state, primary=primary, source=source)
        graph.add_input(value)
        return value

    dna = add_input("genomic_dna", "genomic DNA", MaterialKind.BIOLOGICAL,
                    state=(Row(chunks=[("genomic DNA duplex", None, False)]),), primary=True)
    bisulfite = add_input("bisulfite_reagent", "bisulfite conversion reagent",
                          MaterialKind.CONDITION)
    converted = Material(
        "converted_ssdna", "fragmented bisulfite-converted single-stranded DNA",
        MaterialKind.MOLECULAR,
        state=(Row(chunks=[("fragmented C→U single-stranded DNA", "w1", False)]),),
        source=source)
    graph.add_step(Step(
        "bisulfite_conversion", "Bisulfite-convert untagged genomic DNA",
        StepKind.CHEMICAL_CONVERSION,
        (Input(dna.id, InputRole.TEMPLATE), Input(bisulfite.id, InputRole.CONDITION)),
        (converted.id,), source=source), (converted,))

    biopea2 = add_input("biopea2_n4", "5-prime-biotinylated BioPEA2-N4 primer",
                        MaterialKind.OLIGO, state=primer_state("BioPEA2N4", BIOPEA2, random=True, biotin=True))
    polymerase = add_input("strand_synthesis_polymerase", "Klenow fragment (3-prime to 5-prime exo-minus)",
                           MaterialKind.CATALYST)
    copied_region = Segment("first copied insert", "X" * 36, placeholder=True)
    first_parts = [Segment("BioPEA2 arm", BIOPEA2, "r1"),
                   Segment("first random N4", "N" * 4, placeholder=True), copied_region]
    first_duplex = Scene()
    first_duplex.strand("biotinylated copy", first_parts, mod5="biotin",
                        label="Representative first-strand extension product")
    parental_region = complement_segments([copied_region])[0]
    first_duplex.anneal("parental strand", [parental_region], to="biotinylated copy",
                        pair=(parental_region.name, copied_region.name),
                        label="Paired region of the converted parental strand")
    first_product = Material(
        "first_extension_product", "biotinylated first random-primer extension product",
        MaterialKind.MOLECULAR,
        state=first_duplex,
        source=source)
    graph.add_step(Step(
        "first_extension", "First random-primer extension", StepKind.EXTENSION,
        (Input(converted.id, InputRole.TEMPLATE),
         Input(biopea2.id, InputRole.STRUCTURAL),
         Input(polymerase.id, InputRole.CATALYST)),
        (first_product.id,), source=source), (first_product,))

    spri = add_input("ampure_beads", "AMPure XP for the first recovery", MaterialKind.SELECTION)
    eluate = graph.product("first_cleanup_eluate", "First-strand DNA eluted in Tris–acetate",
                           MaterialKind.MOLECULAR, state=first_product.state)
    first_waste = graph.product("first_cleanup_waste", "First AMPure supernatant and wash",
                                MaterialKind.WASTE)
    graph.react("first_cleanup", "Recover first-strand DNA with AMPure XP",
                StepKind.CLEANUP, ((first_product, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                (eluate, first_waste))
    graph.discard(first_waste, "Physical supernatant and wash.")
    second_spri = add_input("second_ampure_beads", "Fresh AMPure XP beads", MaterialKind.SELECTION)
    buffer = add_input("cleanup_extaq_buffer", "ExTaq buffer in the receiving tube", MaterialKind.CONDITION)
    cleaned_first = graph.product("cleaned_first", "First-strand DNA after the second AMPure recovery",
                                  MaterialKind.MOLECULAR, state=first_product.state)
    second_waste = graph.product("second_cleanup_waste", "Second AMPure supernatant and wash",
                                 MaterialKind.WASTE)
    graph.react("second_cleanup", "Repeat AMPure recovery after transfer into ExTaq buffer",
                StepKind.CLEANUP,
                ((eluate, InputRole.TEMPLATE), (second_spri, InputRole.SELECTION),
                 (buffer, InputRole.CONDITION)), (cleaned_first, second_waste))
    graph.discard(second_waste, "Physical supernatant and wash.")

    streptavidin = add_input("streptavidin_beads", "streptavidin magnetic beads",
                             MaterialKind.SELECTION)
    captured = Material("captured_first_product", "bead-captured biotinylated product",
                        MaterialKind.MOLECULAR, state=first_product.state, source=source)
    uncaptured = Material("uncaptured_molecules", "uncaptured first-round molecules",
                          MaterialKind.WASTE, source=source)
    graph.add_step(Step(
        "streptavidin_capture", "Capture the biotinylated first extension product",
        StepKind.AFFINITY_CAPTURE,
        (Input(cleaned_first.id, InputRole.TEMPLATE),
         Input(streptavidin.id, InputRole.SELECTION)),
        (captured.id, uncaptured.id), source=source), (captured, uncaptured))
    graph.mark_terminal(Terminal(
        uncaptured.id, Disposition.DISCARD,
        "not retained by the streptavidin capture"))

    capture_source = "Miura et al. (2012), Methods, Purification of first-strand DNA"
    retained_copy = Scene()
    retained_copy.strand("biotinylated copy", first_parts, mod5="biotin",
                         label="First strand retained on streptavidin beads")
    bw_buffer = add_input("capture_bw_buffer", "2× B&W buffer", MaterialKind.CONDITION)
    tris_buffer = add_input("capture_tris_buffer", "Tris–HCl buffer",
                            MaterialKind.CONDITION)
    alkali = add_input("alkaline_denaturation", "Sodium hydroxide for alkaline washes",
                       MaterialKind.CONDITION)
    washed_capture = graph.product("washed_capture", "Washed bead-captured duplex",
                                   MaterialKind.MOLECULAR, state=first_duplex)
    capture_rinse = graph.product("capture_rinse", "Removed B&W capture wash", MaterialKind.WASTE)
    graph.react("wash_capture", "Wash captured DNA before alkaline denaturation",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE),
                                   (bw_buffer, InputRole.CONDITION)),
                (washed_capture, capture_rinse), source=capture_source)
    graph.discard(capture_rinse, "Removed while the captured DNA remains on the beads.")
    bead_strand = graph.product("bead_bound_first_strand", "Bead-bound first extension strand",
                                MaterialKind.MOLECULAR, state=retained_copy)
    released_parent = graph.product("released_parental_strand",
                                    "Released bisulfite-converted parental strand",
                                    MaterialKind.WASTE)
    graph.react("strand_separation", "Alkaline-denature the captured duplex and remove the wash",
                StepKind.STRAND_SEPARATION, ((washed_capture, InputRole.TEMPLATE),
                                             (alkali, InputRole.CONDITION)),
                (bead_strand, released_parent), source=capture_source)
    graph.discard(released_parent, "The released parent leaves with the alkaline wash.")
    wash_scope = ["capture_bw_buffer", "capture_tris_buffer", "wash_capture"]
    for key, label, reagent in (
        ("repeat_alkaline_wash", "Repeat the alkaline wash", alkali),
        ("wash_bead_strand_bw", "Wash the retained strand with B&W buffer", bw_buffer),
        ("wash_bead_strand_tris", "Wash the retained strand with Tris–HCl", tris_buffer),
    ):
        washed = graph.product(key + "_kept", "Washed bead-bound biotinylated DNA",
                               MaterialKind.MOLECULAR, state=retained_copy)
        waste = graph.product(key + "_waste", "Removed wash liquid", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((bead_strand, InputRole.TEMPLATE), (reagent, InputRole.CONDITION)),
                    (washed, waste), source=capture_source)
        graph.discard(waste, "Removed while the biotinylated DNA remains on the beads.")
        bead_strand = washed
        wash_scope.append(key)
    graph.declare_reviewed_scope(wash_scope, capture_source)

    pe_reverse = add_input("pe_reverse_n4", "PE-reverse-N4 second random primer",
                           MaterialKind.OLIGO, state=primer_state("PE-reverse-N4", PE_REVERSE, random=True))
    second_product = Material(
        "second_extension_product", "second random-primer extension product",
        MaterialKind.MOLECULAR,
        state=pbat_priming_scene("second-strand", "PE-reverse", PE_REVERSE),
        source=source)
    graph.add_step(Step(
        "second_extension", "Second random-primer extension", StepKind.EXTENSION,
        (Input(bead_strand.id, InputRole.TEMPLATE),
         Input(pe_reverse.id, InputRole.STRUCTURAL),
         Input(polymerase.id, InputRole.CATALYST)),
        (second_product.id,), source=source), (second_product,))

    bst = add_input("bst_polymerase", "Bst DNA polymerase large fragment", MaterialKind.CATALYST)
    second_strand = primer3_template()
    completed_second = graph.product(
        "completed_second", "Bead-associated duplex with a representative Bst-completed second strand",
        MaterialKind.MOLECULAR, state=second_strand, inferred=True)
    graph.react("bst_completion", "Complete second-strand synthesis with Bst after Klenow heat inactivation",
                StepKind.EXTENSION,
                ((second_product, InputRole.TEMPLATE), (bst, InputRole.CATALYST)),
                (completed_second,))
    phusion = add_input("phusion_polymerase", "Phusion Hot Start High-Fidelity DNA Polymerase",
                         MaterialKind.CATALYST)
    primer3 = add_input("primer_3", "Primer-3 P5 completion primer", MaterialKind.OLIGO,
                        state=Construct([Segment("Primer-3", PRIMER3)]))
    extension = primer3_copy(second_strand, primer3.state)
    library = graph.product("pbat_library", "Completed PBAT duplex in the elution reaction",
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY, inferred=True)
    graph.react("primer3_extension", "Heat-denature and extend Primer-3 on the completed second strand",
                StepKind.EXTENSION,
                ((completed_second, InputRole.TEMPLATE), (primer3, InputRole.STRUCTURAL),
                 (phusion, InputRole.CATALYST)), (library,), geometry=extension)
    magnet = add_input("elution_transfer", "Source collection of PBAT eluate", MaterialKind.CONDITION)
    transferred = graph.product("transferred_duplex", "Transferred supernatant with completed PBAT duplex",
                                MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    retained = graph.product("elution_beads", "Original beads and retained material",
                             MaterialKind.WASTE)
    graph.react("transfer_eluate", "Transfer the completed duplex in the supernatant",
                StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (magnet, InputRole.CONDITION)),
                (transferred, retained))
    graph.discard(retained, "The original beads stay behind when the supernatant is transferred.")
    exoi = add_input("exonuclease_i", "Exonuclease I", MaterialKind.CATALYST)
    digested = graph.product("exoi_treated", "Eluted double-stranded templates after Exonuclease I",
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("exoi_treatment", "Digest residual single-stranded DNA with Exonuclease I",
                StepKind.DIGESTION,
                ((transferred, InputRole.TEMPLATE), (exoi, InputRole.CATALYST)), (digested,))
    selected = graph.product("selected_library", "size-selected amplification-free PBAT library",
                             MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    short = graph.product("short_templates", "short fragments removed by final AMPure size fractionation",
                          MaterialKind.WASTE)
    graph.react("final_size_selection", "Heat-inactivate Exonuclease I; perform two AMPure purifications",
                StepKind.SELECTION,
                ((digested, InputRole.TEMPLATE), (spri, InputRole.SELECTION)), (selected, short))
    graph.discard(short, "Methods report removal of fragments smaller than 200 bp")
    qc = graph.product("quantification_aliquot", "Library aliquot for real-time PCR quantification",
                       MaterialKind.QC, state=selected.state)
    sequencing_stock = graph.product("sequencing_stock", "PBAT library retained for cluster loading",
                                    MaterialKind.LIBRARY, state=selected.state)
    graph.react("allocate_quantification", "Allocate library for qPCR and retain sequencing stock",
                StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (sequencing_stock, qc),
                changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC,
                                 "Quantified by qPCR using the PhiX v2 Control Kit as the standard."))
    graph.mark_terminal(Terminal(sequencing_stock.id, Disposition.SEQUENCING), SequencingPlan(
        FINAL_LIBRARY, tuple(SEQ_PRIMERS), ("Read 1",),
        read_uses={"Read 1": "include"},
        limitation="Table 1 reports 101-, 116-, or 121-base single-end reads for different libraries. "
                   "This representative preparation does not assign one of those runs."))

    graph.declare_reviewed_scope((
        "genomic_dna", "bisulfite_reagent", "bisulfite_conversion", "biopea2_n4",
        "strand_synthesis_polymerase", "first_extension", "streptavidin_beads",
        "streptavidin_capture", "alkaline_denaturation", "strand_separation",
        "pe_reverse_n4", "second_extension", "primer_3", "primer3_extension",
        "pbat_library", "ampure_beads", "first_cleanup", "second_ampure_beads", "cleanup_extaq_buffer",
        "second_cleanup", "bst_polymerase",
        "bst_completion", "phusion_polymerase", "elution_transfer", "transfer_eluate",
        "exonuclease_i", "exoi_treatment",
        "final_size_selection", "selected_library",
        "allocate_quantification", "sequencing_stock",
    ), source)
    return graph.require_publishable()
