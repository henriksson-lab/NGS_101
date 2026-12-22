"""Private RiboLace preview of the purified footprint RNA handoff."""
from pathlib import Path
from dataclasses import replace
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
from page import head, info
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            DepositedReadLayout, DetailView, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, StepKind, Terminal)
from protocol_model import closed_circle, molecule, role
from protocol_views import sequencing_limitation
from seqprimers import read_spec, read_spec_table

PAGE_FILE = "ribolace.html"
SOURCE = "Clamer et al. (2018), doi:10.1016/j.celrep.2018.09.084, STAR Methods: Purification of active polysomes and ribosomes with RiboLace"

TABLE_S2 = ('Published Clamer et al. Supplemental Table 2, primers for ribosome profiling; '
            'https://ars.els-cdn.com/content/image/1-s2.0-S2211124718315444-mmc1.pdf')
LINKER = 'CTGTAGGCACCATCAAT'
RT_PRIMER = 'AGATCGGAAGAGCGTCGT'
FORWARD = 'AATGATACGGCGACCACCGAGATCTACA'
REVERSE_PREFIX = 'CAAGCAGAAGACGGCATACGAGAT'
REVERSE_TAIL = 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'
REVERSE_INDEXES = ('ATTGGC', 'CTGATC')


def indexed_primer_candidates():
    scene = Scene()
    for number, index in enumerate(REVERSE_INDEXES, 1):
        scene.strand(f'RiboLace Ribo-Seq {number}', [
            Segment('P7 arm', REVERSE_PREFIX),
            Segment('source index', index,
                    feature=feature(f'ribolace_index_{number}', 'sample_index', 'fixed')),
            Segment('common reverse arm', REVERSE_TAIL),
        ], label=f'Source RiboLace Ribo-Seq {number} candidate')
    return scene


LIBRARY_REFERENCE = ("Corrected Ingolia 2012, Fig. 1 and steps 18–64; "
                     "Epicentre ARTseq EPILIT360 Rev. C, Fig. 1 and parts 4–9")


INGOLIA_RT = ("Ingolia et al. 2012, Nat. Protoc. 7:1534, Reagents: reverse transcription primer "
              "(cited by the RiboLace STAR Methods for the adapted library preparation)")
# Ingolia 2012 Reagents print the full RT primer; Table S2 prints only its first 18 bases.
INGOLIA_RT_5 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC"
INGOLIA_RT_MID = "CACTCA"
INGOLIA_RT_3 = "TTCAGACGTGTGCTCTTCCGATCT"
RT_CONTACT = revcomp(LINKER)
if not INGOLIA_RT_5.startswith(RT_PRIMER):
    raise ValueError("printed Table S2 RT bases must open the cited Ingolia RT primer")


def rt_primer_parts():
    return (
        Segment("Table S2 printed RT bases", RT_PRIMER),
        Segment("Ingolia RT continuation", INGOLIA_RT_5[len(RT_PRIMER):], inferred=True),
        Segment("RT spacer 1", "[iSp18]", placeholder=True, inferred=True),
        Segment("RT middle tract", INGOLIA_RT_MID, inferred=True),
        Segment("RT spacer 2", "[iSp18]", placeholder=True, inferred=True),
        Segment("Reverse-primer site", INGOLIA_RT_3, inferred=True),
        Segment("Linker contact", RT_CONTACT, inferred=True),
    )


FOOTPRINT_CDNA = Segment("Footprint cDNA", "N" * 20, placeholder=True, inferred=True,
                         note="Copy of a ribosome-protected footprint; width symbolic")
CIRCLE = circularize_ssdna(Construct([*rt_primer_parts(), FOOTPRINT_CDNA], name="Footprint cDNA"),
                           five_prime_phosphate=True, three_prime_oh=True)
FORWARD_PRIMER = Construct([Segment("Table S2 forward PCR primer", FORWARD, "p5")],
                           name="Forward library PCR primer")
REVERSE_PRIMER = Construct([
    Segment("P7 arm", REVERSE_PREFIX, "p7"),
    Segment("Ribo-Seq 1 index", REVERSE_INDEXES[0], "cbc",
            feature=feature("ribolace_index_1", "sample_index", "fixed")),
    Segment("Common reverse arm", REVERSE_TAIL),
], name="RiboLace Ribo-Seq 1 reverse primer")
FORWARD_CONTACT = max(k for k in range(1, len(FORWARD) + 1)
                      if revcomp(FORWARD[-k:]) in INGOLIA_RT_5)
REVERSE_CONTACT = len(INGOLIA_RT_3)
if not REVERSE_TAIL.endswith(INGOLIA_RT_3):
    raise ValueError("the indexed reverse primer must end in the RT-primer reverse site")


def pcr_copies():
    """Forward copy across the circle closure, then the indexed reverse copy."""
    parts = rt_primer_parts()
    rt5 = Segment("RT 5′ tract", INGOLIA_RT_5, inferred=True)
    window = Construct([parts[5], parts[6], FOOTPRINT_CDNA, rt5],
                       name="Closed cDNA from the second spacer through the circle closure")
    first = PrimerExtension(window, FORWARD_PRIMER, FORWARD_CONTACT,
                            "The forward primer copies the RT 5′ tract, crosses the closure and "
                            "copies the footprint, linker contact and reverse-primer site. Copying "
                            "stops at the RT-primer spacer.")
    second = PrimerExtension(first.product("Forward-primer copy"), REVERSE_PRIMER, REVERSE_CONTACT,
                             "The indexed reverse primer pairs with the copied reverse-primer site "
                             "and adds the index and P7 arm.")
    return first, second


def final_library():
    lib = Construct([
        Segment("Forward primer", FORWARD, "p5"),
        Segment("Read 1 site from the RT primer", revcomp(INGOLIA_RT_5)[FORWARD_CONTACT:], "r1",
                inferred=True),
        Segment("Ribosome footprint", "N" * 20, placeholder=True, inferred=True),
        Segment("Linker", LINKER),
        Segment("Reverse-primer site from the RT primer", revcomp(INGOLIA_RT_3), inferred=True),
        Segment("Reverse primer arm", revcomp(REVERSE_TAIL[:-REVERSE_CONTACT])),
        Segment("Sample index", revcomp(REVERSE_INDEXES[0]), "cbc",
                feature=feature("ribolace_index_1", "sample_index", "fixed")),
        Segment("P7", revcomp(REVERSE_PREFIX), "p7"),
    ], name="INFERRED — RiboLace footprint library")
    _, second = pcr_copies()
    if lib.top().upper() != revcomp(second.product().top()).upper():
        raise ValueError("the two PCR copies must account for the final library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])
    problems = sp.verify(lib, primers, required_roles=("Read 1", "Index 1 (i7)"))
    if problems:
        raise ValueError("invalid RiboLace endpoint: " + "; ".join(problems))
    return lib, primers


FINAL_LIBRARY, SEQ_PRIMERS = final_library()


def prepare_library(graph, footprints):
    """Model the common sequence of operations from the study's two cited sources."""
    def recover(key, template, label, retained_label):
        condition = graph.input(key + "_condition", label, MaterialKind.CONDITION,
                                inferred=True, source=LIBRARY_REFERENCE)
        retained = graph.product(key + "_kept", retained_label, MaterialKind.MOLECULAR,
                                 state=template.state, inferred=True)
        other = graph.product(key + "_remainder", "Physically separated fraction",
                              MaterialKind.WASTE, inferred=True)
        graph.react(key, "INFERRED — " + label, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (condition, InputRole.CONDITION)),
                    (retained, other), source=LIBRARY_REFERENCE)
        graph.discard(other, "Fraction excluded in the representative library route.")
        return retained

    purified = recover("select_footprints", footprints, "Recover a footprint-sized RNA fraction",
                        "Selected RNA prior to end preparation")
    phosphatase = graph.input("end_repair_enzyme", "Footprint 3′-phosphatase activity",
                              MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    footprint_strand, = purified.state.strands.values()
    original, = footprint_strand.segs
    rna = replace(original, inferred=True)
    ready = Scene()
    ready.strand("rna", [rna], label="Selected footprint with ligatable 3′ end", mod3="OH")
    repaired = graph.product("end_prepared_rna", "End-prepared RNA and reaction companions",
                             MaterialKind.MOLECULAR, state=ready, inferred=True)
    graph.react("end_prepare", "INFERRED — remove a blocking footprint 3′ phosphate",
                StepKind.DEPHOSPHORYLATION,
                ((purified, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)),
                (repaired,), source=LIBRARY_REFERENCE)

    linker = Segment("Published footprint linker DNA body", LINKER)
    ready.ligation_end("rna", rna.name, kind="single-strand", polarity="3-prime", owner="substrate")
    terminal = Segment("Physical terminal ddC", "C", note="Dideoxycytidine, no 3′ hydroxyl")
    donor = Scene()
    donor.strand("linker", [linker, terminal], label="Activated single-stranded linker", mod5="rApp", mod3="ddC")
    donor.ligation_end("linker", linker.name, kind="single-strand", polarity="5-prime",
                       owner="adapter")
    adapter = graph.input("footprint_linker", "Preadenylated footprint linker class",
                          MaterialKind.ADAPTER, state=donor, source=TABLE_S2)
    ligase = graph.input("footprint_ligase", "RNA ligase activity for linker attachment",
                         MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    joined = Scene()
    joined.strand("linked footprint", (rna, linker, terminal), mod3="ddC",
                  label="Selected footprint with the published linker")
    joined.junction("linked footprint", rna.name, linker.name, "5′ activation group consumed")
    linked = graph.product("linked_footprints", "Linker-bearing RNA and other ligation material",
                           MaterialKind.MOLECULAR, state=joined, inferred=True)
    graph.react("attach_linker", "INFERRED — ligate the activated linker to the footprint 3′ end",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (linked,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", repaired.state, adapter.state,
                    statement="Supplemental Table 2 identifies the activated and blocked source linker. "
                              "The representative retained footprint provides a 3′ hydroxyl."),
                source=LIBRARY_REFERENCE)

    rt_parts = rt_primer_parts()
    rt_stock = Scene()
    rt_stock.strand("RT primer", rt_parts, mod5="P",
                    label="INFERRED — Ingolia 2012 RT primer whose first 18 bases are printed in Table S2")
    rt_primer = graph.input("footprint_rt_primer", "INFERRED — full Ingolia 2012 RT primer",
                            MaterialKind.OLIGO, state=rt_stock, inferred=True, source=INGOLIA_RT)
    contact = Scene()
    linked_strand, = linked.state.strands.values()
    contact.strand("linked footprint", linked_strand.segs, mod3="ddC")
    contact.junction("linked footprint", rna.name, linker.name, "5′ activation group consumed")
    contact.anneal("RT primer", rt_parts, to="linked footprint",
                   pair=(rt_parts[-1].name, linker.name),
                   unpaired=tuple(part.name for part in rt_parts[:-1]), mod5="P")
    primed = graph.product("primed_footprints", "Linker-bearing RNA with the annealed RT primer",
                           MaterialKind.MOLECULAR, state=contact, inferred=True)
    carried_primer = graph.product("carried_rt_primer", "Unannealed RT primer in the same mixture",
                                   MaterialKind.OLIGO, state=rt_stock, inferred=True)
    graph.react("prime_footprints", "INFERRED — pair the RT primer 3′ end with the linker",
                StepKind.HYBRIDIZATION,
                ((linked, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)),
                (primed, carried_primer), source=INGOLIA_RT)
    rt_enzyme = graph.input("footprint_rt_enzyme", "Footprint reverse transcriptase",
                            MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    cdna_parts = (*rt_parts, FOOTPRINT_CDNA)
    rt_state = Scene()
    rt_state.strand("cdna", list(cdna_parts), mod5="P", mod3="OH",
                    label="INFERRED — first-strand cDNA primed on the linker")
    rt_state.strand("source RNA", linked_strand.segs, mod3="ddC",
                    label="Linker-bearing RNA template, still present after RT")
    copied = graph.product("footprint_rt_mixture", "First-strand cDNA, RNA and reaction material",
                           MaterialKind.MOLECULAR, state=rt_state, inferred=True)
    graph.react("copy_footprints", "INFERRED — copy the footprint from the linker-primed RT primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((primed, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST)), (copied,), source=LIBRARY_REFERENCE)
    cdna_only = Scene()
    cdna_only.strand("cdna", list(cdna_parts), mod5="P", mod3="OH",
                     label="INFERRED — first-strand cDNA after RNA removal")
    template_removal = graph.input("rna_removal_conditions", "Treatment of the original RNA",
                                   MaterialKind.CONDITION, inferred=True, source=LIBRARY_REFERENCE)
    removed_template = graph.product("treated_rt_mixture", "cDNA and products of RNA breakdown",
                                     MaterialKind.MOLECULAR, state=cdna_only, inferred=True)
    graph.react("remove_rna_template", "INFERRED — break down the RNA template",
                StepKind.CHEMICAL_CONVERSION,
                ((copied, InputRole.TEMPLATE), (template_removal, InputRole.CONDITION)),
                (removed_template,), source=LIBRARY_REFERENCE,
                reason="The references use different RNA removal chemistry. The study method "
                       "remains unassigned; physical recovery follows the treatment.")
    recovered = recover("recover_cdna", removed_template, "Gel-recover first-strand cDNA",
                         "Recovered cDNA suitable for circularization")

    circle_enzyme = graph.input("circle_ligase", "Single-stranded DNA circularization enzyme",
                                MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    circles = graph.product("footprint_circles", "cDNA circles and remaining reaction companions",
                            MaterialKind.MOLECULAR, state=CIRCLE, inferred=True)
    graph.react("circle_footprints", "INFERRED — circularize the first-strand cDNA",
                StepKind.CIRCULARIZATION,
                ((recovered, InputRole.TEMPLATE), (circle_enzyme, InputRole.CATALYST)),
                (circles,), geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The cited Ingolia method joins the phosphorylated RT-primer 5′ end "
                              "to the cDNA 3′ end. The study circularization conditions remain open."),
                source=LIBRARY_REFERENCE)

    forward = graph.input("library_forward_primer", "Study forward library PCR primer",
                          MaterialKind.OLIGO, state=FORWARD_PRIMER, source=TABLE_S2)
    reverse = graph.input("library_indexed_primer", "RiboLace Ribo-Seq 1 indexed reverse primer",
                          MaterialKind.OLIGO, state=REVERSE_PRIMER, source=TABLE_S2)
    polymerase = graph.input("library_polymerase", "Library PCR polymerase",
                             MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    amplified_state = Scene.duplex(list(FINAL_LIBRARY.segments),
                                   label="INFERRED — amplified footprint library")
    amplified = graph.product("amplified_library", "Amplified footprint library and PCR companions",
                              MaterialKind.MOLECULAR, state=amplified_state, inferred=True)
    first_copy, second_copy = pcr_copies()
    graph.react("library_amplification", "Amplify the circles with the forward and indexed reverse primers",
                StepKind.PCR,
                ((circles, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=StrandPCRGeometry(
                    circles.state,
                    (PCRStrandContact("circle", forward.id, forward.state, FORWARD_CONTACT),),
                    "The forward primer 3′ end pairs with the RT-primer region of the closed cDNA. "
                    "Its copy across the closure creates the site for the indexed reverse primer."),
                source=TABLE_S2)
    graph.annotate(DetailView("library_amplification", "INFERRED — forward-primer copy across the circle closure",
                              first_copy.statement, state=first_copy.rows()))
    graph.annotate(DetailView("library_amplification", "INFERRED — indexed reverse primer on the first copy",
                              second_copy.statement, state=second_copy.rows()))
    graph.declare_reviewed_scope((
        "library_forward_primer", "library_indexed_primer", "library_amplification",
    ), SOURCE + "; footprint PCR roles and available primer orders established by Supplemental Table 2")
    graph.declare_reviewed_scope(("footprint_rt_primer", "prime_footprints"), INGOLIA_RT)
    graph.declare_reviewed_scope((
        'select_footprints', 'select_footprints_condition', 'end_prepare', phosphatase.id,
        adapter.id, ligase.id, 'attach_linker',
        rt_enzyme.id, "copy_footprints", template_removal.id,
        "remove_rna_template", "recover_cdna_condition", "recover_cdna",
        circle_enzyme.id, "circle_footprints", polymerase.id,
    ), LIBRARY_REFERENCE + "; only shared or reference-class operations")
    return amplified


def protocol_graph():
    graph = ProtocolGraph("RiboLace", authority=SOURCE, representation="published_instance")
    digest = graph.input(
        "nuclease_digest", "Nuclease-treated mammalian lysate", MaterialKind.MOLECULAR,
        state=molecule("Nuclease-treated lysate", (role("ribosome-associated RNA footprints"),)),
        primary=True,
    )
    inhibitor = graph.input("digestion_stop", "SUPERase In RNase inhibitor",
                            MaterialKind.CONDITION, source=SOURCE)
    quenched = graph.product("quenched_digest", "Quenched nuclease digest",
                             MaterialKind.MOLECULAR, state=digest.state)
    graph.react("stop_digest", "Stop the footprint digestion before bead capture",
                StepKind.QUENCHING, ((digest, InputRole.TEMPLATE),
                                     (inhibitor, InputRole.CONDITION)), (quenched,),
                source=SOURCE)
    beads = graph.input("capture_beads", "Functionalized RiboLace beads", MaterialKind.SELECTION)
    captured = graph.product(
        "captured", "Magnet-retained bead-associated ribosomes", MaterialKind.MOLECULAR,
        state=molecule("Magnet-retained complexes", (role("bead-bound ribosomes retaining footprint RNA"),)),
    )
    unbound = graph.product("unbound", "Unbound supernatant", MaterialKind.WASTE)
    graph.react("capture", "Capture ribosome complexes on RiboLace beads and separate the supernatant",
                StepKind.AFFINITY_CAPTURE,
                ((quenched, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (captured, unbound))
    graph.discard(unbound, "The original Methods discards the unbound supernatant.")
    wash_buffer = graph.input("wash_buffer", "W-buffer", MaterialKind.CONDITION)
    washed = captured
    wash_scope = []
    for repeat, retained_id in ((1, "once_washed_beads"), (2, "washed_beads")):
        step = f"wash_{repeat}"
        retained = graph.product(retained_id, f"Bead-associated ribosomes after W-buffer wash {repeat}",
                                 MaterialKind.MOLECULAR, state=captured.state)
        washes = graph.product(f"wash_fraction_{repeat}", f"Separated W-buffer wash {repeat}",
                               MaterialKind.WASTE)
        graph.react(step, f"Wash the magnet-retained beads with W-buffer (pass {repeat})",
                    StepKind.CLEANUP,
                    ((washed, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
                    (retained, washes), changes_molecule=False)
        graph.discard(washes, "Physical wash fraction separated from the retained beads.")
        wash_scope.append(step)
        washed = retained
    release_inhibitor = graph.input(
        "release_buffer_inhibitor", "SUPERase In added to the W-buffer resuspension",
        MaterialKind.CONDITION, source=SOURCE)
    suspended = graph.product("resuspended_beads", "Washed bead complexes resuspended for RNA extraction",
                              MaterialKind.MOLECULAR, state=washed.state)
    graph.react("resuspend", "Resuspend the washed complexes in inhibitor-containing buffer",
                StepKind.GENERIC, ((washed, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION),
                                     (release_inhibitor, InputRole.CONDITION)),
                (suspended,), changes_molecule=False, source=SOURCE)
    sds = graph.input("sds", "SDS treatment before acid phenol extraction", MaterialKind.CONDITION)
    proteinase = graph.input("proteinase_k", "Proteinase K for footprint release", MaterialKind.CATALYST)
    released = graph.product(
        "released_footprints", "Footprint RNA, protein breakdown products and reaction material",
        MaterialKind.MOLECULAR,
        state=molecule("Extraction feed", (role("ribosome-protected RNA fragments"),)),
    )
    graph.react("deproteinize", "Release footprint RNA by SDS and proteinase K treatment",
                StepKind.DEPROTEINIZATION,
                ((suspended, InputRole.TEMPLATE), (sds, InputRole.CONDITION),
                 (proteinase, InputRole.CATALYST)), (released,), source=SOURCE)
    extraction = graph.input("extraction", "Acid phenol–chloroform", MaterialKind.CONDITION)
    footprints = graph.product("footprint_rna", "Recovered aqueous RNA containing ribosome-protected fragments",
                               MaterialKind.MOLECULAR, state=released.state)
    remainder = graph.product("extraction_remainder", "Separated extraction remainder", MaterialKind.WASTE)
    graph.react("extract", "Recover footprint RNA by acid phenol–chloroform extraction", StepKind.EXTRACTION,
                ((released, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)), (footprints, remainder),
                source=SOURCE)
    graph.discard(remainder, "Outside the recovered RNA preparation.")
    amplified = prepare_library(graph, footprints)
    gel = graph.input("native_page", "8% native TBE polyacrylamide", MaterialKind.SELECTION)
    selected_duplex = amplified.state
    band = graph.product("selected_library_band", "Native PAGE band containing the selected library",
                         MaterialKind.MOLECULAR, state=selected_duplex, inferred=True)
    excluded = graph.product("gel_remainder", "Other gel fractions", MaterialKind.WASTE)
    graph.react("select_library", "Select the reported approximately 175 nt native PAGE band",
                StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (band, excluded), changes_molecule=False, source=SOURCE)
    graph.discard(excluded, "Only the selected band was recovered for downstream work.")
    selected = graph.product("selected_library", "Recovered approximately 175 nt library class",
                             MaterialKind.LIBRARY, state=band.state, inferred=True)
    recovery = graph.input("native_page_recovery", "PAGE recovery workup; conditions unassigned",
                           MaterialKind.CONDITION, source=SOURCE)
    graph.react("recover_library", "Recover the selected DNA from the PAGE band",
                StepKind.EXTRACTION, ((band, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (selected,), source=SOURCE)
    assay = graph.product("bioanalyzer_aliquot", "Agilent High Sensitivity DNA aliquot",
                          MaterialKind.QC, state=selected.state)
    library = graph.product("retained_library", "Library stock after the Bioanalyzer allocation",
                            MaterialKind.LIBRARY, state=selected.state, source=SOURCE)
    graph.react("allocate_qc", "Allocate a separate Bioanalyzer aliquot", StepKind.SPLIT,
                ((selected, InputRole.TEMPLATE),), (assay, library),
                changes_molecule=False, source=SOURCE)
    bioanalyzer = graph.input("bioanalyzer_assay", "Agilent 2100 Bioanalyzer High Sensitivity DNA assay",
                              MaterialKind.CONDITION, source=SOURCE)
    measured = graph.product("bioanalyzer_result", "Measured size profile of the library aliquot",
                             MaterialKind.QC)
    assayed = graph.product("assayed_library_aliquot", "Assayed DNA aliquot",
                            MaterialKind.QC, state=assay.state)
    graph.react("measure_library_size", "Characterize the purified library on the Bioanalyzer",
                StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
                (measured, assayed), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Analytical size profile."))
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Separate analytical library fraction."))
    graph.declare_reviewed_scope((bioanalyzer.id, "measure_library_size"), SOURCE)
    submitted = graph.product("footprint_sequencing_input", "Selected footprint library for sequencing",
                              MaterialKind.LIBRARY, state=library.state, source=SOURCE)
    graph.react("submit_footprint_library", "Submit the retained footprint library for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE),), (submitted,),
                changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope(
        (gel.id, "select_library", recovery.id, "recover_library",
         "allocate_qc", library.id, "submit_footprint_library", submitted.id),
        SOURCE + " Footprint STAR Methods describe native PAGE band recovery and Bioanalyzer "
        "characterization. The extraction conditions and sequencing configuration remain open.")
    graph.sequence(submitted, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1",), unassigned_roles=("Index 1 (i7)",),
        read_lengths={"Read 1": 50},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex"},
        deposited_reads=(DepositedReadLayout("SRR6900519", (("Read 1", 50),),
                                             "https://www.ncbi.nlm.nih.gov/sra/SRR6900519"),),
        limitation="SRX3849510 for HEK-293 GSM3068264 stores one fixed 50-base read per spot "
        "from a HiSeq 2500. The 50 bases are the deposited length; the programmed run length "
        "and the index read are not reported. The HiSeq 2000 account in the Methods describes "
        "the separate whole-transcriptome libraries.",
    ))
    graph.declare_reviewed_scope(
        ("nuclease_digest", "digestion_stop", "stop_digest", "quenched_digest", "capture_beads", "capture",
         "wash_buffer", *wash_scope, "release_buffer_inhibitor", "resuspend", "sds",
         "proteinase_k", "deproteinize", "extraction", "extract"),
        SOURCE,
    )
    graph.add_source_item(SourceItem(
        "ingolia", "Exact adaptations, printed RT primer discrepancy and native read geometry",
        "The cited corrected Ingolia workflow establishes the operation classes. The printed "
        "Table 2 RT primer has no extended terminal match to the printed linker. The "
        "study-specific native initiating primer geometry, RPI member and reads remain open."))
    graph.cover_source_item(SourceCoverage(
        "ingolia", "modelled", "copy_footprints",
        "Reviewed 2026-12-21: Ingolia 2012 Reagents print the linker, the full RT primer, the "
        "forward primer and the indexed reverse family. Table S2 reproduces the linker and "
        "reverse architecture, the forward primer minus its last base and the first 18 RT bases. "
        "The RT primer is drawn as the inferred full Ingolia oligo; Ribo-Seq 1 stands for the two "
        "interchangeable index members; the read layout follows the deposited 50-base run."))
    graph.add_source_item(SourceItem("table_s2", "Study-specific footprint linker and primer orders", TABLE_S2))
    graph.cover_source_item(SourceCoverage("table_s2", "modelled", "attach_linker",
                                           "Actual linker used; reported RT and PCR orders declared separately."))
    graph.annotate(SourceDiscrepancy(
        "copy_footprints", "Table S2 prints a truncated reverse-transcription primer",
        (SourceClaim("Clamer et al. 2018, Supplemental Table 2, Reverse transcription primer",
                     "5′-/5Phos/" + RT_PRIMER + "/-3′ (18 nt)"),
         SourceClaim("Ingolia et al. 2012, Reagents, reverse transcription primer (cited for the library method)",
                     "5′-(Phos)-" + INGOLIA_RT_5 + "-(SpC18)-" + INGOLIA_RT_MID + "-(SpC18)-"
                     + INGOLIA_RT_3 + RT_CONTACT)),
        "Draw the full Ingolia 2012 RT primer, marked inferred, with the 18 printed bases at its 5′ end.",
        "The printed 18 bases are the first 18 bases of the cited Ingolia primer. As printed, the "
        "oligo pairs with only 2 bases of the linker and carries neither the forward-primer site "
        "nor the reverse-primer site that the Table S2 PCR primers require. The full Ingolia primer "
        "supplies the linker contact and both PCR sites.",
        "The full study RT order is not printed. The spacers and the bases after position 18 are "
        "inferred from the cited method."))
    return graph


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, assemble_page
    from protocol_graph import AnnotationSlot

    graph = protocol_graph()
    plan = graph.sequencing["footprint_sequencing_input"]
    workflow = workflow_from_protocol_graph(
        graph, "footprint_sequencing_input",
        stop_steps=frozenset(("end_prepare",)),
        omit_unchanged={"recover_cdna", "recover_library",
                        "allocate_qc", "submit_footprint_library"})
    return assemble_page(graph, [
        head("RiboLace — active ribosome profiling"),
        '<main class="wrap" data-protocol-complete="true"><h1>RiboLace</h1>',
        '<p>RiboLace captures actively translating ribosomes from a nuclease-digested lysate on '
        'beads carrying a puromycin analogue. The footprint RNA released from the captured '
        'ribosomes receives a 3′ DNA linker. Reverse transcription from the linker, cDNA '
        'circularization and PCR then give a library whose Read 1 starts at the 5′ end of each '
        'ribosome-protected fragment.</p>',
        info('<a href="https://doi.org/10.1016/j.celrep.2018.09.084">Clamer et al., Cell Reports '
             '(2018)</a>, STAR Methods and Supplemental Table 2. The library preparation is the '
             'study’s adaptation of <a href="https://doi.org/10.1038/nprot.2012.086">Ingolia et al. '
             '(2012)</a>. INFERRED: the full reverse-transcription primer, the cDNA and circle, and '
             'the PCR copies follow the cited method; the linker and PCR primers are the study’s own '
             'orders. <a href="#sequencing-readout">Jump to the readout</a>.'),
        AnnotationSlot.INTRO,
        '<h2>From the end-prepared footprint RNA to the library</h2>',
        workflow_panel(workflow),
        '<details><summary>Ribosome capture on RiboLace beads, footprint extraction and 3′ end preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "end_prepared_rna")),
        '</details>',
        '<details><summary>Full library handling, including gel recoveries and the Bioanalyzer aliquot</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "footprint_sequencing_input")),
        '</details>',
        '<details><summary>PCR copies across the circle closure</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            "footprint_sequencing_input",
            note="INFERRED library structure. The deposited HEK-293 run SRR6900519 stores one "
                 "50-base read per spot. Read 1 begins at the footprint 5′ end and runs into the "
                 "linker CTGTAGGCACCATCAAT, which the authors trimmed with the first read base. "
                 "Ribo-Seq 1 is shown; the second RiboLace primer differs only in its index. "
                 "The index read was not reported.",
            caption="INFERRED — footprint library with the Ribo-Seq 1 index"),
        '<details><summary>Published linker and primer orders</summary>',
        panel(graph.materials['footprint_linker'].state.rows(), caption='Published activated linker with terminal ddC'),
        panel(molecule('Printed RT primer', (Segment('Table S2 RT sequence', RT_PRIMER),)).rows(), caption='Printed reverse-transcription primer (Table S2; 5′ phosphate)'),
        panel(molecule('Forward library PCR primer', tuple(FORWARD_PRIMER.segments)).rows(), caption='Published forward PCR primer'),
        panel(indexed_primer_candidates().rows(), caption='The two RiboLace indexed reverse PCR primers'),
        '<p><a href="https://ars.els-cdn.com/content/image/1-s2.0-S2211124718315444-mmc1.pdf">'
        'Supplemental Table 2</a></p>',
        '</details>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Unbound capture fraction is physically discarded", graph.terminals["unbound"].disposition,
          Disposition.DISCARD)
    check("Resuspension takes the washed retained beads", graph.steps["resuspend"].inputs[0].material,
          "washed_beads")
    check("Physical extraction receives RNA from the deproteinized preparation",
          graph.steps["extract"].inputs[0].material, "released_footprints")
    check("Library preparation uses recovered footprint RNA",
          graph.steps["select_footprints"].inputs[0].material, "footprint_rna")
    band = graph.materials["selected_library_band"].state
    check("Recovered PAGE duplex survives the separate QC allocation",
          graph.materials["footprint_sequencing_input"].state is band, True)
    check("Published page carries the publication marker", "data-protocol-complete=\"true\"" in render_page(), True)
    linker = graph.materials['footprint_linker'].state.strands['linker']
    check('The physical terminal ddC is part of the linker order', linker.segs[-1].top, 'C')
    check('Printed RT order pairs with only two linker bases',
          max(length for length in range(1, len(RT_PRIMER) + 1)
              if revcomp(RT_PRIMER[-length:]) in LINKER + linker.segs[-1].top), 2)
    check('Inferred RT primer keeps the printed 18 bases at its 5′ end',
          graph.materials['footprint_rt_primer'].state.strands['RT primer'].segs[0].top, RT_PRIMER)
    check('Forward primer pairs on the RT 5′ tract of the closed cDNA', FORWARD_CONTACT, 19)
    check('Read 1 follows the forward primer into the footprint',
          FINAL_LIBRARY.top().startswith(FORWARD + "C" + "TCTTTCCC"), True)
    check('PCR template is the circle', graph.steps['library_amplification'].inputs[0].material,
          'footprint_circles')
    check('Selected source scope satisfies publication requirements', graph.publication_problems(), [])
    check.report()
