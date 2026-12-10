"""Private RiboLace preview of the purified footprint RNA handoff."""
from pathlib import Path
from dataclasses import replace
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import MolecularState, Scene, Segment, Workflow, feature, panel, workflow_from_protocol_graph, workflow_panel
from circular import CircularizationGeometry
from pcr import PCRGeometry
from page import head, info
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceItem, StepKind, Terminal)
from protocol_model import closed_circle, molecule, role
from protocol_views import sequencing_limitation
from seqprimers import read_spec, read_spec_table

PAGE_FILE = "ribolace.html"
SOURCE = "Clamer et al. (2018), doi:10.1016/j.celrep.2018.09.084, STAR Methods: Purification of active polysomes and ribosomes with RiboLace"

LIBRARY_REFERENCE = ("Corrected Ingolia 2012, Fig. 1 and steps 18–64; "
                     "Epicentre ARTseq EPILIT360 Rev. C, Fig. 1 and parts 4–9")


def ingolia_linker_reference():
    footprint = role("Selected footprint RNA", inferred=True)
    linker = Segment("Ingolia Linker 1 body", "CTGTAGGCACCATCAAT", inferred=True)
    reference = Scene()
    reference.strand("ligated reference", [footprint, linker], mod3="ddC")
    reference.junction("ligated reference", footprint.name, linker.name,
                       "INFERRED — footprint 3′ end joined to the activated linker")
    return reference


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

    linker = role("Linker sequence unresolved", inferred=True)
    ready.ligation_end("rna", rna.name, kind="single-strand", polarity="3-prime", owner="substrate")
    donor = Scene()
    donor.strand("linker", [linker], label="Activated single-stranded linker", mod5="App")
    donor.ligation_end("linker", linker.name, kind="single-strand", polarity="5-prime",
                       owner="adapter")
    adapter = graph.input("footprint_linker", "Preadenylated footprint linker class",
                          MaterialKind.ADAPTER, state=donor, inferred=True, source=LIBRARY_REFERENCE)
    ligase = graph.input("footprint_ligase", "RNA ligase activity for linker attachment",
                         MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    joined = molecule("Selected linker-ligated RNA", (rna, linker),
                      junctions=((rna.name, linker.name, ""),))
    linked = graph.product("linked_footprints", "Linker-bearing RNA and other ligation material",
                           MaterialKind.MOLECULAR, state=joined, inferred=True)
    graph.react("attach_linker", "INFERRED — ligate the activated linker to the footprint 3′ end",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (linked,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", repaired.state, adapter.state,
                    statement="The referenced routes share this single-strand ligation class. "
                              "The exact local linker order and distal block remain open."),
                source=LIBRARY_REFERENCE)

    rt_primer = graph.input("footprint_rt_primer", "Linker-complementary reverse-transcription primer",
                            MaterialKind.OLIGO, inferred=True, source=LIBRARY_REFERENCE)
    rt_enzyme = graph.input("footprint_rt_enzyme", "Footprint reverse transcriptase",
                            MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    parts = (role("RT-primer-derived region", inferred=True), Segment("Copied protected RNA footprint", "X" * 14, placeholder=True, inferred=True))
    copy = Scene()
    copy.strand("cdna", list(parts), label="Representative first-strand DNA", mod5="P", mod3="OH")
    from copy import deepcopy
    rt_state = deepcopy(copy)
    joined_strand, = linked.state.strands.values()
    rt_state.strand("source RNA", joined_strand.segs,
                    label="Independent linker-bearing RNA retained after RT")
    copied = graph.product("footprint_rt_mixture", "First-strand cDNA, RNA and reaction material",
                           MaterialKind.MOLECULAR, state=rt_state, inferred=True)
    graph.react("copy_footprints", "INFERRED — copy the RNA from a linker-complementary primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((linked, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST)), (copied,), source=LIBRARY_REFERENCE)
    template_removal = graph.input("rna_removal_conditions", "Treatment of the original RNA",
                                   MaterialKind.CONDITION, inferred=True, source=LIBRARY_REFERENCE)
    removed_template = graph.product("treated_rt_mixture", "cDNA and products of RNA breakdown",
                                     MaterialKind.MOLECULAR, state=copy, inferred=True)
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
    circle_parts = tuple(recovered.state.strands["cdna"].segs)
    circles = graph.product("footprint_circles", "cDNA circles and remaining reaction companions",
                            MaterialKind.MOLECULAR, state=closed_circle("Selected cDNA circle", circle_parts),
                            inferred=True)
    graph.react("circle_footprints", "INFERRED — circularize a first-strand DNA product",
                StepKind.CIRCULARIZATION,
                ((recovered, InputRole.TEMPLATE), (circle_enzyme, InputRole.CATALYST)),
                (circles,), geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The references close first-strand cDNA. Native precursor "
                              "sequence and exact study circularization conditions remain open."),
                source=LIBRARY_REFERENCE)

    forward = graph.input("library_forward_primer", "Study forward library PCR primer",
                          MaterialKind.OLIGO, source=SOURCE)
    index = feature("ribolace_index", "sample_index", "unknown")
    reverse = graph.input("library_indexed_primer", "Study indexed reverse library PCR primer",
                          MaterialKind.OLIGO, source=SOURCE,
                          state=molecule("Indexed reverse primer", (
                              role("Primer order, index position and length unassigned",
                                   molecular_feature=index),
                          )))
    polymerase = graph.input("library_polymerase", "Library PCR polymerase",
                             MaterialKind.CATALYST, inferred=True, source=LIBRARY_REFERENCE)
    amplified_state = Scene.duplex(
        [Segment("Unassigned left library arm", "X" * 8, placeholder=True),
         circle_parts[1],
         Segment("Unassigned right library arm", "X" * 8, placeholder=True)],
        label="INFERRED — selected PCR library duplex")
    amplified_state.note("top", "The representative PCR daughter preserves the footprint "
                         "interval from the retained circle. Widths are symbolic. Primer "
                         "orders, native junctions and index placement remain unassigned.")
    amplified_state.strand("original circular precursor window", circle_parts,
                           label="Possible unamplified circles in the PCR mixture")
    amplified_state.note("original circular precursor window",
                         "This is a linear view of the closed starting circle. Its residual recovery is unassigned.")
    amplified = graph.product("amplified_library", "Amplified footprint library and PCR companions",
                              MaterialKind.MOLECULAR, state=amplified_state, inferred=True)
    graph.react("library_amplification", "Amplify with a forward and an indexed reverse primer",
                StepKind.PCR,
                ((circles, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    circles.state, reason="Table S2 orders, native circle contacts and "
                                          "any intervening affinity depletion remain unresolved."),
                source=SOURCE)
    graph.declare_reviewed_scope((
        "library_forward_primer", "library_indexed_primer", "library_amplification",
    ), SOURCE + "; footprint PCR roles established, exact Table S2 orders open")
    graph.declare_reviewed_scope((
        'select_footprints', 'select_footprints_condition', 'end_prepare', phosphatase.id,
        adapter.id, ligase.id, 'attach_linker',
        rt_primer.id, rt_enzyme.id, "copy_footprints", template_removal.id,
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
    selected_duplex = Scene.duplex(amplified.state.strands["top"].segs,
                                   label="INFERRED — library duplex from the approximately 175 nt band")
    selected_duplex.note("top", "The gel selects a physical library interval. These drawn "
                                "segments are symbolic; native primer contacts remain unassigned.")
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
        acquired_roles=("Read 1",),
        read_uses={"Read 1": "Trim adapters and the first nucleotide, discard reads shorter "
                   "than 20 bases, and filter rRNA and tRNA alignments before transcript mapping."},
        limitation="ENA SRR6900519 and its matched HEK-293 sample GSM3068264 record "
        "single-end HiSeq 2500 and a mean deposited length of 50 bases. This deposit does "
        "not establish the programmed cycle count, index acquisition or occupied primer sites. "
        "The adjacent published HiSeq 2000 account describes whole-transcriptome libraries.",
    ))
    graph.declare_reviewed_scope(
        ("nuclease_digest", "digestion_stop", "stop_digest", "quenched_digest", "capture_beads", "capture",
         "wash_buffer", *wash_scope, "release_buffer_inhibitor", "resuspend", "sds",
         "proteinase_k", "deproteinize", "extraction", "extract"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("ingolia", "Adapted footprint library preparation and readout",
                                     "Ingolia et al. 2012, doi:10.1038/nprot.2012.086"))
    graph.add_source_item(SourceItem("table_s2", "Study-specific forward and indexed reverse PCR primers",
                                     "Clamer et al., STAR Methods, RNA extraction and library preparation for "
                                     "ribosome profiling, points to Table S2 for the forward and "
                                     "indexed reverse primers. The separate whole-transcriptome "
                                     "TruSeq workflow does not assign these footprint primers."))
    return graph


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing["footprint_sequencing_input"]
    start = graph.materials["end_prepared_rna"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for action, product in (
        ("Attach the activated linker to the footprint 3′ end", "linked_footprints"),
        ("Copy the selected RNA footprint into cDNA", "footprint_rt_mixture"),
        ("Close the gel-recovered cDNA into a circle", "footprint_circles"),
        ("Amplify with a forward primer and indexed reverse primer", "amplified_library"),
        ("Select the approximately 175 nt DNA library band", "selected_library_band"),
    ):
        material = graph.materials[product]
        route.react(action, material.state.rows(), name=material.label)
    return "\n".join([
        head("RiboLace"), '<main class="wrap"><h1>RiboLace</h1>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec("Read 1", None, "RNA fragment protected by a ribosome",
                                   "include"),),
                        "HEK-293 footprint run SRR6900519 is single-end, with a mean deposited "
                        "length of 50 bases. The programmed cycle count remains open."),
        info("The reverse PCR primer carries a sample index. Exact primer orders, molecular "
             "index placement and separate index acquisition remain open."),
        '<h2>From a protected RNA footprint to the library</h2>',
        info("The inferred route follows the shared operations in the cited Ingolia and ARTseq "
             "methods. The study-selected linker, primer contacts and kit revision remain open."),
        workflow_panel(route),
        '<details><summary>Ribosome recovery and full footprint library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "footprint_sequencing_input")),
        '</details>',
        '<details><summary>Read filtering and acquisition evidence</summary>',
        info(plan.read_uses["Read 1"]),
        sequencing_limitation(plan),
        '</details>',
        "<details><summary>Conditional linker reference</summary>",
        panel(ingolia_linker_reference().rows(), caption="INFERRED — product using the cited "
              "Ingolia Linker 1 option. Ligation consumes the 5′ activation group and retains "
              "the distal ddC. The local RiboLace linker has not been assigned."),
        '<p><a href="https://www.beyondsciences.org/wp-content/uploads/Ingolia-et-al.-2012-The-ribosome-profiling-strategy-for-monitoring-tra.pdf#page=6">Cited Ingolia protocol, Reagents</a></p>',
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
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
