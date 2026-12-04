"""Private Click-code-seq preview from released yeast strand to indexed library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
import illumina as il
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, SourceItem, StepKind, Terminal)
from protocol_views import render_annotations
from protocol_model import role

PAGE_FILE = "click-code-seq.html"
SOURCE = "Wu, McKeague and Sturla, doi:10.1021/jacs.8b03715, Supporting Information, yeast genomic DNA methods and Table S1"
P5_SECOND = il.P5[:19]
P7_SECOND = il.P7[:19]
P5_UNI_SUFFIX = "GCCGTCGAC"
CLICK_OLIGO = "TCGACGGCAGATCGGAAGAGCGTTT"
LP7_SPLINT_ARM = "AGATCGGAAGAG"


def lp7_adapter_scene(*, tagged_parts=()):
    """Table S1 splint and the selected Fig. S7 junction when attached."""
    arm = revcomp(LP7_SPLINT_ARM)
    if not il.TRUSEQ_READ2.endswith(arm):
        raise ValueError("Source L-P7 splint no longer pairs at the L-P7 terminus")
    outer = Segment("L-P7 outer arm", il.TRUSEQ_READ2[:-len(arm)])
    lp7_end = Segment("L-P7 paired arm", arm)
    splint_end = Segment("Random 5′ splint end", "NNNNN", placeholder=True)
    genomic_end = Segment("Genomic 5′ contact window", splint_end.top.lower(), placeholder=True)
    scene = Scene()
    if tagged_parts:
        scene.strand("long", (outer, lp7_end, genomic_end, *tagged_parts),
                     mod3="TEG-biotin", label="INFERRED — selected bead-associated ligation product")
    else:
        scene.strand("long", (outer, lp7_end), mod3="OH")
    scene.anneal("splint", (splint_end, Segment("L-P7-c paired arm", LP7_SPLINT_ARM)),
                 to="long", pair=("L-P7-c paired arm", lp7_end.name), mod3="phosphate")
    if tagged_parts:
        scene.junction("long", lp7_end.name, genomic_end.name,
                       "INFERRED — selected L-P7–genomic junction")
        scene.junction("long", "Propargyl-dG", "L-P5-azido locator arm")
    else:
        scene.ligation_end("long", lp7_end.name, kind="splinted", polarity="3-prime",
                           text="L-P7 3′ hydroxyl adjacent to the random splint arm")
    return scene


def protocol_graph():
    graph = ProtocolGraph("Click-code-seq: indexed yeast library amplification",
                          authority=SOURCE, representation="published_instance")
    indexed = Construct([
        Segment("P5-uni outer arm", il.TRUSEQ_P5_FULL, inferred=True),
        Segment("Eight copied locator bases", P5_UNI_SUFFIX[:-1], inferred=True),
        Segment("Complement of the lesion-site dG", P5_UNI_SUFFIX[-1], inferred=True),
        role("yeast genomic fragment"),
        Segment("P7 indexed primer inner arm", revcomp(il.TRUSEQ_READ2), inferred=True),
        Segment("P7 index", "N" * 6, "cbc", placeholder=True,
                feature=feature("click_sample", "sample_index", "unknown")),
        Segment("P7 indexed primer outer arm", revcomp(il.P7), inferred=True),
    ], name="Selected indexed yeast library family")
    native = Construct([
        Segment("L-P7 arm", il.TRUSEQ_READ2, inferred=True),
        role("yeast genomic fragment"),
        Segment("Propargyl-dG", "G", inferred=True),
        Segment("L-P5-azido locator arm", CLICK_OLIGO, inferred=True),
    ], name="Reconstructed released single strand")
    native_view = Scene()
    native_view.strand("released", list(native), mod3="TEG-biotin")
    native_view.junction("released", "L-P7 arm", "yeast genomic fragment",
                         "INFERRED — retained L-P7–genomic junction")
    native_view.junction("released", "Propargyl-dG", "L-P5-azido locator arm",
                         "INFERRED — triazole junction at the attached locator")
    clicked = graph.input("clicked_yeast_dna",
                          "Purified click-labelled yeast DNA before heat denaturation",
                          MaterialKind.MOLECULAR, primary=True, source=SOURCE)
    tagged_parts = list(native)[1:]
    separated_view = Scene()
    separated_view.strand("tagged", tagged_parts, mod3="TEG-biotin",
                          label="Selected coded and biotinylated strand")
    separated_view.junction("tagged", "Propargyl-dG", "L-P5-azido locator arm",
                            "INFERRED — triazole junction at the attached locator")
    separated_view.strand("other", [role("complementary and background DNA")],
                          label="Other denatured strands")
    denature_conditions = graph.input("denature_capture_conditions", "Heat in TE and chill on ice",
                                      MaterialKind.CONDITION, source=SOURCE)
    single = graph.product("denatured_yeast_dna", "Denatured click-labelling preparation",
                           MaterialKind.MOLECULAR, state=separated_view, inferred=True)
    graph.react("denature_capture_input", "Heat-denature the purified DNA before bead capture",
                StepKind.THERMAL_TREATMENT,
                ((clicked, InputRole.TEMPLATE), (denature_conditions, InputRole.CONDITION)),
                (single,), source=SOURCE)
    tagged_view = Scene()
    tagged_view.strand("tagged", tagged_parts, mod3="TEG-biotin",
                       label="Representative bead-bound coded strand")
    tagged_view.junction("tagged", "Propargyl-dG", "L-P5-azido locator arm")
    streptavidin = graph.input("streptavidin_capture", "Dynabeads MyOne C1 and binding buffer",
                               MaterialKind.SELECTION, source=SOURCE)
    captured = graph.product("captured_yeast_dna", "Bead-associated coded DNA",
                             MaterialKind.MOLECULAR, state=tagged_view, inferred=True)
    unbound = graph.product("unbound_yeast_dna", "Removed capture fraction",
                            MaterialKind.WASTE)
    graph.react("capture_coded_dna", "Capture biotinylated DNA on streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((single, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, unbound), source=SOURCE)
    graph.discard(unbound, "Excluded physical capture fraction; recovery remains unquantified.")
    wash = graph.input("bead_wash_buffer", "Source bead-washing buffer",
                       MaterialKind.SELECTION, source=SOURCE)
    washed = graph.product("washed_coded_dna", "Washed bead-associated coded DNA",
                           MaterialKind.MOLECULAR, state=tagged_view, inferred=True)
    capture_waste = graph.product("capture_wash_waste", "Removed capture washes",
                                  MaterialKind.WASTE)
    graph.react("wash_coded_dna", "Wash the captured DNA before phosphorylation",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (washed, capture_waste), source=SOURCE)
    graph.discard(capture_waste, "Removed bead washes.")
    pnk = graph.input("t4_pnk", "T4 polynucleotide kinase", MaterialKind.CATALYST, source=SOURCE)
    atp = graph.input("pnk_atp", "ATP phosphate donor", MaterialKind.MOLECULAR, source=SOURCE)
    phosphorylated_view = Scene()
    phosphorylated_view.strand("tagged", tagged_parts, mod5="phosphate", mod3="TEG-biotin",
                                label="Representative phosphorylated coded strand")
    phosphorylated_view.junction("tagged", "Propargyl-dG", "L-P5-azido locator arm")
    phosphorylated_view.ligation_end("tagged", tagged_parts[0].name, kind="splinted",
                                     polarity="5-prime", owner="substrate",
                                     text="Genomic 5′ phosphate after T4 PNK")
    pnk_product = graph.product("pnk_reaction_product", "Phosphorylated bead-associated preparation",
                                MaterialKind.MOLECULAR, state=phosphorylated_view, inferred=True)
    graph.react("phosphorylate_coded_dna", "Phosphorylate the captured strand's 5′ end",
                StepKind.PHOSPHORYLATION,
                ((washed, InputRole.TEMPLATE), (pnk, InputRole.CATALYST), (atp, InputRole.STRUCTURAL)),
                (pnk_product,), source=SOURCE)
    phosphorylated = graph.product("phosphorylated_bead_dna", "Washed bead-associated DNA after T4 PNK",
                                   MaterialKind.MOLECULAR, state=phosphorylated_view, inferred=True)
    pnk_waste = graph.product("pnk_wash_waste", "Removed post-phosphorylation washes", MaterialKind.WASTE)
    graph.react("wash_after_pnk", "Wash the phosphorylated preparation before L-P7 ligation",
                StepKind.CLEANUP, ((pnk_product, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (phosphorylated, pnk_waste), source=SOURCE)
    graph.discard(pnk_waste, "Removed post-phosphorylation bead washes.")
    adapter = graph.input("lp7_adapter", "Pre-annealed L-P7 and L-P7-c duplex",
                          MaterialKind.ADAPTER, state=lp7_adapter_scene(), source=SOURCE)
    ligase = graph.input("t4_ligase", "T4 DNA ligase", MaterialKind.CATALYST, source=SOURCE)
    ligated = graph.product("bead_ligation", "Bead-associated ligation products", MaterialKind.MOLECULAR,
                            state=lp7_adapter_scene(tagged_parts=tagged_parts),
                            inferred=True, source=SOURCE)
    graph.react("attach_lp7", "Ligate the L-P7 adaptor to bead-associated DNA", StepKind.LIGATION,
                ((phosphorylated, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "splinted", phosphorylated.state, adapter.state,
                    statement="Figure S7 locates the L-P7 attachment at the phosphorylated genomic 5′ end. "
                              "Table S1 supports the L-P7 3′ hydroxyl and the adjacent randomizing splint arm. "
                              "The occupied genomic bases and splint member remain unassigned."), source=SOURCE)
    workup = graph.input("release_conditions", "Wash, heat in water and use the magnetic rack",
                         MaterialKind.CONDITION, source=SOURCE)
    template = graph.product("released_strand", "Yeast supernatant after bead release",
                             MaterialKind.MOLECULAR, state=native_view, inferred=True, source=SOURCE)
    residual = graph.product("bead_residual", "Separated bead-associated remainder",
                             MaterialKind.MOLECULAR)
    graph.react("collect_library", "Recover the single-stranded library supernatant",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (workup, InputRole.CONDITION)),
                (template, residual), source=SOURCE)
    graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                 "Bead-associated material stays outside the library."))
    p5_uni = Construct([Segment("P5-uni outer arm", il.TRUSEQ_P5_FULL),
                        Segment("P5-uni 3′ arm", P5_UNI_SUFFIX)], name="P5-uni")
    first_copy = PrimerExtension(
        native, p5_uni, len(P5_UNI_SUFFIX),
        "P5-uni pairs across the first eight code bases and the propargyl-dG. "
        "This view checks base contacts, with the triazole on the parent strand.", template_mod3="TEG-biotin")
    p7_index = Construct([
        Segment("P7 cap", il.P7),
        Segment("Sample index", "N" * 6, placeholder=True,
                feature=feature("click_sample", "sample_index", "unknown")),
        Segment("L-P7 arm", il.TRUSEQ_READ2),
    ], name="P7-index family")
    second_copy = PrimerExtension(
        first_copy.product("Vent first copy"), p7_index, len(il.TRUSEQ_READ2),
        "P7-index anneals to the copied L-P7 arm. Its chosen six-base index stays outside the contact.")
    indexed_copy = Construct(complement_segments(second_copy.product().segments))
    if indexed_copy.top().upper() != indexed.top().upper():
        raise ValueError("The Vent products do not reconstruct the selected indexed duplex")
    p5_first = graph.input("p5_first", "P5-uni", MaterialKind.OLIGO, state=p5_uni)
    p7_first = graph.input("p7_first", "One Table S1 P7-01, P7-02 or P7-03 primer", MaterialKind.OLIGO,
                           state=p7_index)
    vent = graph.input("vent_exo", "Vent exo− polymerase", MaterialKind.CATALYST)
    raw = graph.product("indexed_pcr", "Index PCR product before SPRIselect", MaterialKind.MOLECULAR,
                        state=indexed, inferred=True)
    graph.react("index_pcr", "INFERRED — index the released single strand in five cycles", StepKind.PCR,
                ((template, InputRole.TEMPLATE), (p5_first, InputRole.STRUCTURAL),
                 (p7_first, InputRole.STRUCTURAL), (vent, InputRole.CATALYST)), (raw,),
                geometry=PCRGeometry.unavailable(native_view, reason="The incoming strand has one reconstructed "
                    "P5-uni contact. The reciprocal P7 contact requires the Vent copy."))
    graph.annotate(DetailView(template.id, "INFERRED — P5-uni on the released strand",
                              first_copy.statement, state=first_copy.rows()))
    graph.annotate(DetailView(raw.id, "INFERRED — P7-index on the Vent copy",
                              second_copy.statement, state=second_copy.rows()))
    graph.annotate(SourceDiscrepancy(
        "index_pcr", "Study records name different click oligos",
        (SourceClaim("Published Supporting Information, yeast genomic DNA methods", "Biotin-tagged L-P5-azido."),
         SourceClaim("GEO GSM3061025 extraction metadata", "L19-azido.")),
        "The selected reference follows the published yeast Methods and Table S1.",
        "It specifies the biotin-tagged oligo for the yeast route and the subsequent capture uses biotin.",
        "The GEO metadata does not independently settle the exact oligo used in that sample."))
    beads = graph.input("spriselect", "SPRIselect beads", MaterialKind.CONDITION, source=SOURCE)
    purified = graph.product("purified_indexed", "Purified indexing PCR product", MaterialKind.MOLECULAR,
                             state=indexed, inferred=True)
    waste = graph.product("cleanup_waste", "Discarded cleanup fractions", MaterialKind.WASTE)
    graph.react("index_cleanup", "INFERRED — purify the indexing PCR product", StepKind.CLEANUP,
                ((raw, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (purified, waste))
    graph.discard(waste, "The selected PCR uses the cleaned library eluate.")
    p5 = graph.input("p5_second", "Pr-P5-2nd", MaterialKind.OLIGO,
                     state=Construct([Segment("Pr-P5-2nd", P5_SECOND)]), source=SOURCE)
    p7 = graph.input("p7_second", "Pr-P7-2nd", MaterialKind.OLIGO,
                     state=Construct([Segment("Pr-P7-2nd", P7_SECOND)]), source=SOURCE)
    enzyme = graph.input("q5", "Q5 polymerase", MaterialKind.CATALYST, source=SOURCE)
    product = graph.product("amplified", "Amplified indexed yeast library family", MaterialKind.MOLECULAR,
                            state=indexed, inferred=True)
    reference = PCRGeometry.exact(indexed,
                                 PCRPrimer("Pr-P5-2nd", P5_SECOND, anneal_nt=len(P5_SECOND)),
                                 PCRPrimer("Pr-P7-2nd", P7_SECOND, anneal_nt=len(P7_SECOND)),
                                 statement="Table S1 places both short second primers at the outer ends of the indexing primers.")
    graph.annotate(DetailView(purified.id, "INFERRED — Q5 contacts on the representative indexed duplex",
                              reference.statement, state=reference.rows()))
    geometry = PCRGeometry.unavailable(
        purified.state, reason="Actual indexing products and occupied Q5 contacts remain unresolved.")
    graph.react("second_pcr", "INFERRED — amplify the indexed duplex with the short Table S1 primers", StepKind.PCR,
                ((purified, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (product,),
                geometry=geometry)
    final_beads = graph.input("final_beads", "SPRIselect cleanup after Q5 PCR", MaterialKind.SELECTION)
    final = graph.product("final_library", "Purified indexed yeast library", MaterialKind.LIBRARY,
                          state=indexed, inferred=True)
    final_waste = graph.product("final_waste", "Discarded cleanup fractions", MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify after Q5 amplification", StepKind.CLEANUP,
                ((product, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)), (final, final_waste))
    graph.discard(final_waste, "Discarded fractions after the reported SPRIselect cleanup.")
    graph.sequence(final, SequencingPlan(acquired_roles=("Read 1",), read_lengths={"Read 1": 150},
                                        limitation="Published yeast Methods report MiSeq single-end 150 "
                                                   "and the locator in the first eight cycles. Physical "
                                                   "sequencing oligo and sample index assignment remain open."))
    graph.declare_reviewed_scope(("clicked_yeast_dna", "denature_capture_conditions", "denature_capture_input",
                                  "streptavidin_capture", "capture_coded_dna", "bead_wash_buffer",
                                  "wash_coded_dna", "t4_pnk", "pnk_atp", "phosphorylate_coded_dna",
                                  "wash_after_pnk", "phosphorylated_bead_dna", "lp7_adapter", "t4_ligase", "attach_lp7",
                                  "release_conditions", "collect_library", "released_strand", "p5_first", "p7_first", "vent_exo", "index_pcr",
                                  "spriselect", "index_cleanup", "p5_second", "p7_second",
                                  "q5", "second_pcr", "final_beads", "final_cleanup"), SOURCE)
    graph.add_source_item(SourceItem("library_completion", "Upstream lesion labeling and full run geometry",
                                     "Published defining full text, physical adapter ligation, selected index and MiSeq primer geometry"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("Click-code-seq"), '<main class="wrap"><h1>Click-code-seq</h1>',
        '<p><a href="01_click-code-seq.html">Research notes</a></p>', info(SOURCE),
        info("Private yeast library preview. The released strand and indexed-duplex termini "
             "are inferred from the printed adapter and indexing primers. The insert and sample index are symbolic."),
        render_annotations(graph, AnnotationSlot.INTRO),
        workflow_panel(workflow_from_protocol_graph(graph, "final_library")),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    lp7_adapter_scene()
    check("Q5 library PCR consumes the purified indexing product", graph.steps["second_pcr"].inputs[0].material,
          "purified_indexed")
    check("MiSeq uses the purified Q5 product", graph.terminals["final_library"].disposition,
          Disposition.SEQUENCING)
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
