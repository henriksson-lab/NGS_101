"""Private 2015 NAD-captureSeq reconstruction through the selected anchor interface."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from page import head, info
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal)
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table

TITLE = "NAD captureSeq — selected 2015 AdaptorA route"
PAGE_FILE = "nad-captureseq.html"
FIGURE = ("Cahová et al. (2015), published Figure 1, "
          "10.1038/nature14020, publisher slide MOESM17.")
OLIGO_TABLE = "Cahová et al. (2015), published Supplementary Table 1, p. 1."
ADAPTER = "CTGTAGGCACCATCAAT"
RT_PRIMER = "ATTGATGGTGCCTACAG"

ANCHOR_A = "CACTCGGGCACCAAGGAC"
ANCHOR_B = "GTCCTTGGTGCCCGAGTGGG"
DETAILED_PROTOCOL = (
    "Winz et al. (2017), 10.1038/nprot.2016.163, steps 82–92; "
    "conditional release and tailing reference for the 2015 diagram."
)


def tailed_end(parts):
    contact = ANCHOR_B[len(ANCHOR_A):]
    if not ANCHOR_B.startswith(revcomp(ANCHOR_A)) or set(contact) != {"G"}:
        raise ValueError("The published anchor pair must leave a G overhang")
    return [*parts, Segment("C tail window matching 2015 AnchorB", revcomp(contact),
                            inferred=True,
                            note="Base-pairing class only. The 2015 tail chemistry and span remain open.")]


def anchor_contact(parts=None):
    view = Scene()
    anchor = Segment("AnchorA", ANCHOR_A)
    duplex = Segment("AnchorB paired arm", ANCHOR_B[:len(ANCHOR_A)])
    tip = Segment("AnchorB G overhang", ANCHOR_B[len(ANCHOR_A):])
    view.strand("AnchorB", [duplex, tip], label="Published AnchorB")
    view.anneal("AnchorA", [anchor], to="AnchorB", pair=(anchor.name, duplex.name),
                mod5="phosphate", mod3="C3 spacer")
    view.ligation_end("AnchorA", anchor.name, kind="splinted", polarity="5-prime")
    if parts is not None:
        view.anneal("tailed cDNA", parts, to="AnchorB", pair=(parts[-1].name, tip.name),
                    label="INFERRED selected C-tailed cDNA")
        view.ligation_end("tailed cDNA", parts[-1].name, kind="splinted", polarity="3-prime",
                          owner="substrate")
    return view


def adapter_state():
    scene = Scene()
    scene.strand("AdaptorA", [Segment("AdaptorA DNA", ADAPTER)],
                 mod5="App", mod3="C3 spacer")
    scene.ligation_end("AdaptorA", "AdaptorA DNA", kind="single-strand", polarity="5-prime")
    return scene


def captured_rna_end():
    scene = Scene()
    scene.strand("RNA", [Segment("Captured RNA", "XXXXXX", placeholder=True)],
                 mod3="OH", label="Selected ligation-competent RNA end")
    scene.ligation_end("RNA", "Captured RNA", kind="single-strand", polarity="3-prime",
                       owner="substrate")
    return scene


def adapted_rna():
    scene = Scene()
    scene.strand("RNA–AdaptorA", [
        Segment("Captured RNA", "XXXXXX", placeholder=True, inferred=True),
        Segment("AdaptorA DNA", ADAPTER, inferred=True),
    ], mod3="C3 spacer", label="INFERRED selected captured RNA and ligated DNA adaptor")
    scene.junction("RNA–AdaptorA", "Captured RNA", "AdaptorA DNA")
    return scene


def rt_contact():
    scene = adapted_rna()
    scene.anneal("RTprimerA", [Segment("RTprimerA", RT_PRIMER)],
                 to="RNA–AdaptorA", pair=("RTprimerA", "AdaptorA DNA"))
    scene.mark("RTprimerA", "RTprimerA", "Primer 3′ end faces the RNA segment")
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=FIGURE + " " + OLIGO_TABLE,
                      representation="published_instance")
    captured = g.input("captured", "Bead-associated RNA after the published NAD capture",
                       MaterialKind.MOLECULAR, state=captured_rna_end(), primary=True, source=FIGURE)
    adaptor = g.input("adaptor", "Published preadenylated and C3-blocked AdaptorA",
                      MaterialKind.ADAPTER, state=adapter_state(), source=OLIGO_TABLE)
    ligase = g.input("ligase", "RNA end ligation activity; historical enzyme and settings open",
                      MaterialKind.CATALYST, source=FIGURE)
    ligated = g.product("ligated", "Selected bead-associated RNA with its first adaptor",
                        MaterialKind.MOLECULAR, state=adapted_rna(), inferred=True)
    g.react("attach_adaptor", "INFERRED — attach AdaptorA to the selected RNA 3′ end",
            StepKind.LIGATION,
            ((captured, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", captured.state, adaptor.state,
                statement="Figure 1 places the first adaptor opposite the bead-bound cap. "
                          "Table 1 supplies the activated 5′ end and blocked distal end."),
            source=FIGURE + " " + OLIGO_TABLE)
    primer_view = Scene()
    primer_view.strand("RTprimerA", [Segment("RTprimerA", RT_PRIMER)])
    primer = g.input("rt_primer", "Published RTprimerA", MaterialKind.OLIGO,
                     state=primer_view, source=OLIGO_TABLE)
    enzyme = g.input("rt_enzyme", "Reverse transcriptase; historical variant and settings open",
                     MaterialKind.CATALYST, source=FIGURE)
    first_strand = Scene()
    first_strand.strand("first cDNA", [
        Segment("RTprimerA retained at cDNA 5′", RT_PRIMER, inferred=True),
        Segment("Copied RNA interval", "XXXXXX", placeholder=True, inferred=True),
    ], label="INFERRED selected first cDNA with unknown extension extent")
    cdna = g.product("cdna", "First cDNA before the Figure 1 tailing step",
                     MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    g.react("reverse_transcribe", "INFERRED — extend the annealed primer into the RNA",
            StepKind.REVERSE_TRANSCRIPTION,
            ((ligated, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (enzyme, InputRole.CATALYST)), (cdna,),
            source=FIGURE)
    g.annotate(DetailView("reverse_transcribe", "INFERRED — RTprimerA contact on the first adaptor",
                          "The whole primer pairs to AdaptorA with its 3′ end facing the RNA.",
                          state=rt_contact()))
    alkali = g.input("cdna_release_reagent", "Alkaline treatment in the 2017 detailed protocol",
                     MaterialKind.CONDITION, inferred=True, source=DETAILED_PROTOCOL)
    released = g.product("released_cdna", "Released cDNA and RNA hydrolysis products",
                         MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    g.react("release_cdna", "INFERRED — release cDNA by degrading the bead-tethered RNA",
            StepKind.CHEMICAL_CONVERSION, ((cdna, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)),
            (released,), source=DETAILED_PROTOCOL)
    recovery = g.input("cdna_recovery_condition", "Bead separation and cDNA precipitation",
                       MaterialKind.CONDITION, inferred=True, source=DETAILED_PROTOCOL)
    recovered = g.product("recovered_cdna", "Recovered cDNA fraction",
                          MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    separated = g.product("cdna_recovery_waste", "Beads and excluded recovery fractions", MaterialKind.WASTE)
    g.react("recover_cdna", "INFERRED — recover the released cDNA before tailing", StepKind.CLEANUP,
            ((released, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
            (recovered, separated), source=DETAILED_PROTOCOL)
    g.discard(separated, "Physical fractions excluded from recovered cDNA.")
    tdt = g.input("tailing_enzyme", "Terminal deoxynucleotidyl transferase", MaterialKind.CATALYST,
                  inferred=True, source=DETAILED_PROTOCOL)
    cytidine = g.input("tailing_substrate", "CTP in the 2017 detailed protocol", MaterialKind.MOLECULAR,
                       inferred=True, source=DETAILED_PROTOCOL)
    selected = tailed_end(first_strand.strands["first cDNA"].segs)
    tailed = Scene()
    tailed.strand("cDNA", selected, label="INFERRED compatible 2015 C-tail window")
    tail_product = g.product("tailed_cdna", "Representative tailed cDNA", MaterialKind.MOLECULAR,
                             state=tailed, inferred=True)
    g.react("tail_cdna", "INFERRED — show the C-tail window compatible with 2015 AnchorB",
            StepKind.TAILING, ((recovered, InputRole.TEMPLATE), (tdt, InputRole.CATALYST),
                               (cytidine, InputRole.STRUCTURAL)),
            (tail_product,), source=DETAILED_PROTOCOL + " " + OLIGO_TABLE)
    g.annotate(DetailView("tail_cdna", "INFERRED — 2015 AnchorA and AnchorB on the selected C tail",
                          "The 2015 AnchorB order pairs two terminal G bases to the selected "
                          "C-tail window. "
                          "The actual 2015 tail chemistry and occupancy remain open.",
                          state=anchor_contact(selected)))
    anchor_source = OLIGO_TABLE + ' Winz et al. (2017), Nature Protocols Supplementary Fig. 2d–e.'
    anchor = g.input("anchor_pair", "Published AnchorA and complementary AnchorB support strand",
                     MaterialKind.ADAPTER, state=anchor_contact(), source=anchor_source)
    ligase = g.input("anchor_ligase", "cDNA anchor ligation activity; exact 2015 stock unresolved",
                     MaterialKind.CATALYST, inferred=True, source=anchor_source)
    product_view = Scene()
    anchor_arm = Segment("AnchorA-derived region", ANCHOR_A, inferred=True)
    product_view.strand("ligated reference", [*selected, anchor_arm], mod3="C3 spacer",
                        label="INFERRED selected C-tailed cDNA and ligated AnchorA")
    product_view.junction("ligated reference", selected[-1].name, anchor_arm.name)
    anchored = g.product("anchored_cdna", "Representative anchored cDNA; other reaction products unresolved",
                         MaterialKind.MOLECULAR, state=product_view, chemical_state=Construct([*selected, anchor_arm]), inferred=True)
    g.react("attach_cdna_anchor", "INFERRED — attach AnchorA to a compatible cDNA tail",
            StepKind.LIGATION,
            ((tail_product,InputRole.TEMPLATE),(anchor,InputRole.STRUCTURAL),
             (ligase,InputRole.CATALYST)), (anchored,),
            geometry=AdapterLigationGeometry.known(
                "splinted", tail_product.state, anchor.state, anchor_contact(selected),
                statement="AnchorB supplies the paired reference across the cDNA 3′ and AnchorA 5′ ends. "
                          "The actual 2015 tail length, selection and sealing remain open."),
            source=anchor_source)
    barcode = 'GCTCCA'
    primer_source = OLIGO_TABLE + ' Fwd-BC3 and Rev-BC4 for B1.'
    forward = Construct([Segment("B1 forward inline barcode", barcode,
                                 feature=feature("b1_fwd", "sample_index", "fixed")),
                         Segment("AnchorA contact",revcomp(ANCHOR_A))],"Fwd-BC3")
    reverse = Construct([Segment("B1 reverse inline barcode", barcode,
                                 feature=feature("b1_rev", "sample_index", "fixed")),
                         Segment("First cDNA contact",RT_PRIMER)],"Rev-BC4")
    enzyme = g.input("b1_polymerase","Reference PCR copying activity; historical stock unresolved",
                     MaterialKind.CATALYST,inferred=True,source=primer_source)
    g.declare_reviewed_scope((enzyme.id,),primer_source)
    template = anchored
    primers = []
    for direction, primer, footprint in (("forward",forward,len(ANCHOR_A)),
                                        ("reverse",reverse,len(RT_PRIMER))):
        stock = g.input("b1_" + direction,primer.name,MaterialKind.OLIGO,state=primer,source=primer_source)
        primers.append((stock, InputRole.STRUCTURAL))
        copy = PrimerExtension(template.chemical_state,primer,footprint,
                               "Conditional B1 copy derived from the matched original Table 1 primer.",
                               template_mod3="C3 spacer" if direction == "forward" else "")
        product = copy.product("Representative B1 " + direction + " copy")
        copy_view = Scene()
        copy_view.strand("B1 " + direction + " copy", list(product), label=product.name)
        copied = g.product("b1_" + direction + "_copy", product.name,MaterialKind.MOLECULAR,
                           state=copy_view,chemical_state=product,inferred=True)
        step = "extend_b1_" + direction
        g.react(step, "INFERRED — extend " + primer.name,StepKind.EXTENSION,
                ((template,InputRole.TEMPLATE),(stock,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST)),
                (copied,),geometry=copy,source=primer_source)
        g.declare_reviewed_scope((stock.id,step),primer_source)
        template = copied
    gel_source = "Cahová et al. Nature 2015, Extended Data Figure 2b caption, JM109 B1"
    representative = Scene.duplex(
        list(template.chemical_state), label="INFERRED — B1 PCR-copy reference with the printed inline barcodes",
    )
    amplified = g.product("b1_amplified", "B1 PCR-amplified cDNA", MaterialKind.MOLECULAR,
                          state=representative, inferred=True, source=gel_source)
    g.react("b1_amplification", "Continue amplification in the B1 preparation",
            StepKind.PCR, ((template, InputRole.TEMPLATE), *primers,
                           (enzyme, InputRole.CATALYST)), (amplified,),
            geometry=StrandPCRGeometry(
                template.state,
                (PCRStrandContact("B1 reverse copy", "b1_forward", forward, len(ANCHOR_A)),),
                "INFERRED — Fwd-BC3 pairs to the reverse copy derived in the preceding step. "
                "This checks one contact on the conditional retained strand. The full cycling "
                "geometry and actual B1 product mixture remain open."),
            source=gel_source)
    interval = g.input("b1_gel_window", "120–160 bp window on the amplified cDNA",
                       MaterialKind.SELECTION, source=gel_source)
    retained = g.product("b1_gel_retained", "Size-selected B1 cDNA for library preparation",
                         MaterialKind.MOLECULAR, state=amplified.state, inferred=True,
                         source=gel_source)
    excluded = g.product("b1_gel_excluded", "Off-window B1 DNA",
                         MaterialKind.MOLECULAR, source=gel_source,
                         state=Scene.duplex([
                             Segment("Off-window amplified DNA interval", "X" * 24,
                                     placeholder=True),
                         ], label="Representative excluded duplex class"))
    g.react("b1_gel_select", "Select the B1 cDNA band from the agarose gel",
            StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (interval, InputRole.SELECTION)),
            (retained, excluded), source=gel_source, changes_molecule=False)
    g.declare_reviewed_scope(("b1_amplification", interval.id, "b1_gel_select"), gel_source)
    library = g.product("b1_solexa_library", "B1 Solexa library with unassigned molecular geometry",
                        MaterialKind.LIBRARY, source=gel_source)
    g.react("b1_library_preparation", "Carry the selected B1 cDNA into its reported library",
            StepKind.MAGIC, ((retained, InputRole.TEMPLATE),), (library,), source=gel_source,
            reason="Extended Data Figure 2 identifies the cDNA input and sequencing library. "
                   "The intervening library assembly and molecular contacts remain open.")
    g.declare_reviewed_scope(("b1_library_preparation", library.id), gel_source)
    g.sequence(library, SequencingPlan(
        acquisition="unspecified",
        limitation="Supplementary Data 1 reports forward and reverse strand counts for B1 and "
                   "the independently prepared A1 control. Extended Data Figure 2 identifies the "
                   "120–160 bp cDNA selection used to prepare those libraries. Acquired read roles, "
                   "read lengths and index cycles remain open.",
    ))
    g.annotate(DetailView(
        'b1_gel_retained', 'B1 and the minus-ADPRC A1 control use separate libraries',
        'Published Extended Data Figure 2b applies the same size window to A1 and B1. '
        'The control does not contribute DNA to B1. Published Figure 2d plots forward and reverse '
        'counts for the matching native genomic region as separate tracks. The display does not '
        'establish the instrument mate roles or the index cycles. The broader A3/B3 window is a '
        'separate experiment.',
        template.state))
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             "This fraction does not enter the B1 library; subsequent handling is unreported in the caption."))
    g.declare_reviewed_scope((anchor.id,ligase.id,"attach_cdna_anchor"),anchor_source)
    g.declare_reviewed_scope(("captured", "adaptor", "ligase", "attach_adaptor", "rt_primer",
                              "rt_enzyme", "reverse_transcribe"), FIGURE + " " + OLIGO_TABLE)
    g.declare_reviewed_scope(("cdna_release_reagent", "release_cdna", "cdna_recovery_condition",
                              "recover_cdna", "tailing_enzyme", "tailing_substrate", "tail_cdna"),
                             DETAILED_PROTOCOL)
    g.add_source_item(SourceItem("defining_methods", "Complete 2015 preparation and sequencing methods",
                                 "10.1038/nature14020; Extended Data Figure 2 caption available, complete 2015 Methods remain inaccessible in checked routes."))
    return g


def render_page():
    graph = protocol_graph()
    states = graph.materials
    route = Workflow(MolecularState(
        'Selected released cDNA',
        tuple(states['recovered_cdna'].state.rows())), track_graph=False)
    for action, identifier, label in (
        ('Show the compatible cDNA tail and attached anchor',
         'anchored_cdna', 'INFERRED — anchor-bearing cDNA'),
        ('Copy from the forward inline-barcoded primer',
         'b1_forward_copy', 'INFERRED — forward-primer copy'),
        ('Copy from the reverse inline-barcoded primer',
         'b1_reverse_copy', 'INFERRED — reverse-primer copy'),
        ('Select the 120–160 bp cDNA window before library preparation',
         'b1_gel_retained', 'INFERRED — representative B1 cDNA from the selected fraction'),
    ):
        route.react(action, states[identifier].state.rows(), name=label)
    return "\n".join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', 'Unassigned',
                                   'RNA-derived cDNA used for sample-versus-control enrichment', 'undetermined'),),
                        graph.sequencing['b1_solexa_library'].limitation),
        info('Supplementary Data 1 compares the fully treated JM109 B1 library with its separate '
             'A1 control. The forward and reverse columns describe strand annotations in the '
             'processed counts. They leave the instrument orientation open.'),
        panel(states['b1_gel_retained'].state.rows(),
              caption='INFERRED — B1 pre-library cDNA reference with both inline primer barcodes. '
                      'The final sequenced molecule remains open.'),
        '<h2>Selected B1 cDNA preparation</h2>',
        info("The conditional copy path uses the 2015 primer orders. A later procedure supports "
             "the illustrated cDNA recovery and tailing reference. The actual 2015 tail, "
             "anchor occupancy and sequencing-library assembly remain open."),
        workflow_panel(route),
        '<details><summary>Full selected preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "b1_solexa_library")), '</details>',
        '<details><summary>Published GeneProf deposit and processed counts</summary>',
        info('The article lists GeneProf accessions gpXP_001108, gpXP_001123 and gpXP_001153. '
             'The original B1 run record and acquired read structure remain unverified.'),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<p><a href="01_nad-captureseq.html">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    check = Check()
    graph = protocol_graph()
    check("AdaptorA and RTprimerA are complete complements", revcomp(ADAPTER), RT_PRIMER)
    check("First cDNA uses the ligation product and named primer",
          tuple(port.material for port in graph.steps["reverse_transcribe"].inputs[:2]),
          ("ligated", "rt_primer"))
    check("Published library receives the B1 gel-selected cDNA",
          graph.steps["b1_library_preparation"].inputs[0].material, "b1_gel_retained")
    check("Unresolved 2015 Methods still block publication",
          graph.publication_problems(), ["authoritative source item 'defining_methods' is not accounted for"])
    source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                    "nature14020_41586_2015_BFnature14020_MOESM24_ESM.pdf.txt",
                    OLIGO_TABLE)
    if have(check, source, label="Published selected oligo orders"):
        text = source.path.read_text()
        check("First adaptor bases and terminal modifications match Table 1",
              f"rAp-5′-5′-p{ADAPTER}-spacer C3" in text, True)
        check("Full RTprimerA order matches Table 1", f"5′ {RT_PRIMER} 3′" in text, True)
    check.report()
