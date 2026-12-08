"""MGI/DNBSEQ ss-circle and DNA-nanoball preparation model."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from batch_ngs import seg
import seqprimers as sp
from chemdraw import Construct, Scene, complement_segments, feature, feature_rows, revcomp, strand_row
from circular import CircularizationGeometry, circularize_ssdna, rolling_circle
from protocol_model import Drawing
from protocol_graph import (DetailView, Disposition, Highlight, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)

TITLE = "DNBSEQ library circularization and DNA-nanoball preparation"
NOTES = "01_dnbseq.html"
SOURCE = ('Commercial protocol: MGI <a href="https://global-mgitech.com/wp-content/uploads/Documents/SOP-013-B02-185-7.0-MGIEasy-Dual-Barcode-Circularization-Kit-User-Manual-2.pdf">MGIEasy Dual Barcode Circularization Kit User Manual 7.0</a> (part SOP-013-B02-185, kit version V1.0, Sep. 2024) and '
          '<a href="https://device.report/m/0bf4e14e4bd592ecce9e4104d29a9f43cb0d3603c3396fe7f998417332f90fea.pdf">DNBSEQ Dual Barcode Adapter &amp; Barcode Sequences 3.0</a>.')
PLATFORM_SOURCE = '<a href="https://us.global-mgitech.com/technologies/dnbseq-technology/">MGI DNBSEQ technology guide</a>'
READ_SPECS = (
    sp.read_spec("Read 1", None, "Insert sequence from the nanoball template", "undetermined"),
    sp.read_spec("Read 2", None, "Opposite end of the insert from the second-strand template in a paired-end run", "undetermined"),
    sp.ReadContent("Barcode 1", "not fixed", "First sample identifier", sp.READ_USES["undetermined"]),
    sp.ReadContent("Barcode 2", "not fixed", "Second sample identifier", sp.READ_USES["undetermined"]),
)

FORWARD_FILTER = "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA"
REVERSE_FILTER = "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"


def oligos():
    return [
        "MGI UDB/UMI adapter read-through motifs (manufacturer reference 3.0):",
        f"Forward: 5′-{FORWARD_FILTER}-3′",
        f"Reverse: 5′-{REVERSE_FILTER}-3′",
    ]

LINEAR = Construct([
    seg("unassigned 5′ terminal region", "X" * 16, placeholder=True, inferred=True),
    seg("barcode near the precursor 5′ end", "N" * 10, "cbc", placeholder=True, inferred=True,
        length_bp=10, feature=feature("udb_near", "sample_index", "unknown",
                                     group="udb_pair", part="5′ precursor side")),
    seg("reverse filter in forward-read orientation", revcomp(REVERSE_FILTER), "r2", inferred=True),
    seg("insert", "N" * 30, placeholder=True),
    seg("forward filter in forward-read orientation", FORWARD_FILTER, "r1", inferred=True),
    seg("barcode near the precursor 3′ end", "N" * 10, "cbc", placeholder=True, inferred=True,
        length_bp=10, feature=feature("udb_far", "sample_index", "unknown",
                                     group="udb_pair", part="3′ precursor side")),
    seg("unassigned 3′ terminal region", "Y" * 16, placeholder=True, inferred=True),
], name="INFERRED regional MGIEasy UDB library strand")
CIRCLE = circularize_ssdna(LINEAR, five_prime_phosphate=True)
# A unique symbolic register derives the repeat order without assigning a physical primer.
RCA = rolling_circle(CIRCLE, "X" * 16, copies=3)
RCA_REPEAT = Construct(complement_segments((*LINEAR.segments[1:], LINEAR.segments[0]), suffix=""),
                       name="One representative DNA nanoball repeat")
if RCA_REPEAT.top().upper() != RCA.unit:
    raise ValueError("The annotated DNB repeat must follow the computed circle complement")
RCA_VIEW = Drawing((strand_row(RCA_REPEAT, prefix="5′ … ", suffix=" … 3′"),
                    *feature_rows(RCA_REPEAT, prefix_width=len("5′ … "))))

def closure_components(library_strand, splint):
    return Drawing(tuple(library_strand.rows() + splint.rows()))


def linear_library_view():
    scene = Scene()
    scene.strand("library strand", list(LINEAR),
                 label="INFERRED representative denatured dual-barcode strand")
    return scene


def splint_view():
    scene = Scene()
    scene.strand("splint", [seg("kit splint", "[Dual Barcode Splint Buffer]",
                                placeholder=True)],
                 label="Splint reagent; sequence and paired register unassigned")
    return scene


def indexed_duplex_view():
    return Scene.duplex(list(LINEAR), label="Representative indexed-library duplex")


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    ds_library = graph.input("indexed_library", "Purified MGI dual-barcode PCR product passed from a caller-selected compatible kit",
                             MaterialKind.MOLECULAR, primary=True, state=indexed_duplex_view(),
                             chemical_state={"input_class": "MGI Duplex UMI/UDB or MGI dual-barcode standard PCR product",
                                             "strandedness": "double-stranded DNA", "single_barcode_compatible": False,
                                             "upstream_producer": "caller selected; no unique protocol inferred",
                                             "stage": "purified indexed PCR product before denaturation and circularization"},
                             source=SOURCE + " (Manual 7.0 §§1.1–1.2, 2.1 and 3.1; selected purified PCR-product route)")
    denaturant = graph.input("denaturant", "95 °C, 3 min heat denaturation of 1 pmol PCR product in 48 µL TE, then ice",
                             MaterialKind.CONDITION)
    strand = graph.product("library_strand", LINEAR.name, MaterialKind.MOLECULAR,
                           state=linear_library_view(), chemical_state=LINEAR, inferred=True,
                           source=SOURCE + " (input-kit-specific adapter structure unresolved)")
    complement = Scene()
    complement.strand("opposite library strand", complement_segments(LINEAR.segments),
                      label="INFERRED complement of the representative denatured strand")
    opposite = graph.product("opposite_strand", "complementary library strand in the same tube",
                             MaterialKind.MOLECULAR, state=complement, inferred=True)
    graph.react("denature", "INFERRED UDB view — the indexed duplex separates",
                StepKind.STRAND_SEPARATION,
                ((ds_library, InputRole.TEMPLATE), (denaturant, InputRole.CONDITION)),
                (strand, opposite))
    splint_source = SOURCE + " (Manual 7.0 §3.1.3, Table 10)"
    splint_stock = graph.input("circle_splint_stock", "Dual Barcode Splint Buffer",
                               MaterialKind.MOLECULAR, source=splint_source)
    splint = graph.product("circle_splint", "Splint oligo contribution from the supplied buffer",
                           MaterialKind.OLIGO, state=splint_view(), inferred=True,
                           source=splint_source)
    splint_buffer = graph.product("circle_splint_buffer", "Buffer contribution from the same stock",
                                  MaterialKind.CONDITION, source=splint_source)
    graph.react("inventory_circle_splint", "Identify the oligo and buffer contributions of the splint stock",
                StepKind.GENERIC, ((splint_stock, InputRole.TEMPLATE),), (splint, splint_buffer),
                changes_molecule=False, source=splint_source)
    ligase = graph.input("circle_ligase", "DNA Rapid Ligase, 0.5 µL; 37 °C for 30 min",
                         MaterialKind.CATALYST)
    circle = graph.product("ss_circle", "splint-ligated ssDNA library circle",
                           MaterialKind.MOLECULAR, state=CIRCLE, inferred=True,
                           source=SOURCE + " (input-kit-specific closure sequences unresolved)")
    unclosed = graph.product("unclosed_library", "Residual linear and complementary strand classes; composition unresolved",
                             MaterialKind.MOLECULAR, state=strand.state, inferred=True)
    graph.react("circularize", "INFERRED UDB view — splint ligation closes one library strand",
                StepKind.CIRCULARIZATION,
                ((strand, InputRole.TEMPLATE), (opposite, InputRole.TEMPLATE),
                 (splint, InputRole.STRUCTURAL), (splint_buffer, InputRole.CONDITION),
                 (ligase, InputRole.CATALYST)), (circle, unclosed),
                geometry=CircularizationGeometry.known(
                    "splinted single-strand ligation",
                    statement="Manual 7.0 §3.1 combines a denatured dual-barcode PCR product, "
                              "Dual Barcode Splint Buffer and DNA Rapid Ligase to produce ssCir. "
                              "Both denatured strands enter in the same tube. The selected strand, splint register and exact closure bases remain unassigned."),
                relations=(MolecularRelation.CIRCLE_CLOSURE,))
    graph.annotate(DetailView(strand.id, "Regional closure inputs",
                              "Kit-specific base pairing remains unassigned.",
                              state=closure_components(strand.state, splint.state)))
    digestion_stock = graph.input("digestion_stock", "Prepared 4 µL digestion mix (Table 13)",
                                  MaterialKind.MOLECULAR)
    digestion = graph.product("digestion_enzyme", "Kit Digestion Enzyme contribution (2.6 µL)",
                              MaterialKind.CATALYST, inferred=True)
    digestion_buffer = graph.product("digestion_buffer", "Kit Digestion Buffer contribution (1.4 µL)",
                                     MaterialKind.CONDITION)
    graph.react("digestion_components", "Identify the two contributions of the prepared digestion mix",
                StepKind.GENERIC, ((digestion_stock, InputRole.TEMPLATE),),
                (digestion, digestion_buffer), changes_molecule=False)
    selected = graph.product("digested_mixture_circle", "ssDNA circle in the digestion mixture",
                             MaterialKind.MOLECULAR, state=CIRCLE, inferred=True,
                             source=SOURCE + " (input-kit-specific circle bases unresolved)")
    residual = graph.product("digestion_products", "Digestion products and any residual linear material",
                             MaterialKind.MOLECULAR)
    graph.react("digest_linear", "The circle remains in the digestion mixture",
                StepKind.DIGESTION, ((circle, InputRole.TEMPLATE), (unclosed, InputRole.TEMPLATE),
                                     (digestion, InputRole.CATALYST), (digestion_buffer, InputRole.CONDITION)),
                (selected, residual))
    stop = graph.input("digestion_stop_buffer", "7.5 µL kit Digestion Stop Buffer",
                       MaterialKind.CONDITION)
    quenched = graph.product("quenched_digestion", "Stopped mixture containing circle and digestion products",
                             MaterialKind.MOLECULAR, state=CIRCLE, inferred=True)
    graph.react("stop_digestion", "Stop digestion and transfer the whole stopped mixture",
                StepKind.QUENCHING, ((selected, InputRole.TEMPLATE), (residual, InputRole.TEMPLATE),
                                    (stop, InputRole.CONDITION)), (quenched,))
    beads = graph.input("clean_beads",
                        "MGIEasy DNA Clean Beads, 170 µL, two 80% ethanol washes, eluted in 22 µL TE (20 µL recovered)",
                        MaterialKind.SELECTION)
    pure_circle = graph.product("clean_circle", "purified ssCir library",
                                MaterialKind.MOLECULAR, state=CIRCLE, inferred=True,
                                source=SOURCE + " (input-kit-specific circle bases unresolved)")
    bead_waste = graph.product("cleanup_waste", "digestion reagents and short products in the discarded supernatant and washes",
                               MaterialKind.WASTE)
    graph.react("clean_up", "Bead cleanup recovers the single-stranded circle", StepKind.CLEANUP,
                ((quenched, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (pure_circle, bead_waste))
    graph.discard(bead_waste, "is removed with the supernatant and ethanol washes")
    qc_aliquot = graph.product("circle_qc_aliquot", "Purified ssCir aliquot for Qubit ssDNA QC",
                               MaterialKind.MOLECULAR, state=pure_circle.state)
    circle_stock = graph.product("retained_circle", "Purified ssCir stock at the kit endpoint",
                                 MaterialKind.MOLECULAR, state=pure_circle.state,
                                 chemical_state=pure_circle.chemical_state)
    graph.react("allocate_circle_qc", "Withdraw a purified ssCir aliquot for quantification", StepKind.SPLIT,
                ((pure_circle, InputRole.TEMPLATE),), (qc_aliquot, circle_stock), changes_molecule=False)
    qubit = graph.input("ssdna_qubit", "Qubit ssDNA assay and 80 fmol minimum product-yield criterion",
                        MaterialKind.CONDITION, source="Manual 7.0 section 3.4")
    assayed = graph.product("circle_qc_assayed", "Qubit-assayed ssCir aliquot", MaterialKind.QC)
    graph.react("measure_circle_yield", "Measure purified ssCir yield by Qubit", StepKind.GENERIC,
                ((qc_aliquot, InputRole.ANALYTE), (qubit, InputRole.CONDITION)), (assayed,),
                changes_molecule=False, source="Manual 7.0 section 3.4")
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent kit endpoint yield measurement."))
    polymerase = graph.input("dnb_polymerase", "DNB-preparation polymerase", MaterialKind.CATALYST,
                             source=PLATFORM_SOURCE)
    dnb = graph.product("dna_nanoball", "DNA nanoball sequencing library",
                        MaterialKind.LIBRARY, state=RCA_VIEW, chemical_state=RCA, inferred=True,
                                source=PLATFORM_SOURCE)
    graph.react("rolling_circle", "INFERRED UDB view — tandem circle copies form a nanoball",
                StepKind.EXTENSION,
                ((circle_stock, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)), (dnb,),
                source=PLATFORM_SOURCE)
    graph.sequence(dnb, SequencingPlan(
        acquisition="unspecified",
        limitation="The circularization manual ends at purified ssCir. DNBSEQ instrument guides "
                   "describe configurable template and barcode reads, with no run recipe specified "
                   "for this kit example. The exact cPAS sequencing-primer sites remain unresolved."))
    graph.annotate(Highlight(
        "clean_circle", "The checked kit manual ends here",
        "Manual 7.0 (sections 3.1–3.4) covers denaturation, splint ligation, digestion, bead cleanup and Qubit ssDNA QC of the purified ssCir library, with a specified yield of at least 80 fmol. It contains no DNB, rolling-circle or sequencing-primer text; the steps drawn after this point describe the DNBSEQ platform rather than this kit, and their reagents and bases remain unverified here."))
    graph.annotate(Highlight(
        "indexed_library", "Only dual-barcode libraries are accepted",
        "Sections 1.1–1.2 restrict the input to PCR products carrying MGI Duplex UMI or UDB adapters, or an &ldquo;MGI Dual-barcode standard product&rdquo;, and state that the kit is not suitable for circularizing single-barcode libraries. The recommended input is 1 pmol, with 0.5 pmol as the stated minimum."))
    graph.declare_reviewed_scope((
        "indexed_library", "denaturant", "denature", "opposite_strand", "circle_splint_stock", "inventory_circle_splint",
        "circle_splint", "circle_splint_buffer",
        "circle_ligase", "circularize", "digestion_stock", "digestion_components",
        "digestion_enzyme", "digestion_buffer", "digest_linear", "digestion_stop_buffer",
        "stop_digestion",
        "clean_beads", "clean_up", "clean_circle", "allocate_circle_qc", "circle_qc_aliquot",
        "ssdna_qubit", "measure_circle_yield", "circle_qc_assayed", "retained_circle"), SOURCE)
    graph.declare_reviewed_scope((polymerase.id, "rolling_circle", dnb.id), PLATFORM_SOURCE)
    return graph.require_publishable()
