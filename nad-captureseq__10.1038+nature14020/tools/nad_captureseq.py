"""Private 2015 NAD-captureSeq reconstruction through the selected anchor interface."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, YAdapterVisual,
                      feature, panel, revcomp, strand_row, workflow_from_protocol_graph,
                      workflow_panel)
from endprep import dA_tailed_scene, repair_and_dA_tail
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from page import head, info
from protocol_graph import (AnnotationSlot, DetailView, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind)
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table

TITLE = "NAD captureSeq — NAD-capped RNA capture and sequencing"
PAGE_FILE = "nad-captureseq.html"
FIGURE = ("Cahová et al. (2015), published Figure 1, "
          "10.1038/nature14020, publisher slide MOESM17.")
OLIGO_TABLE = "Cahová et al. (2015), published Supplementary Table 1, p. 1."
ADAPTER = "CTGTAGGCACCATCAAT"
RT_PRIMER = "ATTGATGGTGCCTACAG"

ANCHOR_A = "CACTCGGGCACCAAGGAC"
ANCHOR_B = "GTCCTTGGTGCCCGAGTGGG"
METHODS = ("Cahová et al. (2015), published Methods (Nature PDF, user download 2026-12-21): "
           "Capture protocol, Ligation and amplification protocol, NGS.")
PRIMER_FWD = "GTCCTTGGTGCCCGAGTG"
READ_HANDLING = ("RobiNA demultiplexes by inline barcode and splits forward and reverse reads by the "
                 "adaptor sequence at the read 5′ end, then clips barcode and adaptor. Leading "
                 "tail-derived Gs are removed from forward reads; reverse reads are reverse-complemented "
                 "and report RNA 3′ ends.")
# Standard Illumina TruSeq adapter sequences (vendor chemistry rule 2026-12-20); drawn locally.
TRUSEQ_UNIVERSAL = P5 + TRUSEQ_READ1[4:]          # P5-side universal adapter, ends in 3' T
TRUSEQ_INDEXED_HEAD = revcomp(TRUSEQ_READ2)[1:]   # indexed adapter 5' part after the dA pair


def index_segment():
    return Segment("i7 sample index", "N" * 6, "cbc", placeholder=True, inferred=True,
                   feature=feature("nad.truseq.index", "sample_index", "fixed"),
                   note="Six-base TruSeq adapter index; member and index read not reported.")


def truseq_y_adapter():
    """INFERRED standard TruSeq single-index Y-adapter before ligation."""
    universal = [Segment("P5 universal arm", TRUSEQ_UNIVERSAL[:-13], "p5", inferred=True),
                 Segment("universal stem", TRUSEQ_UNIVERSAL[-13:-1], "r1", inferred=True),
                 Segment("3′ dT overhang", "T", "r1", inferred=True)]
    indexed = [Segment("indexed stem", TRUSEQ_INDEXED_HEAD[:12], "r2", inferred=True),
               Segment("indexed arm", TRUSEQ_INDEXED_HEAD[12:], "r2", inferred=True),
               index_segment(),
               Segment("P7 arm complement", revcomp(P7), "p7", inferred=True)]
    sc = Scene()
    sc.strand("universal", universal, label="INFERRED — TruSeq universal adapter strand")
    sc.anneal("indexed", indexed, to="universal", pair=("indexed stem", "universal stem"),
              label="INFERRED — TruSeq indexed adapter strand", mod5="p",
              unpaired=("indexed arm", "i7 sample index", "P7 arm complement"))
    sc.ligation_end("universal", "3′ dT overhang", kind="cohesive", polarity="3-prime",
                    owner="adapter")
    return sc


class TruSeqLigatedFork:
    """INFERRED TruSeq Y-adapter product on both ends of the dA-tailed amplicon."""

    def __init__(self, insert):
        self.insert = Construct(list(insert))
        self.universal = TRUSEQ_UNIVERSAL
        self.indexed = "A" + TRUSEQ_INDEXED_HEAD + "N" * 6 + revcomp(P7)
        self.stem = 13
        if revcomp(self.universal[-self.stem:]) != self.indexed[:self.stem]:
            raise ValueError("TruSeq adapter stems must pair")

    @staticmethod
    def _title(name, sequence):
        return Segment(name, sequence, inferred=True).hover_text() + "; INFERRED standard TruSeq"

    def rows(self):
        gutter = len(self.indexed) + 12
        tail = " " * (len(self.indexed) + 12)
        top = strand_row(self.insert, "top", prefix=" " * gutter + "5'- ", suffix=" -3'" + tail)
        bottom = strand_row(self.insert, "bottom", prefix=" " * gutter + "3'- ", suffix=" -5'" + tail)
        u = ("P5 universal arm", self.universal, self._title("P5 universal adapter strand", self.universal))
        i = ("Indexed P7 arm (6-base index)", self.indexed,
             self._title("dA + indexed adapter strand (NNNNNN index)", self.indexed))
        top.visual = (top.visual,
                      YAdapterVisual(top.visual.start, "left", *u, *i, self.stem),
                      YAdapterVisual(top.visual.end, "right", *i, *u, self.stem))
        return [Row(), Row(), top, bottom, Row(), Row()]


def truseq_library(insert):
    return Construct((
        Segment("P5 and Read 1 arm", TRUSEQ_UNIVERSAL, inferred=True),
        *insert,
        Segment("Read 2 arm complement", revcomp(TRUSEQ_READ2), inferred=True),
        index_segment(),
        Segment("P7 arm complement", revcomp(P7), inferred=True),
    ), name="INFERRED — B1 TruSeq library")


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


def rt_hybrid():
    scene = adapted_rna()
    scene.anneal("first cDNA", [Segment("RTprimerA retained at cDNA 5′", RT_PRIMER, inferred=True),
                                Segment("Copied RNA interval", "XXXXXX", placeholder=True, inferred=True)],
                 to="RNA–AdaptorA", pair=("RTprimerA retained at cDNA 5′", "AdaptorA DNA"),
                 label="INFERRED first cDNA on the bead-bound RNA")
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=FIGURE + " " + OLIGO_TABLE,
                      representation="published_instance")
    captured = g.input("captured", "Bead-associated RNA after the published NAD capture",
                       MaterialKind.MOLECULAR, state=captured_rna_end(), primary=True, source=FIGURE)
    adaptor = g.input("adaptor", "Published preadenylated and C3-blocked AdaptorA",
                      MaterialKind.ADAPTER, state=adapter_state(), source=OLIGO_TABLE)
    ligase = g.input("ligase", "T4 RNA ligase 1 with T4 RNA ligase 2, truncated",
                      MaterialKind.CATALYST, source=METHODS)
    ligation_condition = g.input("ligation_condition", "5 µM adaptor, 15% DMSO, 16 h at 4 °C on the beads",
                                 MaterialKind.CONDITION, source=METHODS)
    ligated = g.product("ligated", "Selected bead-associated RNA with its first adaptor",
                        MaterialKind.MOLECULAR, state=adapted_rna(), inferred=True)
    g.react("attach_adaptor", "INFERRED — attach AdaptorA to the selected RNA 3′ end",
            StepKind.LIGATION,
            ((captured, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST), (ligation_condition, InputRole.CONDITION)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", captured.state, adaptor.state,
                statement="Figure 1 places the first adaptor opposite the bead-bound cap. "
                          "Table 1 supplies the activated 5′ end and blocked distal end."),
            source=FIGURE + " " + OLIGO_TABLE)
    primer_view = Scene()
    primer_view.strand("RTprimerA", [Segment("RTprimerA", RT_PRIMER)])
    primer = g.input("rt_primer", "Published RTprimerA", MaterialKind.OLIGO,
                     state=primer_view, source=OLIGO_TABLE)
    enzyme = g.input("rt_enzyme", "SuperScript II reverse transcriptase",
                     MaterialKind.CATALYST, source=METHODS)
    rt_condition = g.input("rt_condition", "5 µM RTprimerA, 0.5 mM dNTPs, 10 U µl⁻¹, 60 min at 37 °C",
                           MaterialKind.CONDITION, source=METHODS)
    first_strand = Scene()
    first_strand.strand("first cDNA", [
        Segment("RTprimerA retained at cDNA 5′", RT_PRIMER, inferred=True),
        Segment("Copied RNA interval", "XXXXXX", placeholder=True, inferred=True),
    ], label="INFERRED selected first cDNA with unknown extension extent")
    cdna = g.product("cdna", "Bead-associated RNA–cDNA hybrid",
                     MaterialKind.MOLECULAR, state=rt_hybrid(), inferred=True)
    g.react("reverse_transcribe", "INFERRED — extend the annealed primer into the RNA",
            StepKind.REVERSE_TRANSCRIPTION,
            ((ligated, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (enzyme, InputRole.CATALYST), (rt_condition, InputRole.CONDITION)), (cdna,),
            source=FIGURE + " " + METHODS)
    g.annotate(DetailView("reverse_transcribe", "INFERRED — RTprimerA contact on the first adaptor",
                          "The whole primer pairs to AdaptorA with its 3′ end facing the RNA.",
                          state=rt_contact()))
    exo = g.input("exo_i", "Exonuclease I", MaterialKind.CATALYST, source=METHODS)
    exo_condition = g.input("exo_condition", "1 U µl⁻¹ Exo I, 20 µl, 30 min at 37 °C on the beads",
                            MaterialKind.CONDITION, source=METHODS)
    primer_free = g.product("primer_free_cdna", "Bead-associated RNA–cDNA after primer removal",
                            MaterialKind.MOLECULAR, state=rt_hybrid(), inferred=True)
    free_primer = g.product("free_primer_digest", "Digested free single-stranded RT primer",
                            MaterialKind.WASTE)
    g.react("remove_free_primer", "Digest the unextended free RT primer", StepKind.CLEANUP,
            ((cdna, InputRole.TEMPLATE), (exo, InputRole.CATALYST), (exo_condition, InputRole.CONDITION)),
            (primer_free, free_primer), source=METHODS)
    g.discard(free_primer, "Exonuclease I removes free single-stranded DNA primers before release.")
    alkali = g.input("cdna_release_reagent", "0.15 M NaOH, 100 µl, 25 min at 55 °C",
                     MaterialKind.CONDITION, source=METHODS)
    released = g.product("released_cdna", "Released cDNA and RNA hydrolysis products",
                         MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    g.react("release_cdna", "Hydrolyse the bead-tethered RNA to release the cDNA",
            StepKind.CHEMICAL_CONVERSION, ((primer_free, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)),
            (released,), source=METHODS)
    recovery = g.input("cdna_recovery_condition", "Spin-column flow-through and ethanol precipitation",
                       MaterialKind.CONDITION, source=METHODS)
    recovered = g.product("recovered_cdna", "Recovered cDNA fraction",
                          MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    separated = g.product("cdna_recovery_waste", "Beads and excluded recovery fractions", MaterialKind.WASTE)
    g.react("recover_cdna", "Collect the released cDNA away from the beads", StepKind.CLEANUP,
            ((released, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
            (recovered, separated), source=METHODS)
    g.discard(separated, "Physical fractions excluded from recovered cDNA.")
    tdt = g.input("tailing_enzyme", "Terminal deoxynucleotidyl transferase", MaterialKind.CATALYST,
                  source=METHODS)
    cytidine = g.input("tailing_substrate", "CTP", MaterialKind.MOLECULAR, source=METHODS)
    tail_condition = g.input("tailing_condition", "1.25 mM CTP, 1 U µl⁻¹ TdT, 20 µl, 30 min at 37 °C; 70 °C 10 min",
                             MaterialKind.CONDITION, source=METHODS)
    selected = tailed_end(first_strand.strands["first cDNA"].segs)
    tailed = Scene()
    tailed.strand("cDNA", selected, label="INFERRED representative C-tailed cDNA")
    tail_product = g.product("tailed_cdna", "Representative tailed cDNA", MaterialKind.MOLECULAR,
                             state=tailed, inferred=True)
    g.react("tail_cdna", "INFERRED — add a short C tail to the cDNA 3′ end",
            StepKind.TAILING, ((recovered, InputRole.TEMPLATE), (tdt, InputRole.CATALYST),
                               (cytidine, InputRole.STRUCTURAL), (tail_condition, InputRole.CONDITION)),
            (tail_product,), source=METHODS + " " + OLIGO_TABLE)
    g.annotate(DetailView("tail_cdna", "INFERRED — AnchorA and AnchorB on the selected C tail",
                          "The AnchorB order pairs two terminal G bases to the selected "
                          "C-tail window. Tail length and occupancy remain open.",
                          state=anchor_contact(selected)))
    anchor_source = OLIGO_TABLE + " " + METHODS
    anchor = g.input("anchor_pair", "Published AnchorA annealed with AnchorB",
                     MaterialKind.ADAPTER, state=anchor_contact(), source=anchor_source)
    ligase = g.input("anchor_ligase", "T4 DNA ligase", MaterialKind.CATALYST, source=anchor_source)
    anchor_condition = g.input("anchor_condition", "5 µM anchor, 10 mM ATP, 1.5 Weiss U µl⁻¹, 16 h at 4 °C",
                               MaterialKind.CONDITION, source=METHODS)
    product_view = Scene()
    anchor_arm = Segment("AnchorA-derived region", ANCHOR_A, inferred=True)
    product_view.strand("ligated reference", [*selected, anchor_arm], mod3="C3 spacer",
                        label="INFERRED selected C-tailed cDNA and ligated AnchorA")
    product_view.junction("ligated reference", selected[-1].name, anchor_arm.name)
    anchored = g.product("anchored_cdna", "Representative anchored cDNA; other reaction products unresolved",
                         MaterialKind.MOLECULAR, state=product_view, chemical_state=Construct([*selected, anchor_arm]), inferred=True)
    g.react("attach_cdna_anchor", "INFERRED — attach AnchorA to a compatible cDNA tail",
            StepKind.LIGATION,
            ((tail_product, InputRole.TEMPLATE), (anchor, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST), (anchor_condition, InputRole.CONDITION)), (anchored,),
            geometry=AdapterLigationGeometry.known(
                "splinted", tail_product.state, anchor.state, anchor_contact(selected),
                statement="AnchorB supplies the paired reference across the cDNA 3′ and AnchorA 5′ ends. "
                          "The actual tail length and selection remain open."),
            source=anchor_source)

    # First PCR on the anchored cDNA (Methods "NGS"): Supplementary Table 1 lists one
    # non-barcoded "Primer fwd"; RTprimerA is the only listed oligo for the other end.
    pre_source = METHODS + " " + OLIGO_TABLE + " Primer fwd; RTprimerA as the inferred reverse primer."
    primer_fwd = Construct([Segment("Primer fwd", PRIMER_FWD)], "Primer fwd")
    primer_rev = Construct([Segment("RTprimerA as PCR primer", RT_PRIMER, inferred=True)],
                           "RTprimerA (inferred reverse PCR primer)")
    pre_enzyme = g.input("pre_pcr_polymerase", "PCR polymerase; stock unreported",
                         MaterialKind.CATALYST, inferred=True, source=pre_source)
    template = anchored
    pre_primers = []
    copies = {}
    for direction, primer, footprint, mod3 in (("forward", primer_fwd, len(PRIMER_FWD), "C3 spacer"),
                                               ("reverse", primer_rev, len(RT_PRIMER), "")):
        stock = g.input("pre_" + direction, primer.name, MaterialKind.OLIGO, state=primer,
                        inferred=direction == "reverse", source=pre_source)
        pre_primers.append((stock, InputRole.STRUCTURAL))
        copy = PrimerExtension(template.chemical_state, primer, footprint,
                               "First-cycle copy from the listed primer orders.",
                               template_mod3=mod3)
        product = copy.product("Representative " + direction + " copy")
        copy_view = Scene()
        copy_view.strand(direction + " copy", list(product), label="INFERRED — " + product.name)
        copied = g.product("pre_" + direction + "_copy", product.name, MaterialKind.MOLECULAR,
                           state=copy_view, chemical_state=product, inferred=True)
        g.react("extend_pre_" + direction, "INFERRED — extend " + primer.name, StepKind.EXTENSION,
                ((template, InputRole.TEMPLATE), (stock, InputRole.STRUCTURAL),
                 (pre_enzyme, InputRole.CATALYST)), (copied,), geometry=copy, source=pre_source)
        copies[direction] = product
        template = copied
    amplicon = copies["forward"]
    pre_pcr = g.product("pre_amplified", "PCR-amplified anchored cDNA", MaterialKind.MOLECULAR,
                        state=Scene.duplex(list(amplicon), label="INFERRED — amplified cDNA duplex"),
                        chemical_state=amplicon, inferred=True, source=pre_source)
    g.react("pre_amplification", "Amplify the anchored cDNA", StepKind.PCR,
            ((template, InputRole.TEMPLATE), *pre_primers, (pre_enzyme, InputRole.CATALYST)),
            (pre_pcr,),
            geometry=StrandPCRGeometry(
                template.state,
                (PCRStrandContact("reverse copy", "pre_forward", primer_fwd, len(PRIMER_FWD)),),
                "INFERRED — Primer fwd pairs to the reverse copy derived in the preceding step. "
                "The Methods do not name the reverse primer or the cycle number."),
            source=pre_source)
    gel_source = METHODS + " Extended Data Figure 2b caption, JM109 B1"
    interval = g.input("b1_gel_window", "120–160 bp window, 2% agarose gel",
                       MaterialKind.SELECTION, source=gel_source)
    retained = g.product("b1_gel_retained", "Size-selected B1 amplified cDNA",
                         MaterialKind.MOLECULAR, state=pre_pcr.state, chemical_state=amplicon,
                         inferred=True, source=gel_source)
    excluded = g.product("b1_gel_excluded", "Off-window amplified DNA", MaterialKind.WASTE)
    g.react("b1_gel_select", "Keep the 120–160 bp amplified cDNA band",
            StepKind.SELECTION, ((pre_pcr, InputRole.TEMPLATE), (interval, InputRole.SELECTION)),
            (retained, excluded), source=gel_source, changes_molecule=False)
    g.discard(excluded, "Gel regions outside the selected window are not carried into the B1 library.")

    barcode = "GCTCCA"
    bc_source = METHODS + " " + OLIGO_TABLE + " Fwd-BC3 and Rev-BC4 for B1."
    fwd_bc = PCRPrimer("Fwd-BC3", barcode + PRIMER_FWD, anneal_nt=len(PRIMER_FWD))
    rev_bc = PCRPrimer("Rev-BC4", barcode + RT_PRIMER, anneal_nt=len(RT_PRIMER))
    barcoded = Construct([
        Segment("B1 forward inline barcode", barcode, "cbc",
                feature=feature("b1_fwd", "sample_index", "fixed")),
        *amplicon,
        Segment("B1 reverse inline barcode complement", revcomp(barcode), "cbc",
                feature=feature("b1_rev", "sample_index", "fixed")),
    ], "B1 barcoded amplicon")
    bc_enzyme = g.input("bc_polymerase", "PCR polymerase; stock unreported", MaterialKind.CATALYST,
                        inferred=True, source=bc_source)
    bc_stocks = [g.input("b1_" + key, primer.name, MaterialKind.OLIGO,
                         state=Construct([Segment(primer.name, primer.sequence)], primer.name),
                         source=bc_source) for key, primer in (("forward", fwd_bc), ("reverse", rev_bc))]
    barcoded_product = g.product("b1_barcoded", "B1 inline-barcoded amplicon", MaterialKind.MOLECULAR,
                                 state=Scene.duplex(list(barcoded), label="INFERRED — B1 barcoded amplicon"),
                                 chemical_state=barcoded, inferred=True, source=bc_source)
    g.react("b1_barcode_pcr", "Add the B1 inline barcodes at both ends", StepKind.PCR,
            ((retained, InputRole.TEMPLATE), *((s, InputRole.STRUCTURAL) for s in bc_stocks),
             (bc_enzyme, InputRole.CATALYST)), (barcoded_product,),
            geometry=PCRGeometry.exact(amplicon, fwd_bc, rev_bc,
                                       statement="Both barcoding primers pair through their 3′ arms to the "
                                                 "amplified cDNA ends; the 5′ barcodes become new ends."),
            source=bc_source)

    lib_source = METHODS + " (NEB gDNA library kit with TruSeq RNA kit adaptors); standard TruSeq chemistry inferred."
    end_mix = g.input("end_prep_mix", "NEB library kit end repair and dA-tailing", MaterialKind.CATALYST,
                      inferred=True, source=lib_source)
    prepared = repair_and_dA_tail(barcoded, inferred=True)
    tailed_lib = g.product("b1_da_tailed", "End-repaired, dA-tailed B1 amplicon", MaterialKind.MOLECULAR,
                           state=dA_tailed_scene(prepared, label="INFERRED — dA-tailed B1 amplicon"),
                           inferred=True, source=lib_source)
    g.react("b1_end_prep", "INFERRED — polish the ends and add single 3′ dA overhangs",
            StepKind.TAILING, ((barcoded_product, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
            (tailed_lib,), source=lib_source)
    y_adapter = truseq_y_adapter()
    adapter = g.input("truseq_adapter", "TruSeq single-index Y-adapter (inferred standard sequence)",
                      MaterialKind.ADAPTER, state=y_adapter, inferred=True, source=lib_source)
    lib_ligase = g.input("library_ligase", "NEB library kit DNA ligase", MaterialKind.CATALYST,
                         inferred=True, source=lib_source)
    ligated = g.product("b1_adapter_ligated", "TruSeq-adapted B1 amplicon", MaterialKind.MOLECULAR,
                        state=TruSeqLigatedFork(list(barcoded)), inferred=True, source=lib_source)
    g.react("b1_adapter_ligation", "INFERRED — ligate the TruSeq Y-adapter to both dA ends",
            StepKind.LIGATION, ((tailed_lib, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                (lib_ligase, InputRole.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", y_adapter, tailed_lib.state,
                statement="INFERRED dA/dT contact between the dA-tailed amplicon and the standard TruSeq "
                          "single-index Y-adapter named by the Methods."),
            source=lib_source)
    library_construct = truseq_library(barcoded)
    enrich_primers = (PCRPrimer("P5 enrichment primer", P5[:22], inferred=True),
                      PCRPrimer("P7 enrichment primer", P7[:22], inferred=True))
    enrich_stocks = [g.input("enrich_" + key, primer.name + " (inferred standard Illumina)",
                             MaterialKind.OLIGO, state=Construct([Segment(primer.name, primer.sequence, inferred=True)], primer.name),
                             inferred=True, source=lib_source)
                     for key, primer in (("p5", enrich_primers[0]), ("p7", enrich_primers[1]))]
    lib_enzyme = g.input("library_polymerase", "NEB library kit PCR master mix", MaterialKind.CATALYST,
                         inferred=True, source=lib_source)
    library = g.product("b1_solexa_library", "B1 TruSeq library", MaterialKind.LIBRARY,
                        state=Scene.duplex(list(library_construct), label="INFERRED — B1 TruSeq library"),
                        chemical_state=library_construct, inferred=True, source=lib_source)
    g.react("b1_library_pcr", "INFERRED — copy the adapted amplicon into full P5/P7 duplexes",
            StepKind.PCR, ((ligated, InputRole.TEMPLATE), *((s, InputRole.STRUCTURAL) for s in enrich_stocks),
                           (lib_enzyme, InputRole.CATALYST)), (library,),
            geometry=PCRGeometry.exact(library_construct, *enrich_primers,
                                       statement="INFERRED standard Illumina P5/P7 backbone primers on the "
                                                 "TruSeq adapter ends; the Methods name the kits only."),
            source=lib_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=("Read 1",), read_lengths={"Read 1": 100},
        read_uses={"Read 1": READ_HANDLING},
        limitation="HiSeq 2000, 100 bp single end (published Methods). The loaded Read 1 primer and any "
                   "index read of the TruSeq adapter are not reported; samples are separated by the "
                   "inline barcodes. Ligation is non-directional, so Read 1 starts at either barcoded end."))
    g.annotate(DetailView(
        "b1_gel_retained", "B1 and the minus-ADPRC A1 control use separate libraries",
        "Published Extended Data Figure 2b applies the same size window to A1 and B1. "
        "The control carries its own barcodes (Fwd-BC1, Rev-BC2) and does not contribute DNA to B1. "
        "The broader 50–300 bp A3/B3 window is a separate experiment.",
        retained.state))
    g.declare_reviewed_scope(("captured", "adaptor", "ligase", "ligation_condition", "attach_adaptor",
                              "rt_primer", "rt_enzyme", "rt_condition", "reverse_transcribe"),
                             FIGURE + " " + OLIGO_TABLE + " " + METHODS)
    g.declare_reviewed_scope(("exo_i", "exo_condition", "remove_free_primer", "cdna_release_reagent",
                              "release_cdna", "cdna_recovery_condition", "recover_cdna",
                              "tailing_enzyme", "tailing_substrate", "tailing_condition", "tail_cdna",
                              "anchor_pair", "anchor_ligase", "anchor_condition", "attach_cdna_anchor"),
                             METHODS + " " + OLIGO_TABLE)
    g.declare_reviewed_scope(("pre_forward", "pre_reverse", "pre_pcr_polymerase", "extend_pre_forward",
                              "extend_pre_reverse", "pre_amplification"), pre_source)
    g.declare_reviewed_scope(("b1_gel_window", "b1_gel_select"), gel_source)
    g.declare_reviewed_scope(("b1_forward", "b1_reverse", "bc_polymerase", "b1_barcode_pcr"), bc_source)
    g.declare_reviewed_scope(("end_prep_mix", "b1_end_prep", "truseq_adapter", "library_ligase",
                              "b1_adapter_ligation", "enrich_p5", "enrich_p7", "library_polymerase",
                              "b1_library_pcr", "b1_solexa_library"), lib_source)
    g.add_source_item(SourceItem("defining_methods", "Complete 2015 preparation and sequencing methods",
                                 "Published Nature 519:374 (2015) PDF, Methods sections Capture protocol, "
                                 "Ligation and amplification protocol, NGS and Analysis of NGS data "
                                 "(user browser download 2026-12-21)."))
    g.cover_source_item(SourceCoverage("defining_methods", "modelled", "b1_library_pcr"))
    return g


def render_page():
    graph = protocol_graph()
    states = graph.materials
    route = Workflow(MolecularState(
        'Bead-captured RNA with a free 3′ end',
        tuple(states['captured'].state.rows())), track_graph=False)
    for action, identifier, label in (
        ('Ligate the preadenylated AdaptorA to the RNA 3′ end',
         'ligated', 'INFERRED — RNA with AdaptorA'),
        ('Copy the RNA from RTprimerA on AdaptorA',
         'cdna', 'INFERRED — first cDNA on the RNA'),
        ('Remove free primer, hydrolyse the RNA and recover the cDNA',
         'recovered_cdna', 'INFERRED — released first-strand cDNA'),
        ('Add a C tail and attach AnchorA through the AnchorB splint',
         'anchored_cdna', 'INFERRED — anchor-bearing cDNA'),
        ('Amplify between Primer fwd and the RTprimerA site',
         'pre_amplified', 'INFERRED — amplified cDNA'),
        ('Add the B1 inline barcodes after the 120–160 bp gel selection',
         'b1_barcoded', 'INFERRED — B1 barcoded amplicon'),
        ('Add single 3′ dA overhangs',
         'b1_da_tailed', 'INFERRED — dA-tailed amplicon'),
        ('Ligate the TruSeq Y-adapter',
         'b1_adapter_ligated', 'INFERRED — adapter-ligated amplicon'),
        ('Copy into full P5/P7 library duplexes',
         'b1_solexa_library', 'INFERRED — B1 TruSeq library'),
    ):
        route.react(action, states[identifier].state.rows(), name=label)
    plan = graph.sequencing['b1_solexa_library']
    marker = '' if graph.publication_problems() else ' data-protocol-complete="true"'
    return "\n".join((
        head(TITLE), f'<main class="wrap"{marker}><h1>{TITLE}</h1>',
        '<p>NAD-capped RNA is biotinylated at its cap, captured on streptavidin, given a 3′ DNA '
        'adaptor and copied into cDNA. The cDNA gains a C tail and a second adaptor, is amplified, '
        'size-selected, inline-barcoded and converted into a TruSeq library.</p>',
        '<p><a href="https://doi.org/10.1038/nature14020">Cahová et al., Nature 2015</a> · '
        '<a href="01_nad-captureseq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('Shown: the fully treated JM109 sample B1 (120–160 bp window). The capture, ligation, RT, '
             'tailing and anchor chemistry and all oligos are published. The reverse primer of the first '
             'PCR, the tail length and the TruSeq library steps (NEB kit with TruSeq adaptors, standard '
             'sequences) are INFERRED.'),
        '<h2>From the captured RNA to the B1 library</h2>',
        workflow_panel(route),
        '<details><summary>Full B1 preparation graph</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "b1_solexa_library")), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(states['b1_solexa_library'].state.rows(),
              caption='INFERRED — B1 TruSeq library; Read 1 enters from either barcoded end'),
        read_spec_table((read_spec('Read 1', plan.read_lengths['Read 1'],
                                   'Inline barcode, then Primer fwd arm, tail-derived Gs and the RNA 5′ end '
                                   '(forward reads), or barcode, RTprimerA arm and the RNA 3′ end (reverse reads)',
                                   'extract_then_include'),), plan.limitation),
        info(READ_HANDLING),
        '</section>',
        '<details><summary>Published GeneProf deposit</summary>',
        info('The article lists GeneProf accessions gpXP_001108, gpXP_001123 and gpXP_001153. '
             'No read data were examined.'),
        '</details>',
        '</main>',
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
    check("Barcoding PCR uses the gel-selected amplified cDNA",
          graph.steps["b1_barcode_pcr"].inputs[0].material, "b1_gel_retained")
    check("Primer fwd is the reverse complement of AnchorA", PRIMER_FWD, revcomp(ANCHOR_A))
    check("Reviewed 2015 Methods leave the graph publishable", graph.publication_problems(), [])
    check("Page carries the graph-complete marker", 'data-protocol-complete="true"' in render_page(), True)
    source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                    "nature14020_41586_2015_BFnature14020_MOESM24_ESM.pdf.txt",
                    OLIGO_TABLE)
    if have(check, source, label="Published selected oligo orders"):
        text = source.path.read_text()
        check("First adaptor bases and terminal modifications match Table 1",
              f"rAp-5′-5′-p{ADAPTER}-spacer C3" in text, True)
        check("Full RTprimerA order matches Table 1", f"5′ {RT_PRIMER} 3′" in text, True)
        check("Primer fwd order matches Table 1", f"5′ {PRIMER_FWD} 3′" in text, True)
    methods = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                     "user_nad_nature14020.pdf.txt", METHODS)
    if have(check, methods, label="Published 2015 Methods"):
        text = " ".join(methods.path.read_text().split())
        check("Methods name TruSeq adaptors and HiSeq2000 100 bp single end",
              "TruSeq adaptors" in text and "HiSeq2000 using the 100 bp single end" in text, True)
        check("Methods name CTP tailing with TdT", "CTP tailing mixture" in text, True)
    check.report()
