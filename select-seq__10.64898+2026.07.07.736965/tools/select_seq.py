"""SELECT-seq: Smart-seq3 V.3 front end with SNP-selective PCR, Cas12a readout and Nextera library.

Defining source: bioRxiv v1 10.64898/2026.07.07.736965 (posted 8 July 2026, not peer
reviewed; no published version), Methods "SELECT-seq workflow", "Cas12a-mediated
fluorescence detection", "Purification and library preparation" and "Library
purification and sequencing" (PDF text lines 619–700, 796–800), Supplementary Table 1.

Inherited component scope: the Methods state that lysis, RT, the whole-transcriptome
PCR, purification, tagmentation and index PCR follow Smart-seq3 Protocol V.3
(doi:10.17504/protocols.io.bcq4ivyw, 19 February 2020 export). The oligo-dT30VN, N8
TSO and WTA primers below are transcribed from that protocol's "List of oligos"; the
SELECT-seq changes (WTA primers 0.05 µM, SNP primers 0.1 µM, 35 cycles, 0.1% SDS, 14
index cycles, AMPure XP, Element AVITI PE150) are taken from the preprint.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nextera as nx
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan,
                            StepKind as S, Terminal)
import seqprimers as sp
from tagmentation import loaded_tn5_adapter

PAGE_FILE = "select-seq.html"
_SS3_TEXT = ("Transcribed from the cited Smart-seq3 Protocol V.3 PDF (protocolsio_smart-seq3-protocol-"
             "36wgq5rjxgk5.pdf.txt, List of oligos). The generic guard's locator filter excludes that "
             "protocols.io file because it has no catalogue/extra_sources.tsv row; selftest() checks "
             "the four oligos, with modifications, against it.")
SOURCE_OLIGO_EXCEPTIONS = {key: _SS3_TEXT for key in ("oligo_dt", "tso", "wta_fwd", "wta_rev")}
TITLE = "SELECT-seq"
PREPRINT = ("Ding et al. bioRxiv v1 doi:10.64898/2026.07.07.736965, Methods: SELECT-seq workflow, "
            "Cas12a-mediated fluorescence detection, Purification and library preparation, "
            "Library purification and sequencing")
SS3 = ("Smart-seq3 Protocol V.3, doi:10.17504/protocols.io.bcq4ivyw (19 February 2020), "
       "List of oligos, lysis, RT, PCR, tagmentation and index PCR sections")
TABLE1 = "SELECT-seq bioRxiv v1 Supplementary Table 1 (media-2.xlsx), sheets primers, crRNA, probes"

# Smart-seq3 V.3 "List of oligos" (inherited; 5′ biotin and phosphorothioates noted in labels).
DT_HANDLE = "ACGAGCATCAGCAGCATACGA"
OLIGO_DT = DT_HANDLE + "T" * 30 + "VN"
TSO_HANDLE = "AGAGACAGATTGCGCAATG"
TSO = TSO_HANDLE + "N" * 8 + "GGG"            # 3′ rGrGrG
FWD_WTA = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGATTGCGCAATG"
REV_WTA = "ACGAGCATCAGCAGCATACGA"
if FWD_WTA != nx.ADAPTOR_S5 + TSO_HANDLE[8:] or not nx.ME.endswith(TSO_HANDLE[:8]):
    raise ValueError("The Smart-seq3 forward primer must extend the TSO handle into S5 + ME")
# Supplementary Table 1, NRF2 T80K demonstration (printed lowercase; 3′ phosphorothioates).
NRF2_F_T80K = "TTCGCTCAGTTACAACTAGATGAAGAGAA"
NRF2_F_WT = "TTCGCTCAGTTACAACTAGATGAAGAGAC"
NRF2_R = "TCAACAGGGGCTACCTGAGCAAC"
NRF2_CRRNA = "TAATTTCTACTAAGTGTAGATAGGTGACTGAGCCTGATTAGT"
REPORTER = "/56-FAM/TTATTTTAT/ZEN/TTT/3IABkFQ/"
INDEX_LENGTH = 8

UMI = feature("selectseq.umi", "umi", "random", note="Smart-seq3 N8 TSO UMI on 5′ cDNA fragments.")
I5 = feature("selectseq.i5", "sample_index", "unknown",
             note="Custom Nextera i5 index (8 or 10 bases in Smart-seq3 V.3); member not reported.")
I7 = feature("selectseq.i7", "sample_index", "unknown",
             note="Custom Nextera i7 index (8 or 10 bases in Smart-seq3 V.3); member not reported.")


def _n(name, length, kind="insert"):
    return Segment(name, "N" * length, kind, placeholder=True)


def inventory(label, text):
    return MolecularState(label, (Row(chunks=[(text, None, False)]),))


def mrna():
    sc = Scene()
    sc.strand("mRNA", (_n("mRNA body", 24), Segment("poly(A) tail", "A" * 30, "polyA")),
              label="Polyadenylated mRNA (single-stranded)")
    return sc


def rt_product():
    """mRNA, first-strand cDNA with the TSO copy, and the TSO at the template-switch end."""
    body = _n("mRNA body", 24)
    sc = Scene()
    sc.strand("mRNA", (body, Segment("poly(A) tail", "A" * 30, "polyA")), label="mRNA")
    cdna = (Segment("dT handle", DT_HANDLE, "r2"), Segment("dT30", "T" * 30, "polyA"),
            Segment("VN anchor", "VN", "insert", placeholder=True), _n("cDNA", 22),
            Segment("Non-templated C", "CCC", "insert"),
            _n("UMI copy", 8, "umi"), Segment("TSO handle copy", revcomp(TSO_HANDLE), "r1"))
    sc.anneal("cDNA", cdna, to="mRNA", pair=("dT30", "poly(A) tail"), label="First-strand cDNA")
    sc.anneal("TSO", (Segment("TSO handle", TSO_HANDLE, "r1"),
                      Segment("UMI", "N" * 8, "umi", placeholder=True, feature=UMI),
                      Segment("rGrGrG", "GGG", "insert")),
              to="cDNA", pair=("TSO handle", "TSO handle copy"), label="Template-switching oligo (5′ biotin)")
    return sc


def wta_amplicon():
    """Full-length cDNA amplicon after the Smart-seq3 forward and reverse WTA primers."""
    return Construct((
        Segment("S5 handle", nx.S5, "s5"), Segment("Mosaic end", nx.ME, "me"),
        Segment("TSO tag", TSO_HANDLE[8:], "r1"),
        Segment("UMI", "N" * 8, "umi", placeholder=True, feature=UMI),
        Segment("GGG", "GGG", "insert"), _n("cDNA (sense)", 22),
        Segment("BN anchor", "BN", "insert", placeholder=True),
        Segment("poly(A)", "A" * 30, "polyA"), Segment("dT handle copy", revcomp(DT_HANDLE), "r2"),
    ), name="Full-length cDNA amplicon")


def snp_amplicon():
    return Construct((Segment("NRF2_F_T80K", NRF2_F_T80K, "r1"), _n("NFE2L2 interval", 16),
                      Segment("NRF2_R site (copy)", revcomp(NRF2_R), "r2")),
                     name="NRF2 T80K SNP amplicon")


FRAGMENT = _n("cDNA 5′ fragment", 14)
STAGGER = _n("Duplicated target bases", nx.TAGMENTATION_GAP)


def tagmented_fragment():
    """5′ cDNA fragment: the WTA forward-primer end plus one transferred S7 adapter."""
    top = tuple(wta_amplicon().segments[:5]) + (FRAGMENT,)
    sc = Scene()
    sc.strand("top", top, label="UMI-bearing strand (5′ end from the WTA forward primer)")
    bottom = (Segment("S7 handle", nx.S7, "s7"), Segment("Transferred mosaic end", nx.ME, "me"),
              STAGGER, *complement_segments(top))
    sc.anneal("bottom", bottom, to="top", pair=(bottom[3].name, FRAGMENT.name),
              label="Strand carrying the transferred S7 adapter")
    sc.anneal("me_partner", (Segment("ME complement", nx.ME_RC, "me"),), to="bottom",
              pair=("ME complement", "Transferred mosaic end"), label="", mod5="P")
    sc.footer("9-nt gap at the recessed 3′ end", "top")
    return sc


def filled_fragment():
    t = tagmented_fragment().strands
    return Construct((*t["top"].segs, *complement_segments(t["bottom"].segs[:3])),
                     name="Gap-filled 5′ cDNA fragment")


def index_primers():
    i5 = Construct((Segment("P5", P5, "p5", inferred=True),
                    Segment("i5 index", "N" * INDEX_LENGTH, "cbc", placeholder=True, feature=I5),
                    Segment("S5 entry", nx.S5, "s5", inferred=True)), name="Custom Nextera i5 index primer")
    i7 = Construct((Segment("P7", P7, "p7", inferred=True),
                    Segment("i7 index", "N" * INDEX_LENGTH, "cbc", placeholder=True, feature=I7),
                    Segment("S7 entry", nx.S7, "s7", inferred=True)), name="Custom Nextera i7 index primer")
    if i5.top() != nx.n5xx_primer("N" * INDEX_LENGTH) or i7.top() != nx.n7xx_primer("N" * INDEX_LENGTH):
        raise ValueError("Index primers must follow the Nextera N5xx/N7xx layout")
    return i5, i7


def final_library():
    i5, _ = index_primers()
    return Construct((*i5.segments[:2], *filled_fragment().segments,
                      Segment("i7 index (copy)", "N" * INDEX_LENGTH, "cbc", placeholder=True,
                              feature=I7, inferred=True),
                      Segment("P7 (copy)", revcomp(P7), "p7", inferred=True)),
                     name="INFERRED indexed SELECT-seq 5′ UMI fragment")


def _oligo(label, seq, name):
    return Construct((Segment(label, seq),), name=name)


def protocol_graph():
    g = ProtocolGraph(TITLE + " — NRF2 T80K single-cell library", authority=PREPRINT,
                      representation="published_instance")
    WTA, SNP, TAG, FILLED, LIB = (wta_amplicon(), snp_amplicon(), tagmented_fragment(),
                                  filled_fragment(), final_library())

    def cond(key, text, source=PREPRINT):
        return (g.input(key, text, K.CONDITION, source=source), R.CONDITION)

    cell = g.input("cell", "Sorted single cell in Smart-seq3 lysis buffer", K.BIOLOGICAL, primary=True,
                   state=inventory("Single cell", "Polyadenylated mRNA inside the cell"), source=SS3)
    lysed = g.product("lysate", "mRNA released into the lysis buffer", K.MOLECULAR, state=mrna())
    g.react("lyse", "Release the cell's mRNA", S.EXTRACTION,
            ((cell, R.TEMPLATE), cond("lysis_conditions", "3 µL Smart-seq3 V.3 lysis buffer; 72 °C 10 min", SS3)),
            (lysed,), source=SS3)
    dt = g.input("oligo_dt", "Smartseq3_OligodT30VN (5′ biotin), in the lysis buffer", K.OLIGO,
                 state=Construct((Segment("dT handle", DT_HANDLE), Segment("dT30", "T" * 30),
                                  Segment("VN", "VN", placeholder=True)), name="Smartseq3_OligodT30VN"),
                 source=SS3)
    tso = g.input("tso", "Smartseq3_N8_TSO (5′ biotin, 3′ rGrGrG)", K.OLIGO,
                  state=Construct((Segment("TSO handle", TSO_HANDLE),
                                   Segment("UMI", "N" * 8, "umi", placeholder=True, feature=UMI),
                                   Segment("rGrGrG", "GGG")), name="Smartseq3_N8_TSO"), source=SS3)
    rt_enzyme = g.input("maxima", "Maxima H Minus reverse transcriptase", K.CATALYST, source=SS3)
    cdna = g.product("first_strand", "First-strand cDNA extended across the TSO", K.MOLECULAR,
                     state=rt_product())
    g.react("rt", "Reverse-transcribe from oligo-dT and switch template onto the UMI TSO",
            S.EXTENSION, ((lysed, R.TEMPLATE), (dt, R.STRUCTURAL), (tso, R.STRUCTURAL),
                          (rt_enzyme, R.CATALYST),
                          cond("rt_conditions", "1 µL RT mix; 42 °C 90 min; 10 cycles of 50 °C 2 min and "
                               "42 °C 2 min; 85 °C 5 min", SS3)), (cdna,), source=SS3)
    fwd = g.input("wta_fwd", "Smart-seq3 forward WTA primer (0.05 µM)", K.OLIGO,
                  state=Construct((Segment("S5 handle", nx.S5), Segment("Mosaic end", nx.ME),
                                   Segment("TSO tag", TSO_HANDLE[8:])), name="Fwd_PCR_primer"), source=SS3)
    rev = g.input("wta_rev", "Smart-seq3 reverse WTA primer (0.05 µM)", K.OLIGO,
                  state=_oligo("dT handle", REV_WTA, "Rev_PCR_primer"), source=SS3)
    snp_f = g.input("snp_fwd", "NRF2_F_T80K allele-specific primer (0.1 µM; 3′ phosphorothioates)", K.OLIGO,
                    state=_oligo("NRF2_F_T80K", NRF2_F_T80K, "NRF2_F_T80K"), source=TABLE1)
    snp_r = g.input("snp_rev", "NRF2_R primer (0.1 µM; 3′ phosphorothioates)", K.OLIGO,
                    state=_oligo("NRF2_R", NRF2_R, "NRF2_R"), source=TABLE1)
    kapa = g.input("kapa", "KAPA HiFi HotStart polymerase", K.CATALYST, source=SS3)
    wta = g.product("wta", "Amplified full-length cDNA", K.MOLECULAR, state=WTA)
    snp = g.product("snp", "NRF2 T80K amplicons (T80K cells only)", K.MOLECULAR, state=SNP)
    g.react("multiplex_pcr", "Amplify the cDNA and the edited NRF2 allele in one PCR", S.PCR,
            ((cdna, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (snp_f, R.STRUCTURAL),
             (snp_r, R.STRUCTURAL), (kapa, R.CATALYST),
             cond("pcr_conditions", "98 °C 3 min; 35 cycles of 98 °C 20 s, 65 °C 30 s, 72 °C 4 min; "
                  "72 °C 5 min")), (wta, snp),
            geometry=StrandPCRGeometry(
                cdna.state, (PCRStrandContact("cDNA", fwd.id, fwd.state, len(TSO_HANDLE[8:]) + 8),),
                "The forward WTA primer's 3′ end pairs with the TSO copy at the 3′ end of the "
                "first-strand cDNA; the reverse primer then primes on the dT handle copy of the "
                "second strand. The allele-specific NRF2 primers amplify only templates whose "
                "3′ base matches the T80K edit; the NFE2L2 interval is not drawn."))
    cas = g.input("cas12a", "Cas12a (NEB M0653), 50 nM", K.CATALYST)
    crrna = g.input("crrna", "NRF2 crRNA, 100 nM", K.MOLECULAR, source=TABLE1)
    reporter = g.input("reporter", "FAM/ZEN/IBFQ ssDNA reporter, 1 µM", K.MOLECULAR, source=TABLE1)
    wta_after = g.product("wta_after_cas", "Unpurified cDNA after Cas12a detection", K.MOLECULAR, state=WTA)
    snp_after = g.product("snp_after_cas", "NRF2 amplicons after Cas12a detection", K.MOLECULAR, state=SNP)
    signal = g.product("fluorescence", "ΔF fluorescence call (SNP-positive or negative well)", K.QC)
    g.react("cas12a_detect", "Call edited wells by Cas12a reporter cleavage", S.GENERIC,
            ((wta, R.TEMPLATE), (snp, R.ANALYTE), (cas, R.CATALYST), (crrna, R.STRUCTURAL),
             (reporter, R.STRUCTURAL),
             cond("cas_conditions", "5 µL mix in 1× NEBuffer r2.1 added to the unpurified PCR; 37 °C 30 min "
                  "with fluorescence reads; 65 °C 10 min; store at −20 °C")),
            (wta_after, snp_after, signal), changes_molecule=False)
    g.mark_terminal(Terminal(signal.id, Disposition.QC, "Fluorescence classifies wells before sequencing."))
    take = g.product("cleanup_input", "10 µL of the well taken for purification", K.MOLECULAR, state=WTA)
    rest = g.product("well_remainder", "Rest of the well", K.MOLECULAR, state=WTA)
    g.react("take_10ul", "Take 10 µL of the reaction for purification", S.SPLIT,
            ((wta_after, R.TEMPLATE), cond("take_volume", "10 µL plus 30 µL water")), (take, rest),
            changes_molecule=False)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, "Remaining well volume; later use not reported."))
    purified = g.product("purified", "Purified amplified cDNA", K.MOLECULAR, state=WTA)
    co_purified = g.product("snp_purified", "Co-purified NRF2 amplicons", K.MOLECULAR, state=SNP)
    waste = g.product("cleanup_waste", "AMPure supernatant", K.WASTE)
    g.react("ampure", "Purify the cDNA", S.CLEANUP,
            ((take, R.TEMPLATE), (snp_after, R.TEMPLATE),
             (g.input("ampure_beads", "24 µL AMPure XP", K.SELECTION), R.SELECTION)),
            (purified, co_purified, waste))
    g.discard(waste, "Supernatant removed by the bead cleanup.")
    g.mark_terminal(Terminal(co_purified.id, Disposition.UNRESOLVED,
                             "The NRF2 amplicons are purified and tagmented with the cDNA. Their reads "
                             "are excluded from expression analysis; they are not drawn further."))
    qubit = g.product("qubit", "Qubit dsDNA HS measurement", K.QC)
    kept = g.product("measured", "Purified cDNA after quantification", K.MOLECULAR, state=WTA)
    g.react("quantify", "Measure the cDNA concentration", S.SPLIT, ((purified, R.TEMPLATE),),
            (qubit, kept), changes_molecule=False)
    g.mark_terminal(Terminal(qubit.id, Disposition.QC, "Analytical Qubit measurement."))
    diluted = g.product("diluted", "cDNA at 100 pg/µL", K.MOLECULAR, state=WTA)
    g.react("dilute", "Normalize the cDNA", S.GENERIC,
            ((kept, R.TEMPLATE), cond("dilution", "Dilute to 100 pg/µL")), (diluted,), changes_molecule=False)
    atm = g.input("atm", "Nextera XT Amplicon Tagment Mix (Tn5)", K.CATALYST, source=SS3)
    adapters = g.input("tn5_adapters", "Loaded Nextera S5 and S7 adapters", K.ADAPTER, source=SS3,
                       state=loaded_tn5_adapter([Segment("S7 handle", nx.S7), Segment("Mosaic end", nx.ME)],
                                                mosaic_end="Mosaic end", label="Loaded S7 adapter"))
    tagged = g.product("tagged", "Tagmented cDNA fragments", K.MOLECULAR, state=TAG, inferred=True)
    g.react("tagment", "INFERRED — Tn5 cuts the cDNA and joins an adapter to the 5′ fragment",
            S.TAGMENTATION, ((diluted, R.TEMPLATE), (atm, R.CATALYST), (adapters, R.STRUCTURAL),
                             cond("tagment_conditions", "1 µL cDNA with 1 µL tagmentation mix; 55 °C 10 min",
                                  SS3)), (tagged,), source=SS3)
    stripped = g.product("stripped", "Tagmented fragments released from Tn5", K.MOLECULAR, state=TAG,
                         inferred=True)
    g.react("sds", "Strip Tn5 from the DNA", S.QUENCHING,
            ((tagged, R.TEMPLATE), cond("sds_conditions", "0.1% SDS (preprint); 5 min")), (stripped,),
            changes_molecule=False)
    i5, i7 = index_primers()
    p_i5 = g.input("i5_primer", "INFERRED — custom Nextera i5 index primer (member not reported)", K.OLIGO,
                   state=i5, inferred=True, source=SS3)
    p_i7 = g.input("i7_primer", "INFERRED — custom Nextera i7 index primer (member not reported)", K.OLIGO,
                   state=i7, inferred=True, source=SS3)
    kapa2 = g.input("kapa_index", "KAPA HiFi polymerase for index PCR", K.CATALYST, source=SS3)
    filled = g.product("filled", "Gap-filled fragments in the index PCR", K.MOLECULAR, state=FILLED,
                       inferred=True)
    carried = [(g.product(x.id + "_carried", x.label + " carried into cycling", x.kind, state=x.state), role)
               for x, role in ((p_i5, R.STRUCTURAL), (p_i7, R.STRUCTURAL), (kapa2, R.CATALYST))]
    g.react("gap_fill", "INFERRED — fill the gap and copy the S7 adapter", S.EXTENSION,
            ((stripped, R.TEMPLATE), (p_i5, R.STRUCTURAL), (p_i7, R.STRUCTURAL), (kapa2, R.CATALYST),
             cond("gap_fill_conditions", "72 °C 3 min", SS3)),
            (filled, *(m for m, _ in carried)), source=SS3)
    indexed = g.product("indexed", "Indexed library", K.MOLECULAR, state=LIB, inferred=True)
    g.react("index_pcr", "INFERRED — index PCR adds P5/i5 and i7/P7", S.PCR,
            ((filled, R.TEMPLATE), *carried,
             cond("index_conditions", "98 °C 3 min; 14 cycles (preprint) of 98 °C 10 s, 55 °C 30 s, 72 °C 30 s; "
                  "72 °C 5 min")), (indexed,),
            geometry=PCRGeometry.exact(
                FILLED, PCRPrimer("i5 index primer", i5.top(), len(nx.S5), inferred=True),
                PCRPrimer("i7 index primer", i7.top(), len(nx.S7), inferred=True),
                statement="The custom Nextera index primers prime on the S5 end added by the WTA "
                          "forward primer and on the copied S7 adapter."))
    library = g.product("library", "Purified indexed SELECT-seq library", K.LIBRARY, state=LIB, inferred=True)
    waste2 = g.product("final_waste", "AMPure supernatant", K.WASTE)
    g.react("final_cleanup", "Purify the indexed libraries", S.CLEANUP,
            ((indexed, R.TEMPLATE), (g.input("final_beads", "AMPure XP", K.SELECTION), R.SELECTION)),
            (library, waste2))
    g.discard(waste2, "Supernatant removed by the bead cleanup.")
    g.sequence(library, SequencingPlan(
        library=LIB,
        primers=(sp.custom("Read 1", "Read 1 primer on the Nextera Read 1 site (AVITI, inferred)",
                           nx.READ1_PRIMER, PREPRINT + "; AVITI read-primer chemistry not described"),
                 sp.NEXTERA["I1"], sp.NEXTERA["I2"],
                 sp.custom("Read 2", "Read 2 primer on the Nextera Read 2 site (AVITI, inferred)",
                           nx.READ2_PRIMER, PREPRINT + "; AVITI read-primer chemistry not described")),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_lengths={"Read 1": 150, "Read 2": 150},
        read_uses={"Read 1": "extract_then_include", "Read 2": "include"},
        limitation="The preprint reports Element AVITI paired-end 150-cycle sequencing of the "
                   "Nextera-indexed libraries. The AVITI library-compatibility workflow, index-read "
                   "settings and index members are not reported; reads are drawn from the Nextera "
                   "adapter sites."))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), PREPRINT + "; " + SS3 + "; " + TABLE1)
    return g


def render_page():
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, "library", omit_unchanged={"take_10ul", "ampure", "quantify", "dilute", "sds", "final_cleanup"})
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>SELECT-seq</h1>',
        '<p>SELECT-seq adds allele-specific primers to the Smart-seq3 whole-transcriptome PCR. '
        'In cells that carry the edit, the SNP amplicon is detected by Cas12a, whose trans-cleavage '
        'of a quenched reporter lights up the well. Edited wells can then be chosen before the '
        'whole-transcriptome cDNA of each cell is tagmented, indexed and sequenced. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.64898/2026.07.07.736965">SELECT-seq preprint, bioRxiv v1 (2026)</a> · '
        '<a href="01_select-seq.html">Research notes and source evidence</a></p>',
        info('This is a preprint without a published version. Lysis, reverse transcription, the cDNA '
             'PCR, tagmentation and index PCR follow Smart-seq3 Protocol V.3 as the preprint states; '
             'the oligo-dT, TSO and PCR primers are from that protocol. INFERRED — the index primers '
             '(members not reported) and the Tn5 adapter ends are standard Nextera sequences. The '
             'example shows the NRF2 T80K primers and one UMI-bearing 5′ cDNA fragment; insert bases '
             'are unknown.'),
        AnnotationSlot.INTRO,
        '<h2>From a single cell to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full preparation including the Cas12a call, purification and quantification</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library")),
        '</details>',
        SequencingReadout(
            "library", caption="INFERRED — indexed 5′ UMI fragment with Nextera read sites",
            note=("Read 1 starts in the TSO tag, then reads the 8-base UMI, the GGG and the 5′ end of "
                  "the cDNA; zUMIs uses the tag to separate UMI reads from internal fragments. Read 2 "
                  "reads the cDNA from the tagmentation end. Reads from the targeted gene are excluded "
                  "from the expression analysis. Index-read settings are not reported.")),
        "</main>",
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c("Publication gate accounts for every source item", g.publication_problems(), [])
    c("The fluorescence call is an analytical output", g.terminals["fluorescence"].disposition, Disposition.QC)
    c("Tagmentation uses the normalized cDNA", g.steps["tagment"].inputs[0].material, "diluted")
    c("The library keeps the UMI feature", [s.feature.id for s in final_library().segments if s.feature],
      ["selectseq.i5", "selectseq.umi", "selectseq.i7"])
    root = sources_root() / HERE.parent.name
    ss3 = root / "protocolsio_smart-seq3-protocol-36wgq5rjxgk5.pdf.txt"
    table = root / "2026.07.07.736965_media-2.xlsx.txt"
    if ss3.exists() and table.exists():
        text = "".join(ss3.read_text().split())
        for name, seq in (("oligo-dT", "/5Biosg/" + OLIGO_DT), ("TSO", "/5Biosg/" + TSO_HANDLE + "NNNNNNNNrGrGrG"),
                          ("Fwd", FWD_WTA[:-2] + "*" + FWD_WTA[-2] + "*" + FWD_WTA[-1]),
                          ("Rev", REV_WTA[:-2] + "*" + REV_WTA[-2] + "*" + REV_WTA[-1])):
            c("Smart-seq3 V.3 oligo transcription " + name, seq in text, True)
        t = table.read_text().upper().replace("*", "")
        for name, seq in (("NRF2_F_T80K", NRF2_F_T80K), ("NRF2_F_WT", NRF2_F_WT), ("NRF2_R", NRF2_R),
                          ("crRNA", NRF2_CRRNA), ("reporter", REPORTER.upper())):
            c("Supplementary Table 1 transcription " + name, seq in t, True)
    else:
        c.skip("Source transcription", "External originals unavailable")
    c("Finished page carries the completion marker", 'data-protocol-complete="true"' in render_page(), True)
    c.report()
