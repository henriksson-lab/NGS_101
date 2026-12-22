from protocol_handoff import declare_input_origin
import nanopore_library as ont
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import role
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Highlight, Terminal
import illumina as il
import seqprimers as sp
from pcr import PCRStrandContact, StrandPCRGeometry
from rage_seq_chem import R1_PRIMER, TSO_PRIMER, oligos as rage_seq_oligos

# Identifier lengths from Methods "Demultiplexing nanopore sequencing data":
# 16-nt cell barcode; the 13 nt downstream are removed to drop the 10-nt UMI.
CELL_BARCODE = feature("chromium_3p_v2_cell_barcode", "cell_barcode", "whitelist",
                       whitelist="matched CellRanger 2.0 cell-barcode list")
UMI = feature("chromium_3p_v2_umi", "umi", "random")


def _amplicon_segments() -> list[Segment]:
    """Common full-length cDNA from the named Chromium 3′ v2 preparation."""
    return [
        Segment("R1 primer site", R1_PRIMER, "r1"),
        Segment("16-nt cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
        Segment("10-nt UMI", "N" * 10, "umi", placeholder=True, feature=UMI),
        Segment("Bead-primer dT30", "T" * 30, inferred=True),
        Segment("Bead-primer VN anchor", "VN", placeholder=True, inferred=True),
        Segment("Endogenous transcript cDNA", "X" * 24, "insert", placeholder=True),
        Segment("Compatible template-switch tract", "CCCATGT", "tso", inferred=True),
        Segment("TSO primer site", revcomp(TSO_PRIMER), "tso"),
    ]


def _amplicon(name: str) -> Construct:
    return Construct(_amplicon_segments(), name=name)


# INFERRED AMX1D duplex arm.  A bounded sample of the study's own lymph-node GridION
# FASTQ (ENA ERR3268990, first 10,000 reads) shows ...GTAC TTCGTTCAGTTACGTA TTGCT at
# 1,626 read starts, followed directly by the TSO-primer or R1-primer end of the cDNA
# (both orientations).  The same arm is the front recognition template ONT gives for the
# successor Y adapter (see pore-c).  ONT's Dorado LSK109 front template adds the AATGT
# start (class b, ref/concepts/ont_adapter_disclosure.md); the read GTAC before the arm
# matches its last bases.  Drawn inferred for the R9-era LSK108 AMX1D.  The motor protein,
# leader and spacers 5' of AATGT stay unpublished (class e).
AMX_ARM = ont.ADAPTER_ARM
AMX_LEAD = ont.R9_LEAD
AMX_READ_SAMPLE = ("ENA ERR3268990, first 10,000 reads of the submitted lymph-node GridION FASTQ: "
                   "1,626 reads carry TTCGTTCAGTTACGTA within 200 bases of the start, followed by "
                   "TTGCT and the TSO- or R1-primer end; no read carries its reverse complement "
                   "within 200 bases of the end.")


def _amx_arm(name="AMX1D adapter arm (inferred, read-supported)"):
    return Segment(name, AMX_ARM, "r2", inferred=True)


def _amx_lead(name="AMX1D AATGT start (inferred, Dorado LSK109 template)"):
    return Segment(name, AMX_LEAD, "r2", inferred=True)


def _long_library() -> Construct:
    # The read strand: AMX1D arm and its dT, the cDNA, and the cDNA's own 3' dA.
    # The motor protein and leader on the arm's 5' side remain undisclosed.
    return Construct([_amx_lead(), _amx_arm(), Segment("inferred adapter-derived dT", "T", inferred=True),
                      *_amplicon_segments(), Segment("opposite cDNA dA", "A", inferred=True)],
                     name="RAGE-Seq long-read receptor library")


def _duplex(c: Construct) -> Scene:
    sc = Scene.duplex(list(c), label=c.name,
                      unpaired=tuple(seg.name + "'" for seg in c if seg.is_role_token()))
    sc.strand("carried background",[role("co-retained off-target/unconsumed cDNA or probe species; quantitative recovery unassigned")],label="independent carried molecular background")
    return sc


TITLE="RAGE-Seq — repertoire and gene expression by sequencing"
NOTES="01_rage_seq.html"
SOURCE='Singh et al., NatureCommunications(2019), <a href="https://doi.org/10.1038/s41467-019-11049-4">doi:10.1038/s41467-019-11049-4</a>; Methods droplet RNA, capture design, targeted capture, Nanopore sequencing and demultiplexing.'
SUMMARY = ("The selected lymph-node B-cell preparation uses the same amplified "
           "Chromium 3′ v2 cDNA for matched expression and receptor libraries.")
CAVEAT = ("The exact expression index member and 10x guide revision remain open. The short-read "
          "product follows the named 3′ v2 architecture in the 10x technical note. The long-read "
          "branch uses the selected SQK-LSK108 and FLO-MIN106 combination. The historical "
          "AMX1D motor protein and leader are not published by ONT; the adapter arm is inferred "
          "from read starts in the study's own GridION data and its AATGT start from ONT's "
          "Dorado LSK109 template.")
TENX_CONFIGURATION = "10x CG000108 Rev A (2017), Figure 4, Protocols 1.5, 2.2, 3.3 and 3.5"
EXPRESSION_INDEX = feature("rage_expression_i7", "sample_index", "unknown",
                           note="Chromium v2 eight-base sample-index family; study member open.")
SI_FORWARD = Construct([Segment("PN-220111", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC")],
                       name="PN-220111 forward primer")
SI_REVERSE = Construct([
    Segment("P7", il.P7, "p7"),
    Segment("Sample index family", "N" * 8, "cbc", placeholder=True, feature=EXPRESSION_INDEX),
    Segment("Partial Read 2", "GTGACTGGAGTTCAGACGTGT", "r2"),
], name="PN-220103 indexed reverse primer")
EXPRESSION_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
LONG_LIBRARY = _long_library()
SHORT_LIBRARY = Construct([
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("Read 1 continuation", il.TRUSEQ_READ1[4:], "r1", inferred=True),
    *_amplicon_segments()[1:-2],
    Segment("Recipient-derived dA junction", "A", inferred=True),
    Segment("PN-220026 Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True),
    *complement_segments(list(SI_REVERSE)[:-1]),
], name="Compatible Chromium 3′ v2 expression library")


def oligos():
    yield from rage_seq_oligos()
    yield oligo("Published 10x PN-220111 reference", SI_FORWARD)
    yield oligo("Published 10x PN-220103 index family reference", SI_REVERSE)


def _pcr(graph, ident, label, template, cycles, conc, *, starting_strand):
    fwd = graph.input(ident + "_r1", f"R1 primer ({conc})", MaterialKind.OLIGO,
                      state=Construct([Segment("R1 primer", R1_PRIMER)], name="R1 primer"))
    rev = graph.input(ident + "_tso", f"TSO primer ({conc})", MaterialKind.OLIGO,
                      state=Construct([Segment("TSO primer", TSO_PRIMER)], name="TSO primer"))
    pol = graph.input(ident + "_kapa", "KAPA HotStart HiFi ReadyMix", MaterialKind.CATALYST)
    amp = _amplicon(label)
    out = graph.product(ident + "_product", label, MaterialKind.MOLECULAR, state=_duplex(amp))
    if ident == "pre_capture_pcr":
        contacts = (
            PCRStrandContact("bottom", fwd.id, fwd.state, len(R1_PRIMER)),
            PCRStrandContact("top", rev.id, rev.state, len(TSO_PRIMER)),
        )
    else:
        contacts = (PCRStrandContact("captured cDNA", rev.id, rev.state, len(TSO_PRIMER)),)
    geometry = StrandPCRGeometry(
        template.state, contacts,
        starting_strand + " The checked ends belong to the selected cDNA model. "
        "Native occupancy and primer access in the probe-containing capture fractions remain unresolved.")
    graph.react(ident, f"PCR with TSO and R1 primers ({cycles})", StepKind.PCR,
                ((template, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
                 (rev, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)), (out,),
                geometry=geometry,
                source="Published RAGE-Seq Methods, Targeted capture of antigen receptor transcripts")
    return out


CAPTURE_WORKUP_SOURCE = (
    "Roche NimbleGen August 2012 Double Capture Technical Note, Steps 3–4 and 6–7; "
    "SeqCap EZ Library SR v3.0 Chapters 6–7; QIAGEN QIAquick Spin Handbook 1051746 "
    "(March 2008) pp. 11–13 and 19–20; Singh et al. Methods, Targeted capture"
)


def _capture(graph, ident, label, template):
    source = "Singh et al. 2019, Targeted capture and Supplementary Information reagent cost table"
    probes = graph.input(ident + "_probes", "SeqCap RNA Choice probes with SeqCap EZ reagents, no HE oligos",
                         MaterialKind.MOLECULAR, source=source)
    beads = graph.input(ident + "_beads", "Dynabeads M-270 Streptavidin",
                        MaterialKind.SELECTION, source=source)
    captured = graph.product(ident + "_captured", label, MaterialKind.MOLECULAR,
                             state=captured_state(label), inferred=True)
    rejected = graph.product(ident + "_washed", "unbound fractions and capture washes", MaterialKind.WASTE)
    graph.react(ident, "Hybridize overnight at 47 °C and capture on streptavidin beads",
                StepKind.AFFINITY_CAPTURE, ((template, InputRole.TEMPLATE),
                                            (probes, InputRole.STRUCTURAL),
                                            (beads, InputRole.SELECTION)),
                (captured, rejected), source=source)
    graph.discard(rejected, "Not retained after capture and washing. Fraction composition remains open.")
    graph.declare_reviewed_scope((beads.id,), source)
    graph.declare_reviewed_scope((captured.id,), CAPTURE_WORKUP_SOURCE)
    return captured


def _recover_capture_pcr(graph, ident, amplified, label):
    column = graph.input(ident + "_column", "QIAquick PCR Purification silica column",
                         MaterialKind.SELECTION, source=CAPTURE_WORKUP_SOURCE)
    kept = graph.product(ident + "_kept", label, MaterialKind.MOLECULAR,
                         state=amplified.state, inferred=True)
    waste = graph.product(ident + "_waste", "Spent column, capture beads and wash fractions",
                          MaterialKind.WASTE)
    graph.react(ident, "INFERRED Roche workup — adsorb and wash the amplified cDNA on silica, then elute it",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (kept, waste), changes_molecule=False, source=CAPTURE_WORKUP_SOURCE)
    graph.discard(waste, "Removed while the recovered cDNA eluate continues to the next step.")
    graph.declare_reviewed_scope((column.id, ident, kept.id), CAPTURE_WORKUP_SOURCE)
    return kept


LSK108_SOURCE = (
    "ONT CDE_9001_v108_revV_18Oct2016, pp. 2–4, same-kit non-barcoded "
    "end preparation, AMX1D ligation and recovery. Applicable to RAGE-Seq "
    "as a generic kit-level inference."
)
ARCHIVED_LONG_LIBRARY = "https://www.ebi.ac.uk/ena/browser/view/ERR3268990"
ARCHIVED_EXPRESSION_LIBRARY = "https://www.ebi.ac.uk/ena/browser/view/ERR3276429"


def lsk108_library(graph, template):
    end_mix = graph.input("lsk108_end_mix", "SQK-LSK108 end repair and dA-tail enzyme mix",
                          MaterialKind.CATALYST, source=LSK108_SOURCE)
    end_state = dA_tailed_scene(EndPreparedDuplex(
        _amplicon("receptor cDNA"), five_prime_phosphate=None, three_prime_overhang="A",
        overhang_inferred=True), label="Representative dA-tailed receptor cDNA")
    end_product = graph.product("lsk108_end_prepared", "End-prepared receptor cDNA",
                                MaterialKind.MOLECULAR, state=end_state, inferred=True)
    graph.react("lsk108_end_prepare", "INFERRED — end-repair and dA-tail the captured cDNA",
                StepKind.END_REPAIR, ((template, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (end_product,), source=LSK108_SOURCE)

    def clean(key, template, label, kind=MaterialKind.MOLECULAR):
        beads = graph.input(key + "_beads", "AMPure XP kit workup", MaterialKind.SELECTION)
        recovered = graph.product(key + "_kept", "Recovered DNA preparation",
                                  kind, state=template.state, inferred=True)
        waste = graph.product(key + "_waste", "Physically separated wash and supernatant",
                              MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, waste), source=LSK108_SOURCE, changes_molecule=False)
        graph.discard(waste, "Physical kit workup fractions; recovery unquantified.")
        return recovered

    ready = clean("lsk108_end_cleanup", end_product, "INFERRED — purify end-prepared cDNA")
    adapter_state = Scene()
    adapter_state.strand("adapter top", [_amx_lead(), _amx_arm(), Segment("AMX1D 3′ dT", "T", inferred=True)],
                         label="INFERRED AMX1D top strand with 3′ dT (motor-bearing strand)",
                         mod5=ont.MOTOR_NOT_PUBLISHED)
    adapter_state.anneal("adapter bottom", [Segment("AMX1D complementary strand", revcomp(AMX_ARM), "r2",
                                                    inferred=True)],
                         to="adapter top", pair=("AMX1D complementary strand", _amx_arm().name),
                         label="INFERRED complementary adapter strand")
    adapter_state.ligation_end("adapter top", "AMX1D 3′ dT", kind="cohesive", polarity="3-prime",
                               owner="adapter")
    motor = graph.input("motor_adapter", "SQK-LSK108 AMX1D; inferred arm with 3′ dT",
                        MaterialKind.ADAPTER, source=LSK108_SOURCE, state=adapter_state, inferred=True)
    ligase = graph.input("adapter_ligase", "Blunt/TA Ligase Master Mix", MaterialKind.CATALYST,
                         source=LSK108_SOURCE)
    top = list(LONG_LIBRARY)
    bottom = [_amx_lead("second AMX1D AATGT start (inferred)"),
              _amx_arm("second AMX1D adapter arm (inferred)"),
              Segment("second adapter dT", "T", inferred=True),
              *complement_segments(_amplicon_segments(), " opposite"),
              Segment("recipient dA", "A", inferred=True)]
    state = Scene()
    state.strand("motor body", [role("SQK-LSK108 motor protein, leader and spacers; ONT does not publish them; joined 5′ of the AATGT start below", inferred=True)],
                 label="5′ continuation (not drawn as bases)")
    state.strand("top", top, label="One inferred AMX1D ligation orientation")
    state.anneal("bottom", bottom, to="top",
                 pair=("R1 primer site opposite", "R1 primer site"),
                 label="Opposite cDNA strand with the second AMX1D arm")
    state.anneal("left complement", [Segment("AMX1D complementary strand", revcomp(AMX_ARM), "r2", inferred=True)],
                 to="top", pair=("AMX1D complementary strand", _amx_arm().name), above=True,
                 label="INFERRED complementary adapter strand; no read evidence that it is ligated")
    state.anneal("right complement", [Segment("second AMX1D complementary strand", revcomp(AMX_ARM), "r2", inferred=True)],
                 to="bottom", pair=("second AMX1D complementary strand", "second AMX1D adapter arm (inferred)"),
                 label="INFERRED complementary adapter strand; no read evidence that it is ligated")
    state.strand("distal motor", [role("motor protein, leader and spacers of the second adapter; ONT does not publish them; joined 5′ of the opposite strand's AATGT start", inferred=True)],
                 label="5′ continuation of the opposite strand (not drawn as bases)")
    state.strand("background", [role("other captured cDNA and ligation reaction products")],
                 label="Independent carried material")
    state.junction("top", "inferred adapter-derived dT", "R1 primer site",
                   "inferred motor junction, one illustrated strand orientation")
    state.junction("bottom", "second adapter dT", "TSO primer site opposite",
                   "inferred second adapter junction")
    ligated = graph.product("lsk108_ligated", "AMX1D-ligated cDNA preparation",
                            MaterialKind.MOLECULAR, state=state, inferred=True)
    graph.react("ligate_motor", "INFERRED — ligate AMX1D to end-prepared receptor cDNA",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (motor, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), source=LSK108_SOURCE,
                geometry=AdapterLigationGeometry.known(
                    "cohesive", adapter_state, end_state,
                    statement="The same-kit workflow ligates AMX1D to dA-tailed cDNA. "
                              "The 3′ dT is inferred from the dA tail; the arm is inferred from read "
                              "starts in ERR3268990 that run from the arm and dT into either cDNA end. "
                              "The AATGT start follows ONT's Dorado LSK109 template. ONT does not publish "
                              "the motor protein, leader or the partner strand beyond the arm."))
    return clean("long_library", ligated, "INFERRED — recover the ligated library after AMPure/ABB wash",
                 MaterialKind.LIBRARY)


def protocol_graph():
    source=SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    expression_source = "Singh et al. 2019, Droplet-based scRNA-Seq, PMC6635368 JATS line 166"
    cdna_state = _duplex(_amplicon("amplified 10x 3′ v2 full-length cDNA"))
    cdna = graph.input("cdna", "Chromium 3′ v2 full-length cDNA (2 extra amplification cycles)",
                       MaterialKind.MOLECULAR, state=cdna_state, primary=True, source=expression_source)
    expression = graph.product("expression_branch", "Lymph-node cDNA aliquot for the Illumina library",
                               MaterialKind.MOLECULAR, state=cdna_state)
    receptor = graph.product("receptor_branch", "remaining cDNA for targeted capture",
                             MaterialKind.MOLECULAR, state=cdna_state)
    graph.react("split", "Split the same sample’s full-length cDNA stock before expression-library shearing",
                StepKind.SPLIT, ((cdna, InputRole.TEMPLATE),), (expression, receptor),
                changes_molecule=False, source=expression_source)
    pre = _pcr(graph, "pre_capture_pcr", "re-amplified cDNA", receptor,
               "20 cycles for lymph-node primary cells", "3 µM",
               starting_strand="The input is the reserved Chromium full-length cDNA fraction.")
    beads = graph.input("ampure", "AMPure XP beads", MaterialKind.SELECTION)
    cleaned = graph.product("pre_capture_clean", "Purified re-amplified receptor-branch cDNA stock",
                            MaterialKind.MOLECULAR, state=pre.state)
    spent = graph.product("pre_capture_spent", "primers, nucleotides and reagents not bound by beads",
                          MaterialKind.WASTE)
    graph.react("ampure_cleanup", "AMPure XP purification", StepKind.CLEANUP,
                ((pre, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (cleaned, spent),
                changes_molecule=False)
    graph.discard(spent, "left in the AMPure XP supernatant and washes")
    capture_input = graph.product("capture_input", "Selected 500 ng–1 µg for capture",
                                  MaterialKind.MOLECULAR, state=cleaned.state)
    remainder = graph.product("remaining_capture_stock", "Any purified cDNA outside the capture allocation",
                              MaterialKind.MOLECULAR, state=cleaned.state)
    capture_source = "Singh et al. 2019, Targeted capture, PMC6635368 JATS line 174"
    graph.react("allocate_capture", "Allocate purified cDNA for the first capture", StepKind.SPLIT,
                ((cleaned, InputRole.TEMPLATE),), (capture_input, remainder),
                changes_molecule=False, source=capture_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The unallocated amount and fate are unreported."))
    graph.declare_reviewed_scope(("allocate_capture",), capture_source)
    c1 = _capture(graph, "capture1", "first-round captured receptor cDNA", capture_input)
    p1 = _pcr(graph, "post_capture1_pcr", "first-round enriched cDNA", c1, "5 cycles", "1 µM",
              starting_strand="The cited Roche workup takes the first bead-associated cDNA into PCR.")
    mid = _recover_capture_pcr(graph, "mid_capture_cleanup", p1,
                               "Recovered first-round enriched receptor cDNA")
    c2 = _capture(graph, "capture2", "second-round captured receptor cDNA", mid)
    p2 = _pcr(graph, "post_capture2_pcr", "double-captured receptor cDNA (0.6–2 kb)", c2, "20 cycles", "1 µM",
              starting_strand="The cited Roche workup takes the second bead-associated cDNA into PCR.")
    post = _recover_capture_pcr(graph, "post_capture_cleanup", p2,
                                "Recovered double-captured receptor cDNA (0.6–2 kb)")
    long_library = lsk108_library(graph, post)
    nanopore_source = "Singh et al. 2019, Nanopore sequencing, PMC6635368 JATS line 178"
    load_source = "ONT CDE_9001_v108_revV_18Oct2016, pp. 4–5; " + nanopore_source
    loading_reagents = graph.input("lsk108_loading_reagents", "Running Buffer with Fuel Mix, Loading Beads and water",
                                   MaterialKind.CONDITION, source=load_source, inferred=True)
    loading_mix = graph.product("lsk108_loading_mix", "Recovered SQK-LSK108 library in the inferred loading mix",
                                 MaterialKind.LIBRARY, state=long_library.state, inferred=True)
    graph.react("prepare_lsk108_loading_mix", "INFERRED same-kit handoff — place the recovered library in RBF and LLB",
                StepKind.GENERIC, ((long_library, InputRole.TEMPLATE), (loading_reagents, InputRole.CONDITION)),
                (loading_mix,), changes_molecule=False, source=load_source)
    flowcell = graph.input("r941_flowcell", "FLO-MIN106 in archived lymph-node GridION library",
                           MaterialKind.CONDITION, source=nanopore_source + "; " + ARCHIVED_LONG_LIBRARY)
    flush = graph.input("lsk108_priming_mix", "Guide-reference Running Buffer with Fuel Mix and water",
                        MaterialKind.MOLECULAR, source=load_source, inferred=True)
    first_flush = graph.product("lsk108_first_flush", "800 µL first priming-port portion", MaterialKind.CONDITION)
    second_flush = graph.product("lsk108_second_flush", "200 µL second priming-port portion", MaterialKind.CONDITION)
    unused_flush = graph.product("lsk108_unused_flush", "Remaining priming mixture", MaterialKind.MOLECULAR)
    graph.react("allocate_lsk108_priming_mix", "Allocate separate portions of the guide priming mixture",
                StepKind.SPLIT, ((flush, InputRole.TEMPLATE),), (first_flush, second_flush, unused_flush),
                changes_molecule=False, source=load_source)
    graph.mark_terminal(Terminal(unused_flush.id, Disposition.UNRESOLVED,
                                 "The guide leaves the remaining priming mixture outside the loaded route."))
    first_primed = graph.product("lsk108_first_primed", "Flow cell after the first priming-port addition",
                                 MaterialKind.CONDITION)
    graph.react("prime_lsk108_flowcell", "INFERRED — make the first priming-port addition",
                StepKind.GENERIC, ((flowcell, InputRole.CONDITION), (first_flush, InputRole.CONDITION)),
                (first_primed,), changes_molecule=False, source=load_source)
    primed = graph.product("lsk108_primed", "Flow cell primed for SpotON sample loading", MaterialKind.CONDITION)
    graph.react("complete_lsk108_priming", "INFERRED — complete the second priming-port addition",
                StepKind.GENERIC, ((first_primed, InputRole.CONDITION), (second_flush, InputRole.CONDITION)),
                (primed,), changes_molecule=False, source=load_source)
    long_loaded = graph.product("long_loaded", "Motor-adapted cDNA presented for Nanopore acquisition",
                                MaterialKind.LIBRARY, state=loading_mix.state)
    graph.react("load_nanopore", "Present the retained long-read cDNA through SpotON",
                StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE), (primed, InputRole.CONDITION)),
                (long_loaded,), changes_molecule=False, source=load_source)
    graph.declare_reviewed_scope((flowcell.id,), nanopore_source + "; " + ARCHIVED_LONG_LIBRARY)
    graph.declare_reviewed_scope((loading_reagents.id, loading_mix.id, "prepare_lsk108_loading_mix",
                                  flush.id, "allocate_lsk108_priming_mix", "prime_lsk108_flowcell",
                                  "complete_lsk108_priming", "load_nanopore", long_loaded.id), load_source)
    graph.sequence(long_loaded, SequencingPlan(
        library=LONG_LIBRARY, acquisition="unspecified",
        limitation="Supplementary Table 8 identifies SQK-LSK108 and FLO-MIN106 for the lymph node. "
                   "The AMX1D arm is inferred from read starts and its AATGT start from ONT's Dorado LSK109 template; ONT does not publish the motor protein or leader.",
    ))
    guide = "10x Chromium Single Cell 3′ Reagent Kits v2, CG00052 Rev D, steps 3.1–3.6; " + TENX_CONFIGURATION

    def expression_cleanup(key, label, material, *, state=None, library_id=None):
        beads = graph.input(key + "_beads", "Reference SPRIselect allocation", MaterialKind.SELECTION)
        recovered = graph.product(library_id or key + "_kept", label,
                                  MaterialKind.LIBRARY if library_id else MaterialKind.MOLECULAR,
                                  state=state, inferred=True)
        waste = graph.product(key + "_waste", "Physically excluded workup fractions", MaterialKind.WASTE)
        graph.react(key, "INFERRED — " + label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, waste), changes_molecule=False, source=guide)
        graph.discard(waste, "Removed by the guide workup; class-specific recovery remains open.")
        graph.declare_reviewed_scope((key, beads.id, recovered.id), guide)
        return recovered

    enzymes = graph.input("expression_frag_enzymes", "Reference fragmentation and end-prep enzyme blend",
                          MaterialKind.CATALYST, inferred=True)
    surviving = _amplicon_segments()[:-2]
    fragment = Construct(surviving, name="Selected barcode-bearing expression fragment")
    fragment_state = dA_tailed_scene(
        EndPreparedDuplex(fragment, five_prime_phosphate=None, overhang_inferred=True),
        label="Compatible dA-tailed expression fragment")
    fragments = graph.product("expression_fragments", "Reference fragmented, end-prepared cDNA",
                              MaterialKind.MOLECULAR, state=fragment_state, inferred=True)
    graph.react("expression_fragment", "INFERRED — Fragment cDNA, repair its ends and add dA",
                StepKind.FRAGMENTATION, ((expression, InputRole.TEMPLATE), (enzymes, InputRole.CATALYST)),
                (fragments,), source=guide)
    selected = expression_cleanup("expression_size_select", "Select the fragmented cDNA by double-sided SPRI",
                                  fragments, state=fragment_state)
    adapter_source = guide + "; 10x CG000108 Rev A, Protocol 3.3, PN-220026"
    adapter_long = Segment("PN-220026 Read 2 strand", il.INDEX1_PRIMER, "r2")
    adapter_stem = Segment("PN-220026 short stem", il.STEM_COMPLEMENT, "r2")
    adapter_tail = Segment("PN-220026 terminal dT", "T", "r2")
    adapter_stock = Scene()
    adapter_stock.strand("long", (adapter_long,), label="Printed Read 2 adapter strand")
    adapter_stock.anneal("short", (adapter_stem, adapter_tail), to="long",
                         pair=(adapter_stem.name, adapter_long.name))
    adapter_stock.overhang("short", adapter_tail.name, polarity="3-prime", owner="adapter")
    adapter = graph.input("expression_adapter", "Chromium 3′ v2 reference Read 2 adapter PN-220026",
                          MaterialKind.ADAPTER, state=adapter_stock, source=adapter_source, inferred=True)
    ligase = graph.input("expression_ligase", "Reference DNA ligase", MaterialKind.CATALYST, inferred=True)
    ligated_state = Scene()
    recipient = selected.state.strands
    ligated_state.strand("top", [*recipient["top"].segs, adapter_long],
                         label="INFERRED — reference Read 2-bearing cDNA strand")
    complement = next(seg for seg in recipient["bottom"].segs
                      if seg.name.startswith("Endogenous transcript cDNA"))
    ligated_state.anneal("bottom",
                         (adapter_stem, adapter_tail, *recipient["bottom"].segs),
                         to="top", pair=(complement.name, surviving[-1].name),
                         label="Reference opposing strand")
    ligated_state.junction("top", "top 3-prime dA", adapter_long.name, "Read 2 junction")
    ligated_state.junction("bottom", adapter_tail.name, complement.name, "Read 2 junction")
    ligated_state.note("top", "A barcode-bearing fragment retains the partial Read 1 handle and "
                      "receives the PN-220026 Read 2 arm at its distal cut.")
    ligated = graph.product("expression_ligated", "Reference Read 2-adapted cDNA",
                            MaterialKind.MOLECULAR,state=ligated_state, inferred=True)
    graph.react("expression_ligate", "INFERRED — Ligate the kit adaptor to the selected cDNA",
                StepKind.LIGATION, ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)),
                (ligated,), source=adapter_source, geometry=AdapterLigationGeometry.known(
                    "cohesive", selected.state, adapter.state,
                    statement="The v2 technical note prints a 3′ dT on PN-220026 facing the recipient "
                              "3′ dA. This guide reference leaves study occupancy open."))
    graph.declare_reviewed_scope((adapter.id, "expression_ligate"), adapter_source)
    precursor = expression_cleanup("expression_ligation_cleanup", "Recover adaptor-ligated cDNA", ligated,
                                   state=ligated_state)
    forward = graph.input("expression_index_forward", "Reference PN-220111 SI-PCR primer",
                          MaterialKind.OLIGO, state=SI_FORWARD, source=TENX_CONFIGURATION, inferred=True)
    reverse = graph.input("expression_index_reverse", "Reference PN-220103 i7 sample-index family",
                          MaterialKind.OLIGO, state=SI_REVERSE, source=TENX_CONFIGURATION, inferred=True)
    polymerase = graph.input("expression_index_polymerase", "Reference amplification master mix",
                             MaterialKind.CATALYST, inferred=True)
    indexed = graph.product("expression_indexed", "Reference indexed expression library",
                            MaterialKind.MOLECULAR, state=SHORT_LIBRARY, inferred=True)
    graph.react("expression_index_pcr", "INFERRED — Amplify and index the expression library", StepKind.PCR,
                ((precursor, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (indexed,), source=guide, geometry=StrandPCRGeometry(
                    precursor.state,
                    (PCRStrandContact("bottom", forward.id, SI_FORWARD, 13),
                     PCRStrandContact("top", reverse.id, SI_REVERSE, 21)),
                    "10x CG000108 Rev A prints the PCR orders and product at the partial Read 1 "
                    "and PN-220026 arms. Actual study index member and guide revision remain open."))
    short = expression_cleanup("expression_library_cleanup",
                               "Recover the indexed expression library by double-sided SPRI",
                               indexed, state=SHORT_LIBRARY, library_id="expression_library")
    graph.declare_reviewed_scope((
        "expression_frag_enzymes", "expression_fragment", "expression_ligase",
        "expression_index_forward", "expression_index_reverse",
        "expression_index_polymerase", "expression_index_pcr",
    ), guide)
    nextseq = graph.input("nextseq", "Illumina NextSeq paired-end acquisition",
                          MaterialKind.CONDITION, source=expression_source + "; " + ARCHIVED_EXPRESSION_LIBRARY)
    short_loaded = graph.product("expression_loaded", "Indexed expression library presented for acquisition",
                                 MaterialKind.LIBRARY, state=short.state)
    graph.react("load_expression", "Present the indexed expression library for paired-end acquisition",
                StepKind.GENERIC, ((short, InputRole.TEMPLATE), (nextseq, InputRole.CONDITION)),
                (short_loaded,), changes_molecule=False, source=expression_source)
    graph.declare_reviewed_scope((nextseq.id, "load_expression", short_loaded.id), expression_source)
    graph.sequence(short_loaded, SequencingPlan(
        library=SHORT_LIBRARY, primers=EXPRESSION_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)",), read_uses={"Read 1": "extract", "Read 2": "include"},
        limitation="The study reports NextSeq 500, 150 bp paired-end. ENA lists NextSeq 550 "
                   "for the matched lymph-node deposit. The v2 reference fixes "
                   "compatible Read 1 and Read 2 entry and the physical i7 window. "
                   "Actual mate and index acquisition lengths remain open.",
    ))
    graph.declare_reviewed_scope(REVIEWED_TARGETS, source)
    graph.declare_reviewed_scope((
        "lsk108_end_mix", "lsk108_end_prepare", "lsk108_end_cleanup_beads", "lsk108_end_cleanup",
        "motor_adapter", "adapter_ligase", "ligate_motor", "long_library_beads", "long_library",
        "long_library_kept",
    ), LSK108_SOURCE)
    declare_input_origin(
        graph, "cdna", protocol="10x-chromium-single-cell-3-ge-v2",
        stage="Amplified full-length Chromium 3′ v2 cDNA before the expression/capture split",
        page="10x-3prime-v2.html",
        version="Chromium Single Cell 3′ v2; study guide revision unassigned",
        source="Singh et al. 2019 Methods, Droplet-based scRNA-Seq and Targeted capture "
               "(PMC6635368, lines 164–174); CG00052 Rev D Steps 2–3 as a stage reference.",
        limitation="RAGE-Seq adds two cycles to the initial cDNA amplification and allocates "
                   "the same sample’s cDNA stock before expression-library fragmentation. The guide places that stock after the Step 2.3 cleanup; study-specific cleanup and QC are unassigned. The capture "
                   "aliquot enters a separate PCR after this split. Molecular state remains "
                   "locally declared, with the historical guide revision unassigned.")
    return graph.require_publishable()


def captured_state(label):
    sc = Scene()
    sc.strand("captured cDNA", _amplicon_segments(), label=label + " in the retained bead fraction")
    sc.note("captured cDNA", "Guide-inferred bead-associated PCR input. Probe footprint and native strand occupancy remain open.")
    sc.strand("capture probes", [role("biotinylated SeqCap probes; exact pairing geometry unassigned")],
              label="Capture probe population retained on streptavidin beads")
    sc.strand("background", [role("carried off-target cDNA; quantitative capture specificity unassigned")],
              label="Independent retained background")
    return sc

REVIEWED_TARGETS=("cdna","split","pre_capture_pcr_r1","pre_capture_pcr_tso","pre_capture_pcr_kapa","pre_capture_pcr","ampure","ampure_cleanup","capture1_probes","capture1","post_capture1_pcr_r1","post_capture1_pcr_tso","post_capture1_pcr_kapa","post_capture1_pcr","capture2_probes","capture2","post_capture2_pcr_r1","post_capture2_pcr_tso","post_capture2_pcr_kapa","post_capture2_pcr")
