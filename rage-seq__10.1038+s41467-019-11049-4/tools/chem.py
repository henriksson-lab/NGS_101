from protocol_handoff import declare_input_origin
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import role
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Highlight, Terminal
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from rage_seq_chem import R1_PRIMER, TSO_PRIMER, oligos as rage_seq_oligos

# Identifier lengths from Methods "Demultiplexing nanopore sequencing data":
# 16-nt cell barcode; the 13 nt downstream are removed to drop the 10-nt UMI.
CELL_BARCODE = feature("chromium_3p_v2_cell_barcode", "cell_barcode", "whitelist",
                       whitelist="matched CellRanger 2.0 cell-barcode list")
UMI = feature("chromium_3p_v2_umi", "umi", "random")


def _amplicon_segments() -> list[Segment]:
    """Full-length 10x 3′ v2 cDNA as amplified by the published TSO and R1 primers.

    The R1 primer is the 5′ end of the strand carrying the barcode; the TSO primer
    anneals to the opposite end. Barcode then UMI order and lengths come from the
    demultiplexing Methods; oligo(dT) length and the remaining TSO-derived bases are
    not printed in the paper and stay role-level.
    """
    return [Segment("R1 primer site", R1_PRIMER, "r1"),
            Segment("16-nt cell barcode", "B" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
            Segment("10-nt UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
            role("oligo(dT) from the 10x v2 bead primer"),
            Segment("cDNA interval (receptor or non-receptor; antisense to mRNA)", "X" * 24, "insert", placeholder=True),
            role("remaining template-switch-derived bases unassigned"),
            Segment("TSO primer site", revcomp(TSO_PRIMER), "tso")]


def _amplicon(name: str) -> Construct:
    return Construct(_amplicon_segments(), name=name)


def _long_library() -> Construct:
    return Construct([role("unresolved SQK-LSK108 motor adapter body", inferred=True),
                      Segment("inferred adapter-derived dT", "T", inferred=True),
                      *_amplicon_segments(), Segment("opposite insert-derived dA", "A", inferred=True)],
                     name="RAGE-Seq long-read receptor library")


def _duplex(c: Construct) -> Scene:
    sc = Scene.duplex(list(c), label=c.name,
                      unpaired=tuple(seg.name + "'" for seg in c if seg.is_role_token()))
    sc.strand("carried background",[role("co-retained off-target/unconsumed cDNA or probe species; quantitative recovery unassigned")],label="independent carried molecular background")
    return sc


TITLE="RAGE-Seq — repertoire and gene expression by sequencing"
NOTES="01_rage_seq.html"
SOURCE='Singh et al., NatureCommunications(2019), <a href="https://doi.org/10.1038/s41467-019-11049-4">doi:10.1038/s41467-019-11049-4</a>; Methods droplet RNA, capture design, targeted capture, Nanopore sequencing and demultiplexing.'
SUMMARY="Source-amplified Chromium3′v2 cDNA is aliquoted to matched Illumina expression and double-hybrid-capture long-read receptor libraries."
CAVEAT="This graph begins with the source-amplified 3′ v2 cDNA stock for one sample, whose initial commercial RT/amplification is a declared upstream boundary. Exact R1/TSO reamplification primers and16ntbarcode/10ntUMI come from the defining paper; oligo(dT), remaining native TSO, full capture-bound first-cycle geometry and full historical adapter body and opposite junction remain unassigned. The inferred ONT end preparation and AMX1D 3′ dT follow a historical same-kit reference. Physical hybrid capture enrichment does not establish pure receptor recovery. LSK1081D is baseline; the one LSK3081D2 sample was analysed as1D, not merged into one adapter chemistry."
LONG_LIBRARY=_long_library()
SHORT_LIBRARY=Construct([role("source Chromium3′v2 Illumina adapter/index assembly unassigned"),Segment("source16ntcellbarcode","N"*16,placeholder=True,feature=CELL_BARCODE),Segment("source10ntUMI","N"*10,placeholder=True,feature=UMI),role("matched transcriptome fragment; full end geometry unassigned")],name="RAGE matched expression library")
FINAL_LIBRARIES=(("Long-read receptor library",LONG_LIBRARY,(),"Native adapter assembly bounded; source R1/TSO and identifier lineage retained.","BaselineLSK108 onR9.4.1; statedLSK308/R9.5.1 sample alternatives remain separate."),("Matched expression library",SHORT_LIBRARY,(),"Matched3′v2 transcriptome aliquot; historical library finishing remains source-named boundary.","SourceNextSeq500 “150bps,paired-end”; per-read/index cycle allocation unassigned."))
SEQUENCING_UNAVAILABLE="Historical kit/end geometry and unassigned primer sites are not supplied by generic endpoints."
READ_SPECS={"Long-read receptor library":(sp.read_spec("Sequencing output",None,"MinION1D receptor cDNA with16ntcellbarcode/10ntUMI; identifiers extracted computationally","extract_then_include"),),"Matched expression library":(sp.read_spec("Read 1","unassigned","source NextSeq500150bp paired-end statement; exact per-read allocation/native geometry unassigned","undetermined"),sp.read_spec("Read 2","unassigned","source NextSeq500150bp paired-end statement; exact per-read allocation/native geometry unassigned","undetermined"),sp.read_spec("Index 1 (i7)","unassigned","physical sample index; acquisition/cycles unassigned","undetermined"),sp.read_spec("Index 2 (i5)","unassigned","physical index architecture and acquisition unassigned","undetermined"))}

def oligos():return rage_seq_oligos()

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


def _capture(graph, ident, label, template, reviewed):
    probes = graph.input(ident + "_probes", "SeqCap RNA Choice probes (644 exons) + SeqCap EZ hybridization/wash reagents, no HE oligos",
                         MaterialKind.SELECTION)
    captured = graph.product(ident + "_captured", label, MaterialKind.MOLECULAR,
                             state=captured_state(label))
    rejected = graph.product(ident + "_washed", "unbound capture fractions and washes; exact specificity unassigned", MaterialKind.WASTE)
    graph.react(ident, "Hybridize overnight at 47 °C and capture on streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((template, InputRole.TEMPLATE), (probes, InputRole.SELECTION)),
                (captured, rejected))
    graph.discard(rejected, "not retained by the biotinylated probes; removed in the SeqCap EZ washes")
    return captured

LSK108_SOURCE = (
    "ONT CDE_9001_v108_revV_18Oct2016, pp. 2–4, same-kit non-barcoded "
    "end preparation, AMX1D ligation and recovery. Applicable to RAGE-Seq "
    "as a generic kit-level inference."
)


def lsk108_library(graph, template):
    end_mix = graph.input("lsk108_end_mix", "SQK-LSK108 end repair and dA-tail enzyme mix",
                          MaterialKind.CATALYST, source=LSK108_SOURCE)
    end_state = dA_tailed_scene(EndPreparedDuplex(
        _amplicon("receptor cDNA"), five_prime_phosphate=False, three_prime_overhang="A",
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
    motor = graph.input("motor_adapter", "SQK-LSK108 AMX1D; inferred compatible 3′ dT",
                        MaterialKind.ADAPTER, source=LSK108_SOURCE)
    ligase = graph.input("adapter_ligase", "Blunt/TA Ligase Master Mix", MaterialKind.CATALYST,
                         source=LSK108_SOURCE)
    top = list(LONG_LIBRARY)
    bottom = complement_segments(top[:-1], " opposite")
    state = Scene()
    state.strand("top", top, label="One inferred AMX1D ligation orientation")
    state.anneal("bottom", bottom, to="top",
                 pair=("R1 primer site opposite", "R1 primer site"),
                 unpaired=tuple(segment.name for segment in bottom if segment.is_role_token()),
                 label="Opposite cDNA strand")
    state.strand("background", [role("other captured cDNA and ligation reaction products")],
                 label="Independent carried material")
    state.junction("top", "inferred adapter-derived dT", "R1 primer site",
                   "inferred motor junction, one illustrated strand orientation")
    ligated = graph.product("lsk108_ligated", "AMX1D-ligated cDNA preparation",
                            MaterialKind.MOLECULAR, state=state, inferred=True)
    graph.react("ligate_motor", "INFERRED — ligate AMX1D to end-prepared receptor cDNA",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (motor, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), source=LSK108_SOURCE,
                geometry=reported_adapter_end(
                    "SQK-LSK108 AMX1D", kind="cohesive", polarity="3-prime", terminal_sequence="T",
                    substrate_scenes=(end_state,), inferred=True,
                    statement="The same-kit workflow ligates AMX1D to dA-tailed cDNA. "
                              "The compatible 3′ dT is inferred; exact motor-adapter body, "
                              "opposite junction, and study reagent lot remain unresolved."))
    return clean("long_library", ligated, "INFERRED — recover the ligated library after AMPure/ABB wash",
                 MaterialKind.LIBRARY)


def protocol_graph():
    source=SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    expression_source = "Singh et al. 2019, Droplet-based scRNA-Seq, PMC6635368 JATS line 166"
    cdna_state = _duplex(_amplicon("amplified 10x 3′ v2 full-length cDNA"))
    cdna = graph.input("cdna", "Chromium 3′ v2 full-length cDNA (2 extra amplification cycles)",
                       MaterialKind.MOLECULAR, state=cdna_state, primary=True, source=expression_source)
    expression = graph.product("expression_branch", "30 µL (tumor 35 µL) cDNA for the Illumina library",
                               MaterialKind.MOLECULAR, state=cdna_state)
    receptor = graph.product("receptor_branch", "remaining cDNA for targeted capture",
                             MaterialKind.MOLECULAR, state=cdna_state)
    graph.react("split", "Split the same sample’s full-length cDNA stock before expression-library shearing",
                StepKind.SPLIT, ((cdna, InputRole.TEMPLATE),), (expression, receptor),
                changes_molecule=False, source=expression_source)
    reviewed=()
    pre = _pcr(graph, "pre_capture_pcr", "re-amplified cDNA", receptor,
               "5 cycles cell lines / 20 primary cells", "3 µM",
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
    c1 = _capture(graph, "capture1", "first-round captured receptor cDNA", capture_input, reviewed)
    p1 = _pcr(graph, "post_capture1_pcr", "first-round enriched cDNA", c1, "5 cycles", "1 µM",
              starting_strand="The input is the first bead-selected hybrid-capture fraction.")
    c2 = _capture(graph, "capture2", "second-round captured receptor cDNA", p1, reviewed)
    p2 = _pcr(graph, "post_capture2_pcr", "double-captured receptor cDNA (0.6–2 kb)", c2, "20 cycles", "1 µM",
              starting_strand="The input is the second bead-selected hybrid-capture fraction.")
    long_library = lsk108_library(graph, p2)
    nanopore_source = "Singh et al. 2019, Nanopore sequencing, PMC6635368 JATS line 178"
    flowcell = graph.input("r941_flowcell", "Oxford Nanopore FLO-MIN106 for the represented LSK108 route",
                           MaterialKind.CONDITION, source=nanopore_source)
    long_loaded = graph.product("long_loaded", "Motor-adapted cDNA presented for Nanopore acquisition",
                                MaterialKind.LIBRARY, state=long_library.state)
    graph.react("load_nanopore", "Present the retained long-read cDNA on the selected R9.4.1 flow cell",
                StepKind.GENERIC, ((long_library, InputRole.TEMPLATE), (flowcell, InputRole.CONDITION)),
                (long_loaded,), changes_molecule=False, source=nanopore_source)
    graph.declare_reviewed_scope((flowcell.id, "load_nanopore", long_loaded.id), nanopore_source)
    graph.sequence(long_loaded, SequencingPlan(library=LONG_LIBRARY,acquisition="unspecified",limitation="SourceMinION1D:R9.4.1FLO-MIN106,threecell-lineR9.5.1FLO-MIN107; Albacore2.2.7. HistoricalONTadapter/motor/endassembly bounded."))
    guide = "10x Chromium Single Cell 3′ Reagent Kits v2, CG00052 Rev D, steps 3.1–3.6"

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
    interior = Segment("cDNA insert interval", "X" * 24, placeholder=True)
    fragment_state = dA_tailed_scene(EndPreparedDuplex(Construct([interior]), five_prime_phosphate=None, overhang_inferred=True))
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
    complement = recipient["bottom"].segs[0]
    ligated_state.anneal("bottom",
                         (adapter_stem, adapter_tail, *recipient["bottom"].segs),
                         to="top", pair=(complement.name, interior.name),
                         label="Reference opposing strand")
    ligated_state.junction("top", "top 3-prime dA", adapter_long.name, "Read 2 junction")
    ligated_state.junction("bottom", adapter_tail.name, complement.name, "Read 2 junction")
    ligated_state.note("top", "The v2 reference shows this Read 2-side junction. "
                      "The study aliquot's attachment register and opposite end remain unassigned.")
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
    forward = graph.input("expression_index_forward", "Reference SI-PCR primer",
                          MaterialKind.OLIGO, inferred=True)
    reverse = graph.input("expression_index_reverse", "Reference Chromium i7 sample-index primer",
                          MaterialKind.OLIGO, inferred=True)
    polymerase = graph.input("expression_index_polymerase", "Reference amplification master mix",
                             MaterialKind.CATALYST, inferred=True)
    indexed = graph.product("expression_indexed", "Reference indexed expression library",
                            MaterialKind.MOLECULAR, state=SHORT_LIBRARY, inferred=True)
    graph.react("expression_index_pcr", "INFERRED — Amplify and index the expression library", StepKind.PCR,
                ((precursor, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (indexed,), source=guide, geometry=PCRGeometry.unavailable(
                    precursor.state, reason="Actual guide revision, index choice and native primer contacts remain open."))
    short = expression_cleanup("expression_library_cleanup",
                               "Recover the indexed expression library by double-sided SPRI",
                               indexed, state=SHORT_LIBRARY, library_id="expression_library")
    graph.declare_reviewed_scope((
        "expression_frag_enzymes", "expression_fragment", "expression_ligase",
        "expression_index_forward", "expression_index_reverse",
        "expression_index_polymerase", "expression_index_pcr",
    ), guide)
    nextseq = graph.input("nextseq", "Illumina NextSeq 500 paired-end acquisition",
                          MaterialKind.CONDITION, source=expression_source)
    short_loaded = graph.product("expression_loaded", "Indexed expression library presented for acquisition",
                                 MaterialKind.LIBRARY, state=short.state)
    graph.react("load_expression", "Present the indexed expression library for paired-end acquisition",
                StepKind.GENERIC, ((short, InputRole.TEMPLATE), (nextseq, InputRole.CONDITION)),
                (short_loaded,), changes_molecule=False, source=expression_source)
    graph.declare_reviewed_scope((nextseq.id, "load_expression", short_loaded.id), expression_source)
    graph.sequence(short_loaded, SequencingPlan(library=SHORT_LIBRARY,acquired_roles=("Read 1","Read 2"),limitation="NextSeq500 source150bps paired-end, >50000 raw reads/cell; exact per-read/index cycle allocation and native read geometry unassigned."))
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
    sc=Scene();sc.strand("captured cDNA",_amplicon_segments(),label=label+" bead-selected cDNA strand class; native pairing unassigned")
    sc.strand("capture probes",[role("biotinylated SeqCap probes; exact bound-strand geometry unassigned")],label="independent capture oligo population")
    sc.strand("background",[role("carried off-target cDNA; quantitative capture specificity unassigned")],label="independent retained background")
    return sc

REVIEWED_TARGETS=("cdna","split","pre_capture_pcr_r1","pre_capture_pcr_tso","pre_capture_pcr_kapa","pre_capture_pcr","ampure","ampure_cleanup","capture1_probes","capture1","post_capture1_pcr_r1","post_capture1_pcr_tso","post_capture1_pcr_kapa","post_capture1_pcr","capture2_probes","capture2","post_capture2_pcr_r1","post_capture2_pcr_tso","post_capture2_pcr_kapa","post_capture2_pcr")
