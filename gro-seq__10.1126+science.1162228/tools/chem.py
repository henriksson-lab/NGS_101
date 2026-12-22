"""Original Core2008 GRO-seq chemistry, owned by its defining source."""
from copy import deepcopy
from types import SimpleNamespace
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from illumina import TRUSEQ_SMALL_RNA_RA5
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role
import seqprimers as sp

TITLE = "GRO-seq — global run-on sequencing"
NOTES = "01_gro-seq.html"
SOURCE = (
    '<a href="https://doi.org/10.1126/science.1162228">Core, Waterfall and Lis, Science (2008)</a>, '
    'Supporting Online Material, Methods pp. 17–19 and Figure S1. '
    '<a href="https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/11251913_smallrna_sample_prep.pdf">'
    'Illumina 11251913 Rev. A</a>, pp. 4–5, 9–12. '
    '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/">Independent 2008-era kit use</a>, '
    'Illumina miRNA sequencing Methods. '
    '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm">'
    'Illumina Small RNA v1 and v1.5 oligo orders</a>.'
)
SUMMARY = ("Already-engaged polymerases incorporate BrUTP during nuclear run-on. After RNA recovery, "
           "base hydrolysis and end repair, the original method ligates the 5′ adapter before the 3′ "
           "adapter, with three anti-BrU capture/elution rounds in total. Reverse transcription, "
           "RNA digestion, PCR and PAGE yield the sequencing library.")
CAVEAT = (
    "INFERRED: the 5′ adapter, both PCR termini and the Read 1 entry come from the shared "
    "Illumina Small RNA v1 and v1.5 orders. The 3′ adapter is drawn as the Small RNA v1 "
    "stock because the SOM ligates the 5′ adapter first and uses T4 RNA ligase 1 for both "
    "adapters, as in the 2007 v1 guide (11251913 Rev. A). The v1.5 preadenylated DNA "
    "adapter would add ATC at the 3′ insert junction. The v1 and v1.5 models contain 70 and "
    "73 adapter-derived bases; the study supplement estimates about 90. The exact kit "
    "revision is not stated."
)
# Historical sequence evidence is the miRNA Methods, not the name of the shared constant.
ADAPTER_5_RNA = Segment(
    "5′ RNA adapter body", TRUSEQ_SMALL_RNA_RA5.replace("T", "U"), inferred=True
)
ADAPTER_5_CDNA = Segment(
    "cDNA copy of 5′ RNA adapter", revcomp(TRUSEQ_SMALL_RNA_RA5), inferred=True
)
GX2_REFERENCE = "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA"
GX1_REFERENCE = "CAAGCAGAAGACGGCATACGA"
READ1_REFERENCE = "CGACAGGTTCAGAGTTCTACAGTCCGACGATC"
GX2_FOOTPRINT = 21
KIT_ORDERS = "Illumina obsolete Small RNA v1 and v1.5 oligo table"
COPY_PRIMER = Segment("SRA RT / GX1 body", GX1_REFERENCE, inferred=True)
GX2 = Segment("GX2 PCR primer", GX2_REFERENCE, inferred=True)
RNA_INSERT = role("BrU-containing RNA")
V1_ADAPTER_3 = Segment("Small RNA v1 3′ adapter RNA body",
                       "UCGUAUGCCGUCUUCUGCUUGU", inferred=True)
V15_ADAPTER_3 = Segment("Small RNA v1.5 3′ adapter DNA body",
                        "ATCTCGTATGCCGTCTTCTGCTTG", inferred=True)
FINAL_LIBRARY = Construct(
    [Segment("GX2 terminal addition", GX2_REFERENCE[:-GX2_FOOTPRINT], inferred=True),
     Segment("5′ adapter-derived DNA", TRUSEQ_SMALL_RNA_RA5, inferred=True),
     role("nascent-RNA-derived insert"),
     Segment("GX1-derived 3′ end", revcomp(GX1_REFERENCE), inferred=True)],
    name="GRO-seq 2008 library with inferred Small RNA v1 termini",
)
SEQ_PRIMERS = (sp.custom("Read 1", "Inferred Small RNA sequencing primer",
                         READ1_REFERENCE, KIT_ORDERS),)
READ_LENGTHS = {"Read 1": 33}
ACQUIRED_ROLES = tuple(READ_LENGTHS)
READ_SPECS = (sp.read_spec("Read 1", READ_LENGTHS["Read 1"],
                           "5′ end of fragmented BrU-containing RNA", "include"),)
FINAL_CAPTION = (
    "INFERRED Illumina Small RNA v1 termini and Read 1 contact"
)
SEQUENCING_INTRO = ""
SEQUENCING_ENDING = ("The original study obtained 33-base reads on the Illumina 1G Genome Analyzer, "
                     "sequencing from the 5′ end of fragmented BrU-containing RNA. The read 5′ coordinate "
                     "was used as the polymerase-position measurement. Only reads lacking a unique alignment "
                     "were retried after trimming one base at a time from the 3′ end, down to 29 bases. "
                     "This preserved the 5′ coordinate. Reads aligning to rRNA were excluded. "
                     + CAVEAT)
SEQUENCING_UNAVAILABLE = ""


def oligos():
    return ()


def _three_prime_reference():
    ready = Scene()
    ready.strand("recaptured RNA", (ADAPTER_5_RNA, RNA_INSERT), mod3="OH")
    ready.strand("candidate adapter", (V1_ADAPTER_3,), mod5="P", mod3="inverted dT")
    ready.ligation_end("recaptured RNA", RNA_INSERT.name, kind="single-strand",
                       polarity="3-prime", owner="substrate", text="Repaired RNA 3′ hydroxyl")
    ready.ligation_end("candidate adapter", V1_ADAPTER_3.name, kind="single-strand",
                       polarity="5-prime", text="Candidate adapter 5′ phosphate")
    sealed = Scene()
    sealed.strand("candidate doubly adapted RNA", (ADAPTER_5_RNA, RNA_INSERT, V1_ADAPTER_3),
                  mod3="inverted dT")
    sealed.junction("candidate doubly adapted RNA", RNA_INSERT.name, V1_ADAPTER_3.name,
                    "sealed local 3′ adapter junction")
    return ready, sealed


def _copying_reference(adapter, terminal_block):
    """Derive a candidate full library from one versioned 3′ adapter stock."""
    adapter_dna = adapter.top.replace("U", "T")
    rt_start = adapter_dna.index(revcomp(GX1_REFERENCE))
    rt_end = rt_start + len(GX1_REFERENCE)
    junction = adapter.top[:rt_start]
    distal = adapter.top[rt_end:]
    rt_site = Segment("RT site on 3′ adapter", adapter.top[rt_start:rt_end], inferred=True)
    linked_parts = [ADAPTER_5_RNA, RNA_INSERT]
    if junction:
        linked_parts.append(Segment("Version-specific 3′ linker addition", junction, inferred=True))
    linked_parts.append(rt_site)
    if distal:
        linked_parts.append(Segment("Distal 3′ adapter base", distal, inferred=True))

    scene = Scene()
    scene.strand("Doubly adapted RNA", linked_parts, mod3=terminal_block)
    scene.anneal("RT primer", [COPY_PRIMER], to="Doubly adapted RNA",
                 pair=(COPY_PRIMER.name, rt_site.name))

    copied_parts = [COPY_PRIMER]
    if junction:
        copied_parts.append(Segment("Copy of 3′ linker addition", revcomp(adapter_dna[:rt_start]),
                                    inferred=True))
    copied_parts.extend((RNA_INSERT, ADAPTER_5_CDNA))
    template = Construct(copied_parts, name="Candidate first-strand cDNA")
    gx2 = PrimerExtension(template, Construct([GX2], name="GX2"),
                          GX2_FOOTPRINT, "GX2 primes the copied 5′ adapter on the first cDNA.")
    gx1 = PrimerExtension(
        gx2.product("GX2 daughter"), Construct([COPY_PRIMER], name="GX1"), len(GX1_REFERENCE),
        "GX1 primes the copied RT-primer interval on the GX2 daughter.",
    )
    product = Construct(complement_segments(gx1.product().segments),
                        name="Calculated compatibility library")
    return scene, gx2, gx1, product


def _state(label, *parts):
    return molecule(label, tuple(role(part) for part in parts))


def _extract(graph, prefix, template, label):
    condition = graph.input(prefix + "_condition", label, MaterialKind.CONDITION)
    recovered = graph.product(prefix + "_rna", "recovered RNA", MaterialKind.MOLECULAR, state=template.state)
    removed = graph.product(prefix + "_removed", "RNA extraction removed fraction", MaterialKind.WASTE)
    graph.react(prefix, label, StepKind.EXTRACTION,
                ((template, InputRole.TEMPLATE), (condition, InputRole.CONDITION)), (recovered, removed))
    graph.discard(removed, "is separated from the source RNA fraction during extraction/precipitation")
    return recovered


def _capture_elute(graph, prefix, template):
    """Repeated original2008 anti-BrU binding, washes, elution and extraction."""
    beads = graph.input(prefix + "_beads", "anti-deoxyBrU beads", MaterialKind.SELECTION)
    retained = graph.product(prefix + "_bound", "bead-bound BrU-containing RNA", MaterialKind.MOLECULAR, state=template.state)
    wash = graph.product(prefix + "_wash", "unbound binding/wash fraction", MaterialKind.WASTE)
    graph.react(prefix + "_capture", "Capture BrU-containing RNA (" + prefix + ")", StepKind.AFFINITY_CAPTURE,
                ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (retained, wash))
    graph.discard(wash, "is removed during source antibody binding/washes")
    elution = graph.input(prefix + "_elution", "source Buffer E elution, four collected fractions", MaterialKind.CONDITION)
    eluate = graph.product(prefix + "_eluate", "combined source RNA eluates", MaterialKind.MOLECULAR, state=template.state)
    spent = graph.product(prefix + "_spent", "beads separated from RNA eluates", MaterialKind.WASTE)
    graph.react(prefix + "_release", "Elute RNA from antibody beads", StepKind.EXTRACTION,
                ((retained, InputRole.TEMPLATE), (elution, InputRole.CONDITION)), (eluate, spent))
    graph.discard(spent, "is separated from the collected RNA eluates")
    return _extract(graph, prefix + "_extract", eluate, "Extract and precipitate antibody-enriched RNA")


def protocol_graph():
    source = "Core et al.2008, original Supporting Online Material Methods629–714/overview381–410; doi:10.1126/science.1162228"
    graph = ProtocolGraph("GRO-seq 2008", authority=source)
    cells = graph.input("cells", "IMR90 cells", MaterialKind.BIOLOGICAL,
                        state=_state("source cells", "nuclei with engaged polymerases and nascent RNA"), primary=True)
    isolation = graph.input("isolation", "cold swelling, Igepal lysis and nuclei washes", MaterialKind.CONDITION)
    nuclei = graph.product("nuclei", "isolated nuclei", MaterialKind.MOLECULAR, state=cells.state)
    supernatant = graph.product("isolation_removed", "lysis and nuclei-wash supernatants", MaterialKind.WASTE)
    graph.react("isolate_nuclei", "Isolate and wash nuclei", StepKind.EXTRACTION,
                ((cells, InputRole.TEMPLATE), (isolation, InputRole.CONDITION)), (nuclei, supernatant))
    graph.discard(supernatant, "is removed during source nuclei preparation")
    ntps = graph.input("run_on_ntps", "500 µM ATP, GTP and BrUTP with limiting 2 µM CTP in the reaction buffer", MaterialKind.MOLECULAR)
    tracer = graph.input("ctp_tracer", "source α-32P-CTP tracer", MaterialKind.MOLECULAR)
    polymerase = graph.input("polymerase", "already-engaged RNA polymerases", MaterialKind.CATALYST)
    run_condition = graph.input("run_condition", "source 1% Sarkosyl, 300 mM KCl run-on buffer; 5 min at 30 °C", MaterialKind.CONDITION)
    labelled = graph.product("labelled_rna", "run-on-labelled nuclear RNA", MaterialKind.MOLECULAR,
                             state=_state("run-on RNA", "pre-existing nascent RNA", "extension containing BrU"))
    graph.react("run_on", "Extend already-engaged transcripts", StepKind.RUN_ON,
                ((nuclei, InputRole.TEMPLATE), (ntps, InputRole.STRUCTURAL), (tracer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (run_condition, InputRole.CONDITION)), (labelled,))
    dnase = graph.input("dnase_first", "RNase-free DNase I", MaterialKind.CATALYST)
    dna_digested = graph.product("dna_digested", "RNA mixture after DNA digestion", MaterialKind.MOLECULAR, state=labelled.state)
    graph.react("digest_dna_first", "Digest DNA after run-on", StepKind.DIGESTION,
                ((labelled, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (dna_digested,))
    protein = graph.input("protein_removal", "SDS and proteinase K", MaterialKind.CONDITION)
    deproteinized = graph.product("deproteinized", "RNA mixture after protein digestion", MaterialKind.MOLECULAR, state=labelled.state)
    graph.react("remove_proteins", "Digest proteins with SDS/proteinase K", StepKind.DEPROTEINIZATION,
                ((dna_digested, InputRole.TEMPLATE), (protein, InputRole.CONDITION)), (deproteinized,))
    recovered = _extract(graph, "recover_rna", deproteinized, "Acid phenol/chloroform extraction and ethanol precipitation")
    hydrolysis = graph.input("hydrolysis", "NaOH hydrolysis on ice", MaterialKind.CONDITION)
    fragmented = graph.product("fragmented", "hydrolysed RNA pool", MaterialKind.MOLECULAR,
                               state=_state("hydrolysed RNA", "RNA fragments including hydrolysis-generated 5′-OH ends", "hydrolysis-generated 3′-phosphate ends"))
    graph.react("hydrolyse", "Base-hydrolyse RNA", StepKind.FRAGMENTATION,
                ((recovered, InputRole.TEMPLATE), (hydrolysis, InputRole.CONDITION)), (fragmented,))
    tris = graph.input("neutralization_tris", "Tris-Cl pH 6.8 to neutralize NaOH", MaterialKind.CONDITION)
    neutralized = graph.product("neutralized_fragments", "Neutralized RNA fragment mixture",
                                MaterialKind.MOLECULAR, state=fragmented.state)
    graph.react("neutralize_hydrolysis", "Neutralize the hydrolysis reaction with Tris-Cl",
                StepKind.QUENCHING, ((fragmented, InputRole.TEMPLATE),(tris, InputRole.CONDITION)),
                (neutralized,))
    p30 = graph.input("p30", "two P-30 spin-column passes", MaterialKind.SELECTION)
    desalted = graph.product("desalted", "column-recovered RNA", MaterialKind.MOLECULAR, state=fragmented.state)
    column_removed = graph.product("column_removed", "spin-column removed fraction", MaterialKind.WASTE)
    graph.react("p30_cleanup", "Recover RNA through P-30 columns", StepKind.CLEANUP,
                ((neutralized, InputRole.TEMPLATE), (p30, InputRole.SELECTION)), (desalted, column_removed))
    graph.discard(column_removed, "is separated from the collected RNA during source spin-column cleanup")
    dnase2 = graph.input("dnase_second", "second RNase-free DNase I treatment", MaterialKind.CATALYST)
    edta = graph.input("edta", "EDTA stop after second DNA digestion", MaterialKind.CONDITION)
    redigested = graph.product("redigested", "RNA after second DNA digestion", MaterialKind.MOLECULAR, state=desalted.state)
    graph.react("digest_dna_second", "Digest residual DNA with RNase-free DNase I", StepKind.DIGESTION,
                ((desalted, InputRole.TEMPLATE), (dnase2, InputRole.CATALYST)), (redigested,))
    quenched = graph.product("quenched_dnase_mixture", "RNA mixture after DNase quench",
                             MaterialKind.MOLECULAR, state=redigested.state)
    graph.react("quench_second_dnase", "Stop the second DNA digestion with EDTA", StepKind.QUENCHING,
                ((redigested, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (quenched,))
    first = _capture_elute(graph, "first", quenched)
    tap = graph.input("tap", "tobacco acid pyrophosphatase", MaterialKind.CATALYST)
    decapped_view = Scene()
    decapped_view.strand("formerly capped RNA", [RNA_INSERT], mod5="P",
                         label="INFERRED — RNA end after TAP decapping")
    decapped_view.note("formerly capped RNA", "5′ monophosphate represents the decapped class. "
                       "The 3′ end remains unresolved until repair.")
    decapped = graph.product("decapped", "decapped RNA pool", MaterialKind.MOLECULAR, state=decapped_view)
    graph.react("decap", "Remove remaining 5′ caps with TAP", StepKind.DIGESTION,
                ((first, InputRole.TEMPLATE), (tap, InputRole.CATALYST)), (decapped,))
    pnk_low = graph.input("pnk_low", "PNK under source low-pH conditions", MaterialKind.CATALYST)
    oh = graph.product("three_prime_oh", "RNA with repaired 3′-OH ends", MaterialKind.MOLECULAR,
                       state=_state("3′-repaired RNA", "RNA with 3′-OH ends"))
    graph.react("repair3", "Remove hydrolysis-derived 3′ phosphate", StepKind.DEPHOSPHORYLATION,
                ((decapped, InputRole.TEMPLATE), (pnk_low, InputRole.CATALYST)), (oh,))
    pnk_high = graph.input("pnk_high", "PNK with raised pH and ATP", MaterialKind.CATALYST)
    repaired_view = Scene()
    repaired_view.strand("substrate", [RNA_INSERT], label="PNK-treated RNA", mod5="P", mod3="OH")
    repaired_view.ligation_end("substrate", RNA_INSERT.name, kind="single-strand",
                               polarity="5-prime", owner="substrate", text="5′ phosphate")
    p = graph.product("five_prime_p", "RNA with ligation-ready 5′-phosphate/3′-OH",
                      MaterialKind.MOLECULAR, state=repaired_view)
    graph.react("repair5", "Add RNA 5′ phosphate", StepKind.PHOSPHORYLATION,
                ((oh, InputRole.TEMPLATE), (pnk_high, InputRole.CATALYST)), (p,))
    ready = _extract(graph, "repair_extract", p, "Extract and precipitate end-repaired RNA")
    ligation_source = "Core, Waterfall and Lis 2008 published SOM, Adapter ligations, p. 18"
    ligation_buffer = graph.input(
        "adapter_ligation_buffer", "RNA ligase-1 buffer with PEG 8000",
        MaterialKind.CONDITION, source=ligation_source)
    ligation_inhibitor = graph.input(
        "adapter_ligation_inhibitor", "SUPERase In for the adapter ligations",
        MaterialKind.CONDITION, source=ligation_source)
    ligation_program = graph.input(
        "adapter_ligation_program", "Four-hour bench incubation",
        MaterialKind.CONDITION, source=ligation_source)
    ligation_conditions = tuple((stock, InputRole.CONDITION)
                                for stock in (ligation_buffer, ligation_inhibitor, ligation_program))
    graph.declare_reviewed_scope(
        (ligation_buffer.id, ligation_inhibitor.id, ligation_program.id), ligation_source)
    adapter5_view = Scene()
    adapter5_view.strand("adapter", [ADAPTER_5_RNA], label="Historical 5′ adapter, inferred body", mod3="OH")
    adapter5_view.ligation_end("adapter", ADAPTER_5_RNA.name, kind="single-strand",
                              polarity="3-prime", owner="adapter", text="3′ OH")
    adapter5 = graph.input("adapter5", "5′ adapter, historical Illumina Small RNA Isolation Kit",
                           MaterialKind.ADAPTER, state=adapter5_view, source=ligation_source)
    ligase5 = graph.input("ligase5", "T4 RNA ligase-1", MaterialKind.CATALYST)
    adapted5 = molecule("5′-adapted RNA", (ADAPTER_5_RNA, RNA_INSERT),
                        junctions=((ADAPTER_5_RNA.name, RNA_INSERT.name, "ligation"),))
    adapted5.strands["molecule"].mod3 = "OH"
    adapted5.ligation_end("molecule", RNA_INSERT.name, kind="single-strand",
                           polarity="3-prime", owner="substrate", text="Repaired RNA 3′ hydroxyl")
    ligated5 = graph.product("ligated5", "5′-adapter-ligated RNA", MaterialKind.MOLECULAR,
                            state=adapted5)
    graph.react("ligate5", "INFERRED — historical 5′ adapter body at the first ligation", StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL), (ligase5, InputRole.CATALYST), *ligation_conditions),
                (ligated5,), geometry=AdapterLigationGeometry.known(
                    "single-strand", ready.state, adapter5.state,
                    statement="T4 RNA ligase joins the adapter 3′ hydroxyl to the prepared RNA 5′ phosphate. "
                              "The donor body is assigned by historical kit inference; its distal end is unassigned."))
    second = _capture_elute(graph, "second", ligated5)
    adapter3_view = Scene()
    adapter3_view.strand("historical 3′ adapter", (V1_ADAPTER_3,), mod5="P", mod3="inverted dT",
                         label="INFERRED — Small RNA v1 3′ RNA adapter")
    adapter3_view.ligation_end("historical 3′ adapter", V1_ADAPTER_3.name, kind="single-strand",
                               polarity="5-prime", text="Adapter 5′ phosphate")
    adapter3 = graph.input("adapter3", "3′ adapter, historical Illumina Small RNA Isolation Kit",
                           MaterialKind.ADAPTER, state=adapter3_view, inferred=True,
                           source=ligation_source + "; Small RNA v1 order, " + KIT_ORDERS)
    ligase3 = graph.input("ligase3", "T4 RNA ligase-1", MaterialKind.CATALYST)
    _, sealed3 = _three_prime_reference()
    ligated3 = graph.product("ligated3", "RNA bearing both adapters", MaterialKind.MOLECULAR,
                             state=sealed3, inferred=True)
    graph.react("ligate3", "INFERRED Small RNA v1 adapters — ligate the 3′ RNA adapter second", StepKind.LIGATION,
                ((second, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL), (ligase3, InputRole.CATALYST), *ligation_conditions),
                (ligated3,), geometry=AdapterLigationGeometry.known(
                    "single-strand", second.state, adapter3.state,
                    statement="T4 RNA ligase 1 joins the recaptured RNA’s repaired 3′ hydroxyl "
                              "to the adapter’s 5′ phosphate. INFERRED: the Small RNA v1 RNA adapter "
                              "with its 3′ inverted dT, matching the SOM's 5′-first, ligase-1 workflow "
                              "and the 2007 v1 guide. The study does not name the kit revision."))
    third = _capture_elute(graph, "third", ligated3)
    rt_source = "Core, Waterfall and Lis 2008 published SOM, Reverse transcription and amplification, lines 699–709"
    rt_input = graph.product("rt_input","Adapter-ligated RNA for the represented RT tube",
                             MaterialKind.MOLECULAR,state=third.state)
    companion = graph.product("parallel_rt_input","Sibling RNA contribution to the second RT tube",
                              MaterialKind.MOLECULAR,state=third.state)
    graph.react("allocate_rt","Distribute the recovered ligated RNA to two RT reactions",
                StepKind.SPLIT,((third,InputRole.TEMPLATE),),(rt_input,companion),
                changes_molecule=False,source=rt_source)
    graph.mark_terminal(Terminal(companion.id,Disposition.UNRESOLVED,
                                 "A parallel RT tube is described. The combination point with the represented tube is unassigned."))
    graph.declare_reviewed_scope(("allocate_rt",),rt_source)
    rt_primer = graph.input("rt_primer", "RT primer, historical Illumina Small RNA Isolation Kit",
                            MaterialKind.OLIGO,
                            state=Construct([COPY_PRIMER], name="Period Illumina RT-primer candidate"),
                            inferred=True, source=rt_source)
    rtase = graph.input("rtase", "SuperScript III reverse transcriptase", MaterialKind.CATALYST)
    # Small RNA v1: the RT primer covers the 3′ adapter from its first base, so the
    # copy enters the insert with no adapter-derived junction bases.
    cdna_parts = (COPY_PRIMER, role("Nascent-RNA-derived cDNA"), ADAPTER_5_CDNA)
    rt_state = deepcopy(rt_input.state)
    rt_state.strand("cdna", cdna_parts, label="Adapter-primed cDNA")
    cdna = graph.product("cdna", "RNA/cDNA after reverse transcription", MaterialKind.MOLECULAR,
                         state=rt_state)
    graph.react("reverse_transcribe", "Copy the doubly adapted RNA into first-strand cDNA", StepKind.REVERSE_TRANSCRIPTION,
                ((rt_input, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rtase, InputRole.CATALYST)), (cdna,))
    v1_rt, v1_gx2, v1_gx1, _ = _copying_reference(V1_ADAPTER_3, "inverted dT")
    graph.annotate(DetailView("reverse_transcribe", "Small RNA v1 RT primer contact",
        "INFERRED — the RT primer pairs with the first 21 bases of the Small RNA v1 3′ adapter, "
        "leaving its final U and inverted dT uncopied. The study does not name the kit revision.",
        state=v1_rt))
    rnases = graph.input("rnases", "RNase cocktail and RNase H", MaterialKind.CATALYST)
    pcr_preparation = molecule("Selected cDNA after RNA digestion", cdna_parts)
    pcr_preparation.strand("RNA digest", [role("possible co-carried RNA digestion products")],
                           label="Hydrolyzed RNA products. Physical separation is unassigned.")
    template = graph.product("pcr_template", "cDNA reaction preparation after RNA digestion",
                             MaterialKind.MOLECULAR, state=pcr_preparation)
    graph.react("digest_rna", "Digest RNA before PCR", StepKind.DIGESTION,
                ((cdna, InputRole.TEMPLATE), (rnases, InputRole.CATALYST)), (template,))
    forward = graph.input("pcr_forward", "Inferred Illumina GX2 primer", MaterialKind.OLIGO,
                          state=Construct([GX2], name="Historical Small RNA GX2"),
                          inferred=True, source=KIT_ORDERS)
    reverse = graph.input("pcr_reverse", "Inferred Illumina GX1 primer", MaterialKind.OLIGO,
                          state=Construct([COPY_PRIMER], name="Historical Small RNA GX1"),
                          inferred=True, source=KIT_ORDERS)
    phusion = graph.input("phusion", "Phusion high-fidelity DNA polymerase", MaterialKind.CATALYST)
    amplified = graph.product("amplified", "Amplified cDNA with inferred kit-family termini",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY, inferred=True)
    graph.react("pcr", "Amplify cDNA with Illumina primers", StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                 (phusion, InputRole.CATALYST)), (amplified,), geometry=PCRGeometry.exact(
                    FINAL_LIBRARY,
                    PCRPrimer("GX2", GX2_REFERENCE, anneal_nt=GX2_FOOTPRINT, inferred=True),
                    PCRPrimer("GX1", GX1_REFERENCE, anneal_nt=len(GX1_REFERENCE), inferred=True),
                    statement="INFERRED Small RNA v1 primers. GX2 primes the copied 5′ adapter on the "
                              "first cDNA; GX1 primes the RT-primer interval on the GX2 daughter. Both "
                              "inward sites are checked on the derived duplex."))
    graph.annotate(DetailView(
        "pcr", "Small RNA v1 GX2 contact on the first cDNA",
        v1_gx2.statement, state=v1_gx2.rows(),
    ))
    graph.annotate(DetailView(
        "pcr", "Small RNA v1 GX1 contact on the GX2 daughter",
        v1_gx1.statement, state=v1_gx1.rows(),
    ))
    gel = graph.input("gel", "native 8% TBE PAGE; excise cDNA greater than 90 nt", MaterialKind.SELECTION)
    band = graph.product("gel_band", "Excised cDNA band larger than 90 nucleotides",
                         MaterialKind.MOLECULAR,state=amplified.state)
    gel_removed = graph.product("gel_removed", "Material outside selected gel fraction", MaterialKind.WASTE)
    graph.react("size_select", "Excise cDNA longer than 90 nucleotides from native PAGE", StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (band, gel_removed))
    graph.discard(gel_removed, "Outside the source-selected gel fraction.")
    recovery = graph.input("gel_recovery_condition",
                           "Overnight rotating TE/300 mM NaCl elution, then extraction and precipitation",
                           MaterialKind.CONDITION)
    recovered = graph.product("recovered_library", "DNA recovered from the excised band",
                              MaterialKind.MOLECULAR,state=band.state)
    graph.react("recover_library","Elute, extract and precipitate the selected library",StepKind.EXTRACTION,
                ((band,InputRole.TEMPLATE),(recovery,InputRole.CONDITION)),(recovered,))
    qc_plan = graph.input("library_qc_condition",
                          "Library complexity by re-amplification and separate conventional clone sequencing",
                          MaterialKind.CONDITION)
    assay = graph.product("library_qc_aliquot","Analytical contributions for complexity and clone checks",
                          MaterialKind.QC,state=recovered.state)
    retained = graph.product("library_for_submission","Production library retained after analytical allocation",
                             MaterialKind.MOLECULAR,state=recovered.state)
    graph.react("allocate_library_qc","Allocate separate analytical samples from the recovered stock",
                StepKind.SAMPLING,((recovered,InputRole.TEMPLATE),(qc_plan,InputRole.CONDITION)),
                (retained,assay),changes_molecule=False)
    graph.mark_terminal(Terminal(assay.id,Disposition.QC,"Source analytical QC uses separate library contributions."))
    submission = graph.input("sequencing_platform","Illumina 1G Genome Analyzer",MaterialKind.CONDITION)
    library = graph.product("library", "GRO-seq 2008 sequencing library",MaterialKind.LIBRARY,state=retained.state)
    graph.react("submit_library","Submit the retained production library for sequencing",
                StepKind.GENERIC,((retained,InputRole.TEMPLATE),(submission,InputRole.CONDITION)),
                (library,),changes_molecule=False)
    graph.sequence(library, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
                                          acquired_roles=ACQUIRED_ROLES,
                                          read_lengths=READ_LENGTHS,read_uses={"Read 1":"include"},
                                          limitation=SEQUENCING_ENDING))
    graph.annotate(Highlight("ligate5", "Original 2008 adapter order",
                            "The original SOM overview and Figure S1 specify 5′ adapter first, then 3′ adapter, with immunopurification after each. No later poly(A)/circularization recipe is imported."))
    graph.annotate(Highlight("size_select", "Reported library length",
                            "Original SOM overview p.10: after amplification and PAGE purification the library averages "
                            "about 100 bases (~190-base product minus ~90 bases of adapter), with a pre-amplification "
                            "complexity of 1x10^9 molecules estimated by re-amplification of a known aliquot. "
                            "The measurements use separate analytical contributions from the recovered stock."))
    graph.annotate(Highlight("library", "Physical library versus computational read filtering",
                            "Original reads were 33 bases. Iterative 3′ trimming to 29 and rRNA alignment removal occur after sequencing; they do not discard molecules during this preparation.", slot=AnnotationSlot.SEQUENCING))
    targets = ["cells", "isolation", "isolate_nuclei", "run_on_ntps", "ctp_tracer", "polymerase", "run_condition", "run_on", "dnase_first", "digest_dna_first", "protein_removal", "remove_proteins", "hydrolysis", "hydrolyse", "neutralization_tris", "neutralize_hydrolysis", "p30", "p30_cleanup", "dnase_second", "edta", "digest_dna_second", "quench_second_dnase", "tap", "decap", "pnk_low", "repair3", "pnk_high", "repair5", "adapter5", "ligase5", "ligate5", "adapter3", "ligase3", "ligate3", "rt_primer", "rtase", "reverse_transcribe", "rnases", "digest_rna", "pcr_forward", "pcr_reverse", "phusion", "pcr", "gel", "size_select", "gel_recovery_condition", "recover_library",
               "library_qc_condition", "allocate_library_qc", "sequencing_platform", "submit_library", "library"]
    for prefix in ("recover_rna", "repair_extract"):
        targets.extend((prefix, prefix + "_condition"))
    for prefix in ("first", "second", "third"):
        targets.extend(prefix + suffix for suffix in ("_beads", "_capture", "_elution", "_release", "_extract", "_extract_condition"))
    graph.declare_reviewed_scope(targets, source)
    return graph.require_publishable()


SPEC = SimpleNamespace(**{name: globals()[name] for name in (
    "TITLE", "NOTES", "SOURCE", "SUMMARY", "CAVEAT", "FINAL_LIBRARY", "SEQ_PRIMERS", "READ_LENGTHS",
    "ACQUIRED_ROLES", "READ_SPECS", "FINAL_CAPTION", "SEQUENCING_INTRO", "SEQUENCING_ENDING", "SEQUENCING_UNAVAILABLE", "oligos", "protocol_graph")})
