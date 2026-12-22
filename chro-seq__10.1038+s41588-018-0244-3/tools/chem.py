"""Source-owned ChRO-seq route; leChRO and adapter variants are explicit boundaries."""
from copy import deepcopy
from dataclasses import replace
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind)
from protocol_model import molecule, role

TITLE = "ChRO-seq — chromatin run-on sequencing"
NOTES = "01_chro-seq.html"
SOURCE = ('<a href="https://doi.org/10.1038/s41588-018-0244-3">Chu et al., Nature Genetics (2018)</a>. '
          'Jurkat sample records <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3309956">GSM3309956</a> '
          'and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3309957">GSM3309957</a> cite '
          '<a href="https://doi.org/10.1126/science.1229386">Kwak et al. (2013)</a>. '
          '<a href="https://doi.org/10.1038/nprot.2016.086">Mahat et al. (2016), Table 1</a> gives the '
          'VRA3, VRA5, RP1 and RPI-n orders used in the model.')
CAVEAT = ("The depicted Jurkat branch follows the TruSeq option in the PRO-seq source cited by both "
          "Jurkat sample records. Its VRA3 comes from that source and its VRA5 is supported by both "
          "Jurkat deposits. RP1, RPI-n, the outer arms and read contact are inferred for that "
          "preparation. Exact oligo stocks, sample index and acquired index settings remain open.")
VRA3 = "GAUCGUCGGACUGUAGAACUCUGAAC"
VRA5_DNA = revcomp(TRUSEQ_SMALL_RNA_RA3)
VRA5 = VRA5_DNA.replace("T", "U")
RPI_INDEX_ARM = "GTGACTGGAGTT"
VRA5_SOURCE = ("Kwak et al. 2013, Supporting Online Material pp. 2–3, TruSeq option; "
               "full VRA5 complement observed in both Jurkat deposits SRR7616133 and SRR7616134.")
VRA3_SOURCE = ("GEO GSM3309956 and GSM3309957 delegate library preparation to Kwak et al. 2013, "
               "Supporting Online Material pp. 2–3, first PRO-seq ligation; "
               "Mahat et al. 2016, Table 1 corroborates the body and terminal groups.")
Q5_REFERENCE = ("NEB M0491 PCR protocol, Reaction Components and General Guidelines §13; "
                "current manufacturer reference, study revision not established")
TRUSEQ_SOURCE = ("Kwak et al. 2013, Supporting Online Material pp. 2–3, TruSeq RP1/RPI and VRA5 route; "
                 "Mahat et al. 2016, Table 1, complete RP1 and RPI-n orders")
JURKAT_RUN_SAMPLES = {"SRR7616133": "GSM3309956", "SRR7616134": "GSM3309957"}
JURKAT_SPOT_LENGTH = 76
SEQUENCING_ENDING = ("The Jurkat archives describe one application read per 76-base spot. "
                     "Instrument cycles, full loaded primer stock and any index acquisition remain open.")
OLIGOS = (
    "Cited PRO-seq predecessor, 3′ RNA adapter VRA3: 5′-pGAUCGUCGGACUGUAGAACUCUGAAC-/Inverted dT/-3′",
    "Cited PRO-seq predecessor, 5′ RNA adapter VRA5: 5′-CCUUGGCACCCGAGAAUUCCA-3′",
    "Cited PRO-seq predecessor, RT/PCR primer RP1: 5′-AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA-3′",
    "Cited PRO-seq predecessor, indexed PCR primer RPI-n: 5′-CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA-3′",
)

def oligos():
    return OLIGOS


def _state(label, *parts):
    return molecule(label, tuple(role(part) for part in parts))


def _capture_release(graph, prefix, template):
    """One locally declared source streptavidin capture and Trizol recovery."""
    beads = graph.input(prefix + "_beads", "streptavidin beads, source S1421S", MaterialKind.SELECTION)
    bound = graph.product(prefix + "_bound", "biotin-RNA retained on streptavidin beads",
                          MaterialKind.MOLECULAR, state=template.state)
    separate_first_wash = prefix == "first"
    unbound_label = ("unbound liquid removed at the first magnetic capture"
                     if separate_first_wash else "unbound capture/wash fraction")
    wash = graph.product(prefix + "_wash", unbound_label, MaterialKind.WASTE)
    graph.react(prefix + "_capture", "Capture biotin-containing RNA (" + prefix + ")",
                StepKind.AFFINITY_CAPTURE,
                ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (bound, wash))
    graph.discard(wash, "Separated from the retained streptavidin beads")
    if separate_first_wash:
        wash_source = "Chu et al. ChRO Methods; cited Mahat et al. 2016, PRO-seq steps 25–30"
        buffers = graph.input("first_wash_buffers", "High-salt, binding, then low-salt wash buffers",
                              MaterialKind.CONDITION, source=wash_source)
        washed = graph.product("first_washed_beads", "Washed streptavidin beads bearing biotin-RNA",
                               MaterialKind.MOLECULAR, state=bound.state)
        wash_waste = graph.product("first_removed_washes", "Removed wash liquids", MaterialKind.WASTE)
        graph.react("first_wash_beads", "Wash the captured RNA on streptavidin beads",
                    StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (buffers, InputRole.CONDITION)),
                    (washed, wash_waste), changes_molecule=False, source=wash_source)
        graph.discard(wash_waste, "Removed while the captured RNA remains on the beads")
        bound = washed
    trizol = graph.input(prefix + "_trizol", "Trizol RNA recovery", MaterialKind.CONDITION)
    released = graph.product(prefix + "_rna", "recovered biotin-RNA",
                             MaterialKind.MOLECULAR, state=template.state)
    removed = graph.product(prefix + "_removed", "beads and extraction removed fraction", MaterialKind.WASTE)
    graph.react(prefix + "_release", "Recover RNA from beads using Trizol",
                StepKind.EXTRACTION, ((bound, InputRole.TEMPLATE), (trizol, InputRole.CONDITION)),
                (released, removed))
    graph.discard(removed, "is separated from recovered RNA during source bead release/extraction")
    return released


def _rna_product(parts, *, mod5=""):
    sc = Scene()
    sc.strand("ligated RNA", parts, mod5=mod5,
              mod3="inverted dT", label="INFERRED — Jurkat VRA3 branch")
    sc.junction("ligated RNA", parts[-2].name, "VRA3")
    if parts[0].name == "VRA5":
        sc.junction("ligated RNA", "VRA5", parts[1].name)
    return sc


def rna_adapter_end_geometry(end, *, substrate, adapter):
    """Regional acceptor and donor roles for the inherited RNA ligations."""
    adapter_is_donor = end == "3′"
    scene = deepcopy(substrate)
    name = "retained nascent RNA" if adapter_is_donor else "ligated RNA"
    boundary = scene.strands[name].segs[-1 if adapter_is_donor else 0]
    scene.strand("adapter", [adapter], mod5="inferred phosphate" if adapter_is_donor else "",
                 mod3="inverted dT" if adapter_is_donor else "inferred OH")
    scene.blank("adapter")
    scene.ligation_end(name, boundary.name, kind="single-strand",
                       polarity="3-prime" if adapter_is_donor else "5-prime", owner="substrate")
    scene.ligation_end("adapter", adapter.name, kind="single-strand",
                       polarity="5-prime" if adapter_is_donor else "3-prime")
    return AdapterLigationGeometry.known(
        "single-strand", substrate, scene,
        statement="Regional end roles follow the captured RNA and cited ligation route. "
                  "The depicted seal is representative. Actual occupancy and stock lots remain open.",
    )


def protocol_graph():
    source = "Chu et al.2018, original Methods chromatin isolation and ChRO library preparation; doi:10.1038/s41588-018-0244-3"
    graph = ProtocolGraph("ChRO-seq", authority=source)
    sample = graph.input("sample", "Jurkat chromatin (GSM3309956 and GSM3309957)", MaterialKind.BIOLOGICAL,
                         state=_state("Jurkat ChRO specimen", "chromatin containing engaged polymerases and nascent RNA"), primary=True)
    nun = graph.input("nun", "NUN isolation and wash conditions with RNase inhibitor", MaterialKind.CONDITION)
    chromatin = graph.product("chromatin", "washed chromatin pellet", MaterialKind.MOLECULAR,
                              state=sample.state)
    supernatant = graph.product("isolation_removed", "isolation and wash supernatants", MaterialKind.WASTE)
    graph.react("isolate", "Isolate and wash chromatin in NUN buffer", StepKind.EXTRACTION,
                ((sample, InputRole.TEMPLATE), (nun, InputRole.CONDITION)), (chromatin, supernatant))
    graph.discard(supernatant, "is removed from the chromatin pellet during isolation/washes")
    sonication = graph.input("sonication", "sonication in chromatin storage buffer", MaterialKind.CONDITION)
    suspended = graph.product("suspended_chromatin", "chromatin suspension", MaterialKind.MOLECULAR, state=chromatin.state)
    graph.react("suspend", "Sonicate to suspend the chromatin pellet", StepKind.GENERIC,
                ((chromatin, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)), (suspended,), changes_molecule=False)
    polymerase = graph.input("engaged_polymerase", "already-engaged RNA polymerase", MaterialKind.CATALYST)
    ntps = graph.input("run_on_ntps", "ATP, GTP, biotin-11-CTP and biotin-11-UTP", MaterialKind.MOLECULAR)
    run_condition = graph.input("run_condition", "2× chromatin run-on buffer (300 mM KCl, 1% Sarkosyl, SUPERase In), 37 °C 5 min", MaterialKind.CONDITION)
    labelled = graph.product("labelled_rna", "run-on-labelled chromatin-associated RNA", MaterialKind.MOLECULAR,
                             state=_state("run-on RNA", "pre-existing nascent RNA", "run-on extension containing biotin nucleotides"))
    graph.react("run_on", "Extend already-engaged nascent transcripts", StepKind.RUN_ON,
                ((suspended, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
                 (ntps, InputRole.STRUCTURAL), (run_condition, InputRole.CONDITION)), (labelled,))
    trizol = graph.input("stop_trizol", "Trizol LS stopping and extraction reagent", MaterialKind.CONDITION)
    carrier = graph.input("recovery_carrier", "GlycoBlue RNA pellet visualization coprecipitant",
                          MaterialKind.MOLECULAR, source=source)
    recovered = graph.product("recovered_rna", "recovered run-on RNA", MaterialKind.MOLECULAR, state=labelled.state)
    removed = graph.product("run_on_removed", "run-on extraction removed fraction", MaterialKind.WASTE)
    graph.react("recover_rna", "Stop run-on and recover RNA", StepKind.EXTRACTION,
                ((labelled, InputRole.TEMPLATE), (trizol, InputRole.CONDITION),
                 (carrier, InputRole.STRUCTURAL)), (recovered, removed))
    graph.discard(removed, "is removed during source RNA extraction/precipitation")
    heat = graph.input("rna_denaturation_heat", "65 °C for 40 s", MaterialKind.CONDITION)
    denatured = graph.product("denatured_rna", "Heat-denatured run-on RNA before fragmentation",
                               MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("denature_rna", "Heat-denature recovered run-on RNA", StepKind.THERMAL_TREATMENT,
                ((recovered, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (denatured,),
                changes_molecule=False)
    graph.declare_reviewed_scope(("rna_denaturation_heat", "denature_rna"), source)
    base = graph.input("hydrolysis_base", "0.2 N NaOH on ice for 8 min", MaterialKind.CONDITION)
    run_on_fragment = Scene()
    run_on_fragment.strand("retained nascent RNA", [
        role("native RNA fragment"),
        role("3′ run-on region with covalently incorporated biotinylated nucleotides"),
    ], label="INFERRED — fragment retaining a ligation-compatible original 3′ end", mod3="OH")
    run_on_fragment.note("retained nascent RNA", "This class retains an original 3′ hydroxyl. "
                         "The chemistry and recovery of other hydrolysis products remain unassigned.")
    run_on_fragment.strand("other hydrolysis products", [
        role("RNA fragments with unassigned 3′ and 5′ end states"),
    ])
    run_on_fragment.blank("other hydrolysis products")
    fragments = graph.product("rna_fragments", "hydrolysed RNA pool", MaterialKind.MOLECULAR,
                              state=run_on_fragment)
    graph.react("hydrolyse", "Fragment RNA by base hydrolysis (ChRO branch)", StepKind.FRAGMENTATION,
                ((denatured, InputRole.TEMPLATE), (base, InputRole.CONDITION)), (fragments,))
    first = _capture_release(graph, "first", fragments)
    vra3_rna = Segment("VRA3", VRA3, inferred=True)
    vra3_stock = Scene()
    vra3_stock.strand("VRA3", [vra3_rna], mod5="phosphate", mod3="inverted dT")
    adapter3 = graph.input("adapter3", "inferred VRA3, common 3′ adapter of the GEO-cited PRO-seq method",
                           MaterialKind.ADAPTER, state=vra3_stock, source=VRA3_SOURCE, inferred=True)
    ligase3 = graph.input("ligase3", "T4 RNA ligase I, source M0204L", MaterialKind.CATALYST)
    tagged_rna = first.state.strands["retained nascent RNA"].segs
    ligated_parts = [*tagged_rna, vra3_rna]
    ligated3 = graph.product("ligated3", "3′-adapter-ligated RNA", MaterialKind.MOLECULAR,
                            state=_rna_product(ligated_parts))
    graph.react("ligate3", "INFERRED — VRA3 joins the recovered RNA 3′ end", StepKind.LIGATION,
                ((first, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL), (ligase3, InputRole.CATALYST)),
                (ligated3,), geometry=rna_adapter_end_geometry(
                    "3′", substrate=first.state, adapter=ligated3.state.strands["ligated RNA"].segs[-1]),
                source=source + "; " + VRA3_SOURCE)
    second = _capture_release(graph, "second", ligated3)
    rpph = graph.input("rpph", "RppH, source M0356S", MaterialKind.CATALYST)
    decapped = graph.product("decapped", "5′-decapped RNA pool", MaterialKind.MOLECULAR, state=second.state)
    graph.react("decap", "RppH removes remaining 5′ caps", StepKind.DIGESTION,
                ((second, InputRole.TEMPLATE), (rpph, InputRole.CATALYST)), (decapped,))
    pnk = graph.input("pnk", "polynucleotide kinase, source M0201L", MaterialKind.CATALYST)
    phosphorylated = graph.product("phosphorylated", "Selected 5′-phosphorylated RNA class",
                                   MaterialKind.MOLECULAR,
                                   state=_rna_product(decapped.state.strands["ligated RNA"].segs,
                                                      mod5="phosphate"), inferred=True)
    graph.react("phosphorylate", "PNK supplies the RNA 5′ phosphate", StepKind.PHOSPHORYLATION,
                ((decapped, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (phosphorylated,))
    cleanup = graph.input("repair_trizol", "Trizol purification after 5′ end preparation", MaterialKind.CONDITION)
    ready = graph.product("ready5", "recovered 5′-prepared RNA", MaterialKind.MOLECULAR, state=phosphorylated.state)
    waste = graph.product("repair_removed", "5′ preparation purification removed fraction", MaterialKind.WASTE)
    graph.react("purify5", "Purify RNA after RppH and PNK", StepKind.EXTRACTION,
                ((phosphorylated, InputRole.TEMPLATE), (cleanup, InputRole.CONDITION)), (ready, waste))
    graph.discard(waste, "is removed during source Trizol purification")
    vra5_rna = Segment("VRA5", VRA5, inferred=True)
    adapter5 = graph.input("adapter5", "VRA5 5′ RNA adapter supported by the Jurkat reads",
                           MaterialKind.ADAPTER, state=molecule("TruSeq reference VRA5", (vra5_rna,)),
                           inferred=True, source=VRA5_SOURCE)
    ligase5 = graph.input("ligase5", "RNA ligase for inherited 5′-adapter step", MaterialKind.CATALYST)
    ligated5 = graph.product("ligated5", "RNA bearing both adapters", MaterialKind.MOLECULAR,
                            state=_rna_product([vra5_rna, *ready.state.strands["ligated RNA"].segs]),
                            inferred=True)
    graph.react("ligate5", "INFERRED — VRA5 joins the phosphorylated RNA 5′ end", StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL), (ligase5, InputRole.CATALYST)),
                (ligated5,), geometry=rna_adapter_end_geometry(
                    "5′", substrate=ready.state, adapter=vra5_rna), source=VRA5_SOURCE)
    third = _capture_release(graph, "third", ligated5)
    recovered_rna = third.state.strands["ligated RNA"]
    vra5, *nascent, vra3 = recovered_rna.segs
    vra3_dna_notation = replace(vra3, top=vra3.top.replace("U", "T"))
    vra3_copy = revcomp(vra3_dna_notation.top)
    rt_footprint = TRUSEQ_SMALL_RNA_RA5[:21]
    rp1 = Construct((Segment("P5", P5, "p5", inferred=True),
                     Segment("RP1 terminal footprint", rt_footprint, "r1", inferred=True)),
                    name="Inferred TruSeq RP1")
    rpi = Construct((
        Segment("P7", P7, "p7", inferred=True),
        Segment("Six-base i7 sample index", "N" * 6, "cbc", inferred=True, placeholder=True,
                feature=feature("chro.jurkat.index", "sample_index", "fixed")),
        Segment("RPI index-primer extension", RPI_INDEX_ARM, inferred=True),
        Segment("RPI 3′ footprint", VRA5_DNA, inferred=True),
    ), name="Inferred TruSeq RPI-n family")
    rna_reference = Construct((
        replace(vra5, top=VRA5_DNA),
        role("Upstream transcript interval"),
        role("Nascent RNA 3′-end interval"),
        vra3_dna_notation,
    ), name="Reference VRA5-bearing RNA in DNA notation")
    rt_extension = PrimerExtension(
        rna_reference, rp1, len(rt_footprint),
        "The TruSeq option places RP1 on VRA3. Copying continues through the remaining VRA3 "
        "bases, the run-on RNA, and VRA5.", template_mod3=recovered_rna.mod3)
    first_strand = rt_extension.product("Inferred Jurkat first-strand cDNA")
    rt_primer = graph.input("rt_primer", "Inferred TruSeq RP1 RT primer", MaterialKind.OLIGO,
                            state=rp1, source=TRUSEQ_SOURCE, inferred=True)
    rtase = graph.input("rtase", "SuperScript III Reverse Transcriptase (18080-044)",
                        MaterialKind.CATALYST)
    cdna_view = molecule(first_strand.name, first_strand.segments)
    cdna_view.strand("original RNA", recovered_rna.segs,
                     mod5=recovered_rna.mod5, mod3=recovered_rna.mod3,
                     label="Possible original RNA retained after reverse transcription")
    cdna_view.blank("original RNA")
    cdna_view.note("original RNA", "The published ChRO Methods proceed from RT to Q5 PCR. "
                   "RNA integrity and hybrid occupancy remain open.")
    cdna = graph.product("cdna", "RT preparation containing nascent-RNA-derived first-strand cDNA",
                         MaterialKind.MOLECULAR, state=cdna_view, inferred=True)
    carried_rp1 = graph.product("pcr_forward", "Inferred excess RP1 carried from the RT mixture",
                                MaterialKind.OLIGO, state=rp1, inferred=True, source=TRUSEQ_SOURCE)
    graph.react("reverse_transcribe", "RP1 copies the double-adapted RNA in the TruSeq option",
                StepKind.REVERSE_TRANSCRIPTION,
                ((third, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rtase, InputRole.CATALYST)),
                (cdna, carried_rp1), source=source + "; " + TRUSEQ_SOURCE)
    rpi_input = graph.input("pcr_reverse", "Inferred TruSeq RPI-n index-primer family", MaterialKind.OLIGO,
                            state=rpi, source=TRUSEQ_SOURCE, inferred=True)
    pcr = graph.input("pcr_enzyme", "Q5 High-Fidelity DNA Polymerase (NEB M0491L)",
                      MaterialKind.CATALYST)
    nucleotide_mix = graph.input("pcr_dntps", "Deoxynucleotide substrates for Q5 amplification",
                                 MaterialKind.MOLECULAR, source=Q5_REFERENCE, inferred=True)
    buffer = graph.input("pcr_buffer", "Q5 reaction buffer",
                         MaterialKind.CONDITION, source=Q5_REFERENCE, inferred=True)
    indexed_extension = PrimerExtension(
        first_strand, rpi, len(VRA5_DNA),
        "RPI-n pairs to the VRA5-derived end of the first strand and extends from that contact. "
        "Its 5′ end adds P7 and the sample index.")
    reciprocal = PrimerExtension(
        indexed_extension.product("RPI-n daughter"), rp1, len(rp1),
        "The carried RP1 pairs to its copied region in the RPI-n daughter. This extension "
        "supplies the complementary P7-side arm and makes the duplex.")
    copied_cDNA = [segment for segment in first_strand if segment.is_role_token()]
    product = Construct(
        (rp1.segments[0], Segment("VRA3 copy", vra3_copy, "r1", inferred=True), *copied_cDNA,
         *complement_segments(rpi.segments)), name="Inferred Jurkat ChRO-seq TruSeq library",
    )
    if product.top().upper() != reciprocal.product().top().upper():
        raise ValueError("The two PCR copies must account for the selected library")
    blunt_dna = Scene.duplex(
        product.segments, label=product.name,
        unpaired=tuple(segment.name + "'" for segment in copied_cDNA),
    )
    final = graph.product("library", "ChRO-seq sequencing library", MaterialKind.LIBRARY,
                          state=blunt_dna, inferred=True)
    graph.react("library_pcr", "Q5 PCR adds the sample index and completes both arms", StepKind.PCR,
                ((cdna, InputRole.TEMPLATE), (carried_rp1, InputRole.STRUCTURAL),
                 (rpi_input, InputRole.STRUCTURAL), (pcr, InputRole.CATALYST),
                 (nucleotide_mix, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION)), (final,),
                geometry=StrandPCRGeometry(
                    cdna.state, (PCRStrandContact("molecule", "pcr_reverse", rpi, len(VRA5_DNA)),),
                    "The RPI-n primer pairs to first-strand cDNA. Its daughter provides the RP1 contact."),
                source=source + "; " + TRUSEQ_SOURCE + "; " + Q5_REFERENCE)
    graph.declare_reviewed_scope(("pcr_dntps", "pcr_buffer"), Q5_REFERENCE)
    graph.annotate(Highlight("library_pcr", "Manufacturer PCR reference in the published article",
                            "The version of record names NEB Q5 M0491L for cDNA amplification "
                            "and Illumina NextSeq 500 for sequencing. The schematic uses current NEB "
                            "guidance for the blunt PCR ends. Study cycling and the historical NEB "
                            "guide revision remain open."))
    for target, title, extension in (
        ("reverse_transcribe", "RP1 contact on VRA3", rt_extension),
        ("library_pcr", "RPI-n contact on the first-strand cDNA", indexed_extension),
        ("library_pcr", "Reciprocal RP1 contact on the RPI-n daughter", reciprocal),
    ):
        graph.annotate(DetailView(target, title, extension.statement, state=extension))
    gx2 = Construct((
        Segment("Kwak et al. GX2 RT primer", "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA",
                inferred=True),
    ), name="Cited GX2 reference")
    gx_rna = Construct((
        Segment("Cited GX 5′ adapter", "CTGAACAAGCAGAAGACGGCATACGA", inferred=True),
        *nascent,
        vra3_dna_notation,
    ), name="Reference GX RNA in DNA notation")
    gx2_reference = PrimerExtension(
        gx_rna, gx2, len(rt_footprint),
        "The cited GX option uses GX2 for reverse transcription and carries excess GX2 into PCR. "
        "The Kwak supplement names GX1 as its other primer. The Jurkat reads support VRA5.",
        template_mod3=recovered_rna.mod3)
    graph.annotate(DetailView(
        "reverse_transcribe", "INFERRED — RT contact in the GX reference option",
        gx2_reference.statement, state=gx2_reference.rows()))
    gx1_contact = Construct((
        Segment("Candidate GX1 3′ contact", gx_rna.segments[0].top, inferred=True),
    ), name="Cited GX option, candidate GX1 contact")
    gx_pcr_reference = PrimerExtension(
        gx2_reference.product("Candidate GX-derived single-stranded cDNA"),
        gx1_contact, len(gx1_contact.top()),
        "If the GX reference option was used, a GX1 primer with this 3′ contact could copy "
        "the cDNA from its GX-derived end. Excess GX2 supplied the other PCR primer "
        "in the cited workflow. The full GX1 order and its use in Jurkat ChRO are unassigned.")
    graph.annotate(DetailView(
        "library_pcr", "INFERRED — first copy in the GX reference option",
        gx_pcr_reference.statement, state=gx_pcr_reference.rows()))
    graph.annotate(Highlight(
        "library", "Library quantification in the cited PRO-seq procedure",
        "Mahat et al. steps 144–146 describe quantifying an aliquot by Qubit or "
        "Bioanalyzer before submission. The selected Jurkat ChRO-seq allocation "
        "and analytical instrument remain open."))
    run_source = "NCBI RunInfo and ENA run descriptors for SRR7616133 and SRR7616134"
    sequencer = graph.input("jurkat_nextseq", "Illumina NextSeq 500",
                            MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("jurkat_submitted_library", "Jurkat library submitted for sequencing",
                              MaterialKind.LIBRARY, state=final.state, inferred=True)
    graph.react("submit_jurkat_library", "Submit the retained Jurkat library to the NextSeq 500",
                StepKind.GENERIC, ((final, InputRole.TEMPLATE), (sequencer, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((sequencer.id, "submit_jurkat_library", submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        library=product, acquired_roles=("Read 1",),
        primers=(sp.custom("Read 1", "Inferred VRA3-derived insert-adjacent contact", vra3_copy,
                           TRUSEQ_SOURCE, "The 3′ footprint follows the inferred library geometry."),),
        read_uses={"Read 1": "include"}, limitation=SEQUENCING_ENDING,
        deposited_reads=tuple(DepositedReadLayout(
            run, (("Read 1", JURKAT_SPOT_LENGTH),), f"https://www.ebi.ac.uk/ena/browser/view/{run}"
        ) for run in JURKAT_RUN_SAMPLES)))
    observed_read = Scene()
    observed_read.strand("Read 1 interval", (
        Segment("VRA5-derived bases observed in both Jurkat deposits", TRUSEQ_SMALL_RNA_RA3),
    ))
    graph.annotate(DetailView(
        "jurkat_submitted_library", "VRA5-derived read interval in both Jurkat deposits",
        "The complete VRA5-complementary interval occurs in 36,628 reads from SRR7616133 "
        "and 29,966 from SRR7616134 in the first 50,000 reads of each run. "
        "These observations leave the complete primer orders and index settings open.",
        state=observed_read, slot=AnnotationSlot.AFTER_WORKFLOW,
    ))
    graph.annotate(Highlight("hydrolyse", "ChRO and leChRO are different source branches",
                            "leChRO is length-extension ChRO: RNase cocktail replaces inhibitor during initial isolation and post-run-on hydrolysis is omitted. It is not a linear-amplification branch."))
    graph.annotate(Highlight("jurkat_submitted_library", "Sample-specific six-base molecule identifiers",
                            "The article says first six sequenced bases only for marked libraries. Original Supplementary Table 1 marks UMU94-13_leChr, GBM-88-04_Chr and PDX-88-04_P57 among others. Blank aggregate/subsample cells are not a universal oligo assignment.", slot=AnnotationSlot.SEQUENCING))
    targets = ["sample", "nun", "isolate", "sonication", "suspend", "engaged_polymerase", "run_on_ntps", "run_condition", "run_on", "stop_trizol", "recovery_carrier", "recover_rna", "hydrolysis_base", "hydrolyse", "first_wash_buffers", "first_wash_beads", "adapter3", "ligase3", "ligate3", "rpph", "decap", "pnk", "phosphorylate", "repair_trizol", "purify5", "adapter5", "ligase5", "ligate5", "rt_primer", "rtase", "reverse_transcribe", "pcr_forward", "pcr_reverse", "pcr_enzyme", "library_pcr", "library"]
    for prefix in ("first", "second", "third"):
        targets.extend(prefix + suffix for suffix in ("_beads", "_capture", "_trizol", "_release"))
    graph.declare_reviewed_scope(targets, source)
    return graph.require_publishable()
