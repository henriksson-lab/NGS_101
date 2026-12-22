"""Protocol-owned source, molecular workflow and reaction graph."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
import nextera as nx
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
from tagmentation import compact_gapped_duplex
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role

DEFINITION = SimpleNamespace(
    title='scTEM-seq',
    doi='10.1038/s41598-022-09765-x',
    citation='Hunt et al., Scientific Reports (2022)',
    summary='Bisulfite-converted single-cell DNA is amplified with indexed SINE Alu or LINE-1 primers while RNA from the same cell is processed in parallel.',
    endpoint='Paired reads span targeted transposable-element CpGs; internal and adapter indexes identify the cell library.',
    notes='01_sctem_seq.html',
)
# Published Table S1 oligos; Table S2 A1 selects i501_F + i701_R.
# This is an explicit second-generation Alu example, not the LINE-1 or first-generation route.
ALU_LEFT_ARM = "CTACACGACGCTCTTCCGATCT"
ALU_RIGHT_ARM = "CAGACGTGTGCTCTTCCGATCT"
ALU_FORWARD_SITE = "AAAAATATAAAAAATTAGTTGGG"
ALU_REVERSE_SITE = "CCCAAACTAAAATACAATAAC"
ALU_I501 = "TAGATCGC"
ALU_I701 = "TCGCCTTA"
ALU_A1_FORWARD = ALU_LEFT_ARM + ALU_I501 + ALU_FORWARD_SITE
ALU_A1_REVERSE = ALU_RIGHT_ARM + ALU_I701 + ALU_REVERSE_SITE

def alu_primer_parts(reverse=False):
    # Stagger is zero for these two printed A1 members. It is not a UMI.
    return [Segment("partial adapter", ALU_RIGHT_ARM if reverse else ALU_LEFT_ARM),
            Segment("internal well index", ALU_I701 if reverse else ALU_I501, "cbc", length_bp=8,
                    feature=feature("sctem_internal_right" if reverse else "sctem_internal_left",
                                    "cell_barcode", "unknown")),
            Segment("Alu binding region", ALU_REVERSE_SITE if reverse else ALU_FORWARD_SITE)]

def alu_amplicon_parts():
    # Polymerase installs the printed primer sequences at the successful candidate's ends.
    left = alu_primer_parts()
    right = complement_segments(alu_primer_parts(reverse=True))
    return [*left, role("bisulfite-converted Alu interval; variable genomic target"), *right]

PAYLOAD = tuple(alu_amplicon_parts())


def converted_alu_target():
    """Representative converted Alu strand at the primer sites (INFERRED).

    Methods: Alu primers were designed against an AluYa5 consensus after bisulphite
    conversion. The C-free forward binding region therefore has the sense of one
    converted strand; the C-rich reverse binding region anneals to that same strand,
    so only the reverse primer can initiate on the native converted template. The
    forward primer anneals to the first-cycle copy (converted strands are no longer
    complementary). Individual loci can differ from the consensus at these sites.
    """
    sc = Scene()
    sc.strand("converted Alu strand", [
        Segment("forward-primer site sense (AluYa5 design; INFERRED)", ALU_FORWARD_SITE, inferred=True),
        role("bisulfite-converted Alu interval; variable genomic target"),
        Segment("reverse-primer target (AluYa5 design; INFERRED)", revcomp(ALU_REVERSE_SITE), inferred=True),
    ], label="representative bisulfite-converted Alu strand (one of thousands of loci)")
    return sc


CONVERTED_ALU = converted_alu_target()

TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a>.'
SUMMARY = DEFINITION.summary
CAVEAT = ("The DNA diagram follows the published second-generation SINE Alu A1 example. "
          "Its internal eight-base well indexes are separate from the outer NEBNext pool indexes. "
          "The RNA library follows the cited on-bead Smart-seq2 and compatible Nextera XT chemistry. "
          "Study-specific outer index members, exact genomic targets and acquisition lengths remain open.")
NEB_SOURCE = ("Hunt et al. Library preparation and Supplementary Figure S2C; NEB E7780 "
              "v3.0 June 2024 family tables as a named-kit compatibility reference")
RNA_SOURCE = ("Hunt et al. Library preparation; cited Macaulay G&T-seq Online Methods and "
              "Angermueller et al. 2016, Online Methods")
XT_SOURCE = ("Cited Angermueller et al. 2016, Online Methods; Illumina Nextera XT "
             "guide 15031942 v07 and Illumina Nextera adapter family orders")


def index_order(name, flow_cell, footprint, pool):
    return Construct([
        Segment(name + " flow-cell arm", flow_cell, name.lower(), inferred=True),
        Segment(name + " pool index", "N" * 8, "cbc", placeholder=True, inferred=True,
                feature=feature(pool + "_" + name.lower(), "sample_index", "unknown")),
        Segment(name + " primer contact arm", footprint, inferred=True),
    ], name=name + " indexed primer family")


DNA_P5 = index_order("P5", P5, TRUSEQ_READ1, "sctem_miseq")
DNA_P7 = index_order("P7", P7, TRUSEQ_READ2, "sctem_miseq")
RNA_P5 = index_order("P5", P5, nx.S5, "sctem_nextseq")
RNA_P7 = index_order("P7", P7, nx.S7, "sctem_nextseq")
FINAL_LIBRARY = Construct([*DNA_P5, *PAYLOAD[1:-1], *complement_segments(list(DNA_P7))],
                          name="Compatible indexed scTEM SINE Alu A1 library")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
RNA_SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["I2"], sp.NEXTERA["R2"])

CAPTURE_HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
ISPCR = "AAGCAGTGGTATCAACGCAGAGT"
TSO_BODY = CAPTURE_HANDLE
TRANSCRIPT = Segment("Endogenous transcript cDNA", "N" * 34, placeholder=True)


def rna_rt_parts():
    return [Segment("G&T capture and RT handle", CAPTURE_HANDLE, inferred=True),
            Segment("dT30", "T" * 30, inferred=True), Segment("VN anchor", "VN", placeholder=True)]


def rna_library_fragment():
    left = Segment("Left nine-base stagger", "N" * nx.TAGMENTATION_GAP, placeholder=True, inferred=True)
    right = Segment("Right nine-base stagger", "N" * nx.TAGMENTATION_GAP, placeholder=True, inferred=True)
    s5 = [RNA_P5.segments[-1], Segment("Mosaic end", nx.ME, "r2", inferred=True)]
    s7 = [RNA_P7.segments[-1], Segment("Mosaic end", nx.ME, "r2", inferred=True)]
    tagged = Scene()
    tagged.strand("top", [*s5, left, TRANSCRIPT], label="S5-transferred strand")
    tagged.anneal("bottom", [*s7, *complement_segments([TRANSCRIPT, right])], to="top",
                  pair=(TRANSCRIPT.name + "'", TRANSCRIPT.name), label="S7-transferred strand")
    tagged.anneal("left short adapter", [Segment("ME complement", nx.ME_RC)], to="top",
                  pair=("ME complement", "Mosaic end"))
    tagged.anneal("right short adapter", [Segment("ME complement", nx.ME_RC)], to="bottom",
                  pair=("ME complement", "Mosaic end"), above=True)
    compact_gapped_duplex(tagged, top="top", bottom="bottom", left_short="left short adapter",
                         right_short="right short adapter", gap_nt=nx.TAGMENTATION_GAP)
    filled = Scene.duplex([*s5, left, TRANSCRIPT, right, *complement_segments(s7)],
                          label="Gap-filled compatible Nextera XT transcript fragment")
    library = Construct([*RNA_P5, *filled.strands["top"].segs[1:],
                         *complement_segments(list(RNA_P7)[:-1])],
                        name="Compatible indexed Nextera XT transcript library")
    return tagged, filled, library


def oligos():
    return ("Second-generation SINE Alu A1 example forward, 5′-" + ALU_A1_FORWARD + "-3′",
            "Second-generation SINE Alu A1 example reverse, 5′-" + ALU_A1_REVERSE + "-3′",'Sine.Alu_F — 5′-CTACACGACGCTCTTCCGATCTAAAAATATAAAAAATTAGTTGGG-3′',
            'Sine.Alu_R — 5′-CAGACGTGTGCTCTTCCGATCTNNNNNNNNCCCAAACTAAAATACAATAAC-3′',
            'LINE.L1_F — 5′-CTACACGACGCTCTTCCGATCTTTTTGAGTTAGGTGTGGGATATA-3′',
            'LINE.L1_R — 5′-TGCTGAACCGCTCTTCCGATCTNNNNNNNNAAAATCAAAAAATTCCCTTTC-3′')


def sorted_cell_population():
    """Independent DNA and RNA populations share a cell, not a covalent strand."""
    sc=Scene()
    sc.strand("genomic DNA population",[role("genomic DNA")],label="one sorted cell: genomic DNA")
    sc.strand("mRNA population",[role("mRNA")],label="one sorted cell: mRNA")
    return sc


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    final = FINAL_LIBRARY
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    cell = graph.input(
        "cell", "one sorted cell containing genomic DNA and mRNA",
        MaterialKind.BIOLOGICAL,
        state=sorted_cell_population(),
        primary=True)
    dna = graph.product("dna_branch", "single-cell genomic DNA branch",
                        MaterialKind.MOLECULAR, state=Construct([role("single-cell genomic DNA")], name="DNA branch"))
    rt_primer = graph.input("rna_rt_primer", "G&T biotin-TEG oligo(dT)30VN capture and RT primer",
                            MaterialKind.OLIGO, state=Construct(rna_rt_parts()), source=RNA_SOURCE, inferred=True)
    capture_beads = graph.input("rna_gt_capture_beads", "G&T streptavidin mRNA capture beads",
                                MaterialKind.SELECTION, source=RNA_SOURCE, inferred=True)
    bound_rna = Scene()
    bound_rna.strand("mRNA", [role("Endogenous transcript RNA"), Segment("poly(A)", "A" * 30)],
                     label="Polyadenylated RNA retained on the beads")
    bound_rna.anneal("bead oligo", rna_rt_parts(), to="mRNA", pair=("dT30", "poly(A)"),
                    unpaired=("VN anchor",), label="G&T capture and RT oligo", mod5="biotin")
    rna = graph.product("rna_branch", "Matched bead-bound mRNA branch",
                        MaterialKind.MOLECULAR, state=bound_rna, inferred=True)
    graph.react("separate_modalities", "Separate genomic DNA from bead-bound mRNA",
                StepKind.SPLIT, ((cell, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                                 (capture_beads, InputRole.SELECTION)), (dna, rna),
                changes_molecule=False, source=RNA_SOURCE)
    graph.declare_reviewed_scope((capture_beads.id,), RNA_SOURCE)
    bisulfite = graph.input("bisulfite", "EZ-96 DNA Methylation-Direct MagPrep Kit D5054, half manufacturer volumes",
                            MaterialKind.CONDITION)
    pcr_source = "Hunt et al., published scTEM-seq Methods, PMC8986802 line 126"
    converted = graph.product(
        "converted_dna", "bisulfite-converted transposable-element templates in the MagBead well",
        MaterialKind.MOLECULAR,
        state=CONVERTED_ALU, inferred=True,
        chemical_state={"well support": "MagBeads retained through PCR"}, source=pcr_source)
    graph.react("bisulfite_conversion", "Bisulfite-convert genomic DNA",
                StepKind.CHEMICAL_CONVERSION,
                ((dna, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)),
                (converted,))
    te_forward = graph.input("te_forward", "Sine.Alu_i501_F, selected Table S2 A1 example",
                             MaterialKind.OLIGO, state=Construct(alu_primer_parts()))
    te_reverse = graph.input("te_reverse", "Sine.Alu_i701_R, selected Table S2 A1 example",
                             MaterialKind.OLIGO, state=Construct(alu_primer_parts(reverse=True)))
    te_mix = graph.input("te_polymerase", "KAPA HiFi HotStart Uracil+ ReadyMix",
                         MaterialKind.MOLECULAR, source=pcr_source)
    te_polymerase = graph.product("te_enzyme", "Polymerase activity in the supplied ReadyMix",
                                  MaterialKind.CATALYST)
    te_mix_other = graph.product("te_mix_other", "Other components of the same ReadyMix",
                                 MaterialKind.MOLECULAR)
    graph.react("te_mix_inventory", "Identify contributions in the supplied ReadyMix",
                StepKind.GENERIC, ((te_mix, InputRole.TEMPLATE),),
                (te_polymerase, te_mix_other), changes_molecule=False, source=pcr_source)
    te_cycling = graph.input("te_cycling", "Published 35-cycle TE amplification programme",
                             MaterialKind.CONDITION, source=pcr_source)
    graph.declare_reviewed_scope(("te_mix_inventory", te_cycling.id), pcr_source)
    amplicons = graph.product("te_amplicons", "scTEM partial-adapter TE amplicons",
                              MaterialKind.MOLECULAR, state=Construct(PAYLOAD, name="Alu A1 partial-adapter PCR candidate"))
    graph.react("te_pcr", "Amplify converted Alu directly in the MagBead well (selected A1 pair, 35 cycles)",
                StepKind.PCR,
                ((converted, InputRole.TEMPLATE), (te_forward, InputRole.STRUCTURAL),
                 (te_reverse, InputRole.STRUCTURAL), (te_polymerase, InputRole.CATALYST),
                 (te_mix_other, InputRole.STRUCTURAL), (te_cycling, InputRole.CONDITION)),
                (amplicons,), source=pcr_source, geometry=StrandPCRGeometry(
                    CONVERTED_ALU,
                    (PCRStrandContact("converted Alu strand", te_reverse.id, te_reverse.state,
                                      len(ALU_REVERSE_SITE)),),
                    statement="INFERRED — the A1 reverse primer's Alu region initiates on the converted "
                              "strand whose sequence the AluYa5-designed primers imply; the forward primer "
                              "anneals only to that first-cycle copy. Converted DNA stays on MagBeads in "
                              "the PCR well, and individual Alu loci can mismatch the consensus sites."))
    cleanup = graph.input("ampure_cleanup", "1.2× AMPure XP", MaterialKind.SELECTION)
    clean_amplicons = graph.product("clean_amplicons", "Purified TE amplicons from one well", MaterialKind.MOLECULAR, state=amplicons.state)
    wash = graph.product("ampure_wash", "AMPure supernatant and wash fraction", MaterialKind.WASTE)
    graph.react("purify_pool", "Purify TE amplicons (1.2× AMPure)", StepKind.CLEANUP,
                ((amplicons, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)), (clean_amplicons, wash), changes_molecule=False)
    graph.discard(wash, "physical AMPure purification fraction")
    qubit = graph.product("qubit_sample", "Qubit dsDNA HS quantification sample", MaterialKind.QC)
    well_stock = graph.product("quantified_well_stock", "Purified well stock retained after quantification",
                               MaterialKind.MOLECULAR, state=amplicons.state)
    graph.react("allocate_qubit", "Reserve material for Qubit quantification", StepKind.SPLIT,
                ((clean_amplicons, InputRole.TEMPLATE),), (qubit, well_stock), changes_molecule=False)
    quant_source = "Hunt et al. 2022, published Library preparation"
    qubit_assay = graph.input("qubit_assay", "Qubit dsDNA HS assay",
                             MaterialKind.CONDITION, source=quant_source)
    measured = graph.product("qubit_measured_sample", "Measured analytical amplicon aliquot",
                             MaterialKind.QC)
    concentration = graph.product("qubit_well_concentration", "Measured well concentration for normalization",
                                  MaterialKind.CONDITION)
    graph.react("quantify_amplicons", "Measure the withdrawn amplicon sample by Qubit",
                StepKind.GENERIC, ((qubit, InputRole.TEMPLATE), (qubit_assay, InputRole.CONDITION)),
                (measured, concentration), changes_molecule=False, source=quant_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical sample."))
    graph.declare_reviewed_scope((qubit_assay.id, "quantify_amplicons", concentration.id), quant_source)
    peer_wells = graph.input("peer_well_amplicons", "Other purified, quantified TE well stocks",
                             MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_amplicons", "Normalized pool of purified well amplicons",
                           MaterialKind.MOLECULAR, state=amplicons.state)
    graph.react("pool_well_amplicons", "Normalize and pool the well amplicons", StepKind.POOL,
                ((well_stock, InputRole.TEMPLATE), (peer_wells, InputRole.TEMPLATE),
                 (concentration, InputRole.CONDITION)),
                (pooled,), changes_molecule=False)
    index_primers = graph.input("nebnext_indexes", "NEBNext E7780S P5 family", MaterialKind.OLIGO,
                                state=DNA_P5, source=NEB_SOURCE, inferred=True)
    index_reverse = graph.input("nebnext_reverse", "NEBNext E7780S P7 family", MaterialKind.OLIGO,
                                 state=DNA_P7, source=NEB_SOURCE, inferred=True)
    index_polymerase = graph.input("index_polymerase", "KAPA HiFi HotStart polymerase", MaterialKind.CATALYST)
    dna_library = graph.product("dna_library", "dual-indexed scTEM TE library", MaterialKind.LIBRARY, state=final)
    graph.react("index_pcr", "Add adapters and dual indexes to pooled TE amplicons (5 cycles)", StepKind.PCR,
                ((pooled, InputRole.TEMPLATE), (index_primers, InputRole.STRUCTURAL), (index_reverse, InputRole.STRUCTURAL), (index_polymerase, InputRole.CATALYST)),
                (dna_library,), geometry=PCRGeometry.exact(
                    pooled.state,
                    PCRPrimer("E7780 i5 primer family", DNA_P5.top(), len(ALU_LEFT_ARM), inferred=True),
                    PCRPrimer("E7780 i7 primer family", DNA_P7.top(), len(ALU_RIGHT_ARM), inferred=True),
                    statement="The documented E7780 family arms have inward terminal matches on the selected A1 duplex. "
                              "Figure S2C places both pool indexes outside the well indexes."),
                source=NEB_SOURCE)
    postbeads = graph.input("post_index_beads", "0.9X AMPure XP", MaterialKind.SELECTION)
    purified_library = graph.product("dna_purified_library", "purified dual-indexed Alu A1 candidate library", MaterialKind.LIBRARY, state=final)
    postwaste = graph.product("post_index_waste", "post-index-PCR supernatant and washes", MaterialKind.WASTE)
    graph.react("post_index_cleanup", "Purify indexed TE libraries (0.9× AMPure)", StepKind.CLEANUP,
                ((dna_library, InputRole.TEMPLATE), (postbeads, InputRole.SELECTION)), (purified_library, postwaste), changes_molecule=False)
    graph.discard(postwaste, "removed during source-stated 0.9X AMPure cleanup")
    peer_libraries = graph.input("peer_indexed_pools", "Other purified, dual-indexed TE pools",
                                 MaterialKind.LIBRARY)
    te_pool = graph.product("dna_combined_te_pools", "Combined normalized TE sequencing pool",
                                    MaterialKind.LIBRARY, state=final)
    graph.react("combine_indexed_pools", "Normalize and combine indexed pools for sequencing",
                StepKind.POOL,
                ((purified_library, InputRole.TEMPLATE), (peer_libraries, InputRole.TEMPLATE)),
                (te_pool,), changes_molecule=False)
    acquisition_source = "Hunt et al. published scTEM-seq, PMC8986802 Sequencing lines 132–134"
    dna_phix = graph.input("dna_phix", "PhiX sequencing control for the TE pool",
                           MaterialKind.LIBRARY, source=acquisition_source)
    miseq_conditions = graph.input("dna_miseq_loading", "MiSeq loading concentration 8–10 pM",
                                    MaterialKind.CONDITION, source=acquisition_source)
    sequencing_pool = graph.product("dna_sequencing_pool", "Combined TE library with separate PhiX at loading",
                                    MaterialKind.LIBRARY, state=te_pool.state)
    graph.react("dna_add_phix", "Combine the indexed TE pool with 1% PhiX for MiSeq loading",
                StepKind.POOL, ((te_pool, InputRole.TEMPLATE), (dna_phix, InputRole.TEMPLATE),
                                (miseq_conditions, InputRole.CONDITION)), (sequencing_pool,),
                changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((dna_phix.id, miseq_conditions.id, "dna_add_phix"), acquisition_source)
    graph.sequence(sequencing_pool, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=sp.ROLES,
        read_uses={"Read 1": "extract_then_include", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "demultiplex", "Read 2": "extract_then_include"},
        limitation="The Methods report paired MiSeq reads and initial demultiplexing by "
                   "the primary Illumina indexes, followed by demultiplexing with the "
                   "two internal eight-base well indexes. Acquired cycle counts, "
                   "the study-selected NEBNext index members remain open."))
    rna_source = RNA_SOURCE
    rt_enzyme = graph.input("rna_rt_enzyme", "Smart-seq2 reverse transcriptase contribution",
                            MaterialKind.CATALYST, source=rna_source, inferred=True)
    first_parts = [*rna_rt_parts(), TRANSCRIPT, Segment("Compatible untemplated bases", "CCC", inferred=True)]
    first_strand = Scene()
    first_strand.strand("cDNA", first_parts, label="Inferred on-bead first strand", mod5="biotin")
    first_strand.strand("parent RNA", [role("Original RNA retained in the reaction")])
    copied = graph.product("rna_first_cdna", "Matched first-strand cDNA reaction",
                           MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    graph.react("rna_reverse_transcription", "Copy matched RNA from the retained bead oligo",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (rna, InputRole.SELF_PRIMER),
                 (rt_enzyme, InputRole.CATALYST)), (copied,), source=rna_source)
    tso = graph.input("rna_tso", "G&T TSO with 3′ rGrG+G terminus",
                      MaterialKind.OLIGO, state=Construct([Segment("TSO", TSO_BODY + "GGG")]),
                      source=rna_source, inferred=True)
    switched_parts = [*first_parts, Segment("Copied G&T TSO body", revcomp(TSO_BODY), inferred=True)]
    switched_state = Scene()
    switched_state.strand("cDNA", switched_parts, label="Inferred switched matched cDNA", mod5="biotin")
    switched_state.strand("parent RNA", list(first_strand.strands["parent RNA"].segs))
    switched = graph.product("rna_switched_cdna", "Matched template-switched cDNA",
                             MaterialKind.MOLECULAR, state=switched_state, inferred=True)
    graph.react("rna_template_switch", "Copy the template-switch handle during RT",
                StepKind.TEMPLATE_SWITCHING,
                ((copied, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST)), (switched,), source=rna_source)
    ispcr = Construct([Segment("ISPCR", ISPCR)], name="G&T ISPCR family")
    amp = graph.input("rna_cdna_primer", "G&T ISPCR", MaterialKind.OLIGO,
                      state=ispcr, source=rna_source, inferred=True)
    polymerase = graph.input("rna_cdna_polymerase", "Smart-seq2 cDNA amplification polymerase",
                             MaterialKind.CATALYST, source=rna_source, inferred=True)
    preamp_geometry = StrandPCRGeometry(
        switched.state, (PCRStrandContact("cDNA", amp.id, ispcr, len(ISPCR)),), symmetric_species=True,
        statement="The source G&T ISPCR order can initialize amplification on the copied TSO site.",
    )
    launch, = preamp_geometry.bindings()
    wta = PrimerExtension(launch.product(), ispcr, len(ISPCR),
                          "Reciprocal copy of the G&T capture handle").product()
    amplified_state = Scene.duplex(list(wta), label="Compatible G&T cDNA preamplification duplex")
    rna_cdna = graph.product("rna_cdna", "Matched amplified single-cell cDNA",
                             MaterialKind.MOLECULAR, state=amplified_state, inferred=True)
    graph.react("rna_preparation", "Amplify matched Smart-seq2 cDNA with ISPCR",
                StepKind.PCR, ((switched, InputRole.TEMPLATE), (amp, InputRole.STRUCTURAL),
                               (polymerase, InputRole.CATALYST)), (rna_cdna,),
                source=rna_source, geometry=preamp_geometry)
    cdna_beads = graph.input("rna_cdna_beads", "G&T-seq reference AMPure cleanup",
                             MaterialKind.SELECTION, source=rna_source, inferred=True)
    purified_cdna = graph.product("rna_purified_cdna", "Purified matched cDNA for library preparation",
                                  MaterialKind.MOLECULAR, state=rna_cdna.state, inferred=True)
    excluded_cdna = graph.product("rna_cdna_cleanup_waste", "Excluded cDNA cleanup fraction",
                                  MaterialKind.WASTE)
    graph.react("rna_cdna_cleanup", "INFERRED — recover the amplified cDNA",
                StepKind.CLEANUP, ((rna_cdna, InputRole.TEMPLATE), (cdna_beads, InputRole.SELECTION)),
                (purified_cdna, excluded_cdna), changes_molecule=False, source=rna_source)
    graph.discard(excluded_cdna, "Excluded by the reference AMPure cleanup.")
    tagged, filled, rna_final = rna_library_fragment()
    xt_source = XT_SOURCE
    transposase = graph.input("rna_xt_transposase", "Nextera XT Amplicon Tagment Mix",
                              MaterialKind.CATALYST, inferred=True, source=xt_source)
    tags = graph.input("rna_xt_tags", "Compatible S5/S7 transposome arms",
                       MaterialKind.ADAPTER, inferred=True, source=xt_source)
    tagged_cdna = graph.product("rna_tagged_cdna", "Compatible S5/S7-tagged cDNA fragment",
                                MaterialKind.MOLECULAR, inferred=True, state=tagged)
    graph.react("rna_xt_tagment", "INFERRED — fragment and tag matched cDNA",
                StepKind.TAGMENTATION, ((purified_cdna, InputRole.TEMPLATE),
                                       (transposase, InputRole.CATALYST), (tags, InputRole.STRUCTURAL)),
                (tagged_cdna,), source=xt_source)
    neutralizer = graph.input("rna_xt_neutralizer", "Nextera XT Neutralize Tagment Buffer",
                              MaterialKind.CONDITION, inferred=True, source=xt_source)
    neutralized = graph.product("rna_xt_neutralized", "Reference fragments after tagmentation stop",
                                 MaterialKind.MOLECULAR, state=tagged, inferred=True)
    graph.react("rna_xt_stop", "INFERRED — stop tagmentation before library PCR",
                StepKind.QUENCHING, ((tagged_cdna, InputRole.TEMPLATE),
                                      (neutralizer, InputRole.CONDITION)),
                (neutralized,), changes_molecule=False, source=xt_source)
    i5 = graph.input("rna_xt_i5", "Nextera XT i5 primer family", state=RNA_P5,
                     kind=MaterialKind.OLIGO, inferred=True, source=xt_source)
    i7 = graph.input("rna_xt_i7", "Nextera XT i7 primer family", state=RNA_P7,
                     kind=MaterialKind.OLIGO, inferred=True, source=xt_source)
    index_mix = graph.input("rna_xt_index_mix", "Nextera PCR Master Mix",
                            MaterialKind.CATALYST, inferred=True, source=xt_source)
    extended = graph.product("rna_xt_filled", "Gap-filled transcript fragment", MaterialKind.MOLECULAR,
                             state=filled, inferred=True)
    carried = tuple(graph.product(part.id + "_carried", part.label, part.kind, state=part.state)
                    for part in (i5, i7, index_mix))
    graph.react("rna_xt_fill", "INFERRED — copy the staggered ends during the initial PCR hold",
                StepKind.EXTENSION, ((neutralized, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                                     (i7, InputRole.STRUCTURAL), (index_mix, InputRole.CATALYST)),
                (extended, *carried), source=xt_source)
    left, right, mix = carried
    indexed_rna = graph.product("rna_xt_indexed", "Compatible indexed transcriptome duplex",
                                MaterialKind.MOLECULAR, state=rna_final, inferred=True)
    graph.react("rna_xt_index", "INFERRED — amplify and index the tagged cDNA",
                StepKind.PCR, ((extended, InputRole.TEMPLATE), (left, InputRole.STRUCTURAL),
                               (right, InputRole.STRUCTURAL), (mix, InputRole.CATALYST)),
                (indexed_rna,), source=xt_source, geometry=StrandPCRGeometry(filled, (
                    PCRStrandContact("bottom", left.id, RNA_P5, len(nx.S5)),
                    PCRStrandContact("top", right.id, RNA_P7, len(nx.S7)),
                ), "Compatible inward Nextera XT contacts on the filled S5/S7 fragment."))
    rna_cleanup = graph.input("rna_xt_cleanup", "Reference Nextera XT post-PCR cleanup",
                          MaterialKind.SELECTION, inferred=True, source=xt_source)
    rna_library = graph.product("rna_library", "Matched transcriptome library",
                                MaterialKind.LIBRARY, state=rna_final)
    excluded = graph.product("rna_xt_cleanup_waste", "Reference non-retained cleanup fraction",
                             MaterialKind.WASTE, inferred=True)
    graph.react("rna_library_construction", "INFERRED — recover the indexed transcriptome library",
                StepKind.CLEANUP, ((indexed_rna, InputRole.TEMPLATE), (rna_cleanup, InputRole.SELECTION)),
                (rna_library, excluded), changes_molecule=False, source=xt_source)
    graph.discard(excluded, "Excluded in the reference cleanup. Study recovery remains open.")
    graph.declare_reviewed_scope((transposase.id, tags.id, "rna_xt_tagment",
                                  neutralizer.id, "rna_xt_stop", i5.id, i7.id, index_mix.id, "rna_xt_fill", extended.id,
                                  "rna_xt_index", rna_cleanup.id, "rna_library_construction"), xt_source)
    phix = graph.input("rna_phix", "PhiX sequencing control for the RNA library", MaterialKind.LIBRARY)
    nextseq_conditions = graph.input("rna_nextseq_loading", "NextSeq loading concentration 1.5 pM",
                                     MaterialKind.CONDITION, source=acquisition_source)
    rna_pool = graph.product("rna_sequencing_pool", "Matched RNA sequencing preparation with separate PhiX",
                             MaterialKind.LIBRARY, state=rna_library.state)
    graph.react("rna_add_phix", "Combine the matched RNA library with 1% PhiX for NextSeq loading",
                StepKind.POOL, ((rna_library, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE),
                                (nextseq_conditions, InputRole.CONDITION)),
                (rna_pool,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((nextseq_conditions.id,), acquisition_source)
    graph.sequence(rna_pool, SequencingPlan(library=rna_final, primers=RNA_SEQ_PRIMERS,
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation="Published Methods report paired-end processing on NextSeq. The insert read "
                   "cycle counts and index acquisition remain open. The drawn contacts follow a compatible Nextera XT duplex."))
    graph.declare_reviewed_scope((rt_primer.id, rt_enzyme.id, "rna_reverse_transcription",
                                  tso.id, "rna_template_switch", amp.id, polymerase.id,
                                  "rna_preparation", cdna_beads.id, "rna_cdna_cleanup"), rna_source)
    reviewed = ["cell", "separate_modalities", "bisulfite", "bisulfite_conversion",
                "te_forward", "te_reverse", "te_polymerase", "te_pcr", "dna_library",
                "ampure_cleanup", "purify_pool", "allocate_qubit", "peer_well_amplicons", "pool_well_amplicons", "nebnext_indexes", "nebnext_reverse", "index_polymerase", "index_pcr",
                "post_index_beads", "post_index_cleanup", "dna_purified_library", "peer_indexed_pools", "combine_indexed_pools", "dna_sequencing_pool", "rna_library",
                "rna_phix", "rna_add_phix", "rna_sequencing_pool"]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
