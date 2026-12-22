"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from types import SimpleNamespace
from protocol_model import molecule, role
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, Terminal, SequencingPlan
from chemdraw import Segment, Scene, complement_segments, feature, oligo
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, revcomp
from protocol_graph import Highlight, InputRole, SourceClaim, SourceDiscrepancy
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import StepKind

DEFINITION = SimpleNamespace(
    caveat=("Figure S1A and Methods S1 step 10 support the ATAC cell-barcode and index layout. "
            "The 10x CG000168 Rev A guide supports the ATAC library continuation. "
            "The cited CG000209 Rev D original remains open. The SBO RPIX index is six bases "
            "within an eight-cycle mixed-run Index 1 read. The Methods name no SBO Index 1 or "
            "Read 2 primer; the page draws the TruSeq Small RNA contacts formed by the RPIX arm as inferred. Table S1 lists the 18-base sample barcodes represented here "
            "as a variable interval."),
    title='SNuBar-ATAC — oligo sample multiplexing for scATAC',
    doi='10.1016/j.molcel.2021.09.026',
    source_label='Wang et al., Molecular Cell (2021)',
    summary='An Illumina TDE1 transposome tags each sample, then a sample-barcode oligo anneals to its universal tail before nuclei are pooled for 10x scATAC.',
    sequencing='After 10x GEM cleanup, separate ATAC and SBO barcode templates are PCR-amplified and the two libraries are mixed for sequencing. ATAC reads report genomic accessibility and a cell barcode; the SBO branch reports sample barcode and UMI.',
)


# Sequences printed in the original STAR Methods (PMC8611914 JATS lines 187 and 193;
# key-resources table lines 769-777; published STAR Methods, Document S2 lines
# 1672-1697) and in Methods S1 step 7(2) / Table S1 (Document S1).
SBO_HANDLE = "CCTTGGCACCCGAGAATTCCA"
# Table S1 caption: 19-bp universal sequence then the 14-bp complementary sequence of
# the transposome universal tail (CST).  The spiked I5 index primer prints both.
SBO_UNIVERSAL = "CTACTCTGCGTTGATACCA"
SBO_CST = "GACGCTGCCGACGA"
SBO_TAIL = SBO_UNIVERSAL + SBO_CST
RPIX_PRIMER = "CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
RPIX_P7_ARM = il.P7  # Printed RPIX primer P7 arm, STAR Methods.
# RPIX bases between the index and SBO_HANDLE, derived from the printed primer.
RPIX_INNER_ARM = RPIX_PRIMER[len(RPIX_P7_ARM) + 6:-len(SBO_HANDLE)]
if RPIX_PRIMER != RPIX_P7_ARM + "N" * 6 + RPIX_INNER_ARM + SBO_HANDLE:
    raise AssertionError("printed RPIX primer no longer splits into P7 arm, N6, arm and handle")
P5_ADAPTOR = il.P5  # Printed P5 Adaptor, Methods S1 step 7(2).
SBO_READ1_PRIMER = "TCGTCGGCAGCGTCTGGTATCAACGCAGAGTAG"
SBO_I5_INDEX_PRIMER = "CTACTCTGCGTTGATACCAGACGCTGCCGACGA"
_SRC = ("Wang et al. 2021 STAR Methods (PMC8611914 JATS line 193; key resources line 775-777; "
        "published Document S2 lines 1697-1698); Methods S1 step 10")
_SMALL_RNA_SRC = ("INFERRED standard-primer contact: Illumina TruSeq Small RNA arm (Illumina Adapter "
                  "Sequences #1000000002694); 10x CG000477 Rev E p. 72 reads Small RNA Read 2 libraries "
                  "on NextSeq 500/550 without custom primers. Wang et al. name no SBO Index 1 or Read 2 primer.")
if RPIX_INNER_ARM + SBO_HANDLE != il.TRUSEQ_SMALL_RNA_PCR_ARM:
    raise AssertionError("printed RPIX arm no longer equals the TruSeq Small RNA PCR arm")
if revcomp(SBO_TAIL) != SBO_READ1_PRIMER or SBO_I5_INDEX_PRIMER != SBO_TAIL:
    raise AssertionError("printed SBO tail and spiked sequencing primers no longer interlock")
if revcomp(SBO_CST) != nx.S5:
    raise AssertionError("Table S1 CST no longer complements the Nextera S5 tail")


def _cell_barcode():
    return Segment("10x cell barcode", "N" * 16, "cbc", placeholder=True, length_bp=16,
                   feature=feature("snubar_cell", "cell_barcode", "unknown"),
                   note="16 bp, read as Index 2 (STAR Methods line 205). Junctions as in the "
                        "authors' Figure S1A cell-barcode primer "
                        "AATGATACGGCGACCACCGAGATCTACAC-N16-TCGTCGGCAGCGTC. "
                        "The inspected CG000168 Rev A guide supports the workflow. "
                        "CG000209 Rev D and the actual barcode member remain open.")


def atac_library():
    """ATAC branch: 10x cell barcode in the i5 position, single Chromium i7 sample index."""
    lib = Construct([
        Segment("P5", il.P5, "p5"),
        _cell_barcode(),
        Segment("S5", nx.S5, "s5"),
        Segment("left mosaic end", nx.ME, "me"),
        Segment("accessible DNA", "X" * 28, placeholder=True),
        Segment("right mosaic end reverse complement", nx.ME_RC, "me"),
        Segment("S7 reverse complement", nx.S7_RC, "s7"),
        Segment("Chromium i7 sample index (Set A)", "I" * 8, "cbc", placeholder=True,
                length_bp=8,
                feature=feature("snubar_atac_i7", "sample_index", "unknown"),
                note="8 bp: Figure S1A ATAC library primer and final library (-I8-), "
                     "Methods S1 step 10 (Index 1: 8bp)."),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="SNuBar-ATAC accessible-DNA library")
    primers = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["I2"], sp.NEXTERA["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("; ".join(problems))
    return lib, primers


def sbo_library():
    """SBO barcode branch, assembled from the printed SBO, RPIX and P5 oligos."""
    lib = Construct([
        Segment("P5 adaptor", P5_ADAPTOR, "p5"),
        _cell_barcode(),
        Segment("CST complement (custom Read 1 site, part 1)", revcomp(SBO_CST), "r1"),
        Segment("universal sequence complement (custom Read 1 site, part 2)",
                revcomp(SBO_UNIVERSAL), "r1"),
        Segment("sample barcode", "N" * 18, "cbc", placeholder=True, length_bp=18,
                feature=feature("snubar_sample", "sample_index", "unknown")),
        Segment("UMI", "N" * 8, "umi", placeholder=True, length_bp=8,
                feature=feature("snubar_umi", "umi", "random")),
        Segment("PCR handle complement", revcomp(SBO_HANDLE), "r2"),
        Segment("RPIX inner arm complement", revcomp(RPIX_INNER_ARM), "r2"),
        Segment("RPIX i7 index", "I" * 6, "cbc", placeholder=True, length_bp=6,
                feature=feature("snubar_pcr_index", "sample_index", "unknown")),
        Segment("P7 reverse complement", revcomp(RPIX_P7_ARM), "p7"),
    ], name="SNuBar-ATAC SBO barcode library")
    primers = (
        sp.custom("Read 1", "SNuBar custom Read 1", SBO_READ1_PRIMER, _SRC,
                  "Spiked into the NextSeq run; reads the 18-bp sample barcode then 8-bp UMI."),
        sp.custom("Index 2 (i5)", "SNuBar I5 index primer", SBO_I5_INDEX_PRIMER, _SRC,
                  "Spiked into the NextSeq run; reads the 16-bp cell barcode."),
        sp.custom("Index 1 (i7)", "Candidate Small RNA index contact",
                  revcomp(il.TRUSEQ_SMALL_RNA_PCR_ARM), _SMALL_RNA_SRC,
                  "INFERRED: not named by the study. The RPIX arm completes the TruSeq Small RNA "
                  "index-read site; six index cycles, then two P7 bases."),
        sp.custom("Read 2", "Candidate Small RNA Read 2 contact", il.TRUSEQ_SMALL_RNA_PCR_ARM,
                  _SMALL_RNA_SRC,
                  "INFERRED: not named by the study; reads the UMI, then the sample barcode."),
    )
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("; ".join(problems))
    return lib, primers


def snubar_oligos():
    """Published ATAC-only SBO family and barcode-library primers (STAR Methods)."""
    return (
        oligo("SNuBar-ATAC SBO family", [
            Segment("PCR handle", SBO_HANDLE),
            Segment("UMI", "N" * 8, "umi", placeholder=True, length_bp=8,
                    feature=feature("snubar_umi", "umi", "random")),
            Segment("sample barcode", "N" * 18, "cbc", placeholder=True, length_bp=18,
                    feature=feature("snubar_sample", "sample_index", "unknown")),
            Segment("universal sequence", SBO_UNIVERSAL),
            Segment("CST", SBO_CST),
        ]),
        oligo("TruSeq RPIX barcode-library primer", [
            Segment("P7 and index-primer arm", RPIX_P7_ARM),
            Segment("sample index", "N" * 6, "cbc", placeholder=True, length_bp=6,
                    feature=feature("snubar_pcr_index", "sample_index", "unknown")),
            Segment("barcode-library arm", RPIX_INNER_ARM + SBO_HANDLE),
        ]),
        oligo("P5 barcode-library primer", [
            Segment("P5 primer", P5_ADAPTOR),
        ]),
    )


# Each branch owns its source-stated endpoint, primers and acquired cycle counts.
READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8, "Index 2 (i5)": 16, "Read 2": 50}
ATAC_FORWARD = il.P5[:22]  # Figure S1A, ATAC library primer (AATG...GAGA).
ATAC_REVERSE = il.P7 + "N" * 8 + nx.S7  # Figure S1A, Set A i7 primer family.
SOURCE_OLIGO_EXCEPTIONS = {
    "atac_reverse": "Figure S1A prints P7-I8-S7 rather than eight literal N bases. The local source test checks the original I8 family and both flanking arms; individual Set A index choices remain unassigned.",
}
ATAC_FINAL, ATAC_SEQ_PRIMERS = atac_library()
SPEC = SimpleNamespace(
    TITLE=DEFINITION.title, NOTES="01_snubar_atac.html",
    SOURCE='<a href="https://doi.org/10.1016/j.molcel.2021.09.026">Wang et al. 2021</a>; Figure S1A and Methods S1.',
    SUMMARY=("The ATAC mates map genomic accessibility. Both libraries use Index 2 "
             "for the cell barcode. In the separate SBO library, custom Read 1 supplies "
             "the sample barcode and UMI. The mixed run acquires 50/8/16/50 cycles "
             "in R1/i7/i5/R2 order. The study names no SBO Index 1 or Read 2 primer; the SBO "
             "library carries the TruSeq Small RNA sites for both (inferred contacts)."),
    CAVEAT=DEFINITION.caveat,
    FINAL_LIBRARY=ATAC_FINAL, SEQ_PRIMERS=ATAC_SEQ_PRIMERS,
    FINAL_CAPTION=DEFINITION.sequencing, SEQUENCING_INTRO=DEFINITION.sequencing,
    SEQUENCING_ENDING=DEFINITION.sequencing, SEQUENCING_UNAVAILABLE="",
    READ_LENGTHS=READ_LENGTHS, oligos=snubar_oligos,
)

def _atac_template():
    # Figure S1A step 3: P5/CB16 is already copied during single-primer GEM
    # amplification. The indexed P7 tail is added only in step 4.
    return Construct(list(ATAC_FINAL)[:-2], name="cell-barcoded ATAC pre-index-PCR template")

def _sbo_template():
    # Figure S1A step 3, before RPIX adds its P7/index/inner arm.
    return Construct(list(sbo_library()[0])[:7], name="cell-barcoded SBO pre-PCR template")


def _sbo_oligo():
    return Construct([
        Segment("PCR handle", SBO_HANDLE),
        Segment("UMI", "N" * 8, "umi", placeholder=True, length_bp=8,
                feature=feature("snubar_umi", "umi", "random")),
        Segment("sample barcode", "N" * 18, "cbc", placeholder=True, length_bp=18,
                feature=feature("snubar_sample", "sample_index", "unknown")),
        Segment("universal sequence", SBO_UNIVERSAL), Segment("CST", SBO_CST),
    ], name="SNuBar-ATAC SBO family")

def _tagged_chromatin(with_sbo=False):
    # Figure S1A step 1 shows SBO hybridization to the S5 tail, rather
    # than covalent insertion of the sample tag into the genomic strand.
    state = Scene()
    atac = list(_atac_template())
    state.strand("genomic", atac[2:-1], label="Tagmented genomic top strand")
    state.anneal("opposite strand", complement_segments(atac[3:]), to="genomic",
                 pair=("left mosaic end'", "left mosaic end"),
                 label="Opposite genomic strand with S7 tail")
    state.note("genomic", "The paired region follows Figure S1A. The terminal S5 and "
               "S7 tails extend beyond the genomic duplex.")
    if with_sbo:
        state.anneal("SBO", list(_sbo_oligo()), to="genomic", pair=("CST", "S5"), label="annealed SBO",
                     unpaired=("PCR handle", "UMI", "sample barcode", "universal sequence"))
        state.note("SBO", "Only the 14-nt CST pairs with S5; the upstream SBO tail is unpaired.")
    return state

def _gap_filled_products():
    # Figure S1A step 2: a completed ATAC template and a distinct SBO.
    atac = list(_atac_template())[2:]
    state = Scene.duplex(atac, label="Gap-filled ATAC duplex")
    state.strand("SBO", list(_sbo_oligo()), label="Independent SBO template")
    return state

def _gem_products():
    state = Scene()
    atac = list(_atac_template())
    state.strand("ATAC", atac, label="Cell-barcoded copy of the genomic ATAC template")
    state.anneal("ATAC template", complement_segments(atac[2:]), to="ATAC",
                 pair=("S5'", "S5"), label="Gap-filled template strand")
    state.strand("SBO", list(_sbo_template()), label="Cell-barcoded copy of the SBO")
    state.anneal("SBO template", list(_sbo_oligo()), to="SBO",
                 pair=("CST", "CST complement (custom Read 1 site, part 1)"),
                 label="Original SBO template strand")
    state.note("SBO", "Representative first copy derived with the published single GEM primer. "
               "The cell-barcode and P5 arm extend beyond the SBO template.")
    return state


def _local_graph(d, final, primers):
    source = f"{d.source_label}; doi:{d.doi}; published Figure S1A steps 1–4 and Methods S1, ATAC steps 3–10"
    graph = ProtocolGraph(d.title, authority=source)
    nuclei = graph.input("nuclei", "sample-separated nuclei containing accessible chromatin",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("sample-specific nuclei", (role("accessible chromatin"),)),
                         primary=True)
    transposome = graph.input("transposome", "Illumina TDE1 loaded transposome",
                              MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = graph.product("tagged", "tagmented chromatin carrying the universal tail",
                           MaterialKind.MOLECULAR,
                           state=_tagged_chromatin())
    waste = graph.product("tn5_waste", "other tagmentation products (not individually resolved)", MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment each sample with Illumina TDE1",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged, waste))
    graph.mark_terminal(Terminal(waste.id, Disposition.UNRESOLVED,
        "The inspected original does not establish class-specific physical removal of other tagmentation outcomes; amplification and recovery are unresolved."))
    snubar = graph.input("snubar", "sample-barcode/UMI SNuBar oligo",
                         MaterialKind.OLIGO, state=_sbo_oligo(), source=_SRC)
    sample_tagged = graph.product("sample_tagged", "ATAC fragments with hybridized, noncovalent SBO",
                                  MaterialKind.MOLECULAR, state=_tagged_chromatin(with_sbo=True))
    graph.react("anneal_snubar", "Anneal the SNuBar oligo to the transposome tail",
                StepKind.HYBRIDIZATION,
                ((tagged, InputRole.TEMPLATE), (snubar, InputRole.STRUCTURAL)),
                (sample_tagged,))
    pool_source = "Published SNuBar-ATAC STAR Methods, Tn5 tagmentation and oligonucleotide barcoding"
    pbs_bsa = graph.input("sample_wash_buffer", "Chilled PBS with BSA",
                          MaterialKind.CONDITION)
    washed = graph.product("washed_sample_nuclei", "Sample-specific washed, tagged nuclei",
                           MaterialKind.MOLECULAR,state=sample_tagged.state)
    sample_waste = graph.product("sample_wash_waste", "Removed sample wash supernatants",
                                 MaterialKind.WASTE)
    graph.react("wash_tagged_sample", "Wash sample-specific tagged nuclei before pooling",
                StepKind.CLEANUP, ((sample_tagged,InputRole.TEMPLATE),(pbs_bsa,InputRole.CONDITION)),
                (washed,sample_waste),changes_molecule=False)
    graph.discard(sample_waste,"The washed sample pellet is retained for pooling.")
    peers = graph.input("other_washed_samples", "Independently tagged and washed sample nuclei",
                        MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_sample_nuclei", "Pool of washed, independently tagged samples",
                           MaterialKind.MOLECULAR,state=washed.state)
    graph.react("pool_tagged_samples", "Pool the separately barcoded samples",
                StepKind.POOL, ((washed,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),
                (pooled,),changes_molecule=False)
    strainer = graph.input("sample_strainer", "20 µm filter", MaterialKind.SELECTION)
    filtered = graph.product("filtered_sample_pool", "Filtered pooled nuclei",
                             MaterialKind.MOLECULAR,state=pooled.state)
    aggregates = graph.product("sample_pool_aggregates", "Excluded filter-retained material",
                               MaterialKind.WASTE)
    graph.react("filter_sample_pool", "Filter the nuclei pool",
                StepKind.SELECTION, ((pooled,InputRole.TEMPLATE),(strainer,InputRole.SELECTION)),
                (filtered,aggregates),changes_molecule=False)
    graph.discard(aggregates,"Filter-retained material lies outside the nuclei stock.")
    nuclei_buffer = graph.input("sample_nuclei_buffer", "10x Diluted Nuclei Buffer",
                                MaterialKind.CONDITION)
    prepared = graph.product("prepared_sample_pool", "Washed nuclei pool for count and loading",
                             MaterialKind.MOLECULAR,state=filtered.state)
    pool_waste = graph.product("sample_pool_waste", "Removed pooled wash supernatants",
                               MaterialKind.WASTE)
    graph.react("wash_sample_pool", "Wash and resuspend the filtered nuclei",
                StepKind.CLEANUP, ((filtered,InputRole.TEMPLATE),(nuclei_buffer,InputRole.CONDITION)),
                (prepared,pool_waste),changes_molecule=False)
    graph.discard(pool_waste,"The source carries the resuspended nuclei forward.")
    graph.declare_reviewed_scope((pbs_bsa.id,"wash_tagged_sample",peers.id,"pool_tagged_samples",
                                  strainer.id,"filter_sample_pool",nuclei_buffer.id,
                                  "wash_sample_pool"),pool_source)
    count_input = graph.product("nuclei_count_sample", "Analytical nuclei count sample",
                                MaterialKind.QC,state=prepared.state)
    counted_stock = graph.product("nuclei_counted_stock",
                                  "Nuclei retained for concentration adjustment",
                                  MaterialKind.MOLECULAR,state=prepared.state)
    graph.react("allocate_nuclei_count", "Allocate a separate sample for nuclei counting",
                StepKind.SPLIT,((prepared,InputRole.TEMPLATE),),
                (count_input,counted_stock),changes_molecule=False)
    counter = graph.input("nuclei_counter", "Countess II automated cell counter",
                          MaterialKind.CONDITION)
    counted = graph.product("nuclei_count_result", "Nuclei concentration measurement",
                            MaterialKind.CONDITION)
    assayed = graph.product("nuclei_count_assayed", "Assayed nuclei fraction",MaterialKind.QC)
    graph.react("measure_nuclei_count", "Measure concentration on the count sample",
                StepKind.GENERIC,((count_input,InputRole.TEMPLATE),(counter,InputRole.CONDITION)),
                (counted,assayed),changes_molecule=False)
    graph.mark_terminal(Terminal(assayed.id,Disposition.QC,"Nuclei counted separately from loading stock."))
    adjusted = graph.product("adjusted_nuclei_pool", "Concentration-adjusted nuclei pool",
                             MaterialKind.MOLECULAR,state=counted_stock.state)
    graph.react("adjust_nuclei_concentration", "Adjust the retained pool for capture",
                StepKind.GENERIC,((counted_stock,InputRole.TEMPLATE),(counted,InputRole.CONDITION),
                                  (nuclei_buffer,InputRole.CONDITION)),
                (adjusted,),changes_molecule=False)
    loading = graph.product("nuclei_loading_aliquot", "8 µL aliquot of adjusted nuclei",
                            MaterialKind.MOLECULAR,state=adjusted.state)
    reserve = graph.product("nuclei_loading_reserve", "Remaining adjusted nuclei stock",
                            MaterialKind.MOLECULAR,state=adjusted.state)
    graph.react("allocate_nuclei_loading", "Draw the source loading aliquot",
                StepKind.SPLIT,((adjusted,InputRole.TEMPLATE),),
                (loading,reserve),changes_molecule=False)
    graph.mark_terminal(Terminal(reserve.id,Disposition.UNRESOLVED,"Amount and later use remain open."))
    graph.declare_reviewed_scope(("allocate_nuclei_count",counter.id,"measure_nuclei_count",
                                  "adjust_nuclei_concentration","allocate_nuclei_loading"),
                                 pool_source+" and Single nuclei ATAC-seq library construction")
    droplets = graph.input("droplets", "10x single-cell ATAC droplet condition",
                           MaterialKind.CONDITION)
    barcoded = graph.product("barcoded", "partitioned sample-tagged nuclei",
                             MaterialKind.MOLECULAR,
                             state=sample_tagged.state)
    collisions = graph.product("collisions", "empty or ambiguous droplets", MaterialKind.MOLECULAR)
    graph.react("partition", "Partition the recovered nuclei pool into 10x droplets",
                StepKind.PARTITION,
                ((loading, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)),
                (barcoded, collisions))
    graph.mark_terminal(Terminal(collisions.id, Disposition.UNRESOLVED,
        "Barcode ambiguity is a computational selection criterion; physical material is not shown to be removed here."))
    gem_enzyme = graph.input("gem_enzyme", "10x Barcoding Enzyme PN-2000125/2000139", MaterialKind.CATALYST, source="Methods S1 step 5")
    cell_primer = graph.input("cell_barcode_primer", "10x cell-barcode primer family, Figure S1A", MaterialKind.OLIGO,
        state=Construct([Segment("P5", P5_ADAPTOR), _cell_barcode(), Segment("S5", nx.S5)], name="GEM cell-barcode primer"),
        source="Figure S1A step 3; Methods S1 step 5")
    gap_filled = graph.product("gap_filled", "gap-filled ATAC molecules and separate SBO templates", MaterialKind.MOLECULAR,
        state=_gap_filled_products())
    graph.react("gem_gap_fill", "Fill the ATAC adapter gaps and retain separate SBO templates", StepKind.EXTENSION,
        ((barcoded, InputRole.TEMPLATE), (cell_primer, InputRole.STRUCTURAL),
         (gem_enzyme, InputRole.CATALYST)), (gap_filled,))
    amplified = graph.product("gem_amplified", "cell-barcoded ATAC and SBO products of GEM linear amplification", MaterialKind.MOLECULAR,
        state=_gem_products())
    graph.react("gem_linear_amplification", "Copy each template with the same droplet cell barcode", StepKind.EXTENSION,
        ((gap_filled, InputRole.TEMPLATE), (cell_primer, InputRole.STRUCTURAL), (gem_enzyme, InputRole.CATALYST)), (amplified,))
    dynabeads = graph.input("dynabeads_cleanup_mix", "Methods S1 step 6 SILANE cleanup mix",
                           MaterialKind.SELECTION)
    cleaned = graph.product("gem_cleaned", "SILANE-cleaned GEM product with both template classes",
                            MaterialKind.MOLECULAR, state=amplified.state)
    dynabeads_waste = graph.product("dynabeads_waste", "SILANE cleanup supernatant and washes",
                                   MaterialKind.WASTE)
    graph.react("dynabeads_cleanup", "Clean post-GEM DNA with SILANE beads",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (dynabeads, InputRole.SELECTION)),
                (cleaned, dynabeads_waste), changes_molecule=False)
    graph.discard(dynabeads_waste, "Removed with the source SILANE workup")

    first_spri = graph.input("first_spri", "Initial 1.2X SPRIselect suspension",
                             MaterialKind.SELECTION)
    separation_source = "Wang et al., published Methods S1, Step 6d"
    atac_class = Construct(cleaned.state.strands["ATAC"].segs,
                           name="Cell-barcoded ATAC class carried into first bead fraction")
    sbo_class = Construct(cleaned.state.strands["SBO"].segs,
                          name="Cell-barcoded SBO class carried into initial supernatant")
    bound = graph.product("atac_bound", "Initial bead fraction enriched for ATAC templates",
                          MaterialKind.MOLECULAR, state=atac_class)
    supernatant = graph.product("barcode_supernatant", "Initial supernatant containing SBO templates",
                                MaterialKind.MOLECULAR, state=sbo_class)
    graph.react("separate_templates", "Transfer the initial SPRI supernatant away from the ATAC bead fraction",
                StepKind.SELECTION, ((cleaned, InputRole.TEMPLATE), (first_spri, InputRole.SELECTION)),
                (bound, supernatant), changes_molecule=False, source=separation_source)

    def recover_template(key, material, reagent, label):
        stock = graph.input(key + "_workup", reagent, MaterialKind.SELECTION)
        result = graph.product(key, label, MaterialKind.MOLECULAR, state=material.state)
        waste = graph.product(key + "_waste", "Nonretained fraction and washes",
                              MaterialKind.WASTE)
        graph.react(key + "_recovery", label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (stock, InputRole.SELECTION)),
                    (result, waste), changes_molecule=False)
        graph.discard(waste, "Physically removed during the source workup")
        return result

    atac_washed_beads = recover_template(
        "atac_washed_beads", bound, "Ethanol washes of the ATAC bead fraction",
        "Wash the ATAC template while it stays on the first bead fraction")
    atac_template = recover_template(
        "atac_template", atac_washed_beads, "Buffer EB (Methods S1 step 6d)",
        "Elute the ATAC template from the washed bead fraction")
    sbo_beads = recover_template(
        "sbo_template_beads", supernatant, "Additional SPRIselect and ethanol washes",
        "Capture and wash the SBO template on beads from the transferred supernatant")
    barcode_template = recover_template(
        "barcode_template", sbo_beads, "Water elution (Methods S1 step 6d)",
        "Elute the SBO template from the washed beads")
    graph.declare_reviewed_scope((
        "atac_washed_beads_workup", "atac_washed_beads_recovery",
        "sbo_template_beads_workup", "sbo_template_beads_recovery"), separation_source)
    reviewed = ["nuclei", "transposome", "tn5", "tagment", "snubar", "anneal_snubar",
                "droplets", "partition", "dynabeads_cleanup_mix", "dynabeads_cleanup",
                "first_spri", "separate_templates", "atac_template_workup",
                "atac_template_recovery", "barcode_template_workup", "barcode_template_recovery"]
    # Figure S1A gives these primers and the actual pre-PCR templates.
    # Exact geometry checks only inward primer landing, not reaction efficiency.
    atac_forward = graph.input("atac_forward", "SI-PCR Primer B (Figure S1A ATAC forward primer)", MaterialKind.OLIGO,
        state=Construct([Segment("SI-PCR Primer B", ATAC_FORWARD)]), source="Figure S1A step 4; Methods S1 step 7(1)")
    atac_reverse = graph.input("atac_reverse", "Chromium i7 Sample Index N, Set A primer family", MaterialKind.OLIGO,
        state=Construct([Segment("P7", il.P7), Segment("i7 sample index", "N" * 8, "cbc", placeholder=True, length_bp=8,
            feature=feature("snubar_atac_i7", "sample_index", "unknown")), Segment("S7", nx.S7)]), source="Figure S1A step 4")
    atac_mix = graph.input("atac_polymerase", "10x Amp Mix PN-2000047/2000103", MaterialKind.CATALYST, source="Methods S1 step 7(1)")
    atac_pcr = graph.product("atac_pcr_product", "ATAC sample-index PCR product", MaterialKind.MOLECULAR, state=final)
    graph.react("atac_pcr", "ATAC sample-index PCR (9–12 cycles)", StepKind.PCR,
        ((atac_template, InputRole.TEMPLATE), (atac_forward, InputRole.STRUCTURAL), (atac_reverse, InputRole.STRUCTURAL),
         (atac_mix, InputRole.CATALYST)), (atac_pcr,), geometry=PCRGeometry.exact(atac_template.state,
            PCRPrimer("SI-PCR Primer B", ATAC_FORWARD, len(ATAC_FORWARD)), PCRPrimer("Chromium i7 Set A family", ATAC_REVERSE, len(nx.S7)),
            statement="Figure S1A steps 3–4 gives the pre-PCR template and primer families; Methods S1 step 7(1) specifies Amp Mix and 9–12 cycles."))
    atac_size_source = "Wang et al., published Methods S1, Step 8"
    first_cut = graph.input("atac_selection", "0.4× SPRIselect first cut", MaterialKind.SELECTION)
    atac_supernatant = graph.product("atac_size_supernatant", "ATAC DNA transferred in the first supernatant",
                                     MaterialKind.MOLECULAR, state=atac_pcr.state)
    large_atac = graph.product("atac_large_fragments", "Large fragments retained in the first bead cut",
                               MaterialKind.WASTE)
    graph.react("atac_first_cut", "Transfer the first ATAC supernatant",
                StepKind.CLEANUP, ((atac_pcr,InputRole.TEMPLATE),(first_cut,InputRole.SELECTION)),
                (atac_supernatant, large_atac), source=atac_size_source, changes_molecule=False)
    graph.discard(large_atac, "The first high-size fraction is excluded from the transferred supernatant.")
    second_cut = graph.input("atac_second_cut_beads", "SPRIselect second cut to 1.2×",
                             MaterialKind.SELECTION)
    atac_library_product = graph.product("atac_library", "SNuBar-ATAC accessible-DNA library",
                                          MaterialKind.LIBRARY, state=atac_supernatant.state)
    atac_waste = graph.product("atac_cleanup_waste", "Second supernatant and ethanol wash fractions",
                               MaterialKind.WASTE)
    graph.react("atac_cleanup", "Recover the selected ATAC library from the second bead cut",
                StepKind.CLEANUP, ((atac_supernatant,InputRole.TEMPLATE),(second_cut,InputRole.SELECTION)),
                (atac_library_product, atac_waste), source=atac_size_source, changes_molecule=False)
    graph.discard(atac_waste, "Excluded during the second capture and wash.")
    graph.declare_reviewed_scope(("atac_first_cut", second_cut.id), atac_size_source)
    barcode_final, barcode_primers = sbo_library()
    sbo_forward = graph.input("sbo_forward", "P5 Adaptor", MaterialKind.OLIGO,
        state=Construct([Segment("P5 Adaptor", P5_ADAPTOR)]), source=_SRC)
    sbo_reverse = graph.input("sbo_reverse", "TruSeq RPIX primer family", MaterialKind.OLIGO,
        state=Construct([Segment("P7 arm", RPIX_P7_ARM), Segment("RPIX i7", "N" * 6, "cbc", placeholder=True, length_bp=6,
            feature=feature("snubar_pcr_index", "sample_index", "unknown")), Segment("inner arm and handle", RPIX_INNER_ARM + SBO_HANDLE)]), source=_SRC)
    sbo_mix = graph.input("sbo_polymerase", "2X KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST, source="Methods S1 step 7(2)")
    sbo_pcr = graph.product("sbo_pcr_product", "SBO barcode PCR product", MaterialKind.MOLECULAR, state=barcode_final)
    graph.react("sbo_pcr", "SBO barcode-library PCR (8–10 cycles)", StepKind.PCR,
        ((barcode_template, InputRole.TEMPLATE), (sbo_forward, InputRole.STRUCTURAL), (sbo_reverse, InputRole.STRUCTURAL),
         (sbo_mix, InputRole.CATALYST)), (sbo_pcr,), geometry=PCRGeometry.exact(barcode_template.state,
            PCRPrimer("P5 Adaptor", P5_ADAPTOR, len(P5_ADAPTOR)), PCRPrimer("TruSeq RPIX", RPIX_PRIMER, len(SBO_HANDLE)),
            statement="Figure S1A step 3 supplies the pre-PCR SBO template; the printed RPIX and P5 primers (Methods S1 step 7(2)) add the index/P7 arm."))
    recovery_source = "Wang et al., published Methods S1, step 9a–f"
    sbo_selection = graph.input("sbo_selection", "SPRIselect 1.5X", MaterialKind.SELECTION)
    bead_bound = graph.product("sbo_bead_bound", "SBO library retained on SPRIselect beads",
                               MaterialKind.MOLECULAR, state=barcode_final)
    sbo_waste = graph.product("sbo_cleanup_waste", "SBO unretained supernatant", MaterialKind.WASTE)
    graph.react("sbo_cleanup", "Bind the SBO PCR library and discard the unretained supernatant",
                StepKind.CLEANUP, ((sbo_pcr, InputRole.TEMPLATE), (sbo_selection, InputRole.SELECTION)),
                (bead_bound, sbo_waste), source=recovery_source, changes_molecule=False)
    graph.discard(sbo_waste, "Excluded during magnetic separation.")
    ethanol = graph.input("sbo_ethanol_wash", "80% ethanol for two washes", MaterialKind.CONDITION)
    washed = graph.product("sbo_washed_beads", "SBO library retained on washed beads",
                           MaterialKind.MOLECULAR, state=barcode_final)
    washes = graph.product("sbo_washes", "Removed ethanol washes", MaterialKind.WASTE)
    graph.react("wash_sbo_beads", "Wash the retained SBO library twice with ethanol",
                StepKind.CLEANUP, ((bead_bound, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
                (washed, washes), source=recovery_source, changes_molecule=False)
    graph.discard(washes, "Outside the retained bead fraction.")
    water = graph.input("sbo_elution_water", "30.5 µl water for SBO elution", MaterialKind.CONDITION)
    barcode_library = graph.product("sbo_library", "30 µl transferred SBO barcode library",
                                    MaterialKind.LIBRARY, state=barcode_final)
    residue = graph.product("sbo_elution_residue", "Beads and untransferred eluate",
                            MaterialKind.MOLECULAR)
    graph.react("elute_sbo_library", "Recover 30 µl of SBO library eluate after magnetic separation",
                StepKind.EXTRACTION, ((washed, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (barcode_library, residue), source=recovery_source, changes_molecule=False)
    graph.mark_terminal(Terminal(residue.id, Disposition.UNRESOLVED,
                                 "SBO library remaining outside the transferred eluate is unquantified."))
    graph.declare_reviewed_scope(("sbo_ethanol_wash", "wash_sbo_beads", "sbo_elution_water",
                                  "elute_sbo_library"), recovery_source)
    mix_source = "Wang et al., published Methods S1, Step 10"
    mixed_library = graph.product("mixed_sequencing_library", "Mixed ATAC and SBO library for NextSeq",
                                  MaterialKind.LIBRARY, state=(final, barcode_final))
    graph.react("mix_sequencing_library", "Combine ATAC and SBO libraries for the same NextSeq run",
                StepKind.POOL, ((atac_library_product,InputRole.TEMPLATE),(barcode_library,InputRole.TEMPLATE)),
                (mixed_library,), source=mix_source, changes_molecule=False)
    spike_source = "Wang et al., published STAR Methods, Single nuclei ATAC-seq library construction"
    custom_r1 = graph.input("spiked_custom_r1", "SNuBar custom Read 1 primer",
                            MaterialKind.OLIGO,
                            state=Construct([Segment("SNuBar custom Read 1", SBO_READ1_PRIMER)]),
                            source=spike_source)
    custom_i5 = graph.input("spiked_custom_i5", "SNuBar custom I5 index primer",
                            MaterialKind.OLIGO,
                            state=Construct([Segment("SNuBar custom I5", SBO_I5_INDEX_PRIMER)]),
                            source=spike_source)
    acquisition_mix = graph.product("custom_sequencing_mix", "Mixed library at the custom-primer acquisition boundary",
                                    MaterialKind.LIBRARY, state=mixed_library.state)
    graph.react("supply_custom_sequencing_primers", "Present the shared library with both sequencing primer spike-ins",
                StepKind.GENERIC, ((mixed_library, InputRole.TEMPLATE),
                                   (custom_r1, InputRole.STRUCTURAL), (custom_i5, InputRole.STRUCTURAL)),
                (acquisition_mix,), changes_molecule=False, source=spike_source)
    graph.declare_reviewed_scope((custom_r1.id, custom_i5.id,
                                  "supply_custom_sequencing_primers"), spike_source)
    atac_readout = graph.product("mixed_atac_component", "ATAC component of the same sequencing mixture",
                                 MaterialKind.LIBRARY, state=atac_library_product.state)
    sbo_readout = graph.product("mixed_sbo_component", "SBO component of the same sequencing mixture",
                                MaterialKind.LIBRARY, state=barcode_library.state)
    graph.react("represent_mixed_readouts", "Identify the two co-present sequencing substrates",
                StepKind.GENERIC, ((acquisition_mix,InputRole.TEMPLATE),),
                (atac_readout,sbo_readout), source=mix_source, changes_molecule=False)
    graph.declare_reviewed_scope(("mix_sequencing_library", "represent_mixed_readouts",
                                  atac_readout.id, sbo_readout.id), mix_source)
    graph.sequence(atac_readout,
                   SequencingPlan(library=final, primers=tuple(primers),
                                  acquired_roles=tuple(READ_LENGTHS), read_lengths=READ_LENGTHS))
    graph.sequence(sbo_readout, SequencingPlan(library=barcode_final, primers=tuple(barcode_primers),
        acquired_roles=tuple(READ_LENGTHS), read_lengths=READ_LENGTHS,
        limitation="Methods S1 step 10 acquires R1/I1/I2/R2 at 50/8/16/50 cycles for the mixed libraries. "
                   "SBO Read 1 and Index 2 primers are spiked by the study. It names no SBO Index 1 or Read 2 "
                   "primer; the RPIX arm forms the TruSeq Small RNA sites, drawn as inferred standard-primer "
                   "contacts (10x CG000477 Rev E reads such libraries on NextSeq 500/550). The six-base RPIX "
                   "index occupies the first six of eight Index 1 cycles."))
    reviewed.extend(("gem_enzyme", "gem_gap_fill", "cell_barcode_primer", "gem_linear_amplification",
        "atac_template", "barcode_template", "atac_forward", "atac_reverse", "atac_polymerase", "atac_pcr",
        "atac_selection", "atac_cleanup", "atac_library", "sbo_forward", "sbo_reverse", "sbo_polymerase",
        "sbo_pcr", "sbo_selection", "sbo_cleanup", "sbo_library"))
    graph.declare_reviewed_scope(reviewed, source)
    graph.annotate(Highlight(
        "atac_pcr", "ATAC sample-index PCR",
        "Methods S1 step 7(1): 10x Amp Mix, SI-PCR Primer B and one Chromium i7 Sample "
        "Index N, Set A, 9&ndash;12 cycles, then 0.4X/1.2X double-sided SPRIselect "
        "selection plus an optional extra 1.2X cleanup. Figure S1A draws the i7 primer as "
        "CAAGCAGAAGACGGCATACGAGAT-I8-GTCTCGTGGGCTCGG."))
    graph.annotate(Highlight(
        "sbo_pcr", "SBO barcode-library PCR and run",
        "Methods S1 step 7(2): 2X KAPA HiFi HotStart ReadyMix, 10 &micro;l barcode "
        "template, 1.5 &micro;l each of 10 &micro;M TruSeq RPIX and P5 Adaptor, 8&ndash;10 "
        "cycles, then 1.5X SPRIselect. ATAC and barcode libraries are mixed 8:2 (STAR "
        "Methods) or 4:1&ndash;20:1 (Methods S1 step 10) for NextSeq with the custom Read 1 "
        "and I5 index primers spiked in; run lengths Read 1 50, Index 1 8, Index 2 16, "
        "Read 2 50. No Index 1 or Read 2 primer is named for this library and its RPIX "
        "index is 6 nt, so those reads are not drawn on it."))
    graph.annotate(SourceDiscrepancy(
        "separate_templates", "Published elution buffers for ATAC and SBO templates",
        (SourceClaim("STAR Methods, Single nuclei ATAC-seq library construction",
                     "Lists barcode and ATAC templates, followed by Buffer EB and nuclease-free water, respectively."),
         SourceClaim("Methods S1 step 6d(6–7) and (10–11)",
                     "Elutes ATAC from the first bead fraction with Buffer EB and SBO from the second with water.")),
        "The graph uses the detailed branch-specific elutions in Methods S1.",
        "The detailed instructions identify each physical bead fraction in separate sections.",
        "The source record does not resolve which wording reflects any deviations during the experiments."))
    graph.annotate(SourceDiscrepancy(
        "sbo_pcr", "RPIX junction drawn reversed in Figure S1A",
        (SourceClaim("Wang et al. 2021 STAR Methods and Methods S1 step 7(2); Figure S1A "
                     "barcode-library primer",
                     "RPIX primer CAAGCAGAAGACGGCATACGAGAT-N6-GTGACTGGAGTTCCTTGGCACCC"
                     "GAGAATTCCA, so the library top strand reads "
                     "...CCAAGGAACTCCAGTCAC-I6-ATCTCG..."),
         SourceClaim("Figure S1A, final barcode library",
                     "Top strand ...TGGAATTCTCGGGTGCCAAGGTTGAGGTCAGTG-I6-ATCTCG...: the 12 "
                     "bases after the handle are GTGACTGGAGTT written in reverse.")),
        "The model takes the junction from the printed RPIX primer.",
        "The primer is printed identically in the STAR Methods, Methods S1 and Figure S1A's "
        "own primer list; the final-library drawing is the only source with the reversed "
        "12 bases.",
        "None for the sequence; the figure line is treated as a drawing inconsistency."))
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION, SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)

SPEC.protocol_graph = protocol_graph
# Methods S1 step 10 (Document S1): "Read 1: 50bp, Read 2: 50bp, Index 1: 8bp, Index 2: 16bp".
SPEC.READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8, "Index 2 (i5)": 16, "Read 2": 50}
