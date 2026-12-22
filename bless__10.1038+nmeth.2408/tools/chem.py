"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import chain, molecule, role
from dsb_capture import BreakCaptureDesign
from topology import HairpinTopology

BLESS_PROXIMAL = "TACTACCTCGAGAGTTACGCTAGGGATAACAGGGTAATATAGTTTTTTTCTATATTACCCTGTTATCCCTAGCGTAACTCTCGAGGTAGTA"

BLESS_DISTAL = "CGTCGTCTCGAGAGTTACGCTAGGGATAACAGGGTAATATAGTTTTTTTCTATATTACCCTGTTATCCCTAGCGTAACTCTCGAGACGACG"

BLESS_PCR_PROXIMAL = "CCCTAGCGTAACTCTCGAGGTAGTA"

BLESS_PCR_DISTAL = "CTAGCGTAACTCTCGAGACGACG"

BLESS_PROXIMAL_READ_TAG = "TCGAGGTAGTA"

BLESS_DISTAL_READ_TAG = "TCGAGACGACG"

DESIGN = BreakCaptureDesign('BLESS', 'biotinylated proximal hairpin', 'distal hairpin', 'intact fixed nuclei', False)

def workflow():
    key = 'bless'
    d = DESIGN
    initial = molecule("yeast cells" if key == "i-bless" else d.immobilization,
                       (role("genomic DNA with a native DSB"),))
    prefix = ((
        "Embed, spheroplast and deproteinate cells in agarose beads",
        molecule("agarose-protected genomic DNA", (role("native DSB in deproteinated DNA"),)),
        "Agarose-bead immobilization is the defining i-BLESS change and protects yeast DNA from handling-induced shearing.",
    ),) if key == "i-bless" else ()
    return chain(initial, prefix + (
        ("Blunt and 5′-phosphorylate native break ends",
         molecule("ligation-ready native breaks", (role("blunt 5-prime-phosphorylated DSB"),)),
         "End repair makes 5′ overhangs, 3′ overhangs and blunt breaks enter the same ligation state."),
        ("Ligate the biotinylated proximal hairpin in situ",
         molecule("proximal-labelled break", (role("biotinylated proximal hairpin"), role("break-adjacent genomic DNA")),
                  junctions=(("biotinylated proximal hairpin", "break-adjacent genomic DNA", "T4 DNA ligase"),)),
         "The proximal barcode marks the end that existed in the cell before extraction."),
        ("Fragment DNA with HaeIII and capture proximal-labelled molecules on streptavidin",
         molecule("captured break fragment", (role("biotinylated proximal hairpin"), role("break-to-random genomic fragment"), role("fragmentation-created free end"))),
         "HaeIII fragmentation creates the distal end only after the native break has already been labelled."),
        ("Ligate the distal hairpin to the HaeIII end of captured fragments",
         molecule("dual-hairpin break fragment", (role("proximal hairpin"), role("break-to-random genomic fragment"), role("distal hairpin")),
                  junctions=(("proximal hairpin", "break-to-random genomic fragment", "native-break ligation"),
                             ("break-to-random genomic fragment", "distal hairpin", "distal ligation"))),
         "Different proximal and distal barcodes preserve which end is the native DSB."),
        ("Release with I-SceI, PCR-amplify with P1/P3, then cut with XhoI",
         molecule("barcoded BLESS insert", (role("proximal 11-nt tag"), role("break-to-random genomic DNA"), role("distal 11-nt tag"))),
         "I-SceI releases the captured molecule from its hairpins; XhoI leaves the short end-identifying tags."),
        ("INFERRED — install the sequencing-kit ends",
         molecule("Illumina-compatible break library", (role("Illumina left end", inferred=True), role("proximal or distal tag"), role("genomic insert"), role("Illumina right end", inferred=True))),
         "The paper names TruSeq DNA Sample Preparation Kit v2, used without fragmentation or size selection (Methods, Next-generation sequencing), but does not print its complete adapter construct."),
    ))


TITLE = 'BLESS — Breaks Labeling, Enrichment on Streptavidin and Sequencing'
NOTES = '01_bless.html'
SOURCE = 'Crosetto et al., Nature Methods (2013); <a href="https://doi.org/10.1038/nmeth.2408">doi:10.1038/nmeth.2408</a>.'
SUMMARY = ('The native break is identified by its proximal tag, which comes from a '
           'biotinylated hairpin ligated to the repaired break before fragmentation. '
           'The opening material already carries that tag. A different hairpin later '
           'identifies the end created by fragmentation.')
TRUSEQ_V2_GUIDE = (
    "Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev. C (July 2012), "
    "revision history and LS/HS workflow: Repair Ends, Adenylate 3′ Ends, "
    "Ligate Adapters and Enrich DNA Fragments."
)

CAVEAT = "The proximal/distal tags are exact. The paper names TruSeq DNA Sample Preparation Kit v2 (Methods, Next-generation sequencing); Illumina guide 15026486 Rev. C establishes the LT kit workflow and six-base index family. The paper prints no adapter or primer and does not report the index given to each sample or whether the kit PCR enrichment was run, so the outer regions are drawn from the standard TruSeq universal/single-index adapter and PCR Primer 1.0/2.0 orders and marked inferred."
FINAL_CAPTION = 'One insert orientation is shown. Proximal and distal 11-nt tags identify which genomic end was the native break; inferred outer sequencing-kit regions are shaded.'
# Supplementary Table 1 (published Springer supplement) lists GAII single-end runs for most
# BLESS samples and HiSeq 2000 paired-end runs for N1/N2; no read length or index read is
# stated, so no cycle counts are declared here.
SEQUENCING_INTRO = ('Supplementary Table 1 lists Illumina GAII single-end runs for most BLESS samples and HiSeq 2000 '
                    'paired-end runs (TruSeq PE Cluster Kit v3, TruSeq SBS Kit v3-HS) for the neocarzinostatin samples; '
                    'read lengths and any index read are not stated, so no cycle counts are drawn. Either end can carry the '
                    'proximal tag; reads are scanned for the exact proximal or distal barcode (Methods, Illumina data analysis).')
SEQUENCING_ENDING = ''
SEQUENCING_UNAVAILABLE = ''
# INFERRED outer ends: the BLESS sources name the TruSeq DNA Sample Preparation Kit v2
# but print no adapter, index primer or junction; canonical TruSeq single-index bases
# (Illumina Adapter Sequences) and the kit's dA/T ligation junction are drawn as inferred.
def bless_library():
    # Six bases in a TruSeq LT adapter do not establish acquired index cycles.
    lib=Construct([Segment("P5 + Read1 arm",il.TRUSEQ_P5_FULL,"p5",inferred=True),
        Segment("proximal read tag",BLESS_PROXIMAL_READ_TAG,"cbc",feature=feature("proximal_break_end","feature_barcode","fixed")),
        role("break-to-random genomic DNA"),
        Segment("distal read tag reverse complement",revcomp(BLESS_DISTAL_READ_TAG),"cbc",
                feature=feature("distal_fragment_end","feature_barcode","fixed")),
        Segment("ligation junction","A",inferred=True),
        Segment("Index1 + Read2 arm",il.INDEX1_PRIMER,"r2",inferred=True),
        Segment("i7 sample index", "N" * 6, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_index_i7", "sample_index", "unknown")),
        Segment("P7 reverse complement",il.P7_RC,"p7",inferred=True)],name="BLESS conditional TruSeq v2 library")
    primers=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
    problems=sp.verify(lib,primers,required_roles=tuple(p.role for p in primers))
    if problems:raise ValueError("BLESS library: "+"; ".join(problems))
    for primer, tag in ((primers[0], BLESS_PROXIMAL_READ_TAG), (primers[2], BLESS_DISTAL_READ_TAG)):
        if not sp.locate(lib, primer, n=len(tag)).reads.startswith(tag):
            raise ValueError(f"{primer.role} must enter the BLESS insert through its sequenced tag")
    return lib,primers

FINAL_LIBRARY,SEQ_PRIMERS=bless_library()

# INFERRED standard vendor parts (2026-12-20 rule): the paper names the TruSeq DNA
# Sample Preparation Kit v2 (LT, single-index) but prints no adapter.  The TruSeq
# Universal and single-index Indexed Adapter orders and the PCR Primer 1.0/2.0 ends
# of the kit's PCR Primer Cocktail come from Illumina's published adapter sequences.
TRUSEQ_PCR_PRIMER_1 = il.TRUSEQ_P5_FULL
TRUSEQ_PCR_PRIMER_2 = il.P7


def truseq_adapter_parts(tag=""):
    """TruSeq universal (P5/Read 1) and single-index (Read 2/i7/P7) adapter oligos."""
    universal = (
        Segment(f"P5/Read 1 adapter arm{tag}", il.TRUSEQ_P5_FULL[:-13], "p5", inferred=True),
        Segment(f"universal paired core{tag}", il.TRUSEQ_P5_FULL[-13:-1], inferred=True),
        Segment(f"adapter 3′ dT{tag}", il.TRUSEQ_P5_FULL[-1], inferred=True),
    )
    indexed = (
        Segment(f"indexed paired core{tag}", il.CANONICAL_ARM_READ2[:12], inferred=True),
        Segment(f"Read 2 adapter arm{tag}", il.CANONICAL_ARM_READ2[12:], "r2", inferred=True),
        Segment(f"i7 sample index{tag}", "N" * 6, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_index_i7", "sample_index", "unknown")),
        Segment(f"P7 adapter end{tag}", il.P7_RC, "p7", inferred=True),
    )
    return universal, indexed


def truseq_adapter_scene():
    universal, indexed = truseq_adapter_parts()
    adapter = Scene()
    adapter.strand("universal", universal, label="INFERRED TruSeq universal adapter")
    adapter.anneal("indexed", indexed, to="universal",
                   pair=(indexed[0].name, universal[1].name), mod5="p",
                   unpaired=tuple(part.name for part in indexed[1:]),
                   label="INFERRED TruSeq single-index adapter (one six-base index per sample)")
    adapter.ligation_end("universal", universal[-1].name, kind="cohesive",
                         polarity="3-prime", owner="adapter")
    return adapter


def truseq_ligated_scene(tailed):
    """Y adapters joined to both dA ends of the tagged insert."""
    top_parts = tailed.strands["top"].segs
    bottom_parts = tailed.strands["bottom"].segs
    u1, i1 = truseq_adapter_parts()
    u2, i2 = truseq_adapter_parts(" (opposite end)")
    joined = Scene()
    joined.strand("ligated top", (*u1, *top_parts, *i1),
                  label="INFERRED adapter-ligated top strand")
    joined.anneal("ligated bottom", (*u2, *bottom_parts, *i2), to="ligated top",
                  pair=(bottom_parts[1].name, top_parts[1].name),
                  unpaired=(u1[0].name, *(p.name for p in i1[1:]),
                            u2[0].name, *(p.name for p in i2[1:])),
                  label="INFERRED adapter-ligated bottom strand")
    joined.junction("ligated top", u1[-1].name, top_parts[0].name, "adapter-to-insert bond")
    joined.junction("ligated top", top_parts[-1].name, i1[0].name, "insert-to-adapter bond")
    return joined

# Supplementary Table 5 marks the biotinylated base by cyan highlighting only (46th base,
# in the T7 loop); it prints no 5'-phosphate on L1/L3, and the Methods do not say whether
# the annealed linkers were phosphorylated, so no /5Phos/ is displayed.
BIOTIN_INDEX = 45


def oligos():
    return (f'L1 proximal hairpin — 5′-{BLESS_PROXIMAL[:BIOTIN_INDEX]}/iBiodT/{BLESS_PROXIMAL[BIOTIN_INDEX + 1:]}-3′ (5′-phosphate not stated)',
            f'L3 distal hairpin — 5′-{BLESS_DISTAL}-3′ (5′-phosphate not stated)',
            f'P1 proximal PCR primer — 5′-{BLESS_PCR_PROXIMAL}-3′',
            f'P3 distal PCR primer — 5′-{BLESS_PCR_DISTAL}-3′')


def _primer(name, bases):
    return (Segment(name, bases),)

def hairpin_reagent(sequence, *, proximal):
    # One covalent oligo; folding is declared by the paired HairpinTopology below
    # and shown in the public molecular-detail view, not a fictitious second oligo.
    sc=Scene()
    sc.strand("hairpin oligo",[Segment("first42nt stem",sequence[:STEM_NT]),
        Segment("hairpin loop",sequence[STEM_NT:-STEM_NT],note="internal biotin-dT in L1 only" if proximal else ""),
        Segment("opposite42nt stem",sequence[-STEM_NT:])],label="L1 proximal" if proximal else "L3 distal")
    return sc


def released_pcr_geometry():
    """Check P1/P3 against the paired portions retained after hairpin cleavage."""
    # NEB I-SceI cleaves the 18-base recognition site after bases 9 and 5,
    # measured in the recognition direction. The retained duplex on the
    # returning arm therefore starts 18 - 5 bases into its reverse site.
    reverse_site = revcomp("TAGGGATAACAGGGTAAT")
    paired_offset = len(reverse_site) - 5
    proximal = BLESS_PROXIMAL[BLESS_PROXIMAL.index(reverse_site) + paired_offset:]
    distal = BLESS_DISTAL[BLESS_DISTAL.index(reverse_site) + paired_offset:]
    template = Construct([
        Segment("retained proximal linker", proximal),
        role("break-to-random genomic DNA"),
        Segment("retained distal linker", revcomp(distal)),
    ], name="Paired region of the I-SceI-released fragment")
    return PCRGeometry.exact(
        template,
        PCRPrimer("P1", BLESS_PCR_PROXIMAL, anneal_nt=len(BLESS_PCR_PROXIMAL)),
        PCRPrimer("P3", BLESS_PCR_DISTAL, anneal_nt=len(BLESS_PCR_DISTAL)),
        statement="Both full primers land on the paired linker regions retained "
                  "after I-SceI release. Single-stranded cut ends and the native "
                  "genomic insert are outside this regional view.",
    )


def xhoi_retained_insert():
    """Representative P1/P3 insert after C^TCGAG cleavage at both tags."""
    site = "CTCGAG"
    def retained_tag(primer, name, feature_id):
        _, recognition_site, flank = primer.partition(site)
        if not recognition_site or site in flank:
            raise ValueError(f"{name} must have one XhoI site")
        return Segment(name, site[1:] + flank, "cbc",
                       feature=feature(feature_id, "feature_barcode", "fixed"))

    proximal = retained_tag(BLESS_PCR_PROXIMAL, "proximal tag", "proximal_break_end")
    distal = retained_tag(BLESS_PCR_DISTAL, "distal tag", "distal_fragment_end")
    insert = Segment("genomic insert", "X" * 24, placeholder=True,
                     note="Sequence and length vary")
    # The 5′ TCGA overhang is on opposite strands at the two ends.
    proximal_pair = Segment("paired proximal tag", revcomp(proximal.top[4:]))
    distal_pair = Segment("paired distal tag", revcomp(distal.top[4:]))
    view = Scene.duplex(
        [proximal, insert, distal_pair], on=insert.name,
        bottom=[distal, *complement_segments([insert]), proximal_pair],
        label="Selected XhoI-trimmed duplex",
    )
    return view


def truseq_repaired_insert(xhoi_view, *, tailed=False):
    """Fill the two 5′ overhangs of a representative XhoI-cut molecule."""
    proximal, insert, distal_pair = xhoi_view.strands["top"].segs
    distal = xhoi_view.strands["bottom"].segs[0]
    distal_fill = Segment("filled distal tag", revcomp(distal.top), inferred=True)
    proximal_fill = Segment("filled proximal tag", revcomp(proximal.top), inferred=True)
    top = [proximal, insert, distal_fill]
    bottom = [distal, *complement_segments([insert]), proximal_fill]
    if tailed:
        top.append(Segment("top 3′ dA", "A", inferred=True))
        bottom.append(Segment("bottom 3′ dA", "A", inferred=True))
    view = Scene.duplex(top, on=insert.name, bottom=bottom,
                        label="A-tailed BLESS insert" if tailed else "Blunt BLESS insert")
    if tailed:
        for strand in ("top", "bottom"):
            view.ligation_end(strand, f"{strand} 3′ dA", kind="cohesive",
                              polarity="3-prime", owner="substrate")
    return view


def protocol_graph():
    key = 'bless'
    source = SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    sample = graph.input("sample", "yeast cells" if key == "i-bless" else "intact fixed nuclei",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("DSB-bearing sample", (role("genomic DNA with native DSBs"),)),
                         primary=True)
    current = sample
    reviewed = ["sample"]
    if key == "i-bless":
        deproteinization = graph.input("deproteinization_condition",
                                       "agarose immobilization, spheroplasting and deproteinization condition",
                                       MaterialKind.CONDITION)
        protected = graph.product("protected_dna", "agarose-protected deproteinated yeast DNA",
                                  MaterialKind.MOLECULAR, state=sample.state)
        graph.react("immobilize", "Immobilize and deproteinate cells in agarose beads",
                    StepKind.DEPROTEINIZATION,
                    ((sample, InputRole.TEMPLATE),
                     (deproteinization, InputRole.CONDITION)), (protected,))
        current = protected
        reviewed.extend(("deproteinization_condition", "immobilize"))
    repair = graph.input("proximal_repair", "native-break blunting and phosphorylation enzyme mix",
                         MaterialKind.CATALYST)
    native_end = Scene.duplex([Segment("Genomic duplex near the native break", "X" * 24,
                                       placeholder=True)],
                              label="Representative repaired native break")
    native_end.strands["top"].mod5 = "P"
    native_end.strands["bottom"].mod5 = "P"
    repaired = graph.product("repaired_breaks", "blunt 5-prime-phosphorylated native breaks",
                             MaterialKind.MOLECULAR, state=native_end)
    graph.react("repair_breaks", "Blunt and 5-prime-phosphorylate native breaks",
                StepKind.END_REPAIR,
                ((current, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,))
    proximal = graph.input("proximal_adapter", "biotinylated proximal hairpin",
                           MaterialKind.ADAPTER,state=hairpin_reagent(BLESS_PROXIMAL,proximal=True),
                           chemical_state=PROXIMAL_TOPOLOGY)
    proximal_ligase = graph.input("proximal_ligase", "proximal-hairpin DNA ligase",
                                  MaterialKind.CATALYST)
    labelled = graph.product("proximal_labelled", "proximal-hairpin-labelled native breaks",
                             MaterialKind.MOLECULAR,
                             state=molecule("proximal-labelled break", (
                                 role("biotinylated proximal hairpin"),
                                 role("break-adjacent genomic DNA")),
                                 junctions=(("biotinylated proximal hairpin",
                                             "break-adjacent genomic DNA",
                                             "proximal ligation"),)))
    graph.react("ligate_proximal", "Ligate the proximal hairpin in situ",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (proximal, InputRole.STRUCTURAL),
                 (proximal_ligase, InputRole.CATALYST)), (labelled,),
                geometry=reported_adapter_end(
                    "BLESS proximal hairpin", kind="blunt",
                    substrate_scenes=(repaired.state,),
                    statement="The repaired native DSB is blunt and 5′ phosphorylated before proximal-hairpin ligation."))
    fragmentation = graph.input("fragmentation_enzyme", "HaeIII (6 U per million fixed cells, 18-20 h, 16 °C)",
                                MaterialKind.CATALYST)
    fragments = graph.product("fragments", "proximal-labelled break-to-HaeIII-site fragments",
                              MaterialKind.MOLECULAR, state=labelled.state)
    graph.react("fragment", "Extract gDNA and fragment it with HaeIII after proximal break labelling",
                StepKind.DIGESTION,
                ((labelled, InputRole.TEMPLATE), (fragmentation, InputRole.CATALYST)),
                (fragments,))
    streptavidin = graph.input("streptavidin", "streptavidin capture beads",
                               MaterialKind.SELECTION)
    captured = graph.product("captured", "captured proximal-labelled break fragments",
                             MaterialKind.MOLECULAR, state=fragments.state)
    rejected = graph.product("uncaptured", "unlabelled genomic fragments", MaterialKind.WASTE)
    graph.react("capture", "Capture proximal-labelled molecules on streptavidin",
                StepKind.AFFINITY_CAPTURE,
                ((fragments, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, rejected))
    graph.discard(rejected, "does not retain the biotinylated native-break adapter")
    distal = graph.input("distal_adapter", "distinct distal hairpin",
                         MaterialKind.ADAPTER,state=hairpin_reagent(BLESS_DISTAL,proximal=False),
                         chemical_state=DISTAL_TOPOLOGY)
    distal_ligase = graph.input("distal_ligase", "distal-hairpin DNA ligase",
                                MaterialKind.CATALYST)
    dual = graph.product("dual", "dual-hairpin break fragments", MaterialKind.MOLECULAR,
                         state=molecule("dual-hairpin break fragment", (
                             role("proximal hairpin"), role("break-to-random genomic DNA"),
                             role("distal hairpin")),
                             junctions=(("proximal hairpin", "break-to-random genomic DNA",
                                         "native-break ligation"),
                                        ("break-to-random genomic DNA", "distal hairpin",
                                         "distal ligation"))))
    graph.react("ligate_distal", "Ligate the distinct distal hairpin on the beads",
                StepKind.LIGATION,
                ((captured, InputRole.TEMPLATE), (distal, InputRole.STRUCTURAL),
                 (distal_ligase, InputRole.CATALYST)), (dual,),
                geometry=reported_adapter_end(
                    "BLESS distal hairpin", kind="blunt",
                    substrate_scenes=(captured.state,),
                    statement="The distal hairpin is ligated directly to the HaeIII-created end of captured fragments; the Methods describe no separate distal blunting step, and HaeIII (GG^CC) cuts blunt."))
    iscei = graph.input("iscei", "I-SceI hairpin-release nuclease", MaterialKind.CATALYST)
    pcr_geometry = released_pcr_geometry()
    released = graph.product("released", "linearized dual-tag break inserts",
                             MaterialKind.MOLECULAR, state=pcr_geometry.template)
    graph.react("linearize", "Linearize the captured hairpin product with I-SceI",
                StepKind.DIGESTION,
                ((dual, InputRole.TEMPLATE), (iscei, InputRole.CATALYST)), (released,))
    p1 = graph.input("bless_p1", "P1 proximal PCR primer (Supplementary Table 5)",
                     MaterialKind.OLIGO, state=_primer("P1", BLESS_PCR_PROXIMAL))
    p3 = graph.input("bless_p3", "P3 distal PCR primer (Supplementary Table 5)",
                     MaterialKind.OLIGO, state=_primer("P3", BLESS_PCR_DISTAL))
    phusion = graph.input("phusion", "Phusion polymerase (18 cycles, Ta 55 °C)",
                          MaterialKind.CATALYST)
    amplified = graph.product("amplified", "P1/P3-amplified BLESS fragments",
                              MaterialKind.MOLECULAR, state=Construct([
                                  Segment("P1-defined proximal end", BLESS_PCR_PROXIMAL),
                                  role("break-to-random genomic DNA"),
                                  Segment("P3-defined distal end", revcomp(BLESS_PCR_DISTAL)),
                              ], name="Representative P1/P3 amplification product"))
    graph.react("bless_pcr", "Amplify released fragments with linker-specific primers P1/P3",
                StepKind.PCR,
                ((released, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                 (p3, InputRole.STRUCTURAL), (phusion, InputRole.CATALYST)), (amplified,),
                geometry=pcr_geometry)
    gel = graph.input("gel_conditions", "Source gel extraction", MaterialKind.CONDITION)
    purified = graph.product("purified_pcr", "Gel-purified P1/P3 amplicons",
                             MaterialKind.MOLECULAR, state=amplified.state)
    excluded = graph.product("pcr_gel_excluded", "Material excluded from the amplicon fraction",
                             MaterialKind.WASTE)
    graph.react("purify_pcr", "Recover PCR products by gel extraction", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (gel, InputRole.CONDITION)),
                (purified, excluded))
    graph.discard(excluded, "Only the extracted amplicon fraction enters XhoI digestion.")
    xhoi = graph.input("xhoi", "XhoI tag-trimming nuclease", MaterialKind.CATALYST)
    trimmed_view = xhoi_retained_insert()
    trimmed = graph.product("trimmed", "Selected digested insert with excised ends in the mixture",
                            MaterialKind.MOLECULAR, state=trimmed_view)
    graph.react("trim_tags", "Cut with XhoI to expose tagged 5′ cohesive ends",
                StepKind.DIGESTION,
                ((purified, InputRole.TEMPLATE), (xhoi, InputRole.CATALYST)), (trimmed,))
    kit_input = graph.product("kit_input", "Gel-purified break inserts after XhoI",
                              MaterialKind.MOLECULAR, state=trimmed_view)
    excluded = graph.product("trim_gel_excluded", "Material excluded from the trimmed fraction",
                             MaterialKind.WASTE)
    graph.react("purify_trimmed", "Recover trimmed inserts by gel extraction", StepKind.CLEANUP,
                ((trimmed, InputRole.TEMPLATE), (gel, InputRole.CONDITION)),
                (kit_input, excluded))
    graph.discard(excluded, "Only the extracted trimmed fraction enters TruSeq preparation.")
    end_mix = graph.input("truseq_end_mix", "TruSeq End Repair Mix",
                          MaterialKind.CATALYST, source=TRUSEQ_V2_GUIDE)
    blunt = graph.product("truseq_blunt", "Representative filled-in XhoI insert",
                          MaterialKind.MOLECULAR, state=truseq_repaired_insert(trimmed_view),
                          inferred=True, source=TRUSEQ_V2_GUIDE)
    graph.react("truseq_repair", "INFERRED — fill the opposed 5′ XhoI overhangs",
                StepKind.END_REPAIR,
                ((kit_input, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (blunt,), source=TRUSEQ_V2_GUIDE)
    tail_mix = graph.input("truseq_a_tail_mix", "TruSeq A-Tailing Mix",
                           MaterialKind.CATALYST, source=TRUSEQ_V2_GUIDE)
    tailed = graph.product("truseq_tailed", "Representative insert with two opposed 3′ dA ends",
                           MaterialKind.MOLECULAR,
                           state=truseq_repaired_insert(trimmed_view, tailed=True),
                           inferred=True, source=TRUSEQ_V2_GUIDE)
    graph.react("truseq_tail", "INFERRED — add one 3′ dA to each strand",
                StepKind.TAILING,
                ((blunt, InputRole.TEMPLATE), (tail_mix, InputRole.CATALYST)),
                (tailed,), source=TRUSEQ_V2_GUIDE)
    adapter_state = truseq_adapter_scene()
    adapter = graph.input("truseq_adapter", "INFERRED TruSeq LT single-index Y adapter (kit v2)",
                          MaterialKind.ADAPTER, state=adapter_state, inferred=True, source=TRUSEQ_V2_GUIDE)
    ligase = graph.input("truseq_ligase", "TruSeq ligation mix",
                         MaterialKind.CATALYST, source=TRUSEQ_V2_GUIDE)
    shell = truseq_ligated_scene(tailed.state)
    ligated = graph.product("truseq_ligated", "INFERRED TruSeq Y-adapter-ligated BLESS insert",
                            MaterialKind.MOLECULAR, state=shell, inferred=True, source=TRUSEQ_V2_GUIDE)
    graph.react("truseq_ligate", "INFERRED — ligate TruSeq adapters to the BLESS insert",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapter.state,
                    statement="The kit guide establishes the 3′ dA/3′ dT contact. The adapter strands are the "
                              "standard TruSeq universal and single-index orders (inferred); the paper does not "
                              "report which six-base index each sample received."),
                source=TRUSEQ_V2_GUIDE)
    cleanup = graph.input("truseq_ligation_cleanup_beads", "Guide-reference AMPure ligation cleanup",
                          MaterialKind.SELECTION, source=TRUSEQ_V2_GUIDE, inferred=True)
    recovered = graph.product("truseq_recovered_ligation", "Retained guide-reference ligation eluate",
                              MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    excluded = graph.product("truseq_ligation_cleanup_waste", "Excluded ligation cleanup fractions",
                             MaterialKind.WASTE)
    graph.react("truseq_recover_ligation", "INFERRED — recover the ligated material before PCR",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (recovered, excluded), changes_molecule=False, source=TRUSEQ_V2_GUIDE)
    graph.discard(excluded, "Excluded in the guide-reference recovery; the guide does not characterise the removed fragment classes.")
    graph.declare_reviewed_scope((cleanup.id, "truseq_recover_ligation"), TRUSEQ_V2_GUIDE)
    cocktail = graph.input("truseq_primers", "TruSeq PCR Primer Cocktail",
                           MaterialKind.MOLECULAR, source=TRUSEQ_V2_GUIDE)
    p5 = graph.product("truseq_p5_primer", "INFERRED PCR Primer 1.0 (P5 end) in the cocktail",
                       MaterialKind.OLIGO, state=Construct((Segment("PCR Primer 1.0", TRUSEQ_PCR_PRIMER_1, "p5", inferred=True),), name="PCR Primer 1.0"),
                       inferred=True, source=TRUSEQ_V2_GUIDE)
    p7 = graph.product("truseq_p7_primer", "INFERRED PCR Primer 2.0 (P7 end) in the cocktail",
                       MaterialKind.OLIGO, state=Construct((Segment("PCR Primer 2.0", TRUSEQ_PCR_PRIMER_2, "p7", inferred=True),), name="PCR Primer 2.0"),
                       inferred=True, source=TRUSEQ_V2_GUIDE)
    graph.react("truseq_primer_components", "PCR cocktail component inventory",
                StepKind.GENERIC, ((cocktail, InputRole.TEMPLATE),), (p5, p7),
                changes_molecule=False, source=TRUSEQ_V2_GUIDE)
    pcr_mix = graph.input("truseq_pcr_mix", "TruSeq PCR Master Mix",
                          MaterialKind.CATALYST, source=TRUSEQ_V2_GUIDE)
    library = graph.product("library_library", TITLE + " representative TruSeq library",
                            MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True)
    graph.react("truseq_enrich", "INFERRED — representative kit PCR enrichment",
                StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (pcr_mix, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.exact(
                    Construct(recovered.state.strands["ligated top"].segs, name="INFERRED Y-ligated BLESS insert"),
                    PCRPrimer("PCR Primer 1.0", TRUSEQ_PCR_PRIMER_1, anneal_nt=25, inferred=True),
                    PCRPrimer("PCR Primer 2.0", TRUSEQ_PCR_PRIMER_2, anneal_nt=len(TRUSEQ_PCR_PRIMER_2), inferred=True),
                    statement="INFERRED — the kit cocktail's PCR Primer 1.0 and 2.0 ends anneal to the adapter "
                              "P5/Read 1 and P7 arms. The paper does not state whether or how many PCR cycles "
                              "were used after ligation."), source=TRUSEQ_V2_GUIDE)
    graph.declare_reviewed_scope((
        "truseq_end_mix", "truseq_repair", "truseq_a_tail_mix", "truseq_tail",
        "truseq_adapter", "truseq_ligase", "truseq_ligate", "truseq_primers",
        "truseq_primer_components", "truseq_pcr_mix", "truseq_enrich",
    ), TRUSEQ_V2_GUIDE)
    size_sample = graph.product("truseq_bioanalyzer_sample", "Bioanalyzer High Sensitivity DNA aliquot",
                                MaterialKind.QC)
    quant_sample = graph.product("truseq_kapa_sample", "KAPA library qPCR aliquot", MaterialKind.QC)
    sequencing_stock = graph.product("retained_hiseq_library", "Retained BLESS library for HiSeq acquisition",
                                     MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("allocate_truseq_qc", "Allocate separate sizing and quantification aliquots",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),),
                (sequencing_stock, size_sample, quant_sample), source=source, changes_molecule=False)
    graph.mark_terminal(Terminal(size_sample.id, Disposition.QC, "Published Bioanalyzer sizing."))
    graph.mark_terminal(Terminal(quant_sample.id, Disposition.QC, "Published KAPA qPCR quantification."))
    graph.sequence(sequencing_stock, SequencingPlan(library=sequencing_stock.state, primers=tuple(SEQ_PRIMERS),
                                           acquired_roles=("Read 1", "Read 2"),
                                           unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="Representative paired-end HiSeq2000 N1/N2 branch from Supplementary Table1; most other BLESS libraries use GAII single-end sequencing. No index acquisition/length or read cycles are inferred from this kit shell."))
    reviewed.extend(("proximal_repair", "repair_breaks", "proximal_adapter",
                     "proximal_ligase", "ligate_proximal", "fragmentation_enzyme",
                     "fragment", "streptavidin", "capture", "distal_adapter", "distal_ligase",
                     "ligate_distal", "iscei", "linearize", "bless_p1", "bless_p3", "phusion",
                     "bless_pcr", "gel_conditions", "purify_pcr", "xhoi", "trim_tags",
                     "purify_trimmed",
                     "library_library", "allocate_truseq_qc", "retained_hiseq_library"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


STEM_NT = 42
PROXIMAL_TOPOLOGY = HairpinTopology(
    "BLESS L1 proximal hairpin", BLESS_PROXIMAL, 0,
    len(BLESS_PROXIMAL) - STEM_NT, STEM_NT,
    colour="var(--c-r1)")
DISTAL_TOPOLOGY = HairpinTopology(
    "BLESS L3 distal hairpin", BLESS_DISTAL, 0,
    len(BLESS_DISTAL) - STEM_NT, STEM_NT,
    colour="var(--c-r2)")
