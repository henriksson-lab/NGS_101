"""meta3C restriction-ligation library from mixed microbial populations."""
from chemdraw import Construct, Scene, Segment, feature
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from chemdraw import revcomp
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role
from protocol_views import SourceRead
TITLE="meta3C — metagenomic chromosome-conformation capture"
NOTES="01_meta3c.html"
SOURCE='Defining source: <a href="https://doi.org/10.7554/eLife.03318">Marbouty et al., <i>eLife</i> (2014)</a>.'
SUMMARY="Crosslinked cells from an intact microbial mixture are restriction-digested and diluted-ligated; ordinary shotgun library construction preserves both contact junctions and unligated genomic fragments without biotin enrichment."
MM70="GTANNNNNNAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
MM71="ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNNTACT"
MM76="CAGNNNNNNAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
MM77="ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNNCTGT"
def oligos():
    return [f"<b>{name}</b> (Table 1, 5′→3′): <code>{sequence}</code>"
            for name, sequence in (("MM70, yeast/river", MM70), ("MM71, yeast/river", MM71),
                                   ("MM76, bacteria", MM76), ("MM77, bacteria", MM77))]
PE_REFERENCE = "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm"


def adapted_strand():
    """Keep contiguous Table 1 intervals without assigning the ligation-end chemistry."""
    umi = feature("adapter_n6", "umi", "random",
                  note="Methods: six Ns on each adapter collapse PCR duplicates")
    tag = feature("meta3c_library_tag", "inline_barcode", "fixed",
                  note="Methods: small tag in the custom adapters demultiplexes libraries")
    return (
        Segment("MM77 PE site", MM77[:33]),
        Segment("Read 1 N6", MM77[33:39], feature=umi),
        Segment("Read 1 tag", MM77[39:42], feature=tag),
        Segment("MM77 terminal T", MM77[42:]),
        role("3C fragment and ligation register"),
        Segment("Read 2 tag", MM76[:3], feature=tag),
        Segment("Read 2 N6", MM76[3:9], feature=umi),
        Segment("MM76 PE site", MM76[9:]),
    )


# Standard Illumina PE PCR Primers 1.0 and 2.0 (Illumina adapter-sequence document). The
# eLife Methods name the PE kit without printing the PCR primers; the custom MM76/MM77
# adapters carry exactly the 33-base PE contacts these primers use, so they are drawn inferred.
PE_PCR_PRIMER_1 = il.TRUSEQ_P5_FULL
PE_PCR_PRIMER_2 = il.PE_PCR_PRIMER_2
if not (PE_PCR_PRIMER_1.endswith(MM77[:33]) and revcomp(PE_PCR_PRIMER_2).startswith(MM76[9:])):
    raise AssertionError("PE PCR primers do not land on the printed MM76/MM77 PE intervals")
ADAPTED_INTERVAL = Construct(adapted_strand(), name="inferred custom-adapter-ligated strand")
FINAL_LIBRARY = Construct((
    Segment("P5 (PE PCR Primer 1.0 tail)", PE_PCR_PRIMER_1[:-33], "p5", inferred=True),
    *adapted_strand(),
    Segment("PE PCR Primer 2.0 tail and P7 (rc)", revcomp(PE_PCR_PRIMER_2)[33:], "p7", inferred=True),
), name="inferred meta3C library")
SEQ_PRIMERS = (
    sp.custom("Read 1", "Candidate PE Read 1 contact", il.TRUSEQ_READ1, PE_REFERENCE,
              "The 33-base reference primer matches the complement of the printed MM77 interval."),
    sp.custom("Read 2", "Candidate PE Read 2 contact", il.PE_READ2_PRIMER, PE_REFERENCE,
              "The 33-base 3′ interval matches MM76. Pairing of the outer four bases remains open."),
)
CAVEAT = ("The graph follows the bacterial MM76–MM77 library. Table 1 also lists separate "
          "yeast and river libraries. The outer P5 and P7 ends come from the standard Illumina "
          "PE PCR primers and are inferred; the paper does not print its PCR primers.")
SEQUENCING_ENDING = "HiSeq2000 paired-end (Methods 2 × 100; Results gives 2 × 104 for the bacterial library); inline tags demultiplex libraries and six random bases on each adapter identify PCR duplicates."
SEQUENCING_INTRO = ("The historical Illumina PE primer reference supports the candidate entry windows "
                    "on the printed adapters. The occupied study contacts and exact read cycles remain open.")
READ_SPECS = tuple(SourceRead(
    r, "unassigned",
    "Genomic or contact-junction sequence with adapter-derived N6 and inline tag. "
    "The candidate entry puts N6 before the tag; the Methods describe a tag at the beginning.",
    "extract_then_include") for r in ("Read 1", "Read 2"))


def bacterial_adapters():
    """Table 1 bacterial ordering strands, split only where the paper assigns meaning."""
    umi = feature("adapter_n6", "umi", "random",
                  note="Methods: six Ns on each adapter collapse PCR duplicates")
    tag = feature("meta3c_library_tag", "inline_barcode", "fixed",
                  note="Methods: small tag in the custom adapters demultiplexes libraries")
    sc = Scene()
    # Independent ordering strands: this does not assert annealed geometry.
    sc.strand("MM76", [Segment("MM76 tag", MM76[:3], feature=tag),
                       Segment("MM76 N6", MM76[3:9], feature=umi),
                       Segment("MM76 PE adapter", MM76[9:])],
              label="MM76 (ordering strand)")
    sc.strand("MM77", [Segment("MM77 PE adapter", MM77[:33]),
                       Segment("MM77 N6", MM77[33:39], feature=umi),
                       Segment("MM77 tag", MM77[39:42], feature=tag),
                       # Extra 3' base beyond the MM76-complementary region; the
                       # paper assigns it no meaning (T-overhang role is inferred in notes).
                       Segment("MM77 3' T", MM77[42:])],
              label="MM77 (ordering strand)")
    return sc
FINAL_CAPTION = "INFERRED — bacterial meta3C library with standard Illumina PE PCR ends"


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    sample = graph.input(
        "microbial_community", "mixed microbial community", MaterialKind.BIOLOGICAL,
        state=molecule("mixed microbial cells", (role("species-resolved chromosomes"),)),
        primary=True)
    formaldehyde = graph.input("formaldehyde", "3% formaldehyde, 30 min RT + 30 min 4 °C; 0.25 M glycine quench 5 min RT + 15 min 4 °C",
                               MaterialKind.CONDITION)
    fixed = graph.product("fixed_chromatin", "cross-linked microbial chromatin",
                          MaterialKind.MOLECULAR, state=sample.state)
    graph.react("crosslink", "Cross-link the intact microbial community",
                StepKind.CROSS_LINKING,
                ((sample, InputRole.TEMPLATE), (formaldehyde, InputRole.CONDITION)),
                (fixed,))

    lysis = graph.input("lysis", "Ready-Lyse lysozyme 20 min RT, then 0.5% SDS 10 min RT",
                        MaterialKind.CONDITION)
    lysed = graph.product("lysed_chromatin", "lysed cross-linked chromatin",
                          MaterialKind.MOLECULAR, state=fixed.state)
    graph.react("lyse", "Lyse fixed cells (bacterial library)", StepKind.PERMEABILIZATION,
                ((fixed, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (lysed,))
    restriction_enzyme = graph.input(
        "restriction_enzyme", "HpaII 100 U in NEBuffer 1 + 1% Triton X-100, 3 h 37 °C (selected bacterial demonstration; yeast DpnII, river HaeIII)",
        MaterialKind.CATALYST)
    digested = graph.product("digested_chromatin", "restriction-digested fixed chromatin",
                             MaterialKind.MOLECULAR, state=fixed.state)
    graph.react("digest", "Digest fixed chromatin", StepKind.DIGESTION,
                ((lysed, InputRole.TEMPLATE),
                 (restriction_enzyme, InputRole.CATALYST)), (digested,))

    ligase = graph.input("proximity_ligase", "T4 DNA ligase, 125 U in 8 ml per aliquot, 4 h 16 °C",
                         MaterialKind.CATALYST)
    pool = graph.product(
        "three_c_pool", "3C pool containing contact junctions and ordinary genomic fragments",
        MaterialKind.MOLECULAR,
        state=molecule("meta3C molecular pool", (
            role("within-cell restriction-junction contact products"),
            role("unligated genomic restriction fragments retained for shotgun coverage"))))
    graph.react("proximity_ligation", "Dilute-ligate proximal restriction ends",
                StepKind.PROXIMITY_LIGATION,
                ((digested, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (pool,))

    reversal = graph.input("crosslink_reversal", "proteinase K / EDTA cross-link reversal, followed by precipitation, RNase and phenol–chloroform recovery",
                           MaterialKind.CONDITION)
    purified = graph.product("purified_three_c", "de-cross-linked meta3C DNA pool",
                             MaterialKind.MOLECULAR, state=pool.state)
    reversal_waste = graph.product(
        "reversal_waste", "digested protein, RNase-degraded RNA, phenol–chloroform phases and precipitation supernatants",
        MaterialKind.WASTE)
    graph.react("reverse_crosslinks", "Reverse cross-links and recover DNA",
                StepKind.DEPROTEINIZATION,
                ((pool, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)),
                (purified, reversal_waste))
    graph.discard(reversal_waste, "removed by proteinase K/RNase digestion, extraction and precipitation")
    covaris = graph.input("covaris", "Covaris S220 shearing of 5 µg 3C DNA", MaterialKind.CONDITION)
    sheared = graph.product("sheared_three_c", "sheared meta3C DNA pool",
                            MaterialKind.MOLECULAR, state=purified.state)
    graph.react("shear", "Shear the recovered 3C pool", StepKind.FRAGMENTATION,
                ((purified, InputRole.TEMPLATE), (covaris, InputRole.CONDITION)), (sheared,))

    qiaquick = graph.input("qiaquick", "QIAquick column recovery", MaterialKind.SELECTION)
    recovered = graph.product("column_recovered", "column-purified sheared DNA",
                              MaterialKind.MOLECULAR, state=sheared.state)
    column_flow = graph.product("column_flowthrough", "QIAquick flow-through and washes",
                                MaterialKind.WASTE)
    graph.react("column_cleanup", "Recover sheared DNA on QIAquick columns", StepKind.CLEANUP,
                ((sheared, InputRole.TEMPLATE), (qiaquick, InputRole.SELECTION)),
                (recovered, column_flow))
    graph.discard(column_flow, "unbound material removed by the column")
    kit = graph.input("library_kit", "Illumina PE-930-1001 processing reagents", MaterialKind.CONDITION)
    prepared = graph.product("kit_prepared", "kit-processed DNA before custom-adapter ligation",
                             MaterialKind.MOLECULAR)
    graph.react("kit_processing", "Process DNA with PE-930-1001 before ligation", StepKind.MAGIC,
                ((recovered, InputRole.TEMPLATE), (kit, InputRole.CONDITION)), (prepared,),
                reason="The article names PE-930-1001. Its revision and the terminal prep steps used in this adaptation remain open.")
    adapter = graph.input(
        "paired_end_adapter", "bacterial custom paired-end adapter pair MM76/MM77 (Table 1)",
        MaterialKind.ADAPTER, state=bacterial_adapters(),
        source=SOURCE + " (both adapter oligos printed in Table 1; ligation-end geometry not specified)")
    adapter_ligase = graph.input("adapter_ligase", "T4 DNA ligase for custom PE adapter ligation",
                                 MaterialKind.CATALYST)
    ligated = graph.product("adapter_ligated", "adapter-ligated meta3C fragments",
                            MaterialKind.MOLECULAR, state=ADAPTED_INTERVAL, inferred=True,
                            source="eLife Table 1 and Illumina's PE DNA oligo register. End chemistry remains open.")
    ligation_program = graph.input("ligation_program", "3 h at room temperature, then 65 °C for 20 min",
                                   MaterialKind.CONDITION, source=SOURCE)
    graph.react("ligate_adapters", "Ligate the custom PE adapters to the fragments",
                StepKind.LIGATION,
                ((prepared, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST), (ligation_program, InputRole.CONDITION)), (ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The defining paper names custom paired-end adapters but does not print their ligation-end geometry."))
    size_matrix = graph.input("size_selection", "PippinPrep 400–800 bp size selection",
                              MaterialKind.SELECTION)
    selected = graph.product("selected_fragments", "size-selected adapter-ligated fragments",
                             MaterialKind.MOLECULAR, state=ligated.state)
    rejected = graph.product("rejected_sizes", "out-of-range library fragments",
                             MaterialKind.WASTE)
    graph.react("size_select", "PippinPrep: retain 400–800 bp fragments",
                StepKind.SELECTION,
                ((ligated, InputRole.TEMPLATE), (size_matrix, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "falls outside the retained library-size range")

    forward = graph.input("pcr_forward", "Illumina PE PCR Primer 1.0 (inferred standard)",
                          MaterialKind.OLIGO, inferred=True, source=PE_REFERENCE,
                          state=Construct([Segment("PE PCR Primer 1.0", PE_PCR_PRIMER_1, "p5", inferred=True)]))
    reverse = graph.input("pcr_reverse", "Illumina PE PCR Primer 2.0 (inferred standard)",
                          MaterialKind.OLIGO, inferred=True, source=PE_REFERENCE,
                          state=Construct([Segment("PE PCR Primer 2.0", PE_PCR_PRIMER_2, "p7", inferred=True)]))
    pe_geometry = lambda: PCRGeometry.exact(
        ADAPTED_INTERVAL, PCRPrimer("PE PCR Primer 1.0", PE_PCR_PRIMER_1, 33, inferred=True),
        PCRPrimer("PE PCR Primer 2.0", PE_PCR_PRIMER_2, 33, inferred=True),
        statement="INFERRED — the standard Illumina PE PCR primers pair with the 33-base PE "
                  "intervals printed in MM77 and MM76 (Table 1). The paper does not print its PCR primers.")
    polymerase = graph.input("pcr_polymerase", "library PCR polymerase (not named in the paper)",
                             MaterialKind.CATALYST)
    trial = graph.product("trial_template", "Size-selected material allocated to test PCRs",
                          MaterialKind.MOLECULAR, state=selected.state)
    production = graph.product("production_template", "Size-selected material for eight production PCRs",
                               MaterialKind.MOLECULAR, state=selected.state)
    graph.react("allocate_pcr", "Separate test and production library material", StepKind.SPLIT,
                ((selected, InputRole.TEMPLATE),), (trial, production), changes_molecule=False)
    trial_amplified = graph.product("trial_amplified", "Test PCR products used to choose the cycle count",
                                    MaterialKind.MOLECULAR)
    graph.react("trial_pcr", "Run test PCRs on the size-selected library", StepKind.PCR,
                ((trial, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (trial_amplified,), geometry=pe_geometry())
    assessment = graph.product("trial_assessment", "Test PCR assessment", MaterialKind.QC)
    cycles = graph.product("cycle_decision", "Production cycle count selected from the test reactions",
                           MaterialKind.CONDITION)
    graph.react("assess_trial", "Use the test PCRs to select production cycles", StepKind.GENERIC,
                ((trial_amplified, InputRole.TEMPLATE),), (assessment, cycles), changes_molecule=False)
    graph.mark_terminal(Terminal(assessment.id, Disposition.QC,
                                "Analytical assessment outside the production library."))
    library = graph.product(
        "amplified_library", "PCR-amplified meta3C library",
        MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True,
        source=SOURCE + " (documented custom adapter intervals; outer PCR-derived arms unassigned)")
    graph.react("library_pcr", "Amplify the production library in eight reactions at the selected cycle count", StepKind.PCR,
                ((production, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (cycles, InputRole.CONDITION)),
                (library,), geometry=pe_geometry())
    minelute = graph.input("minelute", "Qiagen MinElute column recovery", MaterialKind.SELECTION)
    clean = graph.product("sequencing_library", "MinElute-purified meta3C sequencing library",
                          MaterialKind.LIBRARY, state=library.state, inferred=True)
    pcr_flow = graph.product("minelute_flowthrough", "MinElute flow-through and washes",
                             MaterialKind.WASTE)
    graph.react("final_cleanup", "Recover PCR products on MinElute columns", StepKind.CLEANUP,
                ((library, InputRole.TEMPLATE), (minelute, InputRole.SELECTION)),
                (clean, pcr_flow))
    graph.discard(pcr_flow, "unbound PCR-reaction material removed by the column")
    graph.sequence(clean, SequencingPlan(
        library=clean.state, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        limitation="Both distal PCR-derived ends and the occupied study primer registers remain open."))
    graph.annotate(SourceDiscrepancy(
        "sequencing_library", "Published read lengths differ for the bacterial library",
        (SourceClaim("Results, first meta3C paragraph (PMC4381813 JATS line 129)",
                     "bacterial mix sequenced on HiSeq2000, paired end 2 × 104 bp"),
         SourceClaim("Materials and methods, Illumina sequencing (PMC4381813 JATS line 393)",
                     "libraries sequenced on HiSeq2000, PE 2 × 100")),
        "The model records both values and does not assign one acquired cycle count.",
        "Both statements are in the published eLife article (identical in the eLife v1 XML).",
        "The article does not say whether 104 includes extra cycles or the Methods value is generic; the river library reports 91 useful bases."))
    graph.declare_reviewed_scope((
        "microbial_community", "formaldehyde", "crosslink", "restriction_enzyme",
        "digest", "lysis", "lyse", "proximity_ligase", "proximity_ligation", "crosslink_reversal",
        "reverse_crosslinks", "covaris", "shear", "paired_end_adapter",
        "adapter_ligase", "ligation_program", "ligate_adapters", "size_selection", "size_select",
        "pcr_forward", "pcr_reverse", "pcr_polymerase", "allocate_pcr", "trial_pcr",
        "assess_trial", "cycle_decision", "library_pcr",
        "sequencing_library", "qiaquick", "column_cleanup", "library_kit", "kit_processing",
        "minelute", "final_cleanup"), SOURCE)
    return graph.require_publishable()
