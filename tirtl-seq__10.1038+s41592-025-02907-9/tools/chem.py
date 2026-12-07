from types import SimpleNamespace
from chemdraw import Segment, feature, revcomp
import illumina as il
import nextera as nx
from pcr import PCRGeometry, PCRPrimer
import seqprimers as sp
from protocol_model import chain

from readout_protocols import Construct, Definition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, _authority, _unavailable, molecule, role
DEFINITION = Definition("TIRTL-seq — throughput-intensive rapid TCR library sequencing",
        "10.1038/s41592-025-02907-9", "Pogorelyy et al., Nature Methods (2026)",
        "Miniaturized plate RT, multiplex V/C amplification, plate barcodes and well-specific UDIs generate deep alpha/beta TCR repertoires whose chain pairs are inferred across replicate wells.",
        "TCR insert reads are associated with the PCR-I plate barcode and PCR-II well UDI pair.",
        "01_tirtl_seq.html")


METHODS = "Methods, TIRTL-seq library preparation (PMC12791010 JATS)"
SUPP1 = "Supplementary Data 1 (41592_2025_2907_MOESM3_ESM.xls)"


def _tirtl_graph(d: Definition, final: Construct) -> ProtocolGraph:
    source = _authority(d)
    graph = ProtocolGraph(d.title, authority=source)
    cells = graph.input(
        "replicate_well_cells", "T cells dispensed across 384 replicate wells",
        MaterialKind.BIOLOGICAL,
        state=molecule("cells distributed across replicate wells", (role("T-cell RNA"),)),
        primary=True, source=f"{source}; {METHODS}")
    lysis = graph.input("lysis_condition",
                        "0.1% Triton X-100 lysis/RT mix under Vapor-Lock overlay",
                        MaterialKind.CONDITION, source=f"{source}; {METHODS}")
    rt_primers = graph.input("rt_primer_pool",
                             "random hexamer and oligo(dT) RT primers (Thermo; sequences not printed)",
                             MaterialKind.OLIGO, source=f"{source}; {METHODS}")
    reverse_transcriptase = graph.input("reverse_transcriptase",
                                       "Maxima H Minus reverse transcriptase",
                                       MaterialKind.CATALYST, source=f"{source}; {METHODS}")
    cdna = graph.product(
        "tcr_cdna", "first-strand cDNA including TCR alpha/beta",
        MaterialKind.MOLECULAR,
        state=molecule("TCR cDNA", (role("TCR-alpha cDNA"), role("TCR-beta cDNA"))))
    graph.react(
        "reverse_transcription",
        "Lyse and reverse-transcribe in each well (42 C 5 min, 25 C 10 min, 50 C 60 min, 94 C 5 min)",
        StepKind.REVERSE_TRANSCRIPTION,
        ((cells, InputRole.TEMPLATE), (lysis, InputRole.CONDITION),
         (rt_primers, InputRole.STRUCTURAL),
         (reverse_transcriptase, InputRole.CATALYST)), (cdna,),
        source=f"{source}; {METHODS}")

    vc_forward = graph.input("vc_forward_pool",
                             "88 V-segment PCR-I primers with the Nextera Read 2 (P7-side) arm",
                             MaterialKind.OLIGO, source=f"{source}; {SUPP1}, sheet Vmix_PCRI_forward")
    vc_reverse = graph.input("vc_reverse_pool",
                             "TRAC/TRBC PCR-I primers with the Nextera Read 1 (P5-side) arm and a plate barcode",
                             MaterialKind.OLIGO, source=f"{source}; {SUPP1}, sheet C_PCRI_reverse")
    pcr1_polymerase = graph.input("pcr1_polymerase", "KAPA2G Fast Multiplex Mix",
                                  MaterialKind.CATALYST, source=f"{source}; {METHODS}")
    pcr1 = graph.product(
        "pcr1_product", "plate-barcoded TCR C-to-V amplicons",
        MaterialKind.MOLECULAR,
        state=PCR1_AMPLICON)
    graph.react(
        "pcr1", "Multiplex PCR I in the RT well (20 cycles, 59 C anneal)",
        StepKind.PCR,
        ((cdna, InputRole.TEMPLATE), (vc_forward, InputRole.STRUCTURAL),
         (vc_reverse, InputRole.STRUCTURAL), (pcr1_polymerase, InputRole.CATALYST)),
        (pcr1,), geometry=_unavailable(
            cdna.state,
            "The V/C binding coordinates depend on the TCR transcript; the PCR-I product below shows the shared primer tails."),
        source=f"{source}; {METHODS}; {SUPP1}")

    pcr2_forward = graph.input("pcr2_forward",
                               "well-specific i5 PCR-II primer (P5 + 10-nt i5 + Read 1 arm)",
                               MaterialKind.OLIGO, state=A1_FORWARD.sequence, source=f"{source}; {SUPP1}, sheet i5_PCRII_forward (A1 example)")
    pcr2_reverse = graph.input("pcr2_reverse",
                               "well-specific i7 PCR-II primer (P7 + 10-nt i7 + Read 2 arm)",
                               MaterialKind.OLIGO, state=A1_REVERSE.sequence, source=f"{source}; {SUPP1}, sheet i7_PCRII_reverse (A1 example)")
    pcr2_polymerase = graph.input("pcr2_polymerase", "Q5 Hot Start High-Fidelity DNA polymerase",
                                  MaterialKind.CATALYST, source=f"{source}; {METHODS}")
    indexed = graph.product("well_indexed_products", "well-indexed TIRTL-seq amplicons (well A1 example shown)",
                            MaterialKind.MOLECULAR, state=final)
    water = graph.input("pcr1_dilution_water", "Nuclease-free water for PCR I dilution",
                        MaterialKind.CONDITION)
    diluted = graph.product("diluted_pcr1", "Diluted PCR I stock in the original well",
                            MaterialKind.MOLECULAR, state=pcr1.state)
    graph.react("dilute_pcr1", "Dilute PCR I products approximately tenfold", StepKind.GENERIC,
                ((pcr1, InputRole.TEMPLATE), (water, InputRole.CONDITION)), (diluted,),
                changes_molecule=False)
    graph.react(
        "pcr2", "Indexing PCR II on transferred diluted PCR I product (15 cycles)",
        StepKind.PCR,
        ((diluted, InputRole.TEMPLATE), (pcr2_forward, InputRole.STRUCTURAL),
         (pcr2_reverse, InputRole.STRUCTURAL), (pcr2_polymerase, InputRole.CATALYST)),
        (indexed,), geometry=PCRGeometry.exact(
            diluted.state, A1_FORWARD, A1_REVERSE,
            statement="Supplementary Data 1 well A1 example. The 3′ Nextera arms of the A1 primers bind the shared PCR-I tails, leaving P5/P7 and the well indexes as 5′ primer tails."),
        source=f"{source}; {METHODS}; {SUPP1}")
    peers = graph.input("other_indexed_wells", "Indexed PCR II products in other plate wells",
                        MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_plate", "Physical plate pool with the A1 example shown",
                           MaterialKind.MOLECULAR, state=indexed.state)
    graph.react("pool_plate", "Pool indexed wells into the VBLOK200 reservoir by inverted plate centrifugation",
                StepKind.POOL,
                ((indexed, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pooled,),
                changes_molecule=False)
    beads = graph.input("ampure_1x", "1X AMPure XP beads", MaterialKind.SELECTION,
                        source=f"{source}; {METHODS}")
    library = graph.product("sequencing_library", "purified TIRTL-seq library",
                            MaterialKind.LIBRARY, state=final)
    waste = graph.product("ampure_waste", "unbound primers and short products",
                          MaterialKind.WASTE)
    graph.react("bead_cleanup", "Purify the plate pool with 1× AMPure XP",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, waste), changes_molecule=False, source=f"{source}; {METHODS}")
    graph.discard(waste, "AMPure XP supernatant")
    graph.sequence(library, SequencingPlan(acquisition="unspecified", limitation=SEQUENCING_LIMITATION))
    graph.declare_reviewed_scope((
        "replicate_well_cells", "lysis_condition", "rt_primer_pool",
        "reverse_transcriptase", "reverse_transcription", "vc_forward_pool",
        "vc_reverse_pool", "pcr1_polymerase", "pcr1", "pcr2_forward",
        "pcr2_reverse", "pcr2_polymerase", "pcr2", "ampure_1x",
        "dilute_pcr1", "pcr1_dilution_water", "other_indexed_wells", "pool_plate",
        "bead_cleanup", "sequencing_library",
    ), source)
    return graph.require_publishable()


def protocol_graph():
    d = DEFINITION
    final = FINAL_LIBRARY
    return _tirtl_graph(d, final)

# Supplementary Data 1 supplies this pair at well A1. The i7 index
# is printed in the physical reverse primer's 5′→3′ orientation.
A1_I5 = "TTGGTACGCG"
A1_I7 = "ATAGGCGCTC"
A1_FORWARD = PCRPrimer("A1 i5", nx.n5xx_primer(A1_I5), anneal_nt=len(nx.S5))
A1_REVERSE = PCRPrimer("A1 i7", nx.n7xx_primer(A1_I7), anneal_nt=len(nx.S7))
WELL_I5 = Segment("well A1 i5", A1_I5, "cbc", feature=feature(
    "well_udi_i5", "sample_index", "fixed", group="well_udi", part="i5"))
WELL_I7 = Segment("well A1 i7 (reverse complement on this strand)", revcomp(A1_I7), "cbc",
                  feature=feature("well_udi_i7", "sample_index", "fixed",
                                  group="well_udi", part="i7"))
PLATE_BARCODE = role("plate barcode", tag="cbc",
                     molecular_feature=feature("plate_barcode", "sample_index", "unknown"))
# Draw the C-to-V strand. The V-segment primer installs the Read 2 arm
# on the opposite strand, so its copied form belongs here.
PCR1_PARTS = (
    Segment("Nextera Read 1 arm", nx.ADAPTOR_S5, "r1"),
    PLATE_BARCODE, role("C-segment primer site"),
    role("TCR CDR3 / V(D)J region (antisense)"), role("V-segment primer site"),
    Segment("Nextera Read 2 arm (reverse complement)", revcomp(nx.ADAPTOR_S7), "r2"),
)
PCR1_AMPLICON = Construct(PCR1_PARTS, name="PCR-I product with shared Nextera tails")
FINAL_PARTS = (Segment("P5", il.P5, "p5"), WELL_I5, *PCR1_PARTS,
               WELL_I7, Segment("P7 (reverse complement)", il.P7_RC, "p7"))
SEQUENCING_LIMITATION = (
    "The selected 384-well library was sequenced on NovaSeq. Its run cycles "
    "and loaded primers remain unassigned. The separate manual 96-well v2 "
    "protocol (protocols.io, step 50) recommends 2 × 150 bases.")

def _tirtl():
    return chain(molecule("cells distributed across replicate wells", (
        role("T-cell RNA"),)), (
        ("Lyse and reverse-transcribe in each well (Maxima H Minus, random hexamer + oligo(dT))",
         molecule("TCR cDNA", (role("TCR-alpha cDNA"), role("TCR-beta cDNA"))),
         "Alpha/beta pairing is reconstructed from shared occurrence patterns across replicate wells."),
        ("Multiplex PCR I with V-segment (Read 2 arm) and plate-barcoded C-segment (Read 1 arm) primers",
         molecule("PCR-I products", PCR1_PARTS),
         "KAPA2G Fast Multiplex, 20 cycles, in the RT well; alpha and beta primer pools are amplified together."),
        ("Dilute ~1:10 and run indexing PCR II with a well-specific i5/i7 UDI pair",
         molecule("PCR-II products", FINAL_PARTS),
         "Q5 Hot Start, 15 cycles; each of 384 wells receives its own i5 and i7 index."),
        ("Pool the plate and purify with 1X AMPure XP",
         molecule("TIRTL-seq library", FINAL_PARTS),
         "The pooled library is sequenced on Illumina NovaSeq."),
    ))

d = DEFINITION
FINAL_LIBRARY = Construct(FINAL_PARTS, name="TIRTL-seq final library, well A1 example")
SPEC = SimpleNamespace(
    TITLE=d.title, NOTES=d.notes,
    SOURCE=f'Defining source: <a href="https://doi.org/{d.doi}">{d.citation}</a>.',
    SUMMARY=d.summary, CAVEAT="The indexing reaction shows the published well A1 primer pair. The plate barcode and receptor-specific C/V regions vary with the plate and transcript.", FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=(),
    FINAL_CAPTION=d.endpoint, SEQUENCING_INTRO=d.endpoint, READ_LENGTHS=None,
    SEQUENCING_ENDING=d.endpoint + " " + SEQUENCING_LIMITATION,
    READ_SPECS=(sp.read_spec("Sequencing output", "Run cycles unassigned",
                            "TCR insert, inline plate barcode and dual well indexes",
                            "undetermined"),),
    READ_SPECS_NOTE=("The open library is the 384-well example. The plate barcode and "
                     "well indexes identify aliquots; co-occurrence across wells supports "
                     "computational chain pairing."),

    workflow=_tirtl, oligos=lambda: (
        "<p>Published Supplementary Data 1, representative PCR I primers (5′→3′):</p>",
        "<p>P7_TRAV01-1: GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTCATTCCTTAGTCGCTCTGATAGTTATGGTTA</p>",
        "<p>TIRTL_alpha_P5_ID01: TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG<cbc>TCCTTCG</cbc>AGCTGGTACACGGCAGGGTC</p>",
        "<p>The marked window is positions 34&ndash;40, the bases that differ among the 12 alpha (and 12 beta) plate-ID rows. The Methods describe 6- or 8-nt plate barcodes; the supplement does not mark the barcode boundary.</p>",
        f"<p>Published Supplementary Data 1, example well A1 i5 PCR II primer: {il.P5}<cbc>{A1_I5}</cbc>{nx.S5}</p>",
        f"<p>Published Supplementary Data 1, example well A1 i7 PCR II primer: {il.P7}<cbc>{A1_I7}</cbc>{nx.S7}</p>",
    ),
)
SPEC.protocol_graph = protocol_graph
globals().update(vars(SPEC))
