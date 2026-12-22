"""MALBAC constructs for the endogenous human SW480 preparation in Zong et al."""
from __future__ import annotations

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from topology import HairpinTopology
import illumina as il
import seqprimers as sp

SOM = "https://web.archive.org/web/20241207225053id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/3600412/bin/NIHMS445444-supplement-supplementary_data.docx"
FIGURE_1 = "https://cdn.ncbi.nlm.nih.gov/pmc/blobs/1a40/3600412/bf26cab484c3/nihms445444f1.jpg"
EXPERIMENT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=270030&rettype=full&retmode=xml"
REANALYSIS = "https://link.springer.com/content/pdf/10.1186/s13742-015-0068-3.pdf"
ORIGINAL_RUN_ALIAS = "MZH11209_HUMcdvR"
ORIGINAL_FILE_GROUPS = ("I283_FCC00MVACXX_L1", "I315_FCB020CACXX_L1")

HANDLE_BASES = "GTGAGTGATGGTTGAGGTAGTGTGGAG"
HANDLE_NT = len(HANDLE_BASES)
RANDOM_NT = 8
PREAMPLIFICATION_CYCLES = 5
MELT_C = 94
ANNEAL_C = 0
EXTEND_C = 65
LOOP_C = 58


def seg(name: str, seq: str, **kw) -> Segment:
    return Segment(name=name, top=seq, **kw)


def handle(name: str = "common handle") -> Segment:
    return seg(name, HANDLE_BASES, tag="tso", note="Common 27-base sequence printed in the original SOM")


def random_foot(name: str = "N8") -> Segment:
    return seg(name, "N" * RANDOM_NT, placeholder=True)


def random_primer() -> Construct:
    return Construct([handle(), random_foot()], name="MALBAC random primer")


def pcr_primer() -> Construct:
    return Construct([handle()], name="MALBAC PCR primer")


def semi_amplicon(insert_nt: int = 28) -> Construct:
    return Construct([handle(), random_foot(),
                      seg("genomic copy", "X" * insert_nt, placeholder=True)],
                     name="MALBAC semi-amplicon")


def full_amplicon(insert_nt: int = 28) -> Construct:
    left = [handle("left handle"), random_foot("left N8"),
            seg("genomic copy", "X" * insert_nt, placeholder=True)]
    # Extension reaches the parent's common handle by copying its primer-derived N8.
    return Construct([*left, *complement_segments([handle("right handle"), random_foot("parent N8")])],
                     name="MALBAC full amplicon")


def loop_topology(insert_nt: int = 28) -> HairpinTopology:
    """The end-paired full amplicon with the published handle and symbolic insert."""
    loop_nt = 2 * RANDOM_NT + insert_nt
    return HairpinTopology(
        "looped MALBAC full amplicon",
        full_amplicon(insert_nt).top().replace("X", "N"),
        first_stem_start=0, second_stem_start=HANDLE_NT + loop_nt,
        stem_length=HANDLE_NT, colour="var(--c-tso)")


VENDOR_KIT_BASIS = (
    "Original SOM, Sequencing library preparation (vendor standard Illumina library preparation, "
    "HiSeq 2000); Illumina document 1000000002694 v22, TruSeq universal and single-index adapters; "
    "adapter read-through in the first 200,000 ENA spots of SRR611492 (tools/sample_ena_reads.py)")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
# Bounded read sample, 2026-12-20: the first 200,000 spots of each SRR611492 mate.
# Mate 1 read-through: 107 reads contain AGATCGGAAGAGCACACGTCT (TruSeq Read 2 arm), every
# read long enough (18) continues ...CAGTCAC ATCACG ATCTCG (TruSeq single-index adapter,
# index ATCACG = TruSeq Adapter Index 1); 0 reads contain the obsolete PE arm
# AGATCGGAAGAGCGGTTCAG.  Mate 2 read-through: 115 reads contain the TruSeq universal
# adapter complement AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT.
READ_SAMPLE = {"accession": "SRR611492", "spots_per_mate": 200000,
               "truseq_read2_arm_mate1": 107, "pe_arm_mate1": 0, "index_reads_mate1": 18,
               "truseq_universal_mate2": 115}
TRUSEQ_INDEX_SEEN = "ATCACG"
INDEX_FEATURE = feature("malbac_vendor_i7", "sample_index", "fixed")


def shared_illumina_library(genomic_interval: Segment) -> Construct:
    """Read-backed TruSeq single-index library for SW480 single cell 1.

    Adapter read-through in the deposited reads shows the TruSeq universal adapter on the
    Read 1 side and the TruSeq single-index adapter with index ATCACG on the Read 2 side;
    the obsolete PE Read 2 arm is absent from the sample.  The kit itself is not named.
    """
    library = Construct([
        seg("P5/TruSeq Read 1 arm (universal adapter)", il.TRUSEQ_P5_FULL, tag="r1",
            inferred=True, note="TruSeq universal adapter; read-through seen in SRR611492 mate 2"),
        genomic_interval,
        seg("dA junction and shared adapter stem", "A" + il.STEM, inferred=True),
        seg("TruSeq Read 2 arm", revcomp(il.TRUSEQ_READ2)[1 + len(il.STEM):], tag="r2",
            inferred=True, note="read-through seen in SRR611492 mate 1"),
        seg("TruSeq index ATCACG", TRUSEQ_INDEX_SEEN, tag="cbc", inferred=True,
            feature=INDEX_FEATURE, note="read-through seen in SRR611492 mate 1; TruSeq Adapter Index 1"),
        seg("P7 terminus", il.P7_RC, tag="p7", inferred=True),
    ], name="INFERRED TruSeq single-index HiSeq 2000 library (read-backed)")
    errors = sp.verify(library, SEQ_PRIMERS, required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if errors:
        raise ValueError("MALBAC vendor library: " + "; ".join(errors))
    return library


def protocol_graph() -> ProtocolGraph:
    source = f"Zong et al., Science 2012, https://doi.org/10.1126/science.1229164. Original Supplementary Online Material: {SOM}"
    graph=ProtocolGraph("MALBAC",authority=source)
    genome=graph.input("genome","Heat-denatured genomic DNA from SW480 single cell 1",
                       MaterialKind.BIOLOGICAL,primary=True)
    primer=graph.input("random_primer","27-nt-handle plus N8 random primer",
                       MaterialKind.OLIGO,state=random_primer(),source=source)
    polymerase=graph.input("strand_displacing_polymerase","strand-displacing DNA polymerase",
                           MaterialKind.CATALYST)
    semi=graph.product("semi_amplicon","New semiamplicon and associated genomic parent",MaterialKind.MOLECULAR,
                       state=semi_amplicon(),inferred=True,
                       source=source)
    graph.react("first_extension","Random-prime a representative semiamplicon",
                StepKind.EXTENSION,
                ((genome,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(semi,))
    semi_heat = graph.input("semi_heat", "94 °C semiamplicon melting followed by an ice quench",
                            MaterialKind.CONDITION)
    released_semi = graph.product("released_semi_amplicon", "Representative released semiamplicon",
                                  MaterialKind.MOLECULAR, state=semi.state, inferred=True)
    genomic_parent = graph.product("melted_genomic_parent", "Genomic parent separated from the depicted semiamplicon",
                                   MaterialKind.MOLECULAR)
    graph.react("melt_semi", "Melt the semiamplicons off genomic DNA",
                StepKind.THERMAL_TREATMENT,
                ((semi, InputRole.TEMPLATE),(semi_heat, InputRole.CONDITION)),
                (released_semi, genomic_parent), source=source)
    full=graph.product("full_amplicon",full_amplicon().name,MaterialKind.MOLECULAR,
                       state=full_amplicon(),inferred=True,
                       source=source)
    semi_parent = graph.product("semi_parent_after_copy",
                                "Semiamplicon parent available for later preamplification cycles",
                                MaterialKind.MOLECULAR, state=released_semi.state, inferred=True)
    next_polymerase = graph.input("fresh_preamplification_polymerase",
                                  "Fresh addition of the same preamplification polymerase mix",
                                  MaterialKind.CATALYST, source=source)
    graph.react("second_extension","Copy a semi-amplicon to install complementary handles",
                StepKind.EXTENSION,
                ((released_semi,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                 (next_polymerase,InputRole.CATALYST)),(full,),
                source=source + " (Fig. 1 and SOM preamplification cycles)",
                reason="The new strand copies the parent primer-derived N8 interval before its common handle.")
    full_heat = graph.input("full_heat", "94 °C full-amplicon melting condition", MaterialKind.CONDITION)
    released_full = graph.product("released_full_amplicon", "Full amplicon released from its semiamplicon parent",
                                  MaterialKind.MOLECULAR, state=full.state, inferred=True)
    graph.react("melt_full", "Separate the full amplicon from its semiamplicon parent",
                StepKind.THERMAL_TREATMENT, ((full, InputRole.TEMPLATE), (full_heat, InputRole.CONDITION)),
                (released_full, semi_parent), source=source + f" (Fig. 1: {FIGURE_1})")
    continuing_parents = graph.product("recurrent_preamplification_templates",
                                       "Genomic and semiamplicon templates for later cycles",
                                       MaterialKind.MOLECULAR, state=semi_parent.state, inferred=True)
    graph.react("retain_preamplification_templates", "Carry both original template classes into later cycles",
                StepKind.GENERIC, ((genomic_parent, InputRole.TEMPLATE),
                                   (semi_parent, InputRole.TEMPLATE)),
                (continuing_parents,), changes_molecule=False,
                source=source + " (Fig. 1 preamplification cycle)",
                reason="The semiamplicon strand is the representative view. Genomic DNA supplies "
                       "additional semiamplicons and existing single-stranded amplicons supply full copies.")
    graph.mark_terminal(Terminal(continuing_parents.id, Disposition.UNRESOLVED,
                                 "Later repeating cycles and final parent fates are outside this representative view."))
    loop_temp=graph.input("loop_temperature","58-degree intramolecular annealing condition",
                          MaterialKind.CONDITION)
    looped=graph.product("looped_amplicon","looped full amplicon withdrawn from random priming",
                         MaterialKind.MOLECULAR,state=full_amplicon(),
                         chemical_state=loop_topology(),inferred=True,
                         source=source)
    graph.react("loop","Anneal complementary handles intramolecularly after each cycle",
                StepKind.FOLDING,
                ((released_full,InputRole.TEMPLATE),(loop_temp,InputRole.CONDITION)),(looped,),
                relations=(MolecularRelation.HAIRPIN_STEM,))
    pcr_primer_input=graph.input("pcr_primer","common 27-nt MALBAC PCR primer",
                                 MaterialKind.OLIGO,state=pcr_primer(),source=source)
    pcr_pol=graph.input("pcr_polymerase","PCR polymerase",MaterialKind.CATALYST)
    opened = graph.product("opened_amplicon", "Representative opened full amplicon",
                           MaterialKind.MOLECULAR, state=full_amplicon(), inferred=True)
    heat = graph.input("pcr_denaturation", "PCR denaturation conditions", MaterialKind.CONDITION)
    graph.react("open_loop", "INFERRED — open the annealed handles for PCR",
                StepKind.THERMAL_TREATMENT,
                ((looped, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (opened,))
    first_copy = PrimerExtension(
        opened.state, pcr_primer(), HANDLE_NT,
        "One common primer pairs to the published 3′ handle of the opened full amplicon.",
    )
    product_duplex = Scene.duplex(
        list(first_copy.product()), label="INFERRED — representative full-amplicon PCR duplex",
    )
    amplified=graph.product("amplified_genome","PCR-amplified MALBAC genomic DNA",
                            MaterialKind.MOLECULAR,state=product_duplex,inferred=True,
                            source=source)
    pcr_cycles = graph.input("pcr_cycles", "18 amplification cycles from the original supplement",
                             MaterialKind.CONDITION, source=source)
    graph.react("pcr","Amplify full amplicons with the common handle primer for 18 cycles",StepKind.PCR,
                ((opened,InputRole.TEMPLATE),(pcr_primer_input,InputRole.STRUCTURAL),
                 (pcr_pol,InputRole.CATALYST),(pcr_cycles,InputRole.CONDITION)),(amplified,),
                geometry=PCRGeometry.unavailable(
                    opened.state, reason="The original SOM prints the common primer. The representative "
                    "view verifies its 3′ contact on the opened full-amplicon class. The same primer "
                    "can bind a complementary daughter after the first copy. Native product-specific "
                    "occupancy remains open.",
                    symmetric_species=True), source=source)
    graph.annotate(DetailView(
        "pcr", "INFERRED — first PCR copy from the opened common handle",
        first_copy.statement, state=first_copy.rows(),
    ))
    submission = graph.product("vendor_submission", "Amplified SW480 genomic DNA submitted to the Illumina library vendor",
                               MaterialKind.MOLECULAR, state=amplified.state)
    submission_amount = graph.input("vendor_submission_amount", "Approximately 3 µg amplified DNA sent to the vendor",
                                    MaterialKind.CONDITION, source=source)
    graph.react("submit_amplified_dna", "Submit the amplified DNA for Illumina library preparation",
                StepKind.GENERIC, ((amplified,InputRole.TEMPLATE),(submission_amount,InputRole.CONDITION)),(submission,),
                changes_molecule=False, source=source)
    genomic_interval, = (segment for segment in submission.state.strands["top"].segs
                         if "genomic copy" in segment.name)
    shared = shared_illumina_library(genomic_interval)
    prepared = graph.product("prepared_library", "SW480 single cell 1 sequencing library",
                             MaterialKind.LIBRARY,state=shared,inferred=True,source=VENDOR_KIT_BASIS)
    graph.react("downstream_library_prep", "Vendor preparation of the HiSeq 2000 DNA library",
                StepKind.MAGIC, ((submission,InputRole.TEMPLATE),),(prepared,),
                reason="The original SOM sends amplified DNA to an unnamed vendor for standard Illumina "
                       "library preparation. Adapter read-through in a bounded SRR611492 sample shows "
                       "TruSeq universal and single-index (ATCACG) adapter arms, drawn as inferred. The "
                       "supplement does not name the vendor kit or describe its fragmentation and PCR.",
                source=source)
    instrument = graph.input("hiseq_2000", "Illumina HiSeq 2000", MaterialKind.CONDITION, source=source)
    library = graph.product("library", "SW480 single cell 1 library presented for sequencing",
                            MaterialKind.LIBRARY, state=prepared.state, inferred=True, source=source)
    graph.react("load_library", "Present the vendor-prepared library for HiSeq 2000 sequencing",
                StepKind.GENERIC, ((prepared, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=source)
    graph.sequence(library, SequencingPlan(
        library=shared, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)",),
        deposited_reads=(DepositedReadLayout("SRR611492", (("Read 1", 90), ("Read 2", 90)), EXPERIMENT),),
        limitation="Read 1 and Read 2 sites follow the TruSeq adapter arms seen as read-through in the "
                   "deposited mates. The archive does not report an index read, the original cycle "
                   "counts or any trimming before deposition."))
    graph.declare_reviewed_scope((
        "genome","random_primer","strand_displacing_polymerase",next_polymerase.id,"first_extension",
        "semi_heat","melt_semi","second_extension","full_heat","melt_full","released_full_amplicon",
        "retain_preamplification_templates","loop_temperature","loop","pcr_primer","pcr_polymerase",
        "pcr_denaturation","open_loop",pcr_cycles.id,"pcr","vendor_submission_amount","submit_amplified_dna","vendor_submission","downstream_library_prep",
        prepared.id, instrument.id, "load_library", library.id),source)
    return graph.require_publishable()

