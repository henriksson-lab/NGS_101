"""Pixel-seq polony-gel stamping and library chemistry."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Scene, complement_segments, feature, inline_sequence, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, Highlight, InputRole,
                            MaterialKind, ProtocolGraph, SequencingPlan, StepKind,
                            Terminal)
from protocol_model import chain, molecule, role


SOURCE_LOCATION = ("author manuscript PMC9691594 (JATS), STAR Methods 'Polony template "
                   "construction' to 'Library construction and sequencing' and Key Resources "
                   "Table oligonucleotides")
UMI_PRIMER = "CTACACGACGCTCTTCCGATCTNNNNNNNCCGCTAATACGACTCACTATAGGG"
TRUSEQ_SEQUENCING_PRIMER = "CCTACACGACGCTCTTCCGATC"
TSO_PRIMER = "/5’BIOSG/AAGCAGTGGTATCAACGCAGAGT"
TSO_PRIMER_BASES = "AAGCAGTGGTATCAACGCAGAGT"
TSO = "AAGCTGGTATCAACGCAGAGTGAATrG+GrG"
TRUSEQ_LIB_P5 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
POLONY_SEQUENCING_PRIMER = "TTCCATCATTGTTCCCGGGTTCCTCATTCTC"
BA_PLUS = "AATGATACGGCGACCACCGAGAUCTACAC"
BA_MINUS = "CAAGCAGAAGACGGCATACGAGAT"
PS_BA_PLUS = "/5PS/TTTTTTTTTTAATGATACGGCGACCACCGAGAUCTACAC"
PS_BA_MINUS = "/5PS/TTTTTTTTTTCAAGCAGAAGACGGCATACGAGAT"
CY5_PROBE = "/5Cy5/CTTGCGCTAGTCCGGCAACCTCGGTGG"
NEXTERA_INDEX_PRIMER = "CAAGCAGAAGACGGCATACGAGAT[INDEX]GTCTCGTGGGCTCGG"
# Seed-template components exactly as labelled in STAR Methods "Polony template
# construction" (author-manuscript JATS text lines 186-200).
TEMPLATE_P5 = "AATGATACGGCGACCACCGAGATCTACAC"
TEMPLATE_T7 = "TGCGGCCGCTAATACGACTCACTATAGGGATCT"
TEMPLATE_BARCODE = "N" * 24
POLONY_SEQUENCING_SITE = "AGAGAATGAGGAACCCGGGAACAATGATGGAA"
POLY_T_PROBE = "T" * 19
TAQI_SITE = "TCGA"
CY5_PROBE_SITE = "ACCACCGAGGTTGCCGGACTAGCGCAAG"
INTERNAL_SEGMENT = (
    "TACTTGTCCATTCCTGAAGAAATATTATATTTATACAACTTACCCATAGAATCCTATTTACTAGGAAAGGAAAAGCCTCCTATTTATAAAAATTGGATAGAGCTTTCTCAACAACAGTGGAATATCAATGATAGAACAATTGCCGATTTATTAGATGGGGTCTTAATAATACCATCGA")
TEMPLATE_P7 = "TCTCGTATGCCGTCTTCTGCTTG"
POLONY_TEMPLATE = (TEMPLATE_P5 + TEMPLATE_T7 + TEMPLATE_BARCODE + POLONY_SEQUENCING_SITE
                   + POLY_T_PROBE + TAQI_SITE + CY5_PROBE_SITE + INTERNAL_SEGMENT
                   + TEMPLATE_P7)

# The UMI primer is TruSeq Read 1 sequence, seven N bases and a 3' anchor that
# matches the template T7-promoter segment; derive the junctions rather than retype.
UMI_PRIMER_TRUSEQ = UMI_PRIMER[:UMI_PRIMER.index("N")]
UMI_PRIMER_ANCHOR = UMI_PRIMER[UMI_PRIMER.rindex("N") + 1:]
if not il.TRUSEQ_READ1.endswith(UMI_PRIMER_TRUSEQ):
    raise AssertionError("UMI primer 5' arm is not TruSeq Read 1 sequence")
if UMI_PRIMER_ANCHOR not in TEMPLATE_T7:
    raise AssertionError("UMI primer anchor is absent from the template T7 segment")
T7_AFTER_ANCHOR = TEMPLATE_T7[TEMPLATE_T7.index(UMI_PRIMER_ANCHOR) + len(UMI_PRIMER_ANCHOR):]
if il.P5[:-4] + il.TRUSEQ_READ1 != TRUSEQ_LIB_P5:
    raise AssertionError("published TruSeq libP5 primer differs from the P5 + Read 1 arm")
if revcomp(NEXTERA_INDEX_PRIMER.split("]")[1]) != nx.S7_RC:
    raise AssertionError("Nextera index primer 3' end does not prime the S7 site")


SPATIAL = feature("pixel_seq.spatial", "spatial_barcode", "random",
                  note="24-base polony identity mapped once per replicated gel family")
UMI = feature("pixel_seq.umi", "umi", "random",
              note="seven random bases introduced by the published UMI primer")


def transcript_parts():
    return [
        seg("7-nt UMI", "U" * 7, "umi", placeholder=True, feature=UMI),
        seg("T7-promoter anchor (UMI primer 3' end)", UMI_PRIMER_ANCHOR, "t7"),
        seg("T7-promoter end", T7_AFTER_ANCHOR, "t7"),
        seg("24-nt polony spatial barcode", "B" * 24, "cbc", placeholder=True, feature=SPATIAL),
        seg("polony sequencing-primer site", POLONY_SEQUENCING_SITE, "r3"),
        seg("19-nt poly(T) capture probe", POLY_T_PROBE),
        role("captured transcript cDNA (antisense)"),
    ]


def barcode_end_through_transcript():
    n = max(k for k in range(1,len(UMI_PRIMER_TRUSEQ)+1)
            if TRUSEQ_SEQUENCING_PRIMER.endswith(UMI_PRIMER_TRUSEQ[:k]))
    retained = TRUSEQ_SEQUENCING_PRIMER + UMI_PRIMER_TRUSEQ[n:]
    if not TRUSEQ_LIB_P5.endswith(retained):
        raise ValueError("the retained universal-PCR arm must match the TruSeq libP5 suffix")
    return [seg("copied TruSeq primer junction", retained, "r1"), *transcript_parts()]


def pixel_tagmented_scene():
    retained = barcode_end_through_transcript()
    counterpart = complement_segments(retained)
    scene = Scene()
    scene.strand("retained barcode side", retained, label="recessed 3′ end")
    scene.anneal("transferred Nextera side", [
        seg("Nextera s7", nx.S7, "s7"),
        seg("transferred mosaic end", nx.ME, "me"),
        seg("exposed cDNA across stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        *counterpart,
    ], to="retained barcode side", pair=(counterpart[0].name,retained[-1].name),
       unpaired=tuple(part.name for part in counterpart if part.placeholder),
       label="3′-fragment class with the transferred Nextera end")
    scene.anneal("short transposon strand", [seg("mosaic-end complement", nx.ME_RC, "me")],
                 to="transferred Nextera side",pair=("mosaic-end complement","transferred mosaic end"),
                 mod5="p")
    return scene


def pixel_library():
    """Informative product of the published TruSeq libP5 + Nextera i7 index PCR.

    STAR Methods: Nextera XT tagmentation, then PCR with the TruSeq libP5 primer and
    Nextera index primers. The P5 end therefore comes from the UMI primer's TruSeq
    Read 1 arm (no i5 window) and only the Tn5 end carries a sample index.
    """
    lib = Construct([
        seg("P5", il.P5[:-4], "p5"),
        seg("TruSeq Read 1 arm (UMI primer)", il.TRUSEQ_READ1, "r1"),
        *transcript_parts(),
        seg("right mosaic end reverse complement", nx.ME_RC, "me"),
        seg("S7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 sample index reverse complement (length not printed; 8 shown)", "I" * 8,
            "cbc", placeholder=True, inferred=True,
            feature=feature("sample_index_i7", "sample_index", "unknown")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="informative Pixel-seq library")
    primers = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.NEXTERA["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("Pixel-seq library: " + "; ".join(problems))
    return lib, primers


def workflow():
    return chain(molecule("crosslinked polyacrylamide stamp gel", (
        role("covalently grafted plus primer"), role("covalently grafted minus primer"))), (
        ("Seed random 24-base templates and bridge-amplify surface polonies",
         molecule("stamp gel with clonal barcode polonies", (
             role("gel-bound primer"), role("one random 24-base spatial barcode"),
             role("USER-linearizable opposite strand"))),
         "Each approximately one-micrometre polony is a clonal coordinate feature. USER treatment leaves a single-stranded stamp template."),
        ("Press stamp and copy gels together; extend copied strands across the interface",
         molecule("copied barcode pattern on a second gel", (
             role("same polony geometry"), role("complementary copied barcode strands"))),
         "Taq polymerase copies the whole array without consuming the stamp. Bridge amplification on the copy gel restores high local DNA density, so many gels inherit one barcode map."),
        ("TaqI-cut copied polonies to expose their 3-prime poly(dT) capture probes",
         molecule("RNA-capture polony array", (
             role("gel-bound spatial barcode"), role("TaqI cleavage boundary"),
             role("exposed poly(dT)"))),
         "A few sibling gels are sequenced in situ to map the 24-base polony barcodes; other gels with the replicated pattern receive tissue."),
        ("Hybridize tissue RNA and template-switch first-strand synthesis on the gel",
         molecule("spatially barcoded cDNA", (
             role("24-base polony barcode"), role("poly(dT)"),
             role("captured transcript cDNA"), role("template-switch handle"))),
         "Maxima H-minus RT copies poly(A) RNA and appends the TSO-derived universal end. The barcode is inherited from the polony beneath the RNA."),
        ("TSO-prime second strands, elute with KOH, extend the UMI primer and PCR-amplify",
         molecule("amplified barcode–UMI–transcript cDNA", (
             role("24-base spatial barcode"), role("seven-base UMI"),
             role("captured transcript cDNA"), role("universal PCR handles"))),
         "Bst 2.0 WarmStart extends the TSO primer; a single Q5 extension of the UMI primer installs the UMI before thermolabile Exonuclease I cleanup; PCR then uses the TSO and TruSeq sequencing primers."),
        ("Tagment 1 ng amplified cDNA with Nextera XT; PCR with TruSeq libP5 and a Nextera i7 index primer",
         molecule("paired-end Pixel-seq library", (
             role("P5 and TruSeq Read 1 arm"), role("UMI, T7 anchor and spatial barcode"),
             role("transcript insert"), role("mosaic end, S7, i7 and P7"))),
         "Only fragments retaining the TruSeq barcode end, a UMI and a transcript alignment contribute spatial molecules."),
    ))


def _protocol_graph(final, primers) -> ProtocolGraph:
    """Typed Pixel-seq process, including reusable stamp and uninformative fragments."""
    source = "Fu et al., Cell (2022); doi:10.1016/j.cell.2022.10.021"
    graph = ProtocolGraph("Pixel-seq", authority=source)
    stamp = graph.input(
        "stamp_gel", "crosslinked polyacrylamide stamp gel",
        MaterialKind.MOLECULAR,
        state=molecule("crosslinked polyacrylamide stamp gel", (
            role("covalently grafted plus primer"), role("covalently grafted minus primer"))),
        primary=True)
    seed_state = molecule("Representative denatured stamp seed", (
        role("seed flank and primer-handle region"),
        seg("24-base spatial barcode", "B" * 24, "cbc", placeholder=True, feature=SPATIAL),
        role("opposite seed flank and primer-handle region"),
    ))
    random_templates = graph.input(
        "random_barcode_templates",
        "Denatured, gel-purified 370-bp seed amplicons with random 24-base barcodes",
        MaterialKind.OLIGO, state=seed_state)
    plus_primer = graph.input("stamp_plus_primer", "gel-grafted PS-BA(+) (contains U)",
                              MaterialKind.OLIGO)
    minus_primer = graph.input("stamp_minus_primer", "gel-grafted PS-BA(−)",
                               MaterialKind.OLIGO)
    bridge_polymerase = graph.input("stamp_polymerase",
                                    "Taq first-strand extension (74 °C), then Bst bridge amplification (22 formamide cycles, 60 °C)",
                                    MaterialKind.CATALYST)
    polonies = graph.product(
        "stamp_polonies", "stamp gel with clonal barcode polonies",
        MaterialKind.MOLECULAR,
        state=molecule("stamp gel with clonal barcode polonies", (
            role("gel-bound primer"), role("one random 24-base spatial barcode"),
            role("USER-linearizable opposite strand"))))
    double_polonies = graph.product(
        "double_stranded_polonies", "double-stranded bridge-amplified polonies",
        MaterialKind.MOLECULAR,
        state=molecule("double-stranded stamp polonies", (
            role("PS-BA(+)-anchored strand with U"), role("PS-BA(−)-anchored strand"),
            role("one random 24-base spatial barcode"))))
    graph.react(
        "seed_polonies", "Seed and bridge-amplify random barcode polonies",
        StepKind.PCR,
        ((random_templates, InputRole.TEMPLATE), (stamp, InputRole.STRUCTURAL),
         (plus_primer, InputRole.STRUCTURAL), (minus_primer, InputRole.STRUCTURAL),
         (bridge_polymerase, InputRole.CATALYST)), (double_polonies,),
        geometry=PCRGeometry.unavailable(
            random_templates.state,
            reason="Denatured seed strands are copied at the grafted primers. "
                   "The source does not describe which register is occupied during surface bridge cycling."))
    user = graph.input("user_enzyme", "USER enzyme", MaterialKind.CATALYST)
    user_condition = graph.input("user_enzyme_condition", "CutSmart buffer, 37 °C, 1 h", MaterialKind.CONDITION)
    released = graph.product("user_released_strands", "USER-released PS-BA(+)-anchored strands",
                             MaterialKind.WASTE)
    graph.react(
        "user_linearize", "USER-linearize the polonies at the BA(+) uracil",
        StepKind.DIGESTION,
        ((double_polonies, InputRole.TEMPLATE), (user, InputRole.CATALYST), (user_condition, InputRole.CONDITION)),
        (polonies, released))
    graph.discard(released, "is washed away (formamide/elution buffer) before stamping")

    stamp_source = "Published Pixel-seq Methods, Gel stamping and Figure S1A"
    copy_gel = graph.input("copy_gel", "Independent primer-grafted receiving gel",
                           MaterialKind.MOLECULAR, primary=True, source=stamp_source)
    transfer_polymerase = graph.input("transfer_polymerase",
                                     "Taq stamp mix (95 °C contact 1 min, 60 °C 1 min, formamide 95 °C release)",
                                     MaterialKind.CATALYST)
    copied = graph.product(
        "copied_pattern", "copied barcode pattern on a second gel",
        MaterialKind.MOLECULAR,
        state=molecule("copied barcode pattern on a second gel", (
            role("same polony geometry"), role("complementary copied barcode strands"))))
    recovered_stamp = graph.product("recovered_stamp", "reusable original stamp gel",
                                    MaterialKind.MOLECULAR, state=polonies.state)
    graph.react(
        "stamp_transfer", "Press stamp and copy gels together and extend across the interface",
        StepKind.EXTENSION,
        ((polonies, InputRole.TEMPLATE), (copy_gel, InputRole.STRUCTURAL),
         (transfer_polymerase, InputRole.CATALYST)), (copied, recovered_stamp),
        source=stamp_source)
    graph.mark_terminal(Terminal(
        recovered_stamp.id, Disposition.STORED,
        "the nonconsumptive stamp can generate additional sibling copy gels"))

    copy_plus = graph.input("copy_plus_primer", "copy-gel bridge-PCR plus primer",
                            MaterialKind.OLIGO)
    copy_minus = graph.input("copy_minus_primer", "copy-gel bridge-PCR minus primer",
                             MaterialKind.OLIGO)
    copy_polymerase = graph.input("copy_polymerase", "Bst bridge-amplification polymerase",
                                  MaterialKind.CATALYST)
    copy_polymerase_condition = graph.input("copy_polymerase_condition", "20 bridge-amplification cycles", MaterialKind.CONDITION)
    dense_copy = graph.product("amplified_copy", "bridge-amplified copy-gel polonies",
                               MaterialKind.MOLECULAR, state=copied.state)
    graph.react(
        "amplify_copy", "Bridge-amplify the copied barcode pattern",
        StepKind.PCR,
        ((copied, InputRole.TEMPLATE), (copy_plus, InputRole.STRUCTURAL),
         (copy_minus, InputRole.STRUCTURAL), (copy_polymerase, InputRole.CATALYST), (copy_polymerase_condition, InputRole.CONDITION)),
        (dense_copy,), geometry=PCRGeometry.unavailable(
            copied.state,
            reason="The surface contains a spatial family of random-barcode polonies, not one fixed amplicon."))

    taqi = graph.input("taqi", "TaqI restriction endonuclease", MaterialKind.CATALYST)

    taqi_condition = graph.input("taqi_condition", "60 °C, 1.5 h", MaterialKind.CONDITION)
    capture_array = graph.product(
        "capture_array", "RNA-capture polony array with exposed poly(dT)",
        MaterialKind.MOLECULAR,
        state=molecule("RNA-capture polony array", (
            role("gel-bound spatial barcode"), role("TaqI cleavage boundary"),
            role("exposed poly(dT)"))))
    cleaved = graph.product("taqi_cleavage_products", "released TaqI cleavage products",
                            MaterialKind.WASTE)
    graph.react("taqi_digest", "TaqI-cut copied polonies to expose poly(dT)",
                StepKind.DIGESTION,
                ((dense_copy, InputRole.TEMPLATE), (taqi, InputRole.CATALYST), (taqi_condition, InputRole.CONDITION)),
                (capture_array, cleaved))
    graph.discard(cleaved, "is released while the gel-bound poly(dT) capture array is retained")

    tissue_rna = graph.input("tissue_rna", "poly(A) RNA from a fresh 10-µm frozen section",
                             MaterialKind.BIOLOGICAL, primary=True)
    tso = graph.input("template_switch_oligo", "template-switching oligo AAGCTGGTATCAACGCAGAGTGAATrG+GrG",
                      MaterialKind.OLIGO)
    reverse_transcriptase = graph.input("reverse_transcriptase", "Maxima H-minus reverse transcriptase",
                                       MaterialKind.CATALYST)
    reverse_transcriptase_condition = graph.input("reverse_transcriptase_condition", "42 °C, 1 h", MaterialKind.CONDITION)
    barcoded_cdna = graph.product(
        "barcoded_cdna", "gel-bound spatially barcoded first-strand cDNA",
        MaterialKind.MOLECULAR,
        state=molecule("gel-bound first-strand cDNA", (
            role("gel anchor and P5/T7 segment"), role("24-base polony barcode"),
            role("polony sequencing-primer site"), role("poly(T) probe"),
            role("first-strand cDNA (antisense)"), role("TSO complement"))))
    graph.react(
        "capture_rt", "Hybridize tissue RNA for 15 min, then template-switch first-strand synthesis",
        StepKind.REVERSE_TRANSCRIPTION,
        ((capture_array, InputRole.STRUCTURAL), (tissue_rna, InputRole.TEMPLATE),
         (tso, InputRole.STRUCTURAL), (reverse_transcriptase, InputRole.CATALYST), (reverse_transcriptase_condition, InputRole.CONDITION)),
        (barcoded_cdna,))

    proteinase = graph.input("proteinase_k", "proteinase K",
                             MaterialKind.CATALYST)

    proteinase_condition = graph.input("proteinase_k_condition", "PKD buffer, 55 °C, 30 min", MaterialKind.CONDITION)
    cleaned = graph.product("cleaned_cdna_gel", "washed gel carrying first-strand cDNA",
                            MaterialKind.MOLECULAR, state=barcoded_cdna.state)
    tissue_debris = graph.product("tissue_debris", "digested proteins, genomic DNA and tissue debris",
                                  MaterialKind.WASTE)
    graph.react(
        "tissue_cleanup", "Proteinase-K digest the tissue and wash with 2× SSC/0.1% SDS and 0.1× SSC",
        StepKind.DEPROTEINIZATION,
        ((barcoded_cdna, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST), (proteinase_condition, InputRole.CONDITION)),
        (cleaned, tissue_debris))
    graph.discard(tissue_debris, "is washed out of the reaction chamber while cDNA stays gel-bound")

    tso_primer = graph.input("tso_primer", "biotinylated TSO primer /5’BIOSG/AAGCAGTGGTATCAACGCAGAGT",
                             MaterialKind.OLIGO)
    second_polymerase = graph.input("second_strand_polymerase",
                                    "Bst 2.0 WarmStart DNA polymerase",
                                    MaterialKind.CATALYST)
    second_polymerase_condition = graph.input("second_strand_polymerase_condition", "65 °C, 15 min", MaterialKind.CONDITION)
    duplex_on_gel = graph.product(
        "gel_duplex", "gel-bound first strand paired with its second strand",
        MaterialKind.MOLECULAR,
        state=molecule("second-strand duplex on gel", (
            role("TSO primer"), role("transcript-sense cDNA"), role("poly(A)"),
            role("polony-site, barcode and T7/P5 complements"))))
    graph.react(
        "second_strand", "Prime second-strand synthesis with the TSO primer",
        StepKind.EXTENSION,
        ((cleaned, InputRole.TEMPLATE), (tso_primer, InputRole.STRUCTURAL),
         (second_polymerase, InputRole.CATALYST), (second_polymerase_condition, InputRole.CONDITION)), (duplex_on_gel,))

    elution = graph.input("strand_elution", "0.08 M KOH, 10 min RT, neutralized with Tris pH 7.0",
                          MaterialKind.CONDITION)
    eluted = graph.product(
        "eluted_second_strands", "eluted spatially barcoded second strands",
        MaterialKind.MOLECULAR,
        state=molecule("eluted second strand", (
            role("TSO primer"), role("transcript-sense cDNA"), role("poly(A)"),
            role("polony-site complement"), role("24-base barcode complement"),
            role("T7-promoter and P5 complement"))))
    spent_gel = graph.product("spent_capture_gel", "gel retaining covalent first strands",
                              MaterialKind.WASTE)
    graph.react("elute", "Denature with KOH and recover the second strands",
                StepKind.STRAND_SEPARATION,
                ((duplex_on_gel, InputRole.TEMPLATE), (elution, InputRole.CONDITION)),
                (eluted, spent_gel))
    graph.discard(spent_gel, "stays in the chamber; about 35 µL eluate is transferred to a tube")

    umi_primer = graph.input("umi_primer", "published seven-random-base UMI primer",
                             MaterialKind.OLIGO,
                             state=Construct([seg("UMI primer", UMI_PRIMER)]))
    extension_polymerase = graph.input("umi_extension_polymerase",
                                       "Q5 Ultra II master mix (95 °C 30 s, 65 °C 30 s, 72 °C 5 min)",
                                       MaterialKind.CATALYST)
    umi_extension_view = Scene()
    umi_extension_view.strand(
        "UMI-extended cDNA", [
            seg("UMI-primer TruSeq arm", UMI_PRIMER_TRUSEQ, "r1"),
            *transcript_parts(),
            seg("Copied TSO-primer interval", revcomp(TSO_PRIMER_BASES), inferred=True),
        ],
        label="INFERRED — UMI-primer copy of the eluted second strand",
    )
    umi_extension_view.strand(
        "eluted parent DNA", [role("Eluted second-strand templates and any extension companions")],
        label="Separate precursor DNA remains in the tube",
    )
    umi_cdna = graph.product(
        "umi_cdna", "barcode–UMI–transcript cDNA",
        MaterialKind.MOLECULAR, state=umi_extension_view)
    graph.react(
        "umi_extension", "Anneal the UMI primer to the T7-promoter complement and extend once",
        StepKind.EXTENSION,
        ((eluted, InputRole.TEMPLATE), (umi_primer, InputRole.STRUCTURAL),
         (extension_polymerase, InputRole.CATALYST)), (umi_cdna,))

    exo = graph.input("thermolabile_exo_i", "thermolabile Exonuclease I",
                      MaterialKind.CATALYST)

    exo_condition = graph.input("thermolabile_exo_i_condition", "37 °C 4 min, then 80 °C 1 min", MaterialKind.CONDITION)
    universal_source = "Published Pixel-seq STAR Methods, RNA extraction and library construction"
    exo_cleaned = graph.product(
        "exo_cleaned_cdna", "UMI-extended cDNA in the same tube after Exonuclease I",
        MaterialKind.MOLECULAR, state=umi_cdna.state,
        chemical_state={"reaction companions": "Digested free primer and heat-inactivated Exonuclease I"},
        source=universal_source)
    graph.react(
        "exo_cleanup", "Digest non-incorporated UMI primer and heat-inactivate Exonuclease I",
        StepKind.DIGESTION,
        ((umi_cdna, InputRole.TEMPLATE), (exo, InputRole.CATALYST), (exo_condition, InputRole.CONDITION)),
        (exo_cleaned,), source=universal_source)
    universal_forward = graph.input("universal_forward", "TSO primer (Methods: 'TSO' primer for cDNA PCR)",
                                    MaterialKind.OLIGO)
    universal_reverse = graph.input("universal_reverse",
                                    "TruSeq sequencing primer CCTACACGACGCTCTTCCGATC",
                                    MaterialKind.OLIGO,
                                    state=Construct([seg("TruSeq sequencing primer",
                                                         TRUSEQ_SEQUENCING_PRIMER)]))
    universal_polymerase = graph.input("universal_polymerase",
                                       "Q5 HotStart polymerase (4 + 8 cycles for an OB section)",
                                       MaterialKind.CATALYST)
    amplified = graph.product("amplified_cdna", "amplified barcode–UMI–transcript cDNA (5–10 ng)",
                              MaterialKind.MOLECULAR, state=umi_cdna.state)
    graph.react(
        "universal_pcr", "PCR-amplify cDNA with the TSO and TruSeq sequencing primers", StepKind.PCR,
        ((exo_cleaned, InputRole.TEMPLATE), (universal_forward, InputRole.STRUCTURAL),
         (universal_reverse, InputRole.STRUCTURAL),
         (universal_polymerase, InputRole.CATALYST)), (amplified,), source=universal_source,
        geometry=PCRGeometry.unavailable(
            exo_cleaned.state,
            reason="The exonuclease-treated UMI-extension mixture stays in the same tube, including "
                   "the selected UMI daughter and residual eluted template DNA. The original source "
                   "does not establish the occupied founding sites for both PCR primers."))

    transposome = graph.input("nextera_transposome", "Nextera XT (FC-131-1024) tagmentation mix",
                              MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Nextera XT Tn5 transposase", MaterialKind.CATALYST)
    tagmented = graph.product("tagmented_cdna", "Nextera-tagmented Pixel-seq cDNA pool (~1 ng input)",
                              MaterialKind.MOLECULAR, state=pixel_tagmented_scene())
    tn5_losses = graph.product("tagmentation_losses", "other tagmented classes",
                               MaterialKind.MOLECULAR)
    graph.react(
        "tagment", "Tagment about 1 ng amplified cDNA with Nextera XT", StepKind.TAGMENTATION,
        ((amplified, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
         (tn5, InputRole.CATALYST)), (tagmented, tn5_losses))
    graph.mark_terminal(Terminal(tn5_losses.id, Disposition.UNRESOLVED,
        "Other tagmented molecules may remain in the tube; the source does not describe their removal."))

    index_forward = graph.input("index_forward", "TruSeq libP5 primer",
                                MaterialKind.OLIGO,
                                state=Construct([seg("TruSeq libP5 primer", TRUSEQ_LIB_P5)]))
    reverse_ref = NEXTERA_INDEX_PRIMER.replace("[INDEX]", "N"*8)
    index_reverse = graph.input("index_reverse", "Nextera N7xx-format i7 index primer (authors print [INDEX] only)",
                                MaterialKind.OLIGO,
                                state=Construct([seg("P7",il.P7,"p7"),
                                                 seg("i7 index (8 positions inferred from the Nextera XT "
                                                     "N7xx design; the authors print [INDEX] without a member)",
                                                     "N" * 8, "cbc", placeholder=True, inferred=True,
                                                     feature=feature("sample_index_i7", "sample_index", "unknown")),
                                                 seg("Nextera s7",nx.S7,"s7")]))
    index_polymerase = graph.input("index_polymerase", "Nextera XT index-PCR polymerase",
                                  MaterialKind.CATALYST)
    retained = barcode_end_through_transcript()
    pcr_template = Construct([
        *retained,
        seg("terminal cDNA copied across the stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        seg("right mosaic end reverse complement", nx.ME_RC,"me"),
        seg("S7 reverse complement", nx.S7_RC,"s7"),
    ], name="gap-filled Pixel-seq barcode-to-s7 precursor")
    filled = graph.product("index_gap_filled", pcr_template.name,
                           MaterialKind.MOLECULAR,state=pcr_template)
    graph.react("index_gap_fill", "Fill the Nextera stagger before index cycling", StepKind.EXTENSION,
                ((tagmented,InputRole.TEMPLATE),(index_polymerase,InputRole.CATALYST)),(filled,))
    library = graph.product("sequencing_library", "informative Pixel-seq library",
                            MaterialKind.LIBRARY, state=final)
    uninformative = graph.product(
        "uninformative_fragments", "fragments lacking the TruSeq barcode end or a Nextera i7 end",
        MaterialKind.MOLECULAR)
    graph.react(
        "index_pcr", "PCR with the TruSeq libP5 primer and a Nextera i7 index primer",
        StepKind.PCR,
        ((filled, InputRole.TEMPLATE), (index_forward, InputRole.STRUCTURAL),
         (index_reverse, InputRole.STRUCTURAL), (index_polymerase, InputRole.CATALYST)),
        (library, uninformative), geometry=PCRGeometry.exact(
            pcr_template, PCRPrimer("TruSeq libP5",TRUSEQ_LIB_P5,len(retained[0].top)),
            PCRPrimer("Nextera i7 index family",reverse_ref,len(nx.S7),inferred=True),
            statement="The informative capture-side fragment offers the 23-base retained TruSeq "
                      "primer junction and copied 15-base Nextera s7 end. The authors print the IDT index "
                      "primer as CAAGCAGAAGACGGCATACGAGAT[INDEX]GTCTCGTGGGCTCGG and do not list the "
                      "index members; the eight positions follow the Nextera XT N7xx design (INFERRED)."))
    graph.mark_terminal(Terminal(uninformative.id, Disposition.UNRESOLVED,
        "Lack of both primer sites does not establish physical removal."))
    graph.sequence(library, SequencingPlan(
        library.state, tuple(primers), acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "undetermined", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)",)))
    graph.annotate(Highlight(
        "index_pcr", "Single-indexed TruSeq/Nextera hybrid (model correction)",
        "STAR Methods use the TruSeq libP5 primer and Nextera index primers after Nextera XT "
        "tagmentation. The P5 end is the UMI primer's TruSeq Read 1 arm without an i5 "
        "window; only the Tn5 end carries an i7 index. An earlier repository model drew a "
        "dual-indexed Nextera library with the UMI before the barcode. The inspected author "
        "manuscript prints the i7 index as [INDEX] (no member list or length) and no run read lengths.",
        AnnotationSlot.SEQUENCING))
    graph.declare_reviewed_scope((
        "stamp_gel", "random_barcode_templates", "stamp_plus_primer", "stamp_minus_primer",
        "stamp_polymerase", "seed_polonies", "user_enzyme", "user_enzyme_condition", "user_linearize", "copy_gel", "transfer_polymerase",
        "stamp_transfer", "copy_plus_primer", "copy_minus_primer", "copy_polymerase", "copy_polymerase_condition",
        "amplify_copy", "taqi", "taqi_condition", "taqi_digest", "tissue_rna", "template_switch_oligo",
        "reverse_transcriptase", "reverse_transcriptase_condition", "capture_rt", "proteinase_k", "proteinase_k_condition", "tissue_cleanup",
        "tso_primer", "second_strand_polymerase", "second_strand_polymerase_condition", "second_strand", "strand_elution",
        "elute", "umi_primer", "umi_extension_polymerase", "umi_extension",
        "thermolabile_exo_i", "thermolabile_exo_i_condition", "exo_cleanup", "universal_forward",
        "universal_reverse", "universal_polymerase", "universal_pcr",
        "nextera_transposome", "tn5", "tagment", "index_forward", "index_reverse",
        "index_polymerase", "index_pcr", "sequencing_library",
    ), source)
    graph.declare_reviewed_scope(("index_gap_fill",),
        "Source cites Nextera XT FC-131-1024 protocol. Illumina document 15031942, Amplify Libraries opening hold.")
    return graph.require_publishable()


def oligos():
    return (
        f"Published polony seed template (24 random barcode bases) — {inline_sequence(POLONY_TEMPLATE, 'Pixel-seq polony template')}",
        f"Bridge-amplification BA(+), as written — {BA_PLUS}",
        f"Bridge-amplification BA(−), as written — {BA_MINUS}",
        f"Gel-grafted PS-BA(+), as written — {PS_BA_PLUS}",
        f"Gel-grafted PS-BA(−), as written — {PS_BA_MINUS}",
        f"Polony Cy5 probe, as written — {CY5_PROBE}",
        f"UMI primer — {inline_sequence(UMI_PRIMER, 'Pixel-seq UMI primer')}",
        f"Template-switching oligo, as written — {TSO}",
        f"Biotinylated TSO primer, as written — {TSO_PRIMER}",
        f"TruSeq sequencing primer (cDNA PCR) — {inline_sequence(TRUSEQ_SEQUENCING_PRIMER, 'TruSeq sequencing primer')}",
        f"TruSeq library P5 primer — {inline_sequence(TRUSEQ_LIB_P5, 'TruSeq libP5')}",
        f"Nextera index primer, as written — {NEXTERA_INDEX_PRIMER}",
        f"Polony sequencing primer — {inline_sequence(POLONY_SEQUENCING_PRIMER, 'polony sequencing primer')}",
    )


def get():
    final, primers = pixel_library()
    spec = SimpleNamespace(
        TITLE="Pixel-seq — stamped polony-gel spatial transcriptomics",
        NOTES="01_pixel_seq.html",
        SOURCE='<a href="https://doi.org/10.1016/j.cell.2022.10.021">Fu et al., <i>Cell</i> (2022)</a>.',
        SUMMARY="A gel bearing clonal random-barcode polonies enzymatically stamps its complete coordinate pattern onto many copy gels. TaqI exposes poly(dT), tissue RNA is reverse-transcribed on the replicated array, and a TSO-primed second strand is eluted, a UMI primer is extended across the barcode, and Nextera XT tagmentation with TruSeq libP5 and Nextera i7 index primers completes the library.",
        CAVEAT="The displayed final molecule is the selected sequencing product that retains spatial barcode, UMI and transcript information after Nextera XT tagmentation; random tagmentation also makes products lacking one of those analytical regions. INFERRED — the Nextera index primer is printed as [INDEX] without a length, so the eight-position i7 window is a placeholder. Run read lengths are not printed in the inspected author manuscript and are not assigned.",
        oligos=oligos, workflow=workflow,
        FINAL_LIBRARY=final,
        FINAL_CAPTION="Representative informative Pixel-seq fragment: TruSeq libP5 end, UMI-primer UMI and T7-promoter anchor, the template's 24-base polony barcode, polony sequencing-primer site and poly(T), then antisense cDNA ending at a Nextera i7 end. The i7 window length is a placeholder (INFERRED).",
        SEQ_PRIMERS=primers,
        READ_LENGTHS=None,
        SEQUENCING_INTRO="The compatible TruSeq Read 1 starts toward the UMI, T7-promoter anchor and spatial barcode. Read 2 enters the transcript from the Nextera end. The analysis links the extracted transcript-library barcodes to a separately sequenced map of 24-base polony barcodes. The inspected manuscript describes paired-end alignment and does not state the exact per-mate trimming boundaries, run lengths or index-read acquisition.",
        SEQUENCING_ENDING="", SEQUENCING_UNAVAILABLE="",
    )
    spec.protocol_graph = lambda: _protocol_graph(final, primers)
    return spec


SPEC = get()
globals().update(vars(SPEC))


def protocol_graph():
    return _protocol_graph(SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)
