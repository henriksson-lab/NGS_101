"""Source-owned LIGR-seq definition and reaction graph.

Order follows the Sharma et al. (2016) Experimental Procedures and Supplemental
Experimental Procedures: in vivo AMT/365 nm crosslinking, RNA extraction and DNase,
Ribo-Zero Gold depletion, limited S1 nuclease digestion, circRNA-ligase proximity
ligation (85 C denaturation, 60 C ligation), RNase R enrichment, 254 nm crosslink
reversal, then a SMARTer stranded library. Ligation precedes RNase R. Historical
vendor evidence supports an inferred universal PCR primer in the single-index kit.
"""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
import seqprimers as sp
from illumina import P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ2
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Disposition, Highlight, Terminal)
from protocol_model import molecule, role
from protocol_views import SourceRead

RANDOM_BARCODE = feature("ligr.random_barcode", "inline_barcode", "random",
                         note="5-prime random barcode trimmed from single-end reads; "
                              "length and origin within the SMARTer kit not stated")
INDEX = feature("ligr.index", "sample_index", "whitelist",
                whitelist="Clontech SMARTer single-index Illumina Indexing Primer Set",
                note="Reverse-primer index supported by read-through of both positive replicates")

SMARTER_MANUAL = "https://doczz.net/doc/6546668/smarter%C2%AE-stranded-rna-seq-kit-user-manual"
TAKARA_FAQ = "https://www.takara.co.kr/web01/product/productList.asp?lcode=D190704"
ILLUMINA_OLIGOS = (
    "https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/"
    "illumina-adapter-sequences_1000000002694-00.pdf"
)
P5_PRIMER = Segment("SMARTer universal forward PCR primer", TRUSEQ_P5_FULL, inferred=True)
RUN_INDEXES = {"SRR3361013": "TGACCA", "SRR3361017": "ACTTGA"}
REPRESENTATIVE_RUN = "SRR3361017"
# Read-through consensus (bounded ENA sample, 2026-12-20): every position of the
# 34-base TruSeq Read 2 complement is the majority base directly after the insert.
READ_THROUGH_ARM = revcomp(TRUSEQ_READ2)
REVERSE_PRIMER_SITE = (
    Segment("Read 2-side arm from the indexing primer (read-through consensus)", READ_THROUGH_ARM, "r2", inferred=True),
    Segment("Sample index (positive replicate 2)", RUN_INDEXES[REPRESENTATIVE_RUN], "cbc",
            feature=INDEX, inferred=True),
    Segment("P7 complement", P7_RC, "p7", inferred=True),
)

FINAL_LIBRARY = Construct([
    P5_PRIMER,
    role("5-prime random barcode", molecular_feature=RANDOM_BARCODE),
    role("RNA partner A-derived cDNA"),
    role("RNA partner B-derived cDNA"),
    *REVERSE_PRIMER_SITE,
], name="LIGR-seq SMARTer endpoint, positive replicate 2")

SEQUENCING = ("The positive NextSeq 500 replicates are single-end. Read-through in both "
              "public runs supports the full 34-base Read 2-side arm, replicate index and P7 complement. "
              "The 2014 SMARTer family supports the candidate P5 primer and Read 1 entry. "
              "The inline barcode is trimmed before mapping. RNA partner order may vary and "
              "circular ligation products can produce repeated copies (Figure S1C).")

TITLE = "LIGR-seq — ligation of interacting RNA"
NOTES = "01_ligr_seq.html"
SOURCE = (
    '<a href="https://doi.org/10.1016/j.molcel.2016.04.030">Sharma et al. (2016)</a>, '
    'Experimental Procedures and Supplemental Experimental Procedures. '
    f'<a href="{SMARTER_MANUAL}">Clontech SMARTer Stranded user manual 050714</a>, pp. 4–8. '
    f'<a href="{TAKARA_FAQ}">Takara indexing FAQ 17</a> and '
    f'<a href="{ILLUMINA_OLIGOS}">Illumina Adapter Sequences v00</a>.'
)
SUMMARY = ("The view starts with the recovered, resuspended RNA. Earlier AMT crosslinking "
           "holds interacting RNAs together for proximity ligation, which joins the RNA partners. "
           "The view ends at the PAGE eluate that supplies the library. Later sampling withdraws "
           "a separate size-check aliquot.")
CAVEAT = (
    "The universal forward PCR primer is inferred for the historical single-index SMARTer kit. "
    "The deposited positive replicates support index cores TGACCA and ACTTGA. "
    "Read-through supports the complete TruSeq-style reverse primer. Clontech does not print "
    "the SMARTer Stranded oligonucleotide or N6 primer, so the first-cycle contacts, the "
    "5′ random barcode length and its origin are not published."
)
SEQ_PRIMERS = (replace(sp.TRUSEQ["R1"], note="Candidate historical SMARTer single-index contact"),)
READ_LENGTHS = None
ACQUIRED_ROLES = ("Read 1",)
READ_SPECS = (SourceRead("Read 1", "Variable in archive", "5′ random barcode followed by "
                           "chimera-derived sequence; partner order and possible repeats vary",
                          "extract_then_include"),)
READ_SPECS_NOTE = ("The deposited positive runs include reads of different lengths. "
                   "The exact cycle counts and index-read acquisition are unassigned.")
SEQUENCING_INTRO = SEQUENCING
SEQUENCING_ENDING = SEQUENCING
SEQUENCING_UNAVAILABLE = "The exact kit revision, cycles, and index-read acquisition remain open."
FINAL_CAPTION = "LIGR-seq positive replicate 2, inferred SMARTer P5 contact and observed P7-side interval"


def crosslinked_state():
    sc = Scene()
    for name in ("RNA partner A", "RNA partner B"):
        sc.strand(name, [role(name + "; sequence and paired extent unassigned")], label=name)
        sc.note(name, "AMT interstrand crosslink retains the partners; no base-resolved fold assigned")
    return sc


def chimera_state():
    sc = Scene()
    sc.strand("linear chimera", [role("RNA partner A fragment"), role("RNA partner B fragment")], label="representative ligated RNA class")
    sc.junction("linear chimera", "RNA partner A fragment", "RNA partner B fragment", "proximity-ligation junction; bases unassigned")
    sc.strand("circular class", [role("circular ligation products; native strand order/closure unassigned")], label="separate source-reported circular class; not a linear continuation")
    sc.note("circular class", "Figure S1A/C: circular products resist RNase R and can yield concatenated RNA-partner alignments")
    return sc


def protocol_graph():
    source = SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    rna = graph.input("rna", "293T cellular RNA containing paired regions",
                      MaterialKind.BIOLOGICAL,
                      state=molecule("cellular RNA", (role("RNA molecules"),)), primary=True)
    amt = graph.input("crosslinker", "20 µg/ml AMT, 365 nm UV 30 min on ice",
                      MaterialKind.CONDITION)
    crosslinked = graph.product("crosslinked", "AMT-crosslinked RNA duplexes in cells",
                                MaterialKind.MOLECULAR, state=crosslinked_state())
    graph.react("crosslink", "Photocrosslink paired RNA in vivo with AMT",
                StepKind.CROSS_LINKING,
                ((rna, InputRole.TEMPLATE), (amt, InputRole.CONDITION)), (crosslinked,))

    extraction = graph.input("tri_dnase", "TRI-reagent extraction and TURBO DNase I",
                             MaterialKind.SELECTION)
    total = graph.product("total_rna", "crosslinked total RNA", MaterialKind.MOLECULAR,
                          state=crosslinked.state)
    dna_waste = graph.product("dna_waste", "DNase-derived DNA material; later recovery unassigned",
                              MaterialKind.MOLECULAR)
    graph.react("extract", "Extract RNA and digest DNA", StepKind.EXTRACTION,
                ((crosslinked, InputRole.TEMPLATE), (extraction, InputRole.SELECTION)),
                (total, dna_waste))
    graph.mark_terminal(Terminal(dna_waste.id, Disposition.UNRESOLVED, "DNA hydrolysis does not establish physical disposal; the exact partition through subsequent RNA recovery is unassigned."))

    ribozero = graph.input("ribozero", "Ribo-Zero Gold rRNA depletion (4 µg input)",
                           MaterialKind.SELECTION)
    depleted = graph.product("depleted", "rRNA-depleted crosslinked RNA",
                             MaterialKind.MOLECULAR, state=crosslinked.state)
    rrna = graph.product("rrna", "captured rRNA", MaterialKind.WASTE)
    graph.react("deplete_rrna", "Deplete ribosomal RNA", StepKind.SELECTION,
                ((total, InputRole.TEMPLATE), (ribozero, InputRole.SELECTION)),
                (depleted, rrna))
    graph.discard(rrna, "removed by Ribo-Zero Gold capture")

    s1 = graph.input("s1_nuclease", "S1 nuclease (1:100), 30 min room temperature",
                     MaterialKind.CATALYST)
    trimmed = graph.product("trimmed", "S1-trimmed crosslinked duplexes with free RNA ends",
                            MaterialKind.MOLECULAR, state=crosslinked.state)
    s1_products = graph.product("s1_products", "RNA material hydrolysed during S1 trimming", MaterialKind.MOLECULAR)
    graph.react("s1_digest", "Limited S1 single-strand digestion of 400 ng RNA",
                StepKind.DIGESTION,
                ((depleted, InputRole.TEMPLATE), (s1, InputRole.CATALYST)), (trimmed, s1_products))
    s1_extract = graph.input("s1_extract", "Phenol–chloroform extraction", MaterialKind.SELECTION)
    recovered = graph.product("s1_recovered", "Recovered S1-treated RNA for ligation",
                              MaterialKind.MOLECULAR, state=trimmed.state)
    s1_partition = graph.product("s1_partition", "Remaining material after S1 extraction",
                                 MaterialKind.MOLECULAR)
    graph.react("s1_recovery", "Stop S1 digestion and recover RNA", StepKind.EXTRACTION,
                ((trimmed, InputRole.TEMPLATE), (s1_products, InputRole.TEMPLATE),
                 (s1_extract, InputRole.SELECTION)), (recovered, s1_partition))
    graph.mark_terminal(Terminal(s1_partition.id, Disposition.UNRESOLVED,
        "Recovery of individual digestion products is unassigned."))

    ligase = graph.input("proximity_ligase",
                         "circRNA ligase with ATP (85 °C denaturation, 1 h 60 °C)",
                         MaterialKind.CATALYST)
    chimera = graph.product("chimera", "crosslinked, proximity-ligated RNA chimera",
                            MaterialKind.MOLECULAR, state=chimera_state())
    unligated = graph.product("unligated", "RNA outside the tracked chimera class", MaterialKind.MOLECULAR)
    graph.react("proximity_ligation", "Ligate proximal free RNA ends of 50 ng RNA",
                StepKind.PROXIMITY_LIGATION,
                ((recovered, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (chimera, unligated))
    rnase_r = graph.input("rnase_r", "RNase R, 10 min 37 °C",
                          MaterialKind.CATALYST)
    enriched = graph.product("enriched", "RNase R-resistant crosslinked or circular RNA",
                             MaterialKind.MOLECULAR, state=chimera.state)
    linear = graph.product("linear_digested", "RNase R hydrolysis products from susceptible linear RNA",
                           MaterialKind.MOLECULAR)
    graph.react("rnase_r_digest", "Treat the whole ligation reaction with RNase R",
                StepKind.DIGESTION,
                ((chimera, InputRole.TEMPLATE), (unligated, InputRole.TEMPLATE),
                 (rnase_r, InputRole.CATALYST)),
                (enriched, linear))
    rnase_extract = graph.input("rnase_extract", "Phenol–chloroform extraction, ethanol precipitation and 70% ethanol wash",
                                MaterialKind.SELECTION)
    uv_input = graph.product("uv_input", "Recovered RNA enriched for RNase R-resistant molecules",
                             MaterialKind.MOLECULAR, state=enriched.state)
    rnase_partition = graph.product("rnase_partition", "Remaining material after RNase R cleanup",
                                    MaterialKind.MOLECULAR)
    graph.react("rnase_recovery", "Extract RNA and recover it by ethanol precipitation", StepKind.EXTRACTION,
                ((enriched, InputRole.TEMPLATE), (linear, InputRole.TEMPLATE),
                 (rnase_extract, InputRole.SELECTION)), (uv_input, rnase_partition))
    graph.mark_terminal(Terminal(rnase_partition.id, Disposition.UNRESOLVED,
        "Recovery of individual digestion products and nonchimeric RNA is unassigned."))

    ts_buffer = graph.input("photoreversal_ts", "Source TS resuspension buffer",
                            MaterialKind.CONDITION, source=SOURCE)
    in_ts = graph.product("rna_in_ts_buffer", "Recovered RNA resuspended in TS buffer",
                          MaterialKind.MOLECULAR, state=uv_input.state)
    graph.react("resuspend_in_ts", "Resuspend the washed RNA before photoreversal",
                StepKind.GENERIC, ((uv_input, InputRole.TEMPLATE),(ts_buffer, InputRole.CONDITION)),
                (in_ts,), changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope((ts_buffer.id,"resuspend_in_ts"), SOURCE)
    uv254 = graph.input("photoreversal", "254 nm UV 10 min on ice; ethanol precipitation removes AMT",
                        MaterialKind.CONDITION)
    reversed_chimera = graph.product("reversed_chimera", "photoreversed RNA chimera",
                                     MaterialKind.MOLECULAR, state=chimera_state())
    graph.react("photoreverse", "Reverse AMT crosslinks at 254 nm",
                StepKind.CHEMICAL_CONVERSION,
                ((in_ts, InputRole.TEMPLATE), (uv254, InputRole.CONDITION)),
                (reversed_chimera,))

    rt_primer = graph.input("rt_primer", "SMARTer Stranded N6 first-strand primer with a 5′ universal tail (proprietary; Clontech does not print it)",
                            MaterialKind.OLIGO)
    rt = graph.input("rt_enzyme", "SMARTer reverse transcriptase that adds non-templated nucleotides",
                     MaterialKind.CATALYST)
    first_parts = (
        role("first-strand 5′ universal sequence"),
        Segment("chimera cDNA", "N" * 24, placeholder=True,
                note="Representative drawing width; the native copied interval varies."),
        role("added 3′ nucleotides"),
    )
    first = graph.product("first_strand", "first-strand cDNA with universal 5-prime sequence and added 3-prime nucleotides",
                          MaterialKind.MOLECULAR, state=molecule("first-strand cDNA", first_parts))
    residual_rna = graph.product("rt_rna", "RNA templates after RT; fate unassigned", MaterialKind.MOLECULAR, state=reversed_chimera.state)
    graph.react("reverse_transcribe", "First-strand cDNA synthesis", StepKind.REVERSE_TRANSCRIPTION,
                ((reversed_chimera, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first, residual_rna))
    graph.mark_terminal(Terminal(residual_rna.id, Disposition.UNRESOLVED, "RT does not physically remove its RNA templates; their recovery through the kit cleanup remains unassigned."))

    forward = graph.input("universal_forward", "SMARTer Stranded oligonucleotide annealing to the added nucleotides (proprietary; Clontech does not print it)",
                          MaterialKind.OLIGO)
    second_strand = Scene()
    second_strand.strand("first cDNA", list(first.state.strands["molecule"].segs),
                         label="First strand retained after synthesis")
    first_body = first.state.strands["molecule"].segs[1]
    copied_body = replace(complement_segments((first_body,))[0],
                          name="copy of the chimera cDNA", inferred=True)
    second_parts = [
        role("universal forward primer sequence", inferred=True),
        copied_body,
        role("copy of the first-strand universal region", inferred=True),
    ]
    second_strand.anneal("second cDNA", second_parts, to="first cDNA",
                         pair=(copied_body.name, first_body.name),
                         unpaired=(second_parts[0].name, second_parts[-1].name),
                         label="Paired chimera body; Clontech does not print the terminal oligo sequences")
    double = graph.product("ds_cdna", "double-stranded SMARTer cDNA", MaterialKind.MOLECULAR,
                           state=second_strand)
    graph.react("second_strand", "Second-strand synthesis from the universal forward primer",
                StepKind.EXTENSION,
                ((first, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (double,))

    ampure = graph.input("ampure_rt", "AMPure SPRI 1:2 sample:beads", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_cdna", "bead-recovered cDNA", MaterialKind.MOLECULAR,
                            state=double.state)
    sup = graph.product("rt_supernatant", "SPRI supernatant", MaterialKind.WASTE)
    graph.react("cleanup_rt", "SPRI cleanup of the RT reaction", StepKind.CLEANUP,
                ((double, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (cleaned, sup))
    graph.discard(sup, "unbound material removed with the bead supernatant")

    pcr_f = graph.input("pcr_forward", "Inferred single-index SMARTer universal forward PCR primer",
                        MaterialKind.OLIGO, state=Construct([P5_PRIMER]), inferred=True,
                        source=TAKARA_FAQ + " (FAQ 17; TruSeq Universal Adapter); " + ILLUMINA_OLIGOS)
    pcr_r = graph.input("pcr_reverse", "SMARTer reverse-primer interval (positive replicate 2)",
                        MaterialKind.OLIGO, inferred=True,
                        state=Construct(complement_segments(REVERSE_PRIMER_SITE)),
                        source="Read-through in ENA SRR3361017 and Clontech 050714 p. 7.")
    pol = graph.input("pcr_polymerase", "SMARTer kit PCR polymerase",
                      MaterialKind.CATALYST)
    pcr_cycles = graph.input("pcr_cycles", "20 cycles (replicate 1) or 17 cycles (replicate 2)",
                             MaterialKind.CONDITION)
    amplicon = Scene.duplex(
        list(FINAL_LIBRARY), label="INFERRED indexed SMARTer amplicon class",
        unpaired=tuple(part.name + "'" for part in FINAL_LIBRARY if part.is_role_token()),
    )
    amplicon.note("top", "The inferred PCR-primer body belongs to a library copy. "
                         "Clontech does not print the earlier second-strand oligo, so its footprint is not drawn.")
    amplified = graph.product("amplified", "indexed SMARTer amplicons",
                              MaterialKind.MOLECULAR, state=amplicon, inferred=True)
    graph.react("library_pcr", "INFERRED — amplify and index with the historical SMARTer primer family", StepKind.PCR,
                ((cleaned, InputRole.TEMPLATE), (pcr_f, InputRole.STRUCTURAL),
                 (pcr_r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
                 (pcr_cycles, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    cleaned.state, reason="Both PCR primers are TruSeq-style: the forward primer from the historical kit family "
                    "and the indexed reverse primer from read-through. They first bind sequences added by the "
                    "SMARTer Stranded N6 primer and oligonucleotide, which Clontech does not print."))

    pcr_beads = graph.input("ampure_pcr", "AMPure SPRI at 1:2 sample:beads for the PCR reaction",
                            MaterialKind.SELECTION)
    cleaned_pcr = graph.product("cleaned_pcr_library", "Recovered bead-cleaned PCR products",
                                MaterialKind.MOLECULAR,state=amplified.state)
    pcr_waste = graph.product("pcr_spri_waste", "Excluded PCR SPRI workup fractions", MaterialKind.WASTE)
    graph.react("cleanup_pcr", "Recover PCR products by SPRI cleanup", StepKind.CLEANUP,
                ((amplified,InputRole.TEMPLATE),(pcr_beads,InputRole.SELECTION)),
                (cleaned_pcr,pcr_waste),changes_molecule=False)
    graph.discard(pcr_waste,"Excluded physical fractions. The source wording leaves size-specific recovery unresolved.")
    gel = graph.input("page_select", "6% TBE PAGE; excise products above 200 nt",
                      MaterialKind.SELECTION)
    page_band = graph.product("page_band", "Excised PAGE band above 200 nt",
                              MaterialKind.MOLECULAR, state=cleaned_pcr.state)
    short = graph.product("short_products", "Gel material outside the collected interval", MaterialKind.WASTE)
    graph.react("size_select", "INFERRED ends — select the PAGE interval above 200 nt", StepKind.SELECTION,
                ((cleaned_pcr, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (page_band, short), changes_molecule=False)
    graph.discard(short, "Left outside the excised gel interval.")
    eluent = graph.input("page_elution_water", "Water for overnight gel elution at 10 °C",
                         MaterialKind.CONDITION, source=source)
    selected_library = graph.product("page_library", "Recovered PAGE-selected LIGR-seq DNA",
                                     MaterialKind.MOLECULAR, state=page_band.state)
    graph.react("elute_page_band", "Elute the selected DNA from the excised gel band",
                StepKind.EXTRACTION, ((page_band, InputRole.TEMPLATE), (eluent, InputRole.CONDITION)),
                (selected_library,), changes_molecule=False, source=source)
    graph.declare_reviewed_scope((eluent.id, "elute_page_band"), source)
    library = graph.product("library", "LIGR-seq sequencing library", MaterialKind.LIBRARY,state=selected_library.state)
    assay = graph.product("final_bioanalyzer", "Library aliquot for size verification", MaterialKind.MOLECULAR)
    graph.react("allocate_final_qc", "Separate a final library size-check aliquot",
                StepKind.SPLIT,((selected_library,InputRole.TEMPLATE),),(library,assay),
                changes_molecule=False)
    analyzer = graph.input("bioanalyzer_assay", "Bioanalyzer library size assay",
                           MaterialKind.CONDITION, source=source)
    verified = graph.product("size_verification", "Observed library size distribution", MaterialKind.QC)
    graph.react("verify_library_size", "Check the separate size-verification sample",
                StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (verified,), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(verified.id, Disposition.QC, "Source Bioanalyzer size check; amount unassigned."))
    graph.declare_reviewed_scope((analyzer.id, "verify_library_size"), source)
    graph.annotate(Highlight("allocate_final_qc", "Independent Bioanalyzer size check",
                             "The published procedure checks a sample from the recovered PAGE eluate. "
                             "The retained library independently proceeds to sequencing."))

    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=ACQUIRED_ROLES,
        read_uses={"Read 1": "extract_then_include"}, limitation=SEQUENCING,
    ))
    graph.annotate(Highlight(
        "cleanup_rt", "SPRI recovery and final PAGE are separate operations",
        "Published Supplemental Experimental Procedures, Library Preparation, lines 847–854 give "
        "a 1:2 SPRI ratio and an ambiguous below-100-bp statement for the RT/PCR workups. The later "
        "PAGE operation explicitly excises products above 200 nt. Its window does not resolve "
        "which SPRI fraction the below-100-bp wording describes."))
    graph.annotate(Highlight(
        "second_strand", "Source wording and vendor switching description",
        "The 2016 modified method calls this second-strand synthesis from a universal primer. "
        "Clontech manual 050714 pp. 4–5 instead describes the SMARTer oligonucleotide as the "
        "template copied by extension of first-strand cDNA. The paper’s 2016 wording is retained. "
        "The proprietary switch junction and exact relationship to the vendor workflow remain open."
    ))
    graph.declare_reviewed_scope(("rna", "crosslinker", "crosslink", "tri_dnase", "extract", "ribozero", "deplete_rrna", "s1_nuclease", "s1_digest", "s1_extract", "s1_recovery", "proximity_ligase", "proximity_ligation", "rnase_r", "rnase_r_digest", "rnase_extract", "rnase_recovery", "photoreversal", "photoreverse", "rt_primer", "rt_enzyme", "reverse_transcribe", "universal_forward", "second_strand", "ampure_rt", "cleanup_rt", "pcr_forward", "pcr_reverse", "pcr_polymerase", "pcr_cycles", "library_pcr", "ampure_pcr", "cleanup_pcr", "page_select", "size_select", "allocate_final_qc", "final_bioanalyzer", "library"), source)
    return graph.require_publishable()


SPEC = SimpleNamespace(TITLE=TITLE, NOTES=NOTES, SOURCE=SOURCE, SUMMARY=SUMMARY,
    CAVEAT=CAVEAT, FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=SEQ_PRIMERS,
    READ_LENGTHS=READ_LENGTHS, ACQUIRED_ROLES=ACQUIRED_ROLES, READ_SPECS=READ_SPECS,
    READ_SPECS_NOTE=READ_SPECS_NOTE,
    SEQUENCING_INTRO=SEQUENCING_INTRO, SEQUENCING_ENDING=SEQUENCING_ENDING,
    SEQUENCING_UNAVAILABLE=SEQUENCING_UNAVAILABLE, FINAL_CAPTION=FINAL_CAPTION,
    oligos=lambda: (
        "Inferred SMARTer universal forward PCR primer — 5′-" + P5_PRIMER.top + "-3′",
        "Inferred replicate 2 indexed SMARTer reverse PCR primer — 5′-"
        + revcomp("".join(part.top for part in REVERSE_PRIMER_SITE)) + "-3′ (read-through consensus)",
    ),
    protocol_graph=protocol_graph)
