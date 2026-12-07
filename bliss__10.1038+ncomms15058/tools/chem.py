"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
from adapter_ligation import AdapterLigationGeometry
import seqprimers as sp
from bliss_chem import adapter_a1 as bliss_adapter_a1, A1_BARCODE, RA5
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from illumina import P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA3
from protocol_graph import InputRole
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import StepKind
from protocol_graph import SequencingPlan

DEFINITION = SimpleNamespace(
    title="BLISS — breaks labeling in situ and sequencing", doi="10.1038/ncomms15058",
    source_label="Yan et al., Nature Communications (2017)",
    summary="The walkthrough starts with blunted native DNA break ends. In situ ligation adds the T7/RA5 adapter, which contributes the UMI and sample barcode copied during transcription. Most study libraries were single-end. The representative A1 Read 1 starts with the UMI, then the A1 barcode and break-adjacent DNA. The exact primer site and acquired cycle count remain unassigned.",
    sequencing="For the representative classic A1 adapter, Read 1 begins with the 8-nt UMI and 8-nt sample barcode, then break-adjacent DNA. Most study libraries were single-end. Exact sequencing primer sites, acquired cycles and the chosen RPI member remain unassigned.",
)



from bliss_chem import oligos as bliss_oligos
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import DetailView, Disposition, SourceClaim, SourceDiscrepancy, Terminal
from protocol_model import molecule, role
from endprep import blunt_duplex_scene

PAPER = "Yan et al. 2017 Nat. Commun. (PMC5437291)"
PROTEX = ("authors' Protocol Exchange method, Research Square revision v2 "
          "(doi:10.21203/rs.2.1448/v2, posted 2019); the article cites "
          "protex.2017.018; the original RNA finishing and PCR sections were checked separately")
PCR_ORIGINAL = "Cited Protocol Exchange v1, doi:10.1038/protex.2017.018, Library indexing and amplification"
RNA_FINISH_ORIGINAL = ("Cited Protocol Exchange v1, doi:10.1038/protex.2017.018, "
                       "RA3 Illumina adapter ligation and Reverse transcription")


def _oligos():
    return (*bliss_oligos(), oligo("RA3 RNA 3′ adapter (custom-synthesized TruSeq Small RNA sequence)",
                                  [Segment("RA3", TRUSEQ_SMALL_RNA_RA3)]))


# Classic A1 is an explicit source-selected variant, not a generic payload size.
FINAL_LIBRARY = Construct([
    role("RP1-derived library end; exact geometry unassigned"),
    role("RA5-side sequencing entry; exact primer unassigned"),
    Segment("8-nt UMI", "N" * 8, "umi", feature=feature("umi", "umi", "random")),
    Segment("A1 sample barcode", A1_BARCODE, "cbc", feature=feature(
        "sample_barcode", "sample_index", "whitelist", whitelist="BLISS Supplementary Data 1 A1")),
    role("break-adjacent DNA"),
    role("RA3/RPI-derived indexed library end; chosen RPI and exact geometry unassigned"),
], name="BLISS classic A1 endpoint (finishing geometry unassigned)")
SPEC = SimpleNamespace(
    TITLE=DEFINITION.title, NOTES="01_bliss.html",
    SOURCE=f'<a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.source_label}</a>; classic adapter A1 from Supplementary Data 1; the authors’ Protocol Exchange methods cover library preparation and finishing.',
    SUMMARY=DEFINITION.summary,
    CAVEAT="Exact A1 break-adapter strands are source-transcribed. The precise native RP1/RPI geometry remains unresolved. The conditional PCR and recovered library references use Illumina’s documented primer family. The article-cited version supplies RA3 ligation, RT and PCR. Earlier detailed operations are attributed to the 2019 v2 revision.",
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=(), FINAL_CAPTION=DEFINITION.sequencing,
    SEQUENCING_INTRO=DEFINITION.sequencing, READ_LENGTHS=None,
    SEQUENCING_ENDING=DEFINITION.sequencing, SEQUENCING_UNAVAILABLE=DEFINITION.sequencing,
    READ_SPECS=(
        sp.read_spec("Read 1", "unassigned",
                     f"8-nt UMI, 8-nt A1 sample barcode {A1_BARCODE}, then break-adjacent DNA",
                     "extract_then_include"),
    ),
    READ_SPECS_NOTE=("Source-reported order on the representative classic adapter. "
                     "The exact primer binding site, acquired cycles and chosen RPI member remain open."),
    oligos=_oligos,
)


def _state(label, *names, junctions=()):
    parts = []
    for n in names:
        if n == "UMI":
            parts.append(Segment("UMI", "N" * 8, "umi", feature=feature("umi", "umi", "random")))
        elif n in {"sample barcode", "sample barcode complement"}:
            parts.append(Segment(n, A1_BARCODE if n == "sample barcode" else revcomp(A1_BARCODE),
                                 "cbc", feature=feature("sample_barcode", "sample_index", "whitelist",
                                                      whitelist="BLISS Supplementary Data 1 A1")))
        elif n == "RA3":
            parts.append(Segment(n, TRUSEQ_SMALL_RNA_RA3))
        elif n == "RA3 complement":
            parts.append(Segment(n, revcomp(TRUSEQ_SMALL_RNA_RA3)))
        else:
            parts.append(role(n))
    return molecule(label, tuple(parts), junctions=junctions)


def _conditional_pcr_contacts(cdna):
    """Reference contacts on successive copies from one complete A1-derived first strand."""
    first_strand = Construct([
        *cdna.strands["molecule"].segs[:-1],
        Segment("Complete copied RA5", revcomp(RA5), inferred=True),
    ], name="Selected completed A1 cDNA")
    rp1_sequence = "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA"
    rp1_footprint = next(n for n in range(len(RA5), 0, -1) if rp1_sequence.endswith(RA5[:n]))
    rp1 = Construct([Segment("Vendor RP1", rp1_sequence, inferred=True)],
                    name="Illumina RP1 reference")
    first_copy = PrimerExtension(
        first_strand, rp1, rp1_footprint,
        "RP1 can pair to the copied RA5 interval of a completed first strand.",
    )
    daughter = first_copy.product("Representative RP1 extension product")
    rpi = Construct([
        Segment("Vendor RPI P7 tail", P7, inferred=True),
        Segment("Vendor-family index window", "N" * 6, "idx", placeholder=True, inferred=True,
                feature=feature("bliss_rpi_index", "sample_index", "unknown")),
        Segment("Vendor RPI common 3′ arm", TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True),
    ], name="Illumina RPI family reference")
    opposite_copy = PrimerExtension(
        daughter, rpi, len(TRUSEQ_SMALL_RNA_RA3),
        "The common RPI 3′ terminus pairs to the RA3 copy regenerated by extending RP1.",
    )
    return first_copy, opposite_copy


def ivt_mixture_scene(rna_parts, dna_parts, dna_label):
    """IVT RNA and retained/degraded DNA are independent populations."""
    scene = Scene()
    scene.strand("rna", rna_parts, label="Released BLISS IVT RNA")
    scene.strand("dna", dna_parts, label=dna_label)
    scene.labels("rna")
    scene.labels("dna")
    return scene


def _local_graph(d, final, primers):
    source = f"{d.source_label}; doi:{d.doi}"
    protex = f"{source}; {PROTEX}"
    graph = ProtocolGraph(d.title, authority=source)

    dna = graph.input("dna", "formaldehyde-fixed cells, nuclei or tissue section on a coverslip, slide or well",
                      MaterialKind.BIOLOGICAL,
                      state=_state("fixed DNA", "native double-strand break"), primary=True)
    lysis = graph.input("lysis_buffers", "LB1 (1 h, 4 °C) then LB2 with 0.3% SDS (1 h, 37 °C)",
                        MaterialKind.CONDITION, source=protex)
    lysed = graph.product("lysed", "in-situ lysed, still immobilized nuclei",
                          MaterialKind.MOLECULAR,
                          state=_state("accessible fixed DNA", "native double-strand break"))
    graph.react("lyse", "Lyse and permeabilize the immobilized sample in situ",
                StepKind.PERMEABILIZATION,
                ((dna, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (lysed,),
                source=protex, changes_molecule=False)
    repair = graph.input("blunting_enzyme", "NEB Quick Blunting Kit enzyme mix with dNTPs (1 h, room temperature)",
                         MaterialKind.CATALYST, source=protex)
    blunted = graph.product("blunted", "blunted native DNA break ends", MaterialKind.MOLECULAR,
                            state=blunt_duplex_scene(
                                Construct((Segment("genomic interval", "XXXXXX", placeholder=True),)),
                                label="Representative blunted native DSB end"))
    graph.react("blunt", "Blunt the native break ends in situ", StepKind.END_REPAIR,
                ((lysed, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (blunted,))
    adapter = graph.input("break_adapter", "published UMI/sample-barcode/RA5/T7 break adapter",
                          MaterialKind.ADAPTER, state=bliss_adapter_a1(),
                          source=source + "; Supplementary Data 1 and Supplementary Fig. 1a")
    ligase = graph.input("ligase", "T4 DNA ligase (NEB M0202M), 16–18 h at 16 °C",
                         MaterialKind.CATALYST, source=protex)
    tagged = graph.product("tagged", "adapter-tagged break ends", MaterialKind.MOLECULAR,
                           state=_state("tagged break",
                               "T7 promoter", "RA5", "UMI", "sample barcode", "genomic break",
                               junctions=(("sample barcode", "genomic break", "break-adapter ligation"),)))
    free_adapter = graph.product("ligation_mix", "ligation mix with unligated adapters",
                                 MaterialKind.MOLECULAR,
                                 state=_state("unligated adapter", "free BLISS adapter"))
    graph.react("ligate", "Ligate the barcoded T7 adapter to break ends", StepKind.LIGATION,
                ((blunted, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (tagged, free_adapter),
                geometry=AdapterLigationGeometry.known(
                    "blunt", blunted.state, adapter.state,
                    statement=("Supplementary Fig. 1a marks ligation at the blunt, "
                               "5-prime-phosphorylated sample-barcode end; Supplementary "
                               "Data 1 prints both oligos.")))
    hsw = graph.input("high_salt_wash", "high-salt wash buffer (2 M NaCl), 1 h at 37 °C, repeated 3–5 times",
                      MaterialKind.SELECTION, source=protex)
    washed = graph.product("washed", "immobilized tagged nuclei after high-salt washes",
                           MaterialKind.MOLECULAR, state=tagged.state)
    hsw_waste = graph.product("hsw_waste", "high-salt washes carrying unligated adapters",
                              MaterialKind.WASTE)
    graph.react("wash_adapters", "Remove unligated adapters from the immobilized sample",
                StepKind.CLEANUP,
                ((tagged, InputRole.TEMPLATE), (free_adapter, InputRole.TEMPLATE),
                 (hsw, InputRole.SELECTION)), (washed, hsw_waste), source=protex)
    graph.discard(hsw_waste, "washes aspirated from the coverslip, slide or well")
    protk = graph.input("proteinase_k", "DNA extraction buffer (1% SDS) with proteinase K, 16–18 h at 55 °C",
                        MaterialKind.CATALYST, source=protex)
    lysate = graph.product("lysate", "scraped proteinase K lysate containing tagged genomic DNA",
                           MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("extract", "Scrape and digest the sample to release genomic DNA",
                StepKind.DEPROTEINIZATION,
                ((washed, InputRole.TEMPLATE), (protk, InputRole.CATALYST)), (lysate,),
                source=protex, changes_molecule=False)
    column = graph.input("dna_cleanup", "silica column, or phenol–chloroform and isopropanol precipitation",
                         MaterialKind.SELECTION, source=protex)
    gdna = graph.product("gdna", "purified tagged genomic DNA in TE", MaterialKind.MOLECULAR,
                         state=tagged.state)
    gdna_waste = graph.product("gdna_cleanup_waste", "digested protein and extraction-buffer waste",
                               MaterialKind.WASTE)
    graph.react("purify_dna", "Purify the extracted genomic DNA", StepKind.CLEANUP,
                ((lysate, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (gdna, gdna_waste), source=protex)
    graph.discard(gdna_waste, "column flow-through or organic phase/supernatant")
    sonicator = graph.input("sonication", "Bioruptor Plus or Covaris sonication to 300–500 bp mean size",
                            MaterialKind.CONDITION, source=protex)
    sheared = graph.product("sheared", "sheared genomic DNA; tagged fragments end at a random shear point",
                            MaterialKind.MOLECULAR,
                            state=_state("sheared tagged fragment",
                                "T7 promoter", "RA5", "UMI", "sample barcode", "break-adjacent DNA",
                                "random shear end",
                                junctions=(("sample barcode", "break-adjacent DNA", "break-adapter ligation"),)))
    graph.react("shear", "Fragment the extracted DNA by sonication", StepKind.FRAGMENTATION,
                ((gdna, InputRole.TEMPLATE), (sonicator, InputRole.CONDITION)), (sheared,),
                source=protex)
    ampure = graph.input("ampure_concentrate", "AMPure XP 0.8× (option 1; SpeedVac is the stated alternative)",
                         MaterialKind.SELECTION, source=protex)
    concentrated = graph.product("concentrated", "concentrated sheared DNA (8 µl)",
                                 MaterialKind.MOLECULAR, state=sheared.state)
    ampure_waste = graph.product("ampure_supernatant", "AMPure supernatant and ethanol washes",
                                 MaterialKind.WASTE)
    graph.react("concentrate", "Concentrate the sheared DNA on AMPure XP beads", StepKind.CLEANUP,
                ((sheared, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (concentrated, ampure_waste), source=protex)
    graph.discard(ampure_waste, "supernatant and washes discarded")
    t7 = graph.input("t7_polymerase", "MEGAscript T7 kit (Thermo AM1334), 14 h at 37 °C",
                     MaterialKind.CATALYST, source=protex)
    coding_parts = concentrated.state.strands["molecule"].segs
    umi, barcode = (part for part in coding_parts if part.name in {"UMI", "sample barcode"})
    rna_parts = [role("5′ leader boundary unassigned"), Segment("RA5 RNA copy", RA5.replace("T", "U")),
                 umi, replace(barcode, top=barcode.top.replace("T", "U")), role("break-adjacent RNA")]
    ivt = graph.product("ivt", "IVT reaction: break-adjacent RNA plus genomic DNA template",
                        MaterialKind.MOLECULAR,
                        state=ivt_mixture_scene(rna_parts, coding_parts, "Retained tagged DNA, representative strand"))
    graph.react("transcribe", "Linearly amplify tagged fragments by T7 transcription",
                StepKind.TRANSCRIPTION,
                ((concentrated, InputRole.TEMPLATE), (t7, InputRole.CATALYST)), (ivt,))
    dnase = graph.input("dnase", "DNase I, RNase-free (Thermo AM2222), 15 min at 37 °C",
                        MaterialKind.CATALYST, source=protex)
    rna_digest = graph.product("dnase_treated", "IVT RNA with DNase-degraded genomic DNA",
                               MaterialKind.MOLECULAR,
                               state=ivt_mixture_scene(rna_parts, [role("Possible DNA digestion fragments")],
                                                       "DNase-treated DNA population"))
    graph.react("remove_gdna", "Degrade the genomic DNA template", StepKind.DIGESTION,
                ((ivt, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (rna_digest,),
                source=protex)
    rnaclean = graph.input("rnaclean", "RNAClean XP beads, 1.8×", MaterialKind.SELECTION,
                           source=protex)
    rna = graph.product("rna", "purified break-adjacent IVT RNA (6 µl)", MaterialKind.MOLECULAR,
                        state=molecule("Purified BLISS IVT RNA", rna_parts))
    rna_waste = graph.product("rnaclean_supernatant",
                              "supernatant with DNase fragments and nucleotides, plus washes",
                              MaterialKind.WASTE)
    graph.react("rna_cleanup", "Purify the IVT RNA", StepKind.CLEANUP,
                ((rna_digest, InputRole.TEMPLATE), (rnaclean, InputRole.SELECTION)),
                (rna, rna_waste), source=protex)
    graph.discard(rna_waste, "supernatant and ethanol washes discarded")
    ra3_stock = _state("Custom RA3 body", "RA3")
    ra3_ready = Scene()
    ra3_ready.strand("IVT RNA", [role("break-adjacent RNA")], mod3="OH")
    ra3_ready.strand("RA3", [Segment("RA3", TRUSEQ_SMALL_RNA_RA3)])
    ra3_ready.ligation_end("IVT RNA", "break-adjacent RNA", kind="single-strand",
                           polarity="3-prime", owner="substrate")
    ra3_ready.ligation_end("RA3", "RA3", kind="single-strand", polarity="5-prime")
    ra3_geometry = AdapterLigationGeometry.known(
        "single-strand", ra3_ready,
        statement="Regional IVT RNA 3′ end and custom RA3 5′ end. "
                  "Illumina prints the RA3 bases; the custom activation and distal modifications remain open.")
    ra3 = graph.input("ra3_adapter", "custom TruSeq Small RNA RA3 3′ adapter, 1:5 diluted; denature 2 min at 70 °C",
                      MaterialKind.ADAPTER, state=ra3_stock, source=RNA_FINISH_ORIGINAL)
    rna_ligase = graph.input("rna_ligase", "T4 RNA ligase 2, truncated (NEB M0242L), 1 h at 28 °C",
                             MaterialKind.CATALYST, source=RNA_FINISH_ORIGINAL)
    ligated_rna = graph.product("ra3_ligated_rna", "RA3-ligated BLISS IVT RNA",
                               MaterialKind.MOLECULAR,
                               state=molecule("RA3-ligated IVT RNA",
                                              [*rna_parts, Segment("RA3", TRUSEQ_SMALL_RNA_RA3)],
                                              junctions=(("break-adjacent RNA", "RA3", "RA3 ligation"),)))
    graph.react("ligate_ra3", "Ligate RA3 to the IVT RNA 3′ end", StepKind.LIGATION,
                ((rna, InputRole.TEMPLATE), (ra3, InputRole.STRUCTURAL),
                 (rna_ligase, InputRole.CATALYST)), (ligated_rna,),
                geometry=ra3_geometry, source=RNA_FINISH_ORIGINAL)
    rtp = graph.input("rtp", "RTP reverse-transcription primer (custom TruSeq Small RNA sequence)",
                      MaterialKind.OLIGO, state=_state("RTP", "RA3 complement"), source=RNA_FINISH_ORIGINAL)
    rt = graph.input("rt_enzyme", "SuperScript III reverse transcriptase, 1 h at 50 °C",
                     MaterialKind.CATALYST, source=RNA_FINISH_ORIGINAL)
    cdna = graph.product("cdna", "first-strand cDNA of the RA3-ligated IVT RNA",
                         MaterialKind.MOLECULAR,
                         state=_state("BLISS cDNA", "RA3 complement", "break-adjacent DNA",
                                      "sample barcode complement", "UMI", "RA5 complement"))
    graph.react("rt", "Reverse-transcribe from RTP", StepKind.REVERSE_TRANSCRIPTION,
                ((ligated_rna, InputRole.TEMPLATE), (rtp, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna,), source=RNA_FINISH_ORIGINAL)
    rp1 = graph.input("rp1", "RP1 forward PCR primer (custom TruSeq Small RNA sequence)",
                      MaterialKind.OLIGO, source=PCR_ORIGINAL)
    rpi = graph.input("rpi", "chosen RPI index primer (member not specified by the source)",
                      MaterialKind.OLIGO, source=PCR_ORIGINAL)
    polymerase = graph.input("pcr_polymerase", "NEBNext High-Fidelity 2X PCR Master Mix; 10–16 cycles",
                             MaterialKind.CATALYST, source=PCR_ORIGINAL)
    pcr = graph.product("pcr_product", "BLISS indexed PCR product", MaterialKind.MOLECULAR,
                        state=final)
    graph.react("pcr", "Index and amplify the BLISS library", StepKind.PCR,
                ((cdna, InputRole.TEMPLATE), (rp1, InputRole.STRUCTURAL),
                 (rpi, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (pcr,), source=PCR_ORIGINAL,
                geometry=PCRGeometry.unavailable(
                    cdna.state, reason="The transferred RT mixture contains first-strand cDNA. "
                                       "The vendor RP1 reference depends on a complete RA5-derived interval, "
                                       "and the RPI reference uses its daughter. Study occupancy and the chosen "
                                       "RPI member remain open."))
    first_copy, opposite_copy = _conditional_pcr_contacts(cdna.state)
    graph.annotate(DetailView(
        "pcr", "INFERRED — RP1 on a complete RA5-derived first strand",
        "The cited original names custom primers based on TruSeq Small RNA. The Illumina RP1 "
        "order pairs to the copied classic A1 RA5 interval if the first strand includes it.",
        first_copy,
    ))
    graph.annotate(DetailView(
        "pcr", "INFERRED — RPI on the representative RP1 daughter",
        "Extending RP1 through the RTP-derived end regenerates the RA3 base sequence at "
        "the far side. The vendor RPI family has a common 3′ tract that pairs there. "
        "The study RPI member, custom orders, and native occupied contacts remain open.",
        opposite_copy,
    ))
    beads = graph.input("ampure_library", "AMPure XP 0.8×", MaterialKind.SELECTION, source=protex)
    library = graph.product("library", "BLISS sequencing library", MaterialKind.LIBRARY,
                            state=final)
    pcr_waste = graph.product("library_supernatant", "PCR supernatant and ethanol washes",
                              MaterialKind.WASTE)
    graph.react("library_cleanup", "Clean up the amplified library", StepKind.CLEANUP,
                ((pcr, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, pcr_waste), source=protex)
    graph.discard(pcr_waste, "supernatant and washes discarded")
    qubit = graph.product("qubit_sample", "Qubit dsDNA High Sensitivity aliquot",
                          MaterialKind.MOLECULAR, state=library.state)
    retained = graph.product("retained_library", "BLISS library stock retained for sequencing",
                             MaterialKind.LIBRARY, state=final)
    graph.react("allocate_qubit", "Separate the Qubit library quantification aliquot", StepKind.SPLIT,
                ((library, InputRole.TEMPLATE),), (retained, qubit), changes_molecule=False, source=protex)
    assay = graph.input("qubit_ds_dna_hs", "Qubit dsDNA High Sensitivity Assay Kit",
                        MaterialKind.CONDITION, source=PCR_ORIGINAL)
    measured = graph.product("qubit_measured", "Assayed aliquot and concentration result",
                             MaterialKind.QC)
    graph.react("measure_library_concentration", "Measure concentration on the allocated aliquot",
                StepKind.GENERIC, ((qubit, InputRole.ANALYTE), (assay, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=PCR_ORIGINAL)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC,
                                 "Measurement leaves the production library in a separate tube."))
    graph.declare_reviewed_scope((assay.id, "measure_library_concentration"), PCR_ORIGINAL)
    conditional_daughter = opposite_copy.product("Representative completed RP1/RPI product")
    read_oriented = complement_segments(conditional_daughter.segments)
    copy_view = Scene.duplex(
        read_oriented, label="INFERRED — recovered A1 product in RP1-side orientation",
        unpaired=tuple(part.name + "'" for part in read_oriented if part.is_role_token()),
    )
    graph.annotate(DetailView(
        retained.id, "INFERRED — A1 barcode and UMI in a recovered reference product",
        "The authors clean up the amplified product and remove only the Qubit aliquot. "
        "The reference duplex follows successive vendor RP1 and RPI copies and retains "
        "the A1 sample barcode and UMI. Its vendor index window is conditional.",
        state=copy_view,
    ))
    graph.sequence(retained, SequencingPlan(library=final, acquisition="unspecified", limitation=d.sequencing))
    graph.annotate(SourceDiscrepancy(
        "break_adapter", "Two classic adapters print the same sample barcode",
        (SourceClaim("Supplementary Data 1, classic adapter A3 (top/bottom rows)",
                     "top ends …NNNNNNNNTGATGATC; bottom begins GATCATCANNNNNNNN…"),
         SourceClaim("Supplementary Data 1, classic adapter A6 (top/bottom rows)",
                     "top ends …NNNNNNNNTGATGATC; bottom begins GATCATCANNNNNNNN…")),
        "The page draws adapter A1 only; no sample is assigned to A3 or A6.",
        "Both rows are in the published supplementary workbook (PMC Cloud copy and Springer copy are identical).",
        "The source does not say whether A3 and A6 were ever used in the same pool or whether one row is a transcription error."))
    reviewed = ["dna", "lysis_buffers", "lyse", "blunting_enzyme", "blunt", "break_adapter",
                "ligase", "ligate", "high_salt_wash", "wash_adapters", "proteinase_k",
                "extract", "dna_cleanup", "purify_dna", "sonication", "shear",
                "ampure_concentrate", "concentrate", "t7_polymerase", "transcribe", "dnase",
                "remove_gdna", "rnaclean", "rna_cleanup", "ra3_adapter", "rna_ligase",
                "ligate_ra3", "rtp", "rt_enzyme", "rt", "rp1", "rpi", "pcr_polymerase",
                "pcr", "pcr_product", "ampure_library", "library_cleanup", "library", "allocate_qubit", "retained_library"]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION, SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)

SPEC.protocol_graph = protocol_graph
