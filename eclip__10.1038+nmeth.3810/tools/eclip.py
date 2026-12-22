"""Original paired-end eCLIP molecular workflow and exact ENCODE SOP adapters."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from adapter_ligation import reported_adapter_end
from batch_ngs import seg
from chemdraw import Construct, Scene, complement_segments, feature, panel, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)

TITLE = "eCLIP — enhanced crosslinking and immunoprecipitation"
NOTES = "01_eclip.html"
SOURCE = 'Defining paper and protocol: <a href="https://doi.org/10.1038/nmeth.3810">Van Nostrand et al. (2016)</a>; <a href="https://www.encodeproject.org/documents/842f7424-5396-424a-a1a3-3f18707c3222/@@download/attachment/eCLIP_SOP_v1.P_110915.pdf">ENCODE eCLIP SOP v1.P</a>.'
SUMMARY = "UV-crosslinked RBP–RNA complexes are immunoprecipitated and RNase-trimmed. A 3′ RNA adapter precedes reverse transcription; a second adapter is ligated to cDNA so both read-through and crosslink-truncated cDNAs can amplify."
CAVEAT = "The SOP adds two different barcoded RNA adapters to each sample (for example the colour-balanced X1A + X1B pair) and lists several D5/D7 index choices. The panels draw the X1A, D501 and D701 examples; positions, widths and primer family do not vary between those choices. Read lengths follow the defining paper (2 × 55 for the N10 cDNA adapter); acquired index-read cycles are not stated there."
I5_FEATURE=feature("sample_index_i5","sample_index","fixed")
I7_FEATURE=feature("sample_index_i7","sample_index","fixed")
INLINE_FEATURE=feature("inline_rna_barcode","inline_barcode","fixed")
RANDOMER_5=feature("molecular_barcode_rna_adapter","umi","random",group="molecular_barcode",part="RNA adapter")
RANDOMER_10=feature("molecular_barcode_cdna_adapter","umi","random",group="molecular_barcode",part="cDNA adapter")

RIL19 = "AGATCGGAAGAGCGTCGTG"
X1A_TAIL = "AGATCGGAAGAGCGTCGTGTAG"
RNA_X1A_BARCODE = "ATATAGG"
RNA_X1B_BARCODE = "AATAGCA"   # SOP: RNA_X1A and RNA_X1B are the colour-balanced pair
AR17 = "ACACGACGCTCTTCCGA"
RAND103TR3_FIXED = "AGATCGGAAGAGCACACGTCTG"
D501_I5 = "TATAGCCT"
D701_I7_OLIGO = "CGAGTAAT"
# Supplementary Protocol 1 (supplement-2 text lines 357-365)
PCR_F_D501 = il.P5 + D501_I5 + il.TRUSEQ_READ1
PCR_R_D701 = "CAAGCAGAAGACGGCATACGAGAT" + D701_I7_OLIGO + "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC"
RAND103TR3 = "N" * 10 + RAND103TR3_FIXED

_COPIED_RNA_ADAPTER = revcomp(X1A_TAIL)
_X1A_CDNA_ARM = _COPIED_RNA_ADAPTER[_COPIED_RNA_ADAPTER.index(AR17):]
NATIVE_CDNA = Construct([
    seg("AR17 plus copied RNA adapter", _X1A_CDNA_ARM),
    seg("Copied RNA adapter randomer", "U" * 5, placeholder=True, feature=RANDOMER_5),
    seg("Copied X1A barcode", revcomp(RNA_X1A_BARCODE), feature=INLINE_FEATURE),
    seg("Unknown RNA-derived cDNA", "X" * 34, placeholder=True),
    seg("rand103Tr3 randomer", "V" * 10, placeholder=True, feature=RANDOMER_10),
    seg("rand103Tr3 fixed arm", RAND103TR3_FIXED),
], name="Representative ligated X1A cDNA")
D501_PRIMER = Construct([
    seg("P5", il.P5, "p5"),
    seg("D501 i5", D501_I5, "cbc", feature=I5_FEATURE),
    seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
], name="D501 PCR primer")
D701_PRIMER = Construct([
    seg("P7", il.P7, "p7"),
    seg("D701 i7", D701_I7_OLIGO, "cbc", feature=I7_FEATURE),
    seg("D701 binding arm", PCR_R_D701[len(il.P7) + len(D701_I7_OLIGO):], "r2"),
], name="D701 PCR primer")
# SOP Day 4 qPCR uses a "qPCR-grade D5x/D7x" mix. The printed D501/D502 and D701/D702
# orders share their constant arms and differ only in the 8-base index window, so the
# analytical stock is drawn as that family with the index left variable.
QPCR_D5X_FAMILY = Construct([
    seg("P5", il.P5, "p5"),
    seg("D5x i5 (any listed index)", "N" * 8, "cbc", placeholder=True),
    seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
], name="qPCR-grade D5x primer family")
QPCR_D7X_FAMILY = Construct([
    seg("P7", il.P7, "p7"),
    seg("D7x i7 (any listed index)", "N" * 8, "cbc", placeholder=True),
    seg("D7x binding arm", PCR_R_D701[len(il.P7) + len(D701_I7_OLIGO):], "r2"),
], name="qPCR-grade D7x primer family")
_D701_COPY = PrimerExtension(
    NATIVE_CDNA, D701_PRIMER,
    len(RAND103TR3_FIXED) - 1, "D701 pairs to 21 bases of the fixed rand103Tr3 arm.",
    template_mod3="SpC3",
)
_D501_COPY = PrimerExtension(
    _D701_COPY.product("First D701 extension"),
    D501_PRIMER, len(_X1A_CDNA_ARM),
    "D501 pairs after copying the AR17-derived arm.",
)
TOPOLOGY_PANELS = (
    ("Initial D701 extension", panel(_D701_COPY.rows(),
                                     caption="D701 binds 21 bases of the fixed region of the ligated rand103Tr3 adapter.")),
    ("Initial D501 extension", panel(_D501_COPY.rows(),
                                     caption="D501 binds the copy of the AR17-derived arm.")),
)


FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("D501 i5", D501_I5, "cbc", feature=I5_FEATURE),
    seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
    seg("X1A five-base randomer", "U" * 5, "umi", placeholder=True, feature=RANDOMER_5),
    seg("X1A inline RNA barcode read", revcomp(RNA_X1A_BARCODE), "cbc", feature=INLINE_FEATURE),
    seg("RBP-bound RNA cDNA", "X" * 34, placeholder=True),
    seg("rand103Tr3 ten-base randomer", "V" * 10, "umi", placeholder=True, feature=RANDOMER_10),
    seg("Read 2 arm first base", "A", "r2"),
    seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
    seg("D701 i7 reverse complement", "ATTACTCG", "cbc", feature=I7_FEATURE),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="paired-end dual-index eCLIP library")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS):
    raise ValueError("eCLIP final library: " + "; ".join(problems))

FINAL_CAPTION = "Original paired-end eCLIP amplicon using the SOP's X1A/D501/D701 examples. Read 1 starts with the five-base randomer and reverse complement of the seven-base inline RNA barcode; Read 2 starts with the ten-base cDNA-adapter randomer."
READ_LENGTHS = {"Read 1": 55, "Read 2": 55}
SEQUENCING_INTRO = "Original eCLIP was sequenced on HiSeq 2500 or 4000 as paired-end 50-nt (N5 cDNA adapter) or 55-nt (N10 adapter, drawn here) reads. The SOP lists D5/i5 and D7/i7 PCR indexes. The original acquisition record does not assign individual index reads or cycles. Read 1 begins with five random bases then the reverse complement of the RNA-adapter barcode; Read 2 begins at rand103Tr3's ten-base randomer and approaches the RNA 5′ end/crosslink-stop boundary."


def crosslinked_rna_rows():
    rna = [
        seg("RNA 5-prime flank", "X" * 14, placeholder=True),
        seg("crosslinked nucleotide", "X", "umi", placeholder=True),
        seg("RNA 3-prime flank", "X" * 14, placeholder=True),
    ]
    sc = Scene()
    sc.strand("RBP-bound RNA", rna)
    sc.mark("RBP-bound RNA", "crosslinked nucleotide", "UV-crosslinked RBP")
    sc.note("RBP-bound RNA", "partial RNase + antibody-bead enrichment")
    return sc.rows()


def rna_adapter_pair():
    """SOP RNA_X1A + RNA_X1B: /5Phos/ barcode, rN5, 22-base tail, /3SpC3/ (RNA)."""
    sc = Scene()
    for name, barcode in (("RNA_X1A", RNA_X1A_BARCODE), ("RNA_X1B", RNA_X1B_BARCODE)):
        sc.strand(name, [
            seg(f"{name} inline barcode", barcode.replace("T", "U"), "cbc",
                feature=INLINE_FEATURE),
            seg(f"{name} five-base randomer", "N" * 5, "umi", placeholder=True,
                feature=RANDOMER_5),
            seg(f"{name} 3-prime tail", X1A_TAIL.replace("T", "U"), "r1"),
        ], mod5="p", mod3="SpC3")
    return sc


def rna_adapter_ligation_rows():
    """On-bead ligation of the 5'-phosphorylated, 3'-SpC3-blocked X1A RNA adapter."""
    parts = [
        seg("RBP-bound RNA fragment", "X" * 24, placeholder=True),
        seg("X1A inline barcode", RNA_X1A_BARCODE.replace("T", "U"), "cbc",
            feature=INLINE_FEATURE),
        seg("X1A five-base randomer", "N" * 5, "umi", placeholder=True, feature=RANDOMER_5),
        seg("X1A 3-prime tail", X1A_TAIL.replace("T", "U"), "r1"),
    ]
    sc = Scene()
    sc.strand("adapter-ligated RNA", parts, mod3="SpC3")
    sc.junction("adapter-ligated RNA", "RBP-bound RNA fragment", "X1A inline barcode",
                "T4 RNA ligase 1 junction")
    sc.note("adapter-ligated RNA", "fragment 3'-OH after FastAP + T4 PNK; adapter 5'-phosphate")
    return sc.rows()


def reverse_transcription_rows():
    rna = [
        seg("RNA 5-prime flank", "X" * 14, placeholder=True),
        seg("peptide-remnant crosslink", "X", "umi", placeholder=True),
        seg("RNA 3-prime fragment", "X" * 20, placeholder=True),
        seg("3-prime RNA adapter", "X" * 18, "r1", placeholder=True),
    ]
    sc = Scene()
    sc.strand("RNA", rna)
    truncated = complement_segments(rna[2:])
    read_through = complement_segments(rna)
    sc.anneal("crosslink-truncated cDNA", truncated, to="RNA",
              pair=("3-prime RNA adapter'", "3-prime RNA adapter"))
    sc.arrow("crosslink-truncated cDNA", "RT stops at peptide remnant")
    sc.anneal("read-through cDNA", read_through, to="RNA",
              pair=("3-prime RNA adapter'", "3-prime RNA adapter"))
    sc.arrow("read-through cDNA", "read-through RT")
    sc.mark("RNA", "peptide-remnant crosslink", "crosslink site")
    return sc.rows()


def cleaned_cdna_scene():
    """Separate representative truncated and read-through X1A cDNA classes."""
    scene = Scene()
    copied_x1a = NATIVE_CDNA.segments[:3]
    for name, length in (("Crosslink-truncated cDNA", 34), ("Read-through cDNA", 48)):
        insert = seg("Unknown RNA-derived cDNA", "X" * length, placeholder=True)
        scene.strand(name, (*copied_x1a, insert), mod3="OH",
                     label=name + " from X1A-adapted RNA; insert sequence open")
    return scene


def cdna_adapter_ligation_scene(substrate):
    """Attach the SpC3-blocked adapter to each original cDNA strand."""
    scene = Scene()
    adapter = NATIVE_CDNA.segments[-2:]
    for name, strand in substrate.strands.items():
        scene.strand(name, (*strand.segs, *adapter), mod3="SpC3", label=name + " with N10 adapter")
        scene.junction(name, strand.segs[-1].name, adapter[0].name, "cDNA 3′ ligation")
    return scene


def cdna_adapter_ligation_rows():
    return cdna_adapter_ligation_scene(cleaned_cdna_scene()).rows()


def sections():
    return [
        ("Crosslink, trim and immunoprecipitate", crosslinked_rna_rows(), "UV fixes direct contacts; limited RNase and RBP immunoprecipitation define the captured RNA fragment."),
        ("Ligate the 3′ RNA adapter on beads", rna_adapter_ligation_rows(), "After FastAP/T4 PNK end repair, the barcoded RNA adapter is ligated on beads before gel and membrane size selection."),
        ("Reverse transcription can stop at the crosslink", reverse_transcription_rows(), "Both truncated and read-through cDNAs are retained."),
        ("Ligate rand103Tr3 to cDNA", cdna_adapter_ligation_rows(), "The cDNA 3′ ligation adds a ten-base randomer and bypasses iCLIP circularization, making both cDNA classes amplifiable."),
    ]


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    complexes=graph.input("rbp_rna","RBP-bound cellular RNA",MaterialKind.BIOLOGICAL,
                          primary=True)
    uv=graph.input("uv","UV cross-linking condition",MaterialKind.CONDITION)
    crosslinked=graph.product("crosslinked","UV-crosslinked RBP-RNA complexes",
                              MaterialKind.MOLECULAR,state=tuple(crosslinked_rna_rows()))
    graph.react("crosslink","Covalently cross-link direct RBP-RNA contacts",
                StepKind.CROSS_LINKING,
                ((complexes,InputRole.TEMPLATE),(uv,InputRole.CONDITION)),(crosslinked,))
    rnase=graph.input("rnase","limited RNase I (Ambion)",MaterialKind.CATALYST)
    trimmed=graph.product("trimmed","RNase-trimmed crosslinked RBP-RNA fragments",
                          MaterialKind.MOLECULAR)
    digestion_waste=graph.product("digestion_waste","released RNA fragments",
                                   MaterialKind.WASTE)
    graph.react("trim","Partially digest unprotected RNA",StepKind.DIGESTION,
                ((crosslinked,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),
                (trimmed,digestion_waste))
    graph.discard(digestion_waste,"RNA outside the protected RBP footprint is digested")
    antibody=graph.input("antibody_beads","RBP-specific antibody beads",
                         MaterialKind.SELECTION)
    enriched=graph.product("enriched","immunoprecipitated RBP-RNA fragments",
                           MaterialKind.MOLECULAR)
    unbound=graph.product("unbound","unbound RNA-protein material",MaterialKind.WASTE)
    graph.react("immunoprecipitate","Immunoprecipitate the crosslinked RBP",
                StepKind.AFFINITY_CAPTURE,
                ((trimmed,InputRole.TEMPLATE),(antibody,InputRole.SELECTION)),
                (enriched,unbound))
    graph.discard(unbound,"material not retained by the RBP antibody is washed away")
    fastap=graph.input("fastap","FastAP alkaline phosphatase",MaterialKind.CATALYST)
    pnk=graph.input("t4_pnk","T4 PNK (pH 6.5 buffer)",MaterialKind.CATALYST)
    rna_substrate = Scene()
    rna_substrate.strand("RNA", [seg("RBP-bound RNA fragment", "X" * 24, placeholder=True)],
                         mod3="OH", label="Selected on-bead RNA fragment")
    repaired=graph.product("repaired","on-bead RNA fragments with 3'-OH ends",
                           MaterialKind.MOLECULAR, state=rna_substrate)
    graph.react("dephosphorylate","Dephosphorylate RNA fragment ends on beads",
                StepKind.DEPHOSPHORYLATION,
                ((enriched,InputRole.TEMPLATE),(fastap,InputRole.CATALYST),
                 (pnk,InputRole.CATALYST)),(repaired,))
    rna_adapter=graph.input("rna_adapter","X1A (+X1B pair) /5Phos/ /3SpC3/ barcoded RNA adapters",
                            MaterialKind.ADAPTER,state=rna_adapter_pair())
    rna_ligase=graph.input("rna_ligase","T4 RNA ligase 1 high concentration, PEG 8000, DMSO",
                           MaterialKind.CATALYST)
    adapter_rna=graph.product("adapter_rna","3-prime-adapter-ligated RBP-bound RNA",
                              MaterialKind.MOLECULAR,state=tuple(rna_adapter_ligation_rows()))
    free_adapter=graph.product("free_rna_adapter", "Unincorporated RNA adapter in the ligation mixture",
                               MaterialKind.ADAPTER, state=rna_adapter.state)
    rna_geometry=reported_adapter_end(
        "X1A RNA adapter",kind="single-strand",polarity="5-prime",
        terminal_sequence=RNA_X1A_BARCODE+"N"*5+X1A_TAIL,
        substrate_scenes=(repaired.state,),
        statement="The ENCODE SOP prints the X1A barcode, five random bases and its 22-base tail at the RNA 3-prime boundary; RiL19 is a distinct 19-base adapter.")
    graph.react("ligate_rna_adapter","Ligate the barcoded RNA adapter on beads",
                StepKind.LIGATION,
                ((repaired,InputRole.TEMPLATE),(rna_adapter,InputRole.STRUCTURAL),
                 (rna_ligase,InputRole.CATALYST)),(adapter_rna,free_adapter),geometry=rna_geometry)
    wash_source = "Published eCLIP Supplementary Protocol 1, Wash beads after RNA adapter ligation"
    wash_buffer = graph.input("post_adapter_wash_buffers", "Wash buffer and high-salt wash buffer",
                              MaterialKind.CONDITION, source=wash_source)
    washed_rna = graph.product("washed_rna_adapter_complexes", "Adapter-ligated complexes on washed beads",
                               MaterialKind.MOLECULAR, state=adapter_rna.state)
    adapter_waste = graph.product("post_adapter_supernatants", "Separated washes and unincorporated adapter",
                                  MaterialKind.WASTE)
    graph.react("wash_rna_adapter", "Wash the ligated complexes on the magnet before gel loading",
                StepKind.CLEANUP, ((adapter_rna, InputRole.TEMPLATE), (free_adapter, InputRole.TEMPLATE),
                                   (wash_buffer, InputRole.CONDITION)), (washed_rna, adapter_waste),
                changes_molecule=False, source=wash_source)
    graph.discard(adapter_waste, "Unincorporated adapter is washed off the beads; the Methods ligate on-bead \u201cto allow washing away unincorporated adapter\u201d and report no residual amount.")
    graph.declare_reviewed_scope((wash_buffer.id, "wash_rna_adapter"), wash_source)
    membrane=graph.input("membrane","SDS-PAGE, nitrocellulose transfer and band-to-+75 kDa excision",
                         MaterialKind.SELECTION)
    proteinase=graph.input("proteinase_k","Proteinase K",MaterialKind.CATALYST)
    released=graph.product("released_rna","size-selected adapter-ligated RNA with peptide remnant",
                           MaterialKind.MOLECULAR)
    off_window=graph.product("off_window","complexes outside the excised membrane region",
                             MaterialKind.WASTE)
    graph.react("membrane_select","Select the RBP band to 75 kDa above it and release RNA",
                StepKind.SELECTION,
                ((washed_rna,InputRole.TEMPLATE),(membrane,InputRole.SELECTION),
                 (proteinase,InputRole.CATALYST)),(released,off_window))
    graph.discard(off_window,"membrane outside the excised lane region is not processed")
    rt_primer=graph.input("rt_primer","AR17 reverse-transcription primer",
                          MaterialKind.OLIGO,state=AR17)
    rt=graph.input("reverse_transcriptase","AffinityScript reverse transcriptase, 55 °C",MaterialKind.CATALYST)
    truncated=graph.product("truncated_cdna","crosslink-truncated cDNA",
                            MaterialKind.MOLECULAR)
    readthrough=graph.product("readthrough_cdna","crosslink-read-through cDNA",
                              MaterialKind.MOLECULAR)
    graph.react("reverse_transcribe","Reverse-transcribe through or up to the peptide remnant",
                StepKind.REVERSE_TRANSCRIPTION,
                ((released,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(truncated,readthrough))
    cdna_mix = graph.product("cdna_mix", "Truncated and read-through cDNA in the same tube",
                             MaterialKind.MOLECULAR)
    graph.react("retain_cdna_classes", "Carry both co-present cDNA classes into cleanup",
                StepKind.GENERIC, ((truncated, InputRole.TEMPLATE), (readthrough, InputRole.TEMPLATE)),
                (cdna_mix,), changes_molecule=False)
    exosap = graph.input("exosap", "ExoSAP-IT", MaterialKind.CATALYST)
    digested_mix = graph.product("exo_treated_cdna", "cDNA and products of excess-primer digestion",
                                 MaterialKind.MOLECULAR)
    graph.react("digest_free_primer", "Treat the RT mixture with ExoSAP-IT",
                StepKind.DIGESTION,
                ((cdna_mix, InputRole.TEMPLATE), (exosap, InputRole.CATALYST)),
                (digested_mix,))
    edta = graph.input("exosap_edta", "EDTA stop solution", MaterialKind.CONDITION)
    stopped = graph.product("exo_stopped_cdna", "Quenched cDNA and digestion mixture",
                            MaterialKind.MOLECULAR)
    graph.react("stop_exosap", "Add EDTA after ExoSAP-IT treatment", StepKind.QUENCHING,
                ((digested_mix, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (stopped,))
    naoh = graph.input("rna_hydrolysis_naoh", "NaOH and 70 °C incubation", MaterialKind.CONDITION)
    hydrolysed = graph.product("hydrolysed_cdna_mix", "cDNA with RNA hydrolysis products",
                               MaterialKind.MOLECULAR)
    graph.react("hydrolyse_rna", "Hydrolyse RNA in the cDNA mixture", StepKind.CHEMICAL_CONVERSION,
                ((stopped, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)), (hydrolysed,))
    hcl = graph.input("hydrolysis_hcl", "HCl for pH adjustment", MaterialKind.CONDITION)
    neutralised = graph.product("neutralised_cdna_mix", "Neutralised cDNA recovery input",
                                MaterialKind.MOLECULAR)
    graph.react("neutralise_hydrolysis", "Neutralise with HCl", StepKind.QUENCHING,
                ((hydrolysed, InputRole.TEMPLATE), (hcl, InputRole.CONDITION)), (neutralised,))
    silane = graph.input("silane_cdna_beads", "MyONE Silane beads in RLT with ethanol binding",
                         MaterialKind.SELECTION)
    cdna_substrate = cleaned_cdna_scene()
    clean_cdna = graph.product("clean_cdna", "Recovered single-stranded cDNA",
                               MaterialKind.MOLECULAR, state=cdna_substrate)
    rt_waste = graph.product("rt_waste", "Excluded Silane binding and wash fractions",
                             MaterialKind.WASTE)
    graph.react("cleanup_cdna", "Recover cDNA by MyONE Silane cleanup",
                StepKind.CLEANUP,
                ((neutralised, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
                (clean_cdna, rt_waste))
    graph.discard(rt_waste, "Removed during magnetic cleanup; exact composition remains open")
    cdna_adapter=graph.input("cdna_adapter","5-prime-phosphorylated rand103Tr3 N10 adapter",
                             MaterialKind.ADAPTER,state=RAND103TR3)
    cdna_ligase=graph.input("cdna_ligase","T4 RNA ligase 1 high concentration, PEG 8000, DMSO, overnight",
                            MaterialKind.CATALYST)
    dual=graph.product("dual_adapter","dual-adapter eCLIP cDNA",MaterialKind.MOLECULAR,
                       state=cdna_adapter_ligation_scene(clean_cdna.state), chemical_state=NATIVE_CDNA)
    cdna_geometry=reported_adapter_end(
        "rand103Tr3",kind="single-strand",polarity="5-prime",
        terminal_sequence="N"*10+RAND103TR3_FIXED,
        substrate_scenes=(clean_cdna.state,),
        statement="The SOP prints the rand103Tr3 N10 adapter and specifies its ligation to single-stranded cDNA.")
    graph.react("ligate_cdna_adapter","Ligate rand103Tr3 to both cDNA classes",
                StepKind.LIGATION,
                ((clean_cdna,InputRole.TEMPLATE),(cdna_adapter,InputRole.STRUCTURAL),
                 (cdna_ligase,InputRole.CATALYST)),(dual,),geometry=cdna_geometry)
    day4_source = "Supplementary Protocol 1, Day 4, pp. 14–15"
    ligand_cleanup = graph.input("ligated_cdna_silane", "Fresh MyONE Silane beads for linker-ligated cDNA",
                                 MaterialKind.SELECTION)
    recovered = graph.product("ligated_cdna_eluate", "Recovered adapter-ligated cDNA eluate",
                              MaterialKind.MOLECULAR, state=dual.state, chemical_state=dual.chemical_state)
    rejects = graph.product("ligated_cdna_rejects", "Separated Silane binding and wash fractions",
                            MaterialKind.WASTE)
    graph.react("cleanup_ligated_cdna", "Purify adapter-ligated cDNA with fresh Silane beads",
                StepKind.CLEANUP, ((dual, InputRole.TEMPLATE), (ligand_cleanup, InputRole.SELECTION)),
                (recovered, rejects), source=day4_source)
    graph.discard(rejects, "Only the transferred Tris eluate proceeds to qPCR sampling and production PCR.")
    assay = graph.product("qpcr_aliquot", "cDNA aliquot for 1:10 dilution in water",
                          MaterialKind.QC, state=recovered.state,
                          chemical_state=recovered.chemical_state)
    stock = graph.product("pcr_cdna_stock", "Retained production cDNA stock",
                          MaterialKind.MOLECULAR, state=tuple(recovered.state.rows()),
                          chemical_state=recovered.chemical_state)
    graph.react("allocate_qpcr", "Reserve a separate sample for qPCR before library amplification",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (assay, stock), source=day4_source)
    assay_water = graph.input("qpcr_dilution_water", "Water for the 1:10 cDNA dilution",
                              MaterialKind.MOLECULAR, source=day4_source)
    diluted_assay = graph.product("diluted_qpcr_cdna", "Diluted cDNA for the analytical well",
                                  MaterialKind.QC, state=assay.state,
                                  chemical_state=assay.chemical_state)
    graph.react("dilute_qpcr_cdna", "Dilute the reserved cDNA 1:10 in water",
                StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (assay_water, InputRole.STRUCTURAL)),
                (diluted_assay,), changes_molecule=False, source=day4_source)
    qpcr_mix = graph.input("qpcr_mix", "qPCR-grade D5x/D7x primer mix", MaterialKind.MOLECULAR)
    qpcr_d5 = graph.product("qpcr_d5", "D5x contribution from the analytical mix", MaterialKind.OLIGO,
                            state=QPCR_D5X_FAMILY)
    qpcr_d7 = graph.product("qpcr_d7", "D7x contribution from the analytical mix", MaterialKind.OLIGO,
                            state=QPCR_D7X_FAMILY)
    graph.react("qpcr_mix_components", "Identify the two primer contributions from one assay stock",
                StepKind.GENERIC, ((qpcr_mix, InputRole.STRUCTURAL),), (qpcr_d5, qpcr_d7),
                source=day4_source, changes_molecule=False)
    power_sybr = graph.input("power_sybr", "PowerSYBR qPCR master mix", MaterialKind.CATALYST)
    qpcr_mastermix_water = graph.input("qpcr_mastermix_water", "Water added to the qPCR master mix",
                                        MaterialKind.MOLECULAR, source=day4_source)
    measured = graph.product("qpcr_spent", "Spent analytical qPCR reaction", MaterialKind.QC)
    cycle_plan = graph.product("pcr_cycle_plan", "Production cycle estimate from the observed Cq",
                               MaterialKind.CONDITION)
    amplified_assay = graph.product("qpcr_amplified_assay", "Amplified diluted analytical cDNA",
                                    MaterialKind.MOLECULAR)
    graph.react("measure_qpcr", "Amplify the diluted cDNA in the analytical qPCR well",
                StepKind.PCR, ((diluted_assay, InputRole.TEMPLATE), (qpcr_d5, InputRole.STRUCTURAL),
                               (qpcr_d7, InputRole.STRUCTURAL), (power_sybr, InputRole.CATALYST),
                               (qpcr_mastermix_water, InputRole.STRUCTURAL)),
                (amplified_assay,), source=day4_source,
                geometry=PCRGeometry.unavailable(
                    diluted_assay.state,
                    reason="The assay receives a diluted aliquot of the same single-stranded cDNA "
                           "stock used for production. The SOP names the analytical D5x/D7x stock "
                           "without its index pair, so the primers are drawn as the D5x/D7x family "
                           "and the representative D501/D701 contacts are not placed on this well."))
    graph.react("estimate_production_cycles", "Use three fewer cycles than the analytical Cq",
                StepKind.GENERIC, ((amplified_assay, InputRole.TEMPLATE),), (measured, cycle_plan),
                changes_molecule=False, source=day4_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical reaction."))
    graph.declare_reviewed_scope((qpcr_mastermix_water.id,), day4_source)
    graph.declare_reviewed_scope((
        "ligated_cdna_silane", "cleanup_ligated_cdna", "allocate_qpcr", "qpcr_mix",
        "qpcr_dilution_water", "dilute_qpcr_cdna", "qpcr_mix_components", "power_sybr", "measure_qpcr", "estimate_production_cycles",
    ), day4_source)
    d5 = graph.input("d5_primer", "D501 indexed PCR primer", MaterialKind.OLIGO,
                     state=D501_PRIMER)
    d7 = graph.input("d7_primer", "D701 indexed PCR primer", MaterialKind.OLIGO,
                     state=D701_PRIMER)
    polymerase = graph.input("pcr_polymerase", "Q5 PCR master mix", MaterialKind.CATALYST)
    reaction_inputs = (
        (d5, InputRole.STRUCTURAL), (d7, InputRole.STRUCTURAL),
        (polymerase, InputRole.CATALYST), (cycle_plan, InputRole.CONDITION),
    )
    d701_copy = _D701_COPY.product("Representative D701 first copy")
    copy_view = Scene()
    copy_view.strand("D701 copy", list(d701_copy), label=d701_copy.name)
    copied = graph.product("d701_copied", "Representative D701 daughter and retained native cDNA",
                           MaterialKind.MOLECULAR, state=(*stock.state, *copy_view.rows()),
                           chemical_state=d701_copy, inferred=True)
    graph.react("copy_d701", "INFERRED — D701 copies the selected cDNA within index PCR",
                StepKind.EXTENSION, ((stock, InputRole.TEMPLATE), *reaction_inputs),
                (copied,), geometry=_D701_COPY, source=day4_source)
    duplex = graph.product("indexed_duplex", "Representative duplex after both founding copies",
                           MaterialKind.MOLECULAR, state=FINAL_LIBRARY, inferred=True)
    graph.react("copy_d501", "INFERRED — D501 copies the new D701 strand within index PCR",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), *reaction_inputs),
                (duplex,), geometry=_D501_COPY, source=day4_source)
    amplified = graph.product("amplified", "Amplified eCLIP library", MaterialKind.MOLECULAR,
                              state=duplex.state, inferred=True)
    graph.react("library_pcr", "Accumulate indexed duplexes in the same PCR",
                StepKind.PCR, ((duplex, InputRole.TEMPLATE), *reaction_inputs), (amplified,),
                geometry=PCRGeometry.exact(
                    duplex.state, PCRPrimer("D501",PCR_F_D501), PCRPrimer("D701",PCR_R_D701),
                    statement="Both full sites exist after the two representative founding copies."),
                source=day4_source)
    graph.declare_reviewed_scope(("copy_d701", "copy_d501"), day4_source)
    gel_source = 'Supplementary Protocol 1, agarose library size selection and gel extraction, lines 1236–1277'
    gel=graph.input("agarose_gel","3% low-melting agarose for the 175–350 bp interval",MaterialKind.SELECTION)
    gel_slice = graph.product("library_gel_slice", "Excised 175–350 bp library fraction",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    gel_waste=graph.product("gel_waste","Products outside the excised size range",MaterialKind.WASTE)
    graph.react("size_select","Excise the 175–350 bp library interval from agarose",
                StepKind.SELECTION, ((amplified,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),
                (gel_slice,gel_waste),changes_molecule=False)
    graph.discard(gel_waste,"Outside the interval specified in Supplementary Protocol 1.")
    extraction = graph.input("minelute_gel", "Qiagen MinElute gel-extraction reagents", MaterialKind.CONDITION)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=gel_slice.state)
    spent_gel = graph.product("spent_library_gel", "Spent gel and extraction fractions", MaterialKind.WASTE)
    graph.react("recover_library","Recover the selected DNA with MinElute",
                StepKind.CLEANUP, ((gel_slice,InputRole.TEMPLATE),(extraction,InputRole.CONDITION)),
                (library,spent_gel),source=gel_source)
    graph.discard(spent_gel,"Outside the recovered sequencing library.")
    graph.declare_reviewed_scope(("minelute_gel", "recover_library"), gel_source)
    run_source = "Van Nostrand et al. eCLIP-seq library preparation, PMC4887338 JATS line 123"
    platform = graph.input("hiseq_context", "Illumina HiSeq 2500 or 4000 sequencing",
                           MaterialKind.CONDITION)
    submitted = graph.product("submitted_library", "Recovered eCLIP library submitted for sequencing",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Submit the recovered eCLIP library for paired-end HiSeq sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", submitted.id), run_source)
    graph.sequence(submitted,SequencingPlan(library=FINAL_LIBRARY,
                                          primers=tuple(SEQ_PRIMERS),
                                          acquired_roles=("Read 1", "Read 2"),
                                          unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
                                          read_lengths=READ_LENGTHS,
                                          limitation="The drawn N10 reference uses the published 55-base mate lengths. "
                                                     "Both mapped mate starts contribute to duplicate removal. "
                                                     "Cluster calling uses Read 2. The SOP indexes do not establish acquired index roles. "
                                                     "The human RBFOX2 replicate archive GSM2055432/SRX1563178 has unequal, "
                                                     "variable archived mate lengths; its GEO record lists both randomer lengths and does "
                                                     "not identify this sample's adapter version or original cycle count."))
    graph.annotate(SourceDiscrepancy("membrane_select","Published RNA-size equivalent of the 75 kDa membrane window",
        (SourceClaim("Van Nostrand 2016 Online Methods (PMC4887338 JATS text line 123)","75 kDa (~150 nt of RNA) above the protein size"),
         SourceClaim("Van Nostrand 2016 Figure 1a legend (JATS text line 363)","75 kDa (~220 nt of RNA) above the protein size")),
        "Draw the window as the RBP band to 75 kDa above it, as both passages and the SOP state; no nucleotide length is assigned.",
        "Both values are printed in the defining article; Supplementary Protocol 1 states only the 75 kDa cut.",
        "Which nucleotide equivalent the authors intended is unresolved."))
    graph.annotate(SourceDiscrepancy("ligate_cdna_adapter","cDNA adapter name and step heading in Supplementary Protocol 1",
        (SourceClaim("Supplementary Protocol 1 oligo list (supplement-2 text lines 352–353)","rand103Tr3 /5Phos/N10AGATCGGAAGAGCACACGTCTG/3SpC3/"),
         SourceClaim("Supplementary Protocol 1 Day 3 step (text lines 1126–1128)","\u201c5\u2019 linker ligate cDNA\u201d; \u201cAdd 0.8 \u00b5l rand3Tr3 adapter\u201d")),
        "Use the listed rand103Tr3 oligo, ligated by its 5'-phosphate to the cDNA 3' end as the paper Methods state.",
        "The Methods say the second adapter is ligated to the cDNA fragment 3\u2032 end; rand3Tr3 is the only adapter named in the step and no separate rand3Tr3 sequence is listed.",
        "Identity of rand3Tr3 with rand103Tr3 is inferred from context, not stated."))
    graph.declare_reviewed_scope((
        "rbp_rna","uv","crosslink","rnase","trim","antibody_beads",
        "immunoprecipitate","fastap","t4_pnk","dephosphorylate","rna_adapter",
        "rna_ligase","ligate_rna_adapter","membrane","proteinase_k","membrane_select",
        "rt_primer","reverse_transcriptase","reverse_transcribe","retain_cdna_classes",
        "exosap","digest_free_primer","exosap_edta","stop_exosap","rna_hydrolysis_naoh",
        "hydrolyse_rna","hydrolysis_hcl","neutralise_hydrolysis","silane_cdna_beads","cleanup_cdna",
        "cdna_adapter","cdna_ligase","ligate_cdna_adapter","d5_primer",
        "d7_primer","pcr_polymerase","library_pcr","agarose_gel","size_select",
        "library"),SOURCE)
    return graph.require_publishable()
