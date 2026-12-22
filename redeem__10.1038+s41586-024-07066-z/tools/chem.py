"""ReDeeM: source-owned declarations and reaction graph.

Source scope (bounded pass 2026-10-17-breadth-first-16):
- Weng et al. 2024 Nature, Supplementary Information (MOESM1) Supplementary Methods
  "ReDeeM Method" (extracted lines 414-478): fixation, GDN tagmentation, CG000338 Rev A
  Steps 2-4/6-7, in-house N70X/SI-PCR-primer-B ATAC PCR, four-pool xGen capture,
  P5/P7 post-capture PCR, NovaSeq read lengths.
- Supplementary Data 1 (MOESM5) "Primers" sheet: Nextera_N701-N706, P5, P7;
  "MitoProbe_v1(human)" through "MitoProbe_v4(Human)": human capture probes.
- Supplementary ReDeeM protocol 2023-11-20 (MOESM3), compared for the same steps.
- 10x CG000338 Rev A Appendix "Sequences" (cited by Supplementary Methods): ATAC bead
  oligo and final ATAC / gene-expression library layouts.
"""
from __future__ import annotations

import csv
from pathlib import Path

import illumina as il
import nextera as nx
import seqprimers as sp
from protocol_model import molecule,role
from chemdraw import Scene,Segment,complement_segments
from adapter_ligation import reported_adapter_end
seg=Segment
from chemdraw import Construct, feature, revcomp
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Disposition,Terminal,Highlight)

TITLE="ReDeeM — deep mitochondrial mutation profiling"
NOTES="01_redeem.html"
SOURCE='Weng et al., Nature(2024), <a href="https://doi.org/10.1038/s41586-024-07066-z">doi:10.1038/s41586-024-07066-z</a>; SupplementaryMethods/Data1 and explicitly cited originalCG000338RevA.'
SUMMARY=("ATAC and enriched mtDNA use paired 149-base reads. Index 1 reads the sample "
         "index and Index 2 reads the spacer and cell barcode. The published RNA "
         "run descriptions conflict; its readout keeps both alternatives in scope.")
CAVEAT="Source-positive final structures follow the explicitly cited CG000338RevA appendix; this component scope does not establish procedural equivalence to RevB cited by the separate protocol. Native GEM/preamp/capture first-cycle assembly remains unassigned. The RNA-ligation 3′ dT is inferred from CG000338 Steps 7.1–7.3; its full adaptor strands remain unresolved. Barcode plus Tn5start/end defines a computational endogenous UMI, not an added physical UMI sequence. Published probe/revision/run discrepancies remain below."
CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x Multiome ATAC gel-bead barcodes (CG000338)")
GEX_BARCODE = feature("gex_cell_barcode", "cell_barcode", "whitelist",
                      whitelist="10x Multiome gene-expression gel-bead barcodes (CG000338)")
UMI = feature("gex_umi", "umi", "random")
N70X_INDEX = feature("nextera_n70x", "sample_index", "whitelist",
                     whitelist="Weng 2024 Supplementary Data 1 Nextera_N701-N706")
GEX_I7 = feature("gex_i7", "sample_index", "unknown")
GEX_I5 = feature("gex_i5", "sample_index", "unknown")
SI_PCR_SOURCE = ("10x CG000168 Rev A, Appendix, Protocol Step 4.1, SI-PCR Primer B PN-2000128 "
                 "(same catalogue part as CG000338 Rev A and the ReDeeM Supplementary Methods)")
PCR_PRIMER_EXCEPTIONS = {
    "preamplify": "CG000338 Rev A Step 4 names Pre-Amp Primers PN 2000271 only by part number; "
                   "neither the guide nor the ReDeeM supplements print their bases.",
}
TENX_ATAC_SPACER = "CGCGTCTG"      # CG000338 Rev A Appendix, ATAC gel bead and library

# Supplementary Data 1, Primers sheet.
N70X_INDEXES = {"N701": "TCGCCTTA", "N702": "CTAGTACG", "N703": "TTCTGCCT",
                "N704": "GCTCAGGA", "N705": "AGGAGTCC", "N706": "CATGCCTA"}
REDEEM_P5 = "AATGATACGGCGACCACCGAGA"
REDEEM_P7 = il.P7

# Copy the Name and sequence columns in source worksheet and row order.
PROBE_WORKBOOK = ("https://media.springernature.com/original/springer-static/"
                  "esm/art%3A10.1038%2Fs41586-024-07066-z/MediaObjects/"
                  "41586_2024_7066_MOESM5_ESM.xlsx")
with Path(__file__).with_name("human_capture_probes.tsv").open(encoding="utf-8", newline="") as source:
    HUMAN_CAPTURE_PROBES = tuple(csv.DictReader(source, delimiter="\t"))

# Supplementary Data 1, MitoProbe_v1(human), chrM interval 0–120.
V1_PROBE_NAME = "Hs_mtDNA_r1.1_1"
V1_PROBE = next(row["sequence"] for row in HUMAN_CAPTURE_PROBES if row["probe"] == V1_PROBE_NAME)


def n70x_primer(index: str) -> str:
    return il.P7 + index + nx.S7


def atac_shell(name: str, insert: str) -> Construct:
    """CG000338 Rev A ATAC library with the ReDeeM N70X i7 index."""
    return Construct([
        seg("P5", il.P5, "p5"),
        seg("10x cell barcode", "B"*16, "cbc", placeholder=True, feature=CELL_BARCODE),
        seg("10x spacer", TENX_ATAC_SPACER),
        seg("Read 1N (S5)", nx.S5, "s5"), seg("left mosaic end", nx.ME, "me"),
        seg(insert, "X"*34, placeholder=True),
        seg("right mosaic end reverse complement", nx.ME_RC, "me"),
        seg("Read 2N (S7) reverse complement", nx.S7_RC, "s7"),
        seg("N70X i7 index reverse complement", "I"*8, "cbc", placeholder=True,
            feature=N70X_INDEX),
        seg("P7 reverse complement", il.P7_RC, "p7")], name=name)


ATAC_LIBRARY = atac_shell("ReDeeM ATAC library", "accessible-DNA insert")
MT_INSERT = "mtDNA fragment (Tn5 start–end)"
MT_LIBRARY = atac_shell("ReDeeM enriched mtDNA library", MT_INSERT)
# CG000338 Rev A prints the GEX P5 arm as AATGATACGGCGACCACCGAGATCT before N10.
GEX_LIBRARY = Construct([
    seg("P5 (Rev A arm)", il.P5[:-4], "p5"),
    seg("i5 sample index", "J"*10, "cbc", placeholder=True, feature=GEX_I5),
    seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
    seg("10x cell barcode", "B"*16, "cbc", placeholder=True, feature=GEX_BARCODE),
    seg("UMI", "U"*12, "umi", placeholder=True, feature=UMI),
    seg("poly(dT)VN", "T"*30 + "VN", placeholder=True),
    seg("cDNA insert", "X"*36, placeholder=True),
    seg("TruSeq Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
    seg("i7 sample index reverse complement", "I"*10, "cbc", placeholder=True, feature=GEX_I7),
    seg("P7 reverse complement", il.P7_RC, "p7")], name="ReDeeM RNA (Multiome GEX) library")
ATAC_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
GEX_PRIMERS = tuple(sp.TRUSEQ[k] for k in ("R1", "I1", "I2", "R2"))
for _lib, _primers in ((ATAC_LIBRARY, ATAC_PRIMERS), (MT_LIBRARY, ATAC_PRIMERS),
                       (GEX_LIBRARY, GEX_PRIMERS)):
    _problems = sp.verify(_lib, _primers, required_roles=tuple(p.role for p in _primers))
    if _problems:
        raise ValueError(f"{_lib.name}: " + "; ".join(_problems))
# Supplementary Methods "Sequencing for ReDeeM libraries": NovaSeq S4 300 cycles,
# Read1 149, i7 8, i5 24, Read2 149.
ATAC_READ_LENGTHS = {"Read 1": 149, "Index 1 (i7)": 8, "Index 2 (i5)": 24, "Read 2": 149}

def oligos():return [
    f"Nextera N70X (Supplementary Data 1): 5′-{il.P7}<b>[8-nt index]</b>{nx.S7}-3′; "
    + ", ".join(f"{k} {v}" for k, v in N70X_INDEXES.items()),
    f"Post-capture P5: 5′-{REDEEM_P5}-3′; P7: 5′-{REDEEM_P7}-3′ (Supplementary Data 1)",
    f"10x ATAC gel-bead oligo (CG000338 Rev A): 5′-{il.P5}<b>[N16]</b>{TENX_ATAC_SPACER}-3′",
]


FINAL_LIBRARIES=(("ATAC library",ATAC_LIBRARY,ATAC_PRIMERS,"SourceRevA structure and localN70X index; complete native precursor geometry bounded.","Published SupplementaryMethods149/8/24/149."),("RNA library",GEX_LIBRARY,GEX_PRIMERS,"SourceRevA GEX structure; published acquisition statements conflict.","RNA run acquisition remains unassigned; both published alternatives shown below."),("Enriched mtDNA library",MT_LIBRARY,ATAC_PRIMERS,"Same indexedATAC architecture enriched by capture; first-copy substrate is bead-bound DNA.","Published SupplementaryMethods149/8/24/149."))
SHOW_READ_CONTENT=False
READ_SPECS = {
    name: (
        sp.read_spec("Read 1", ATAC_READ_LENGTHS["Read 1"], f"One end of the {insert}", "include"),
        sp.read_spec("Index 1 (i7)", ATAC_READ_LENGTHS["Index 1 (i7)"], "N70X sample index", "demultiplex"),
        sp.read_spec("Index 2 (i5)", ATAC_READ_LENGTHS["Index 2 (i5)"],
                     "8-base spacer followed by the 16-base cell barcode", "extract"),
        sp.read_spec("Read 2", ATAC_READ_LENGTHS["Read 2"], f"Opposite end of the {insert}", "include"),
    )
    for name, insert in (("ATAC library", "accessible genomic DNA fragment"),
                         ("Enriched mtDNA library", "mitochondrial DNA fragment"))
}
READ_SPECS["RNA library"] = (
    sp.read_spec("Read 1", "unassigned", "16-base cell barcode and 12-base UMI", "undetermined"),
    sp.read_spec("Index 1 (i7)", "unassigned", "10-base sample-index region", "undetermined"),
    sp.read_spec("Index 2 (i5)", "unassigned", "10-base sample-index region", "undetermined"),
    sp.read_spec("Read 2", "unassigned", "Transcript-derived cDNA", "undetermined"),
)


def cell_state(label,*,tagged=False,copied=False,amplified=False):
    sc=Scene()
    for key,description in (("nuclear","nuclear chromatin"),("mitochondrial","mtDNA")):
        parts=[role(("Tn5-tagged " if tagged else "")+description+"; native ends unassigned")]
        if copied:parts=[Segment("cellbarcode","N"*16,placeholder=True,feature=CELL_BARCODE),role(description+" barcoded fragment; native end/gap assembly unassigned")]
        sc.strand(key,parts,label=label+" independent "+description+" population")
    if copied:
        parts=[Segment("sourceRevA partialR1","CTACACGACGCTCTTCCGATCT"),Segment("GEXcellbarcode","N"*16,placeholder=True,feature=GEX_BARCODE),Segment("GEXUMI","N"*12,placeholder=True,feature=UMI),Segment("sourceT30","T"*30),Segment("VN","VN",placeholder=True),role("first-strand cDNA; native copiedTSO/end extent unassigned")]
    else:parts=[role("cellularRNA")]
    sc.strand("RNA",parts,label=label+(" RNA-derived strand population" if copied else " independent RNA population"))
    if amplified:sc.strand("opposite copied strands",[role("complementary preamp strand classes; full native duplex geometry unassigned")],label="independent preamp copies")
    return sc

# 10x Adaptor Oligos PN 2000094, printed (same part number) in CG000315 Rev E Appendix p. 62
# (Protocol Step 3.3): 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3' paired with
# 3'-TCTAGCCTTCTCG-5'.  CG000338 Rev A names the part (Step 7.3) without printing it, so the
# strands are catalogue-linked and drawn as inferred.
ADAPTOR_PN = "PN 2000094"
ADAPTOR_SOURCE = ("10x CG000315 Rev E, Appendix p. 62, Protocol Step 3.3, Adaptor Oligos PN-2000094 "
                  "(same catalogue part as CG000338 Rev A Step 7.3)")
ADAPTOR_LONG = il.INDEX1_PRIMER          # 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3'
ADAPTOR_STEM = ADAPTOR_LONG[:len(il.STEM_COMPLEMENT)]


def adaptor_stock():
    """INFERRED PN 2000094 stock: the printed long strand and its short 3' dT strand."""
    long = seg("PN 2000094 long strand (Partial Read 2)", ADAPTOR_LONG, "r2", inferred=True)
    stem = seg("PN 2000094 short strand stem", il.STEM_COMPLEMENT, "r2", inferred=True)
    tip = seg("PN 2000094 3′ dT", "T", inferred=True)
    stock = Scene()
    stock.strand("long", [long], label="INFERRED PN 2000094 long strand")
    stock.anneal("short", [stem, tip], to="long", pair=(stem.name, long.name),
                 label="INFERRED PN 2000094 short strand")
    stock.ligation_end("short", tip.name, kind="cohesive", polarity="3-prime")
    return stock


ADAPTOR_STATEMENT = ("INFERRED — CG000338 Rev A and Rev B Steps 7.1–7.3 add PN 2000094 "
                     "to the end-repaired, dA-tailed cDNA but print no strands. The strands drawn "
                     "are those printed for the same part number in CG000315 Rev E p. 62 "
                     "(long strand GATCGGAAGAGCACACGTCTGAACTCCAGTCAC with a 12-base stem to a "
                     "short 3′ dT strand). 10x does not print terminal modifications "
                     "such as the 5′ phosphate.")


def adaptor_geometry(substrate):
    """Cohesive T/A contact between the PN 2000094 short-strand 3' dT and a dA-tailed fragment end."""
    from copy import deepcopy
    from adapter_ligation import AdapterLigationGeometry
    stock = adaptor_stock()
    tip = stock.strands["short"].segs[-1]
    recipient = next(end for end in substrate.overhangs if end.strand == "RNA target")
    top = substrate.strands["RNA target"].segs
    ready = deepcopy(stock)
    ready.anneal("recipient", [top[-2], top[-1]], to="short", pair=(top[-1].name, tip.name),
                 above=True, label="Local dA-tailed fragment 3′ end")
    donor_end, = ready.overhangs
    return AdapterLigationGeometry.known("cohesive", ready, substrate,
                                         contact_pairs=((donor_end, recipient),),
                                         statement=ADAPTOR_STATEMENT)


def rna_fragment_state(*,a_tailed=False,adapted=False):
    """One barcode-retaining target class, with other fragments carried separately."""
    body=[Segment("retained source partialR1","CTACACGACGCTCTTCCGATCT"),Segment("retained GEX cell barcode","N"*16,placeholder=True,feature=GEX_BARCODE),Segment("retained GEX UMI","N"*12,placeholder=True,feature=UMI),role("RNA-derived fragment interval; full native extent unassigned")]
    if adapted:
        # Y-shaped adaptor on both ends of the dA-tailed fragment: the short strand
        # (stem + 3' dT) pairs with the long strand's 5' stem; the other 21 bases of the
        # long strand stay single-stranded.
        stem_l = seg("adaptor short-strand stem (5′ end)", il.STEM_COMPLEMENT, "r2", inferred=True)
        dt = Segment("adapter-derived dT", "T", inferred=True)
        da = Segment("insert-derived dA", "A", inferred=True)
        stem_r = seg("adaptor long-strand 5′ stem", ADAPTOR_STEM, "r2", inferred=True)
        arm_r = seg("adaptor long-strand Partial Read 2 arm", ADAPTOR_LONG[len(ADAPTOR_STEM):], "r2", inferred=True)
        top = [stem_l, dt, *body, da, stem_r, arm_r]
        short_stem = seg("adaptor short-strand stem", il.STEM_COMPLEMENT, "r2", inferred=True)
        short_dt = Segment("adaptor short-strand 3′ dT", "T", inferred=True)
        long_da = Segment("insert-side dA of bottom strand", "A", inferred=True)
        long_stem = seg("adaptor long-strand stem (bottom)", ADAPTOR_STEM, "r2", inferred=True)
        long_arm = seg("adaptor long-strand arm (bottom)", ADAPTOR_LONG[len(ADAPTOR_STEM):], "r2", inferred=True)
        opposite = complement_segments(body)
        bottom = [short_stem, short_dt, *opposite, long_da, long_stem, long_arm]
        sc=Scene();sc.strand("RNA target",top,label="INFERRED — adaptor-ligated barcode-retaining RNA-derived fragment class")
        sc.anneal("RNA target opposite",bottom,to="RNA target",pair=(opposite[-1].name,body[0].name),unpaired=tuple(x.name for x in opposite if x.is_role_token())+(arm_r.name,long_arm.name),label="opposite strand with the PN 2000094 short strand at the insert end")
        sc.junction("RNA target", "adapter-derived dT", "retained source partialR1",
                    "inferred adapter junction")
        sc.junction("RNA target", "insert-derived dA", stem_r.name,
                    "inferred adapter junction")
        sc.strand("carried fragments",[role("other cDNA, nuclearDNA and mtDNA fragment classes; barcode retention/recovery unassigned")],label="independent carried mixed fragments")
        return sc
    opposite=complement_segments(body)
    top=[*body,Segment("top3′dA","A")] if a_tailed else body
    bottom=[*opposite,Segment("bottom3′dA","A")] if a_tailed else opposite
    sc=Scene();sc.strand("RNA target",top,label="barcode-retaining RNA-derived fragment class; native end extent bounded")
    sc.anneal("RNA target opposite",bottom,to="RNA target",pair=(opposite[-1].name,body[0].name),unpaired=tuple(x.name for x in opposite if x.is_role_token()),label="opposite target strand;5′chemistry unassigned")
    if a_tailed:
        sc.overhang("RNA target","top3′dA",polarity="3-prime",owner="substrate",text="source3′dA")
        sc.overhang("RNA target opposite","bottom3′dA",polarity="3-prime",owner="substrate",text="source opposed3′dA")
    sc.strand("carried fragments",[role("other cDNA, nuclearDNA and mtDNA fragment classes; barcode retention/recovery unassigned")],label="independent carried mixed fragments")
    return sc

def capture_state():
    sc=Scene();sc.strand("captured DNA",list(MT_LIBRARY),label="representative indexed strand retained through hybrid capture")
    sc.strand("probes",[role("biotinylated mtDNA capture probes; exact bound-strand extent unassigned")],label="independent probe oligos")
    sc.strand("background",[role("co-retained off-target indexedDNA; quantitative specificity unassigned")],label="independent background")
    return sc


def v1_probe_contact():
    """Illustrate a complementary molecule with the full reported probe interval."""
    library = list(MT_LIBRARY)
    insert = next(i for i, segment in enumerate(library) if segment.name == MT_INSERT)
    site = seg("inferred complementary mtDNA interval", revcomp(V1_PROBE), inferred=True)
    library[insert:insert + 1] = [
        role("unassigned mtDNA flank"), site, role("unassigned mtDNA flank"),
    ]
    scene = Scene()
    scene.strand("indexed fragment", library, label="Inferred compatible indexed mtDNA strand")
    scene.anneal("capture probe", [seg(V1_PROBE_NAME, V1_PROBE)], to="indexed fragment",
                 pair=(V1_PROBE_NAME, site.name), label=V1_PROBE_NAME)
    return scene

def protocol_graph():
    source=SOURCE
    graph=ProtocolGraph(TITLE,authority=source)
    cells = graph.input("cells", "whole cells (optionally TotalSeq-A hashed)",
                        MaterialKind.BIOLOGICAL,
                        state=cell_state("whole cell"),
                        primary=True)
    fixperm = graph.input("fix_perm", "0.1% formaldehyde 10 min RT, 0.125 M glycine quench; 0.1% NP40 permeabilization 5 min on ice; low-BSA buffers",
                          MaterialKind.CONDITION)
    permeable = graph.product("fixed_cells", "fixed, permeabilized whole cells retaining mtDNA",
                              MaterialKind.BIOLOGICAL, state=cells.state)
    graph.react("fix_permeabilize", "Mildly fix and permeabilize whole cells",
                StepKind.PERMEABILIZATION,
                ((cells, InputRole.TEMPLATE), (fixperm, InputRole.CONDITION)), (permeable,),
                changes_molecule=False)
    tn5 = graph.input("tn5", "10x ATAC Enzyme B in ATAC buffer B with 0.1% GDN, 37 °C 1 h",
                      MaterialKind.CATALYST)
    tn5_adapters = graph.input("tn5_adapters", "ATACEnzymeB loadedadapter population; native assembly unassigned",
                               MaterialKind.ADAPTER)
    tagmented = graph.product("tagmented_cells", "cells with tagmented nuclear and mitochondrial DNA",
                              MaterialKind.BIOLOGICAL,
                              state=cell_state("tagmented cell",tagged=True))
    graph.react("tagment", "Tagment whole cells with GDN added", StepKind.TAGMENTATION,
                ((permeable, InputRole.TEMPLATE), (tn5_adapters, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagmented,))
    droplets = graph.input("multiome_droplets", "10x Multiome chip partitioning supplies",
                           MaterialKind.CONDITION)
    partitioned = graph.product("multiome_partitioned", "Intact GEMs in the chip recovery wells",
                                MaterialKind.MOLECULAR, state=tagmented.state)
    failed = graph.product("failed_partitions", "empty or ambiguous droplet outcomes", MaterialKind.MOLECULAR)
    graph.react("multiome_partition", "Partition the tagmented cells into GEMs",
                StepKind.PARTITION, ((tagmented, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)),
                (partitioned, failed), changes_molecule=False)
    transfer_source = "10x CG000338 Rev A §2.4, cited in ReDeeM Supplementary Methods"
    transferred = graph.product("multiome_transferred", "Reference intact GEMs in a chilled tube strip",
                                MaterialKind.MOLECULAR, state=partitioned.state, inferred=True)
    graph.react("multiome_transfer", "INFERRED — transfer intact GEMs to the chilled strip",
                StepKind.GENERIC, ((partitioned, InputRole.TEMPLATE),),
                (transferred,), changes_molecule=False, source=transfer_source)
    graph.declare_reviewed_scope(("multiome_partition",), source)
    graph.declare_reviewed_scope(("multiome_transfer",), transfer_source)
    barcoded = graph.product("barcoded", "GEMs with matched cell-barcoded cDNA and ATAC DNA",
                             MaterialKind.MOLECULAR,
                             state=cell_state("GEMbarcoded", tagged=True, copied=True))
    graph.react("multiome", "Run 10x Multiome barcoding in the recovered GEMs",
                StepKind.MAGIC,
                ((transferred, InputRole.TEMPLATE),),
                (barcoded,),
                reason="Rev A Step 2 describes cDNA synthesis beside independently barcoded DNA. "
                       "Complete native transfer and product-end geometry remain open.")
    graph.mark_terminal(Terminal(failed.id, Disposition.UNRESOLVED,
                                 "Droplet occupancy classification is computational."))

    recovery = graph.input("gem_recovery_agent", "10x Recovery Agent", MaterialKind.CONDITION)
    aqueous = graph.product("gem_aqueous", "Pooled aqueous fraction of broken GEMs",
                            MaterialKind.MOLECULAR, state=barcoded.state)
    oil = graph.product("gem_oil", "Recovery Agent and partitioning oil", MaterialKind.WASTE)
    graph.react("recover_gem_aqueous", "Break GEMs and recover the pooled aqueous phase",
                StepKind.EXTRACTION, ((barcoded, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (aqueous, oil), changes_molecule=False)
    graph.discard(oil, "Removed from the biphasic mixture in Rev A Step 3.1")

    silane = graph.input("gem_silane", "MyOne SILANE magnetic beads", MaterialKind.SELECTION)
    silane_eluate = graph.product("gem_silane_eluate", "Silane-cleaned barcoded products",
                                 MaterialKind.MOLECULAR, state=aqueous.state)
    silane_waste = graph.product("gem_silane_waste", "Fractions removed during silane cleanup",
                                MaterialKind.WASTE)
    graph.react("cleanup_gem_silane", "Clean up the aqueous fraction on silane beads",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
                (silane_eluate, silane_waste), changes_molecule=False)
    graph.discard(silane_waste, "Fractions excluded by Rev A Step 3.1")

    spri = graph.input("gem_spri", "SPRIselect cleanup beads", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_gem_products", "Cleaned barcoded cDNA and ATAC DNA before PCR",
                            MaterialKind.MOLECULAR, state=silane_eluate.state)
    spri_waste = graph.product("gem_spri_waste", "Fractions removed during SPRIselect cleanup",
                              MaterialKind.WASTE)
    graph.react("cleanup_gem_spri", "Clean the silane eluate with SPRIselect and recover the eluate",
                StepKind.CLEANUP, ((silane_eluate, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                (cleaned, spri_waste), changes_molecule=False)
    graph.discard(spri_waste, "Fractions excluded by Rev A Step 3.2")
    graph.declare_reviewed_scope(
        ("gem_recovery_agent", "recover_gem_aqueous", "gem_silane", "cleanup_gem_silane",
         "gem_spri", "cleanup_gem_spri"),
        "Published ReDeeM Supplementary Methods; 10x CG000338 Rev A, Step 3.1–3.2 (pp. 39–41).")
    primer_source = "10x CG000338 Rev A, Step 4, Pre-Amplification PCR"
    preamp_stock = graph.input("preamp_primer_stock", "One Pre-Amp Primers stock, PN 2000271",
                               MaterialKind.MOLECULAR, source=primer_source)
    preamp_f = graph.product("preamp_forward", "Pre-Amp Primers PN 2000271: first oligo (sequence not printed by 10x)",
                             MaterialKind.OLIGO)
    preamp_r = graph.product("preamp_reverse", "Pre-Amp Primers PN 2000271: second oligo (sequence not printed by 10x)",
                             MaterialKind.OLIGO)
    graph.react("preamp_primer_roles", "Identify the two roles in the supplied primer mix",
                StepKind.GENERIC, ((preamp_stock, InputRole.TEMPLATE),), (preamp_f, preamp_r),
                changes_molecule=False, source=primer_source)
    graph.declare_reviewed_scope((preamp_stock.id, "preamp_primer_roles"), primer_source)
    preamp_pol=graph.input("preamp_polymerase","10x Pre-Amp Mix (CG000338 Rev A Step 4; formulation not printed by 10x)",MaterialKind.CATALYST)
    preamp=graph.product("preamp","pre-amplified mixedMultiome product;100µlEB",MaterialKind.MOLECULAR,state=cell_state("preamp products",tagged=True,copied=True,amplified=True))
    graph.react("preamplify","Pre-amplify RNA andATAC products before physicalaliquots",StepKind.PCR,((cleaned,InputRole.TEMPLATE),(preamp_f,InputRole.STRUCTURAL),(preamp_r,InputRole.STRUCTURAL),(preamp_pol,InputRole.CATALYST)),(preamp,),geometry=PCRGeometry.unavailable(cleaned.state,reason="Actualss-cDNA beside barcoded nuclear/mitochondrialDNA enters named commercial preampmix; full native first-cycle/primer-to-product geometry unassigned."))
    atac = graph.product("atac_branch", "pre-amp aliquots for ATAC PCR (8 × 5 µl)",
                         MaterialKind.MOLECULAR, state=preamp.state)
    rna = graph.product("rna_branch", "pre-amp aliquot for RNA library (35 µl)",
                        MaterialKind.MOLECULAR, state=preamp.state)
    remainder=graph.product("preamp_remainder","remaining25µl source100µl preamp pool",MaterialKind.MOLECULAR,state=preamp.state)
    graph.react("split_branches", "Split the pre-amplified product into ATAC and RNA aliquots",
                StepKind.SPLIT, ((preamp, InputRole.TEMPLATE),), (atac, rna,remainder),
                changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"NamedATAC8×5µl andRNA35µl aliquots leave25µl; subsequent handling unassigned."))
    reviewed = ["cells", "fix_perm", "fix_permeabilize", "tn5", "tn5_adapters", "tagment",
                "multiome_droplets", "multiome", "preamp_forward","preamp_reverse","preamp_polymerase", "preamplify", "split_branches"]

    atac_forward = graph.input("atac_forward", "10x SI PCR Primer B PN 2000128 (partial P5)",
                               MaterialKind.OLIGO, inferred=True, source=SI_PCR_SOURCE,
                               state=Construct([seg("SI PCR Primer B (partial P5)", il.P5[:22], "p5", inferred=True)],
                                               name="SI PCR Primer B"))
    atac_reverse = graph.input("atac_reverse", "Nextera N70X primer (Supplementary Data 1)",
                               MaterialKind.OLIGO,
                               state=Construct([seg("P7", il.P7, "p7"),
                                                seg("N70X index", "N"*8, "cbc", placeholder=True,
                                                    feature=N70X_INDEX),
                                                seg("S7", nx.S7, "s7")], name="Nextera N70X"))
    atac_polymerase = graph.input("atac_polymerase", "NEBNext High-Fidelity 2X PCR Master Mix with SYBR Green",
                                  MaterialKind.CATALYST)
    amplified_atac = graph.product("atac_amplified", "indexed ATAC PCR product",
                                   MaterialKind.MOLECULAR, state=ATAC_LIBRARY)
    graph.react("atac_pcr", "In-house ATAC PCR with N70X and SI PCR Primer B (8 × 50 µl)",
                StepKind.PCR,
                ((atac, InputRole.TEMPLATE), (atac_forward, InputRole.STRUCTURAL),
                 (atac_reverse, InputRole.STRUCTURAL), (atac_polymerase, InputRole.CATALYST)),
                (amplified_atac,), geometry=PCRGeometry.unavailable(
                    atac.state, reason="Actualmixedpreampaliquot retained; The SI PCR Primer B partial-P5 sequence is printed for the same part number in CG000168 Rev A; the substrate is the mixed pre-amp pool, whose Pre-Amp Primer ends (PN 2000271) are not printed by 10x, so the primer contacts are not drawn on a template."))
    atac_spri = graph.input("atac_spri", "SPRI double-sided size selection 0.4×–1.55×",
                            MaterialKind.SELECTION)
    indexed_atac = graph.product("atac_indexed", "indexed ATAC library including mtDNA fragments",
                                 MaterialKind.LIBRARY, state=ATAC_LIBRARY)
    atac_rejected = graph.product("atac_rejected_sizes", "out-of-range ATAC fragments",
                                  MaterialKind.WASTE)
    graph.react("atac_size_select", "Pool and size-select the ATAC PCR product", StepKind.SELECTION,
                ((amplified_atac, InputRole.TEMPLATE), (atac_spri, InputRole.SELECTION)),
                (indexed_atac, atac_rejected), changes_molecule=False)
    graph.discard(atac_rejected, "large fragments on the 0.4× beads and the 1.55× supernatant are discarded")
    atac_for_sequencing = graph.product("atac_library", "ATAC library aliquot for sequencing",
                                        MaterialKind.LIBRARY, state=ATAC_LIBRARY)
    atac_for_capture = graph.product("atac_capture_input", "ATAC library for mtDNA capture (4 × 500 ng)",
                                     MaterialKind.LIBRARY, state=ATAC_LIBRARY)
    graph.react("split_atac_library", "Reserve indexed ATAC aliquots for sequencing and mtDNA capture",
                StepKind.SPLIT, ((indexed_atac, InputRole.TEMPLATE),),
                (atac_for_sequencing, atac_for_capture), changes_molecule=False)
    graph.sequence(atac_for_sequencing, SequencingPlan(
        library=ATAC_LIBRARY, primers=ATAC_PRIMERS,
        acquired_roles=tuple(ATAC_READ_LENGTHS), read_lengths=ATAC_READ_LENGTHS))
    reviewed.extend(("atac_forward", "atac_reverse", "atac_polymerase", "atac_pcr",
                     "atac_spri", "atac_size_select", "atac_indexed", "atac_library",
                     "split_atac_library"))

    cdna_source = 'Weng et al. Supplementary Methods; 10x CG000338 Rev A §6.1, p. 54'
    CDNA_SOURCE = '10x CG000331 Rev E, Appendix, Protocol Step 2.2, cDNA Primers PN-2000089 (same catalogue part as CG000338 Rev A §6.1)'
    cdna_primers = graph.input('rna_cdna_primer_stock', 'Supplied cDNA Primers PN 2000089',
                               MaterialKind.MOLECULAR, source=cdna_source, inferred=True)
    rna_cf = graph.product('rna_cdna_forward', 'cDNA Primers PN 2000089: Partial Read 1 forward primer',
                           MaterialKind.OLIGO, inferred=True, source=CDNA_SOURCE,
                           state=Construct([seg('cDNA forward primer (Partial Read 1)', 'CTACACGACGCTCTTCCGATCT', inferred=True)], name='cDNA forward primer'))
    rna_cr = graph.product('rna_cdna_reverse', 'cDNA Primers PN 2000089: non-poly(dT) reverse primer',
                           MaterialKind.OLIGO, inferred=True, source=CDNA_SOURCE,
                           state=Construct([seg('cDNA reverse primer (non-poly(dT))', 'AAGCAGTGGTATCAACGCAGAG', inferred=True)], name='cDNA reverse primer'))
    graph.react('rna_cdna_primer_components', 'Identify the binding roles of the supplied cDNA primer stock',
                StepKind.GENERIC, ((cdna_primers, InputRole.TEMPLATE),), (rna_cf, rna_cr),
                changes_molecule=False, source=cdna_source)
    graph.declare_reviewed_scope((cdna_primers.id, 'rna_cdna_primer_components'), cdna_source)
    rna_cp = graph.input('rna_cdna_polymerase', 'Amp Mix PN 2000047/2000103 for cDNA amplification',
                          MaterialKind.CATALYST, source=cdna_source)
    rna_amp=graph.product("rna_cdna_amplified","cDNA-amplified RNA-preparation mixture; carried DNA retained",MaterialKind.MOLECULAR,state=cell_state("RNA cDNA-PCR products",tagged=True,copied=True,amplified=True))
    graph.react("rna_cdna_pcr","Amplify cDNA from actual35µl mixed preamp aliquot",StepKind.PCR,((rna,InputRole.TEMPLATE),(rna_cf,InputRole.STRUCTURAL),(rna_cr,InputRole.STRUCTURAL),(rna_cp,InputRole.CATALYST)),(rna_amp,),geometry=PCRGeometry.unavailable(rna.state,reason="Actual mixed preamp aliquot enters cDNA-PCR with the two PN 2000089 primers (sequences printed for the same part in CG000331 Rev E). The substrate is the mixed single-stranded pre-amplification pool, whose barcode-side copy and template-switch end carry no printed bases for the Multiome beads (the Template Switch Oligo PN 3000228 and Pre-Amp Primers PN 2000271 are named, not printed, by 10x), so the primer contacts are not drawn on a template."))
    frag=graph.input("rna_fragmentation_reagents","10x Rev A library fragmentation reagents (formulation not printed by 10x)",MaterialKind.CATALYST)
    fragments=graph.product("rna_fragments","native fragmented RNA-library preparation",MaterialKind.MOLECULAR,state=rna_fragment_state())
    graph.react("rna_fragment","Fragment amplified RNA-library preparation",StepKind.FRAGMENTATION,((rna_amp,InputRole.TEMPLATE),(frag,InputRole.CATALYST)),(fragments,))
    repair=graph.input("rna_end_repair_reagents","10x Rev A end-repair reagents (formulation not printed by 10x)",MaterialKind.CATALYST)
    repaired=graph.product("rna_repaired","end-repaired mixed fragment population",MaterialKind.MOLECULAR,state=rna_fragment_state())
    graph.react("rna_end_repair","End-repair library fragments",StepKind.END_REPAIR,((fragments,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),(repaired,))
    tail=graph.input("rna_a_tail_reagents","10x Rev A dA-tailing reagents (formulation not printed by 10x)",MaterialKind.CATALYST)
    tailed=graph.product("rna_a_tailed","source dA-tailed native fragment classes",MaterialKind.MOLECULAR,state=rna_fragment_state(a_tailed=True))
    graph.react("rna_a_tail","dA-tail repaired fragments",StepKind.TAILING,((repaired,InputRole.TEMPLATE),(tail,InputRole.CATALYST)),(tailed,))
    rna_workup_source = "10x CG000338 Rev A, §§7.2, 7.4 and 7.6; delegated ReDeeM RNA-library route"
    rna_beads = graph.input("gex_recovery_beads", "SPRIselect for the Rev A RNA library workups",
                            MaterialKind.SELECTION, source=rna_workup_source)

    def gex_recover(key, text, template, kind=MaterialKind.MOLECULAR):
        retained = graph.product(key + "_retained", text, kind, state=template.state)
        waste = graph.product(key + "_waste", "Removed SPRIselect fractions", MaterialKind.WASTE)
        graph.react(key, text, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (rna_beads, InputRole.SELECTION)),
                    (retained, waste), changes_molecule=False, source=rna_workup_source)
        graph.discard(waste, "The guide excludes these process fractions; their molecular composition remains open.")
        graph.declare_reviewed_scope((key, retained.id), rna_workup_source)
        return retained

    tailed = gex_recover("gex_end_prep_workup", "Size-select the dA-tailed fragments before ligation", tailed)
    adapter=graph.input("rna_adapter","10x Adaptor Oligos PN 2000094",MaterialKind.ADAPTER,state=adaptor_stock(),inferred=True,source=ADAPTOR_SOURCE)
    ligase=graph.input("rna_adapter_ligase","10x DNA Ligase PN 220110/220131",MaterialKind.CATALYST)
    ligated=graph.product("rna_ligated","actual pre-index adapter-ligated mixed fragments",MaterialKind.MOLECULAR,state=rna_fragment_state(adapted=True))
    graph.react("rna_adapter_ligation","INFERRED — ligate the named RNA-library adapters",StepKind.LIGATION,((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(ligated,),geometry=adaptor_geometry(tailed.state))
    ligated = gex_recover("gex_post_ligation_workup", "Recover adapter-ligated DNA after SPRIselect", ligated)
    index_source = 'Weng et al. Supplementary Methods; 10x CG000338 Rev A §7.5, p. 64'
    TT_SOURCE = ('INFERRED from the CG000338 Rev A Appendix gene-expression library '
                 '(P5-N10-Partial Read 1 ... Partial Read 2-N10-P7): 10x does not print the TT Set A '
                 'primer orders in the Rev A guide; the arm bases are the Illumina TruSeq-type '
                 'Read 1/Read 2 arms of that printed structure')
    index_stock = graph.input('rna_index_stock', 'One selected Dual Index TT Set A well',
                              MaterialKind.MOLECULAR, source=index_source)
    index_f = graph.product('rna_index_forward', 'Dual Index TT Set A i5 primer (P5, 10-nt index, Partial Read 1 arm)',
                            MaterialKind.OLIGO, inferred=True, source=TT_SOURCE,
                            state=Construct([seg('P5', il.P5[:25], 'p5', inferred=True),
                                             seg('TT i5 index', 'N'*10, 'cbc', placeholder=True, inferred=True, feature=GEX_I5),
                                             seg('Partial Read 1 arm', 'ACACTCTTTCCCTACACGACGCTC', inferred=True)], name='TT Set A i5 primer'))
    index_r = graph.product('rna_index_reverse', 'Dual Index TT Set A i7 primer (P7, 10-nt index, Partial Read 2 arm)',
                            MaterialKind.OLIGO, inferred=True, source=TT_SOURCE,
                            state=Construct([seg('P7', il.P7, 'p7', inferred=True),
                                             seg('TT i7 index', 'N'*10, 'cbc', placeholder=True, inferred=True, feature=GEX_I7),
                                             seg('Partial Read 2 arm', 'GTGACTGGAGTTCAGACGTGTG', inferred=True)], name='TT Set A i7 primer'))
    graph.react('rna_index_components', 'Identify the two primer roles in the selected indexing well',
                StepKind.GENERIC, ((index_stock, InputRole.TEMPLATE),), (index_f, index_r),
                changes_molecule=False, source=index_source)
    graph.declare_reviewed_scope((index_stock.id, 'rna_index_components'), index_source)
    index_p = graph.input('rna_index_polymerase', 'Amp Mix PN 2000047/2000131 for sample-index PCR',
                          MaterialKind.CATALYST, source=index_source)
    rna_library=graph.product("rna_library",GEX_LIBRARY.name,MaterialKind.LIBRARY,state=GEX_LIBRARY)
    graph.react("rna_index_pcr","Index-amplify actual adapter-ligated fragments",StepKind.PCR,((ligated,InputRole.TEMPLATE),(index_f,InputRole.STRUCTURAL),(index_r,InputRole.STRUCTURAL),(index_p,InputRole.CATALYST)),(rna_library,),geometry=PCRGeometry.unavailable(ligated.state,reason="Actual pre-index adapter-ligated fragment pool is the substrate. Source RevA mature structure is a separate reference; unknown primer/first-cycle geometry is not supplied by that endpoint."))
    sequenced_rna = gex_recover("gex_post_index_workup", "Recover the double-sided size-selected indexed RNA library",
                               rna_library, MaterialKind.LIBRARY)
    graph.declare_reviewed_scope((rna_beads.id,), rna_workup_source)
    graph.sequence(sequenced_rna,SequencingPlan(library=GEX_LIBRARY,primers=GEX_PRIMERS,acquisition="unspecified",limitation="Conflicting published RNA masks; no acquired roles/cycles selected."))

    capture_source = "Supplementary ReDeeM protocol MOESM3, steps 28–31 and Table 4"
    aliquots = tuple(
        graph.product(f"mt_capture_v{version}_input", f"500 ng indexed ATAC library for mitoV{version}",
                      MaterialKind.LIBRARY, state=atac_for_capture.state)
        for version in range(1, 5)
    )
    graph.react("allocate_mt_capture_wells", "Divide the indexed ATAC material into four capture inputs",
                StepKind.SPLIT, ((atac_for_capture, InputRole.TEMPLATE),), aliquots,
                changes_molecule=False, source=capture_source)
    blockers = graph.input(
        "hyb_condition", "xGen buffer and enhancer, NXT blockers, then streptavidin beads and washes. "
        "Hybridization uses 95 °C for 30 s then 65 °C for 16 h in each probe-set reaction.",
        MaterialKind.CONDITION, source=capture_source)
    graph.declare_reviewed_scope(("allocate_mt_capture_wells",), capture_source)
    capture_wells = []
    for version, aliquot in enumerate(aliquots, 1):
        suffix = "" if version == 1 else f"_v{version}"
        probes = graph.input("capture_probes" + suffix,
                             f"Staggered biotinylated mitoV{version} probe set",
                             MaterialKind.SELECTION, source=capture_source)
        captured = graph.product("captured_mt" + suffix, f"mitoV{version} bead-bound library fragments",
                                 MaterialKind.MOLECULAR, state=capture_state())
        rejected = graph.product("rejected_mt" + suffix, f"mitoV{version} unbound DNA and washes",
                                 MaterialKind.WASTE)
        capture_id = "capture_mt" + suffix
        graph.react(capture_id, f"Capture indexed library DNA with mitoV{version}",
                    StepKind.AFFINITY_CAPTURE,
                    ((aliquot, InputRole.TEMPLATE), (probes, InputRole.SELECTION),
                     (blockers, InputRole.CONDITION)),
                    (captured, rejected), source=capture_source)
        graph.discard(rejected, "removed with the supernatant and xGen washes")
        graph.declare_reviewed_scope((aliquot.id,), capture_source)
        if suffix:
            graph.declare_reviewed_scope((probes.id, capture_id), capture_source)
        capture_wells.append((suffix, captured))
    mt_forward = graph.input("mt_forward", "P5 primer (Supplementary Data 1)", MaterialKind.OLIGO,
                             state=Construct([seg("P5 primer", REDEEM_P5, "p5")], name="ReDeeM P5"))
    mt_reverse = graph.input("mt_reverse", "P7 primer (Supplementary Data 1)", MaterialKind.OLIGO,
                             state=Construct([seg("P7 primer", REDEEM_P7, "p7")], name="ReDeeM P7"))
    capture_pcr_source = "Supplementary ReDeeM protocol MOESM3, step 32 and Table 5"
    mt_mix = graph.input("mt_polymerase", "KAPA HiFi HotStart ReadyMix (KK2601)",
                         MaterialKind.MOLECULAR, source=capture_pcr_source)
    mt_enzyme = graph.product("mt_pcr_enzyme", "Polymerase in the post-capture ReadyMix",
                              MaterialKind.CATALYST)
    mt_mix_other = graph.product("mt_pcr_mix_other", "Other constituents of the same ReadyMix",
                                 MaterialKind.MOLECULAR)
    graph.react("mt_pcr_mix_inventory", "Identify co-present ReadyMix contributions",
                StepKind.GENERIC, ((mt_mix, InputRole.TEMPLATE),),
                (mt_enzyme, mt_mix_other), changes_molecule=False, source=capture_pcr_source)
    mt_syb = graph.input("mt_pcr_syb", "SYBR fluorescence monitoring reagent",
                         MaterialKind.CONDITION, source=capture_pcr_source)
    mt_program = graph.input("mt_pcr_program", "Stop based on the amplification curve at 3–5 cycles",
                             MaterialKind.CONDITION, source=capture_pcr_source)
    graph.declare_reviewed_scope(("mt_pcr_mix_inventory", mt_syb.id, mt_program.id), capture_pcr_source)
    capture_products = []
    for suffix, captured in capture_wells:
        amplified = graph.product("mt_amplified" + suffix,
                                  "Post-capture PCR product from " + captured.label,
                                  MaterialKind.MOLECULAR, state=MT_LIBRARY)
        pcr_id = "mt_pcr" + suffix
        graph.react(pcr_id, "Run the individual post-capture P5/P7 PCR on the washed beads",
                    StepKind.PCR,
                    ((captured, InputRole.TEMPLATE), (mt_forward, InputRole.STRUCTURAL),
                     (mt_reverse, InputRole.STRUCTURAL), (mt_enzyme, InputRole.CATALYST),
                     (mt_mix_other, InputRole.STRUCTURAL), (mt_syb, InputRole.CONDITION),
                     (mt_program, InputRole.CONDITION)),
                    (amplified,), geometry=StrandPCRGeometry(
                        captured.state,
                        (PCRStrandContact("captured DNA", mt_reverse.id, mt_reverse.state, len(REDEEM_P7)),),
                        "The P7 primer pairs to the P7-complement interval of the represented retained "
                        "indexed strand. This checks only the adapter interval. Probe occupancy after "
                        "heating, complementary-strand availability and full PCR remain unresolved."),
                    source=capture_pcr_source)
        if suffix:
            graph.declare_reviewed_scope((pcr_id,), capture_pcr_source)
        capture_products.append(amplified)
    mt_pool = graph.product("mt_pooled", "Combined products from four capture PCR wells",
                            MaterialKind.MOLECULAR, state=MT_LIBRARY)
    graph.react("pool_mt_pcrs", "Pool four post-capture PCR products from the same sample", StepKind.POOL,
                tuple((product, InputRole.TEMPLATE) for product in capture_products),
                (mt_pool,), changes_molecule=False)
    graph.declare_reviewed_scope(("pool_mt_pcrs",), "Supplementary ReDeeM protocol MOESM3, step 33")
    mt_spri = graph.input("mt_spri", "1.6× SPRI for the four-well pool", MaterialKind.SELECTION)
    mt_library = graph.product("mt_library", MT_LIBRARY.name, MaterialKind.LIBRARY,
                               state=MT_LIBRARY)
    mt_waste = graph.product("mt_spri_waste", "SPRI supernatant and washes", MaterialKind.WASTE)
    graph.react("mt_cleanup", "Purify the pooled capture PCR products", StepKind.CLEANUP,
                ((mt_pool, InputRole.TEMPLATE), (mt_spri, InputRole.SELECTION)),
                (mt_library, mt_waste), changes_molecule=False)
    graph.discard(mt_waste, "bead supernatant and washes are discarded")
    graph.sequence(mt_library, SequencingPlan(
        library=MT_LIBRARY, primers=ATAC_PRIMERS,
        acquired_roles=tuple(ATAC_READ_LENGTHS), read_lengths=ATAC_READ_LENGTHS))
    reviewed.extend(("capture_probes", "hyb_condition", "capture_mt", "mt_forward", "mt_reverse",
                     "mt_polymerase", "mt_pcr", "mt_spri", "mt_cleanup", "mt_library"))
    graph.annotate(Highlight("multiome","Native RNA fate across GEM cleanup remains unassigned","The RNA-derived output row tracks copied cDNA. Native RNA templates are not represented as consumed or physically discarded by RT; their persistence, degradation and partition through the source GEM/post-GEM cleanup boundary remain unassigned."))
    graph.declare_reviewed_scope(REVIEWED_TARGETS,source)
    graph.annotate(SourceDiscrepancy(
        "capture_probes", "ReDeeM capture-probe specification changed across published supplements",
        (SourceClaim("Weng et al., Nature (2024), supplementary ReDeeM protocol, extracted lines 64–65",
                     "Four staggered sets of 137 probes are described as 100 nt, with sequences forthcoming."),
         SourceClaim("Same article, Supplementary Methods, extracted lines 456–465",
                     "Each of four sets is described as 138 biotinylated probes of 120 nt."),
         SourceClaim("Same article, Supplementary Data 1, eight MitoProbe sheets",
                     "Individual human and mouse probe bases are supplied, usually 120 nt; sheet counts vary and a few human v1 rows are shorter.")),
        "The model treats Supplementary Data 1 as the sequence inventory for the published version.",
        "The protocol text predates the workbook and disagrees with the final supplementary Methods and sequence inventory.",
        "The workbook lists bases but does not by itself establish each oligo's synthesis modification or a sample-specific pool assignment."))
    graph.annotate(SourceDiscrepancy(
        "multiome", "ReDeeM supplements cite different revisions of the 10x Multiome guide",
        (SourceClaim("Weng et al., Nature (2024), Supplementary Methods, extracted lines 433–440",
                     "GEM generation and RNA library preparation cite CG000338 Rev A."),
         SourceClaim("Same article, supplementary ReDeeM protocol, extracted lines 144–156 and 416",
                     "The corresponding steps cite CG000338 Rev B.")),
        "The post-GEM workup follows Rev A Step 3 as cited by the Supplementary Methods. The Rev A Sequences appendix supplies the library shells.",
        "The supplements do not say which revision was used in each experiment.",
        "Procedural differences between the guide revisions remain unresolved."))
    graph.annotate(SourceDiscrepancy(
        "rna_library", "ReDeeM supplements give different read lengths",
        (SourceClaim("Weng et al., Nature (2024), Supplementary Methods, 'Sequencing for ReDeeM libraries'",
                     "All three libraries were sequenced on NovaSeq S4 300-cycle kits as Read1 149, i7 8, i5 24, Read2 149."),
         SourceClaim("Same article, supplementary ReDeeM protocol, steps 26, 35 and 37",
                     "ATAC and mtDNA: R1 150, i7 8, i5 24, R2 150; RNA: R1 28, i7 10, i5 10, R2 90 following the 10x guide.")),
        "ATAC and mtDNA reads use the Supplementary Methods 149/8/24/149. No acquired cycle counts are assigned to the RNA library.",
        "The Supplementary Methods describe the sequencing actually performed; the protocol gives recommendations.",
        "For the RNA library, 8 i7 cycles would read only part of the 10-nt 10x index printed in CG000338, and the protocol recommends 10/10. The cycles actually acquired remain unresolved."))
    return graph.require_publishable()



REVIEWED_TARGETS=("cells","fix_perm","fix_permeabilize","tn5","tn5_adapters","tagment","multiome_droplets","multiome","preamp_forward","preamp_reverse","preamp_polymerase","preamplify","split_branches","atac_forward","atac_reverse","atac_polymerase","atac_pcr","atac_spri","atac_size_select","atac_indexed","atac_library","split_atac_library","rna_cdna_forward","rna_cdna_reverse","rna_cdna_polymerase","rna_cdna_pcr","rna_fragmentation_reagents","rna_fragment","rna_end_repair_reagents","rna_end_repair","rna_a_tail_reagents","rna_a_tail","rna_adapter","rna_adapter_ligase","rna_adapter_ligation","rna_index_forward","rna_index_reverse","rna_index_polymerase","rna_index_pcr","rna_library","capture_probes","hyb_condition","capture_mt","mt_forward","mt_reverse","mt_polymerase","mt_pcr","mt_spri","mt_cleanup","mt_library")
