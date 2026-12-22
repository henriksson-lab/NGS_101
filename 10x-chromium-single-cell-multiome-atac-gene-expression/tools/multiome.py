"""10x Chromium Next GEM Single Cell Multiome ATAC + Gene Expression."""
from __future__ import annotations
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import nextera as nx
import seqprimers as sp
from multimodal_spatial import modality_split
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule, role

seg=Segment

TITLE = "10x Chromium Single Cell Multiome ATAC + Gene Expression"
NOTES = "01_multiome.html"
SOURCE = 'Commercial protocol: 10x Genomics <a href="https://www.10xgenomics.com/support/instruments/chromium-x-series/chromium-next-gem-single-cell-multiome-atac-plus-gene-expression-reagent-kits-user-guide">CG000338 Rev G</a>.'
SUMMARY = ("The two libraries share a 16-base GEM barcode. In gene expression, Read 1 "
           "gives the barcode and a 12-base UMI, and Read 2 gives the transcript. In ATAC, "
           "both mates map accessible DNA, Index 1 gives the sample index, and Index 2 "
           "gives the GEM barcode after an 8-base spacer in the standard recipe.")
CAVEAT = ("CG000338 RevG prints both gel-bead structures and complete final-library layouts. "
          "Selected barcode/UMI/index values stay variable. 10x does not print the ATAC Enzyme B "
          "transposon strands, the Template Switch Oligo PN-3000228 or the Pre-Amp Primers "
          "PN-2000271, and does not describe how the ATAC bead oligo joins the tagged fragment. "
          "The tagged ends are drawn as standard Nextera mosaic-end adapters (inferred from the "
          "printed final ATAC layout). Same catalogue numbers printed in other 10x guides supply "
          "the cDNA primer pair (CG000331 Rev E), Adaptor Oligos PN-2000094 (CG000315 Rev E) "
          "and SI-PCR Primer B PN-2000128 (CG000168 Rev A). Inferred regions and source-limited "
          "reactions remain explicit.")

PCR_PRIMER_EXCEPTIONS = {
    "preamp_pcr": "CG000338 Rev G §4.1 names Pre-Amp Primers PN-2000271 only by part number. "
                  "CG000338 Rev B, F and G print no oligo sequences for it, and the part is "
                  "specific to the Multiome kit.",
}

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x-multiome-gem-barcode")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")

GEX = Construct([
    seg("P5",il.P5,"p5"),
    seg("i5 sample index","J"*10,"cbc",placeholder=True,
        feature=feature("sample_index_i5","sample_index","unknown")),
    seg("TruSeq Read 1",il.TRUSEQ_READ1,"r1"),
    seg("cell barcode","B"*16,"cbc",placeholder=True,feature=CELL_BARCODE),
    seg("UMI","U"*12,"umi",placeholder=True,feature=UMI_FEATURE),
    seg("poly(dT)30","T"*30),seg("VN anchor","VN",placeholder=True,length_bp=2),
    seg("cDNA insert","X"*36,placeholder=True),
    seg("Read 2 arm reverse complement",revcomp(il.TRUSEQ_READ2),"r2"),
    seg("i7 sample index reverse complement","I"*10,"cbc",placeholder=True,
        feature=I7_FEATURE),
    seg("P7 reverse complement",il.P7_RC,"p7")],
    name="Multiome gene-expression library")
GEX_PRIMERS=tuple(sp.TRUSEQ[k] for k in ("R1","I1","I2","R2"))
_gex_problems=sp.verify(GEX,GEX_PRIMERS,required_roles=tuple(p.role for p in GEX_PRIMERS))
if _gex_problems:
    raise ValueError("Multiome gene-expression library: "+"; ".join(_gex_problems))
ATAC = Construct([
    seg("P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
        feature=CELL_BARCODE),
    seg("10x spacer","CGCGTCTG"), seg("S5", nx.S5, "s5"),
    seg("left mosaic end", nx.ME, "me"),
    seg("accessible genomic DNA", "X" * 34, placeholder=True),
    seg("right mosaic end reverse complement", nx.ME_RC, "me"),
    seg("S7 reverse complement", nx.S7_RC, "s7"),
    seg("i7 sample index", "I" * 8, "cbc", placeholder=True, feature=I7_FEATURE),
    seg("P7 reverse complement", il.P7_RC, "p7")], name="Multiome ATAC library")
ATAC_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
_atac_problems = sp.verify(ATAC, ATAC_PRIMERS,
                           required_roles=tuple(p.role for p in ATAC_PRIMERS))
if _atac_problems:
    raise ValueError("Multiome ATAC library: " + "; ".join(_atac_problems))

ATAC_INDEX2_RECIPE = (
    "For platforms unable to report a 24-base i5 read, including NextSeq 500/550, "
    "the custom recipe uses 8 dark cycles and reports 16 GEM barcode bases. "
    "The 8 dark cycles are outside the base-called i5 read. "
    "NextSeq 1000/2000 does not require the custom recipe."
)

FINAL_LIBRARIES = (
    ("Final gene-expression library", GEX, GEX_PRIMERS,
     "Source-exact CG000338 Rev G layout. Read 1 reports the GEM cell barcode and UMI.",
     "The declared Illumina primers are located on the final gene-expression duplex."),
    ("Final ATAC library", ATAC, ATAC_PRIMERS,
     "Source-exact CG000338 Rev G layout. Paired genomic reads flank the accessible fragment; the standard 24-cycle Index 2 covers the 8-base spacer and the 16-base GEM barcode, and Index 1 reads the sample index.",
     "The declared Nextera sequencing primers are located on the final ATAC duplex. "
     + ATAC_INDEX2_RECIPE),
)

def oligos():
    return [
        "GEX gel-bead oligo: 5′-CTACACGACGCTCTTCCGATCT-[16-bp cell barcode]-[12-bp UMI]-T30VN-3′",
        "ATAC gel-bead oligo: 5′-AATGATACGGCGACCACCGAGATCTACAC-[16-bp cell barcode]-CGCGTCTG-3′",
        "Final GEX shell: P5-[10-bp i5]-TruSeq Read 1-[cell barcode]-[UMI]-T30VN-cDNA-Index 1/Read 2 arm-[10-bp i7]-P7′",
        "Final ATAC shell: P5-[cell barcode]-CGCGTCTG-s5-ME-insert-ME′-s7′-[8-bp i7]-P7′",
        *(f"Catalog-linked {primer.name}: 5′-{primer.top()}-3′"
          for primer in (CDNA_FORWARD, CDNA_REVERSE, GEX_TT_I5, GEX_TT_I7, ATAC_N_I7)),
    ]

def sections():
    return [
        ("Tagment accessible chromatin before partitioning",
         [Row(chunks=[("nucleus chromatin → Tn5 cleavage + adapter transfer → tagged open-DNA fragments", "me", False)])],
         "Transposition (ATAC Buffer B + ATAC Enzyme B, 37 °C 60 min) occurs in bulk nuclei; intact nuclei retain both tagged chromatin and RNA."),
        ("Transfer one GEM barcode to RNA and ATAC molecules",
         [Row(chunks=[("poly(A) RNA + barcoded oligo-dT + Template Switch Oligo → cell barcode + UMI + cDNA", "cbc", False)]),
          Row(chunks=[("tagged genomic DNA + P5/barcode/spacer gel-bead oligo → cell barcode + ATAC fragment", "cbc", False)])],
         "Both reactions occur in the same GEM incubation (37 °C 45 min, 25 °C 30 min, then Quenching Agent) and therefore use the same published 16-base barcode; CG000338 prints each gel-bead structure but not the joining mechanism for the ATAC oligo."),
        ("Pre-amplify both modalities together, then split", modality_split("gene-expression cDNA library", "ATAC DNA library"),
         "After Dynabeads and SPRIselect cleanup, one 7-cycle Pre-Amplification PCR fills gaps and amplifies both products; aliquots then go to ATAC Sample Index PCR and to cDNA amplification."),
    ]

GEX_BEAD = Construct([
    seg("partial TruSeq Read 1", il.TRUSEQ_READ1[-22:], "r1"),
    seg("cell barcode", "B" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
    seg("UMI", "U" * 12, "umi", placeholder=True, feature=UMI_FEATURE),
    seg("poly(dT)30", "T" * 30),seg("VN anchor","VN",placeholder=True,length_bp=2)], name="Single Cell Multiome Gel Beads A GEX oligo")
ATAC_BEAD = Construct([
    seg("P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
    seg("10x spacer", "CGCGTCTG")], name="Single Cell Multiome Gel Beads A ATAC oligo")
# CG000338 Rev G Appendix p. 80 prints these two gel-bead oligos verbatim.
assert GEX_BEAD.get("partial TruSeq Read 1").top == "CTACACGACGCTCTTCCGATCT"
# Rev G Sequencing tables: ATAC 50/8/24/49 (i5 24 = 8-nt spacer + 16-nt barcode;
# custom 8-dark-cycle recipe on NextSeq 500/550); GEX 28/10/10/90.
ATAC_READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8, "Index 2 (i5)": 24, "Read 2": 49}
GEX_READ_LENGTHS = {"Read 1": 28, "Index 1 (i7)": 10, "Index 2 (i5)": 10, "Read 2": 90}
# SI-PCR Primer B PN-2000128 is listed in Multiome Amp Kit A (Rev G p. 6) without bases;
# the same part number is printed as AATGATACGGCGACCACCGAGA in CG000168 Rev A Appendix
# (10x scATAC v1). Catalog-linked assignment, not a Rev G reprint.
SI_PCR_PRIMER_B = il.P5[:22]

# CG000338 names the same plates as the two vendor oligo appendices.
TT_PRIMER_SOURCE = "10x CG000399 Rev B, p. 63, Dual Index Plate TT Set A PN-3000431"
ATAC_PRIMER_SOURCE = "10x CG000496 Rev B, p. 52, Single Index Plate N Set A PN-3000427"
GEX_TT_I5 = Construct([
    seg("P5", il.P5), seg("TT sample i5", "N" * 10, placeholder=True),
    seg("TT partial Read 1", "ACACTCTTTCCCTACACGACGCTC"),
], name="TT Set A i5 primer")
GEX_TT_I7 = Construct([
    seg("P7", il.P7), seg("TT sample i7", "N" * 10, placeholder=True),
    seg("TT partial Read 2", "GTGACTGGAGTTCAGACGTGTG"),
], name="TT Set A i7 primer")
ATAC_N_I7 = Construct([
    seg("P7", il.P7), seg("N Set A sample i7", "N" * 8, placeholder=True),
    seg("N Set A Nextera annealing arm", nx.S7),
], name="Single Index N Set A i7 primer family")


def mixed_population(label, *populations):
    """Independent DNA/RNA populations share a container, never a covalent strand."""
    sc=Scene()
    for index,population in enumerate(populations):
        sc.strand(f"population {index + 1}",[role(population)],label=f"{label}: {population}")
    return sc


CDNA_PRIMER_SOURCE = "10x CG000331 Rev E, Appendix, Step 2.2, cDNA Primers PN-2000089"
CDNA_FORWARD = Construct([GEX_BEAD.segments[0]], name="cDNA partial Read 1 primer")
CDNA_REVERSE = Construct([
    seg("Non-poly(dT) primer", "AAGCAGTGGTATCAACGCAGAG"),
], name="cDNA non-poly(dT) primer")
GEX_BARCODED = Construct([
    *GEX_BEAD.segments, GEX.get("cDNA insert"),
    seg("copied cDNA primer site", revcomp(CDNA_REVERSE.top()), inferred=True),
], name="GEX cDNA, inferred distal primer footprint")


# CG000338 Rev G §7.3 names Adaptor Oligos PN-2000094 without printing its strands.
# The same catalogue part is printed in CG000315 Rev E, Appendix p. 62 (Protocol
# Step 3.3): 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3' paired with
# 3'-TCTAGCCTTCTCG-5'. Catalogue-linked assignment, not a Rev G reprint.
GEX_ADAPTER_SOURCE = ("10x CG000315 Rev E, Appendix p. 62, Protocol Step 3.3, Adaptor Oligos "
                      "PN-2000094 (same catalogue part as CG000338 Rev G §7.3)")


def gex_adapter_stock() -> Scene:
    long = seg("PN-2000094 Partial Read 2 strand", il.INDEX1_PRIMER, "r2", inferred=True)
    stem = seg("PN-2000094 short stem", il.STEM_COMPLEMENT, "r2", inferred=True)
    tip = seg("adaptor 3′ dT", "T", inferred=True)
    stock = Scene()
    stock.strand("long", [long], label="INFERRED PN-2000094 long strand")
    stock.anneal("short", [stem, tip], to="long", pair=(stem.name, long.name),
                 label="INFERRED PN-2000094 short strand")
    stock.ligation_end("short", tip.name, kind="cohesive", polarity="3-prime")
    return stock


def gex_ligation(substrate: Scene, stock: Scene):
    """Join the printed same-part adaptor to the dA-tailed barcode-bearing cDNA end."""
    donor = stock.strands["long"].segs[0]
    stem, tip = stock.strands["short"].segs
    top = substrate.strands["top"]
    bottom = substrate.strands["bottom"]
    flank, da = top.segs[-2:]
    ready = deepcopy(stock)
    ready.anneal("recipient", [flank, da], to="short",
                 pair=(da.name, tip.name), above=True, label="Local prepared cDNA 3′ end")
    donor_end, = ready.overhangs
    recipient = next(end for end in substrate.overhangs if end.strand == "top")
    reference = Construct([*top.segs, donor], name="Multiome adaptor-ligated GEX precursor")
    sealed = Scene()
    sealed.strand("top", reference.segments, label="INFERRED — " + reference.name, mod5=top.mod5)
    sealed.anneal("bottom", [stem, tip, *bottom.segs], to="top",
                  pair=(stem.name, donor.name), label="short adaptor strand on the complementary strand")
    sealed.junction("top", da.name, donor.name)
    sealed.junction("bottom", tip.name, bottom.segs[0].name)
    sealed.overhang("bottom", bottom.segs[-1].name, polarity="3-prime", owner="substrate",
                    text="Opposite 3′ dA in this one-junction view")
    geometry = AdapterLigationGeometry.known(
        "cohesive", substrate, ready, contact_pairs=((donor_end, recipient),),
        statement=GEX_ADAPTER_SOURCE + " prints the adaptor strands and the dA/dT ligation "
        "product. CG000338 Rev G Appendix pp. 80–81 prints the same Read 2 arm in the "
        "final gene-expression library.")
    return geometry, sealed, reference


def gex_index_geometry(reference: Construct) -> PCRGeometry:
    forward_site = GEX_BEAD.segments[0].top[:13]
    if not GEX_TT_I5.segments[-1].top.endswith(forward_site):
        raise ValueError("TT i5 footprint must be at the printed primer's 3′ end")
    reverse_arm = GEX_TT_I7.segments[-1].top
    return PCRGeometry.exact(
        reference,
        PCRPrimer("TT i5 3′ footprint", forward_site, len(forward_site), inferred=True),
        PCRPrimer("TT i7 3′ arm", reverse_arm, len(reverse_arm), inferred=True),
        statement=TT_PRIMER_SOURCE + " prints both TT Set A 3′ arms. The i5 arm overlaps "
        "13 bases of the printed bead partial Read 1; the i7 arm is the reverse complement "
        "of the PN-2000094 Partial Read 2 strand. The well, and so its index pair, is a "
        "per-sample choice.")


def atac_intermediate(*, barcoded: bool) -> Scene:
    """Follow a representative S5/S7 fragment and its source-printed bead end."""
    prefix = list(ATAC_BEAD) if barcoded else []
    genomic = ATAC.get("accessible genomic DNA")
    left = [seg("S5", nx.S5, "s5", inferred=True),
            seg("left mosaic end", nx.ME, "me", inferred=True)]
    right = [seg("S7", nx.S7, "s7", inferred=True),
             seg("right mosaic end", nx.ME, "me", inferred=True)]
    gap = nx.TAGMENTATION_GAP
    core = seg("shared genomic DNA", genomic.top[gap:-gap], placeholder=True)
    top = [*prefix, *left, seg("left stagger", "X" * gap, placeholder=True), core]
    bottom = [*right, seg("right stagger", "X" * gap, placeholder=True),
              *complement_segments([core])]
    scene = Scene()
    scene.strand("top", top, label="Inferred ATAC")
    scene.anneal("bottom", bottom, to="top", pair=("shared genomic DNA'", "shared genomic DNA"),
                 label="")
    return scene


def fill_atac_region(template: Scene) -> Scene:
    """Copy the exposed intervals and opposite arms of the representative duplex."""
    top = template.strands["top"].segs
    bottom = template.strands["bottom"].segs
    return Scene.duplex([*top, *complement_segments(bottom[:-1])], on=top[-1].name,
                        bottom=[*bottom, *complement_segments(top[:-1])],
                        label="Inferred filled ATAC")


def barcoded_mixture(atac: Scene, *, cdna_duplex: bool = False) -> Scene:
    """Keep the two molecular populations separate in the same preparation."""
    scene = deepcopy(atac)
    scene.strand("GEX", GEX_BARCODED.segments, label="GEX cDNA")
    if cdna_duplex:
        bottom = complement_segments(GEX_BARCODED.segments)
        scene.anneal("GEX complement", bottom, to="GEX",
                     pair=(bottom[-1].name, GEX_BARCODED.segments[0].name), label="")
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    nucleus=g.input("nucleus","nucleus containing accessible chromatin and poly(A) RNA",MaterialKind.BIOLOGICAL,state=mixed_population("intact nucleus","accessible chromatin","poly(A) RNA"),primary=True)
    transposome=g.input("transposome","ATAC Enzyme B PN-2000265 (loaded transposome)",MaterialKind.ADAPTER,inferred=True,source=SOURCE+" (transposon oligos not printed; Read 1N/Read 2N arms appear only in the final ATAC layout)")
    tn5=g.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=g.product("tagged_nucleus","nucleus retaining tagmented chromatin and RNA",MaterialKind.MOLECULAR,state=atac_intermediate(barcoded=False), inferred=True, source=SOURCE)
    waste=g.product("tn5_waste","candidate same-adaptor tagmentation products",MaterialKind.MOLECULAR,inferred=True,source=SOURCE+" (candidate end classes; not described in CG000338)")
    g.react("tagment","Tagment accessible chromatin before partitioning",StepKind.TAGMENTATION,((nucleus,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,waste))
    g.mark_terminal(Terminal(waste.id,Disposition.UNRESOLVED,"Candidate insertion products stay in the nuclei through partitioning; no physical separation of them is described and their recovery is not assigned."))
    droplets=g.input("droplets","Chip J GEM partitioning condition",MaterialKind.CONDITION)
    bead_source = SOURCE + " §2 and Rev G Appendix, Sequences"
    gel_beads = g.input("gel_beads_a", "One Gel Beads A supply (PN-2000261)", MaterialKind.MOLECULAR,
                        source=bead_source)
    rtprimer = g.product("rt_primer", "GEX poly(dT) oligo released into GEMs", MaterialKind.OLIGO,
                         state=GEX_BEAD, source=bead_source)
    atac_bead = g.product("atac_bead", "ATAC barcode oligo released from the same beads into GEMs",
                          MaterialKind.OLIGO, state=ATAC_BEAD, source=bead_source)
    occupied=g.product("occupied","occupied GEM products",MaterialKind.MOLECULAR,state=tagged.state)
    failed=g.product("failed","empty or unresolved GEM products",MaterialKind.MOLECULAR)
    g.react("partition","Partition tagged nuclei with barcoded gel beads",StepKind.PARTITION,((tagged,InputRole.TEMPLATE),(droplets,InputRole.CONDITION),(gel_beads,InputRole.STRUCTURAL)),
            (occupied,failed,rtprimer,atac_bead),changes_molecule=False,source=bead_source)
    g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,"Empty or multi-nucleus GEMs are pooled and recovered with the rest; exclusion is computational, not a physical discard."))
    gem_source = SOURCE + " §2.4, Transfer GEMs"
    transfer = g.input("gem_transfer_supply", "Recovery-well transfer to a chilled tube strip",
                       MaterialKind.CONDITION, source=gem_source)
    transferred = g.product("transferred_gems", "Recovered GEM emulsion in the incubation tube strip",
                            MaterialKind.MOLECULAR, state=occupied.state)
    g.react("transfer_gems", "Transfer the recovered GEMs to the incubation tube strip",
            StepKind.GENERIC, ((occupied, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)),
            (transferred,), changes_molecule=False, source=gem_source)
    g.declare_reviewed_scope(("gem_transfer_supply", "transfer_gems"), gem_source)
    rt = g.input("rt", "Barcoding Enzyme Mix (RT activity in the GEM Master Mix)",
                 MaterialKind.CATALYST, source=SOURCE + " §2.1")
    tso=g.input("tso","Template Switch Oligo PN-3000228",MaterialKind.OLIGO,inferred=True,source=SOURCE+" (in the GEM Master Mix; bases not printed in Rev G)")
    incubation_source = SOURCE + " Introduction, GEM Generation and Barcoding, and §2.5"
    incubation = g.input("gem_incubation_conditions", "Shared GEM barcoding incubation",
                         MaterialKind.CONDITION, source=incubation_source)
    barcoded = g.product(
        "barcoded_gem", "GEM mixture with barcoded cDNA and barcoded ATAC fragments",
        MaterialKind.MOLECULAR,
        state=barcoded_mixture(atac_intermediate(barcoded=True)),
        inferred=True, source=incubation_source)
    g.react("reverse_transcribe", "INFERRED local ends — incubate the GEMs to copy RNA and barcode ATAC DNA",
            StepKind.REVERSE_TRANSCRIPTION, ((transferred, InputRole.TEMPLATE),
            (rtprimer, InputRole.STRUCTURAL), (tso, InputRole.STRUCTURAL),
            (atac_bead, InputRole.STRUCTURAL), (rt, InputRole.CATALYST),
            (incubation, InputRole.CONDITION)), (barcoded,), source=incubation_source,
            reason="Rev G records both independent outputs of one incubation. The typed RT reaction "
                   "describes RNA copying. The ATAC strand-forming mechanism, any intervening "
                   "reagents and the complete ATAC junction remain open.")
    g.declare_reviewed_scope((incubation.id, "reverse_transcribe"), incubation_source)
    quench = g.input("quench", "Quenching Agent PN-2000269", MaterialKind.CONDITION)
    quenched = g.product("quenched_gem", "Quenched GEM sample",
                         MaterialKind.MOLECULAR, state=barcoded.state)
    g.react("quench_gem", "Stop the GEM incubation reaction", StepKind.QUENCHING,
            ((barcoded, InputRole.TEMPLATE), (quench, InputRole.CONDITION)), (quenched,))

    recovery_agent = g.input("recovery_agent", "Recovery Agent", MaterialKind.SELECTION)
    aqueous = g.product("gem_aqueous", "Aqueous barcoded ATAC and cDNA products",
                        MaterialKind.MOLECULAR, state=barcoded.state)
    oil = g.product("gem_waste", "Removed Recovery Agent and partitioning oil phase", MaterialKind.WASTE)
    g.react("recover_aqueous", "Break the emulsion and retain the aqueous phase", StepKind.CLEANUP,
            ((quenched, InputRole.TEMPLATE), (recovery_agent, InputRole.SELECTION)), (aqueous, oil),
            changes_molecule=False)
    g.discard(oil, "Rev G step 3.1 removes the lower Recovery Agent and partitioning oil phase.")

    silane = g.input("silane", "Dynabeads MyOne SILANE cleanup mix", MaterialKind.SELECTION)
    silane_eluate = g.product("silane_eluate", "Silane-purified barcoded ATAC and cDNA products",
                              MaterialKind.MOLECULAR, state=barcoded.state)
    silane_waste = g.product("silane_waste", "Silane cleanup rejects", MaterialKind.WASTE)
    g.react("recover_silane", "Purify aqueous GEM products using Dynabeads MyOne SILANE",
            StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
            (silane_eluate, silane_waste), changes_molecule=False)
    g.discard(silane_waste, "Rev G step 3.1 removes the discarded supernatant and washes.")

    spri = g.input("gem_spri", "SPRIselect cleanup reagent", MaterialKind.SELECTION)
    recovered = g.product("recovered", "Recovered barcoded GEM products",
                          MaterialKind.MOLECULAR, state=barcoded.state)
    spri_waste = g.product("gem_spri_waste", "SPRIselect cleanup rejects", MaterialKind.WASTE)
    g.react("recover", "Purify the silane eluate using SPRIselect", StepKind.CLEANUP,
            ((silane_eluate, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
            (recovered, spri_waste), changes_molecule=False)
    g.discard(spri_waste, "Rev G step 3.2 recovers the purified products and discards the supernatant and washes.")
    def primer_stock(stock_id, label, left_id, right_id, section, *, assigned=None):
        source = SOURCE + " " + section
        stock = g.input(stock_id, label, MaterialKind.MOLECULAR, source=source)
        if assigned is None:
            left = g.product(left_id, label + " primer at one end (sequence not printed by 10x)",
                             MaterialKind.OLIGO, inferred=True)
            right = g.product(right_id, label + " primer at the opposite end (sequence not printed by 10x)",
                              MaterialKind.OLIGO, inferred=True)
        else:
            forward, reverse, primer_source = assigned
            left = g.product(left_id, forward.name, MaterialKind.OLIGO, state=forward,
                             inferred=True, source=primer_source)
            right = g.product(right_id, reverse.name, MaterialKind.OLIGO, state=reverse,
                              inferred=True, source=primer_source)
        step_id = stock_id + "_components"
        g.react(step_id, "Identify primer contributions of " + label, StepKind.GENERIC,
                ((stock, InputRole.TEMPLATE),), (left, right),
                changes_molecule=False, source=source)
        g.declare_reviewed_scope((stock.id, step_id), source)
        return left, right

    pre_primers, pre_other_end = primer_stock(
        "preamp_primer_stock", "Pre-Amp Primers PN-2000271",
        "preamp_primers", "preamp_primers_2", "Step 4.1")
    pre_pol = g.input("preamp_mix", "Pre-Amp Mix PN-2000270/2000274", MaterialKind.CATALYST)
    pre_reagents = ((pre_primers, InputRole.STRUCTURAL),
                    (pre_other_end, InputRole.STRUCTURAL), (pre_pol, InputRole.CATALYST))
    filled_atac = fill_atac_region(recovered.state)
    filled = g.product("preamp_filled", "mixed ATAC and cDNA preparation after the initial hold",
                       MaterialKind.MOLECULAR,
                       state=barcoded_mixture(filled_atac), inferred=True)
    remaining = tuple(
        (g.product(port.id + "_carried", port.label + " in the same incubation", port.kind,
                   inferred=True), role)
        for port, role in pre_reagents
    )
    preamp_source = "CG000338 Rev G §4.1, Pre-amplification PCR"
    preamp_hold = g.input("preamp_initial_hold", "72 °C for 5 min", MaterialKind.CONDITION,
                          source=preamp_source)
    preamp_program = g.input(
        "preamp_program", "98 °C for 3 min, then 7 cycles of 98 °C for 20 s, 63 °C "
        "for 30 s and 72 °C for 1 min, then 72 °C for 1 min and hold at 4 °C",
        MaterialKind.CONDITION, source=preamp_source,
    )
    g.declare_reviewed_scope((preamp_hold.id, preamp_program.id), preamp_source)
    g.react("preamp_fill", "Fill ATAC gaps in mixed pre-amplification (timing inferred)",
            StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), *pre_reagents, (preamp_hold, InputRole.CONDITION)),
            (filled, *(port for port, _ in remaining)),
            source=SOURCE+" Step 4 overview and Step 4.2")
    preamp = g.product("preamp", "pre-amplified ATAC and cDNA products",
                        MaterialKind.MOLECULAR, state=barcoded_mixture(filled_atac, cdna_duplex=True),
                        inferred=True, source=preamp_source)
    g.react("preamp_pcr", "Co-amplify barcoded cDNA and tagged ATAC DNA",
            StepKind.PCR, ((filled, InputRole.TEMPLATE), *remaining, (preamp_program, InputRole.CONDITION)), (preamp,),
            geometry=PCRGeometry.unavailable(filled.state,
                reason="The filled ATAC and cDNA molecules share one reaction. Rev G names one "
                       "Pre-Amp Primers stock, PN-2000271, but CG000338 Rev B, F and G print no "
                       "oligo sequences for it, so its primer sites on either branch cannot be drawn."),
            source="CG000338 Rev G §4.1, Pre-amplification PCR")
    atac = g.product("atac_branch", "Mixed preamplification products allocated to the ATAC library",
                     MaterialKind.MOLECULAR, state=preamp.state)
    rna = g.product("rna_branch", "Mixed preamplification products allocated to cDNA amplification",
                    MaterialKind.MOLECULAR, state=preamp.state)
    split_source = "CG000338 Rev G Step 4 overview and §§5.1 and 6.1"
    split_conditions = g.input(
        "preamp_split_conditions", "Allocate 40 µL for ATAC and 35 µL for cDNA amplification. Store the remainder at −20 °C.",
        MaterialKind.CONDITION, source=split_source,
    )
    preamp_reserve = g.product("preamp_reserve", "Remaining preamplification product for storage",
                               MaterialKind.MOLECULAR, state=preamp.state)
    g.react("split", "Allocate separate ATAC, cDNA and stored pre-amplification fractions",
            StepKind.SPLIT, ((preamp, InputRole.TEMPLATE), (split_conditions, InputRole.CONDITION)),
            (atac, rna, preamp_reserve),
            changes_molecule=False, source=split_source)
    g.declare_reviewed_scope((split_conditions.id,), split_source)
    g.mark_terminal(Terminal(preamp_reserve.id, Disposition.STORED,
                             "Reserved for potential additional libraries."))
    cf, cr = primer_stock("cdna_primer_stock", "cDNA Primers PN-2000089",
                          "cdna_forward", "cdna_reverse", "Step 6.1",
                          assigned=(CDNA_FORWARD, CDNA_REVERSE, CDNA_PRIMER_SOURCE))
    camp=g.input("cdna_amp","Amp Mix PN-2000047",MaterialKind.CATALYST)
    cdna_pcr_source = "CG000338 Rev G §6.1, cDNA Amplification"
    cdna_program = g.input(
        "cdna_program", "98 °C for 3 min, then cycles of 98 °C for 15 s, 63 °C "
        "for 20 s and 72 °C for 1 min, then 72 °C for 1 min and hold at 4 °C. "
        "Recommended starting cycles are 9 for ≤2,000, 7 for 2,001–6,000, and 6 for ≥6,001 targeted nuclei.",
        MaterialKind.CONDITION, source=cdna_pcr_source,
    )
    g.declare_reviewed_scope((cdna_program.id,), cdna_pcr_source)
    cdna=g.product("cdna","amplified cell-barcoded cDNA",MaterialKind.MOLECULAR,state=Scene.duplex(GEX_BARCODED.segments, label="GEX cDNA"),
                   inferred=True, source=CDNA_PRIMER_SOURCE)
    g.react("cdna_amplification","Amplify barcoded cDNA",StepKind.PCR,
            ((rna,InputRole.TEMPLATE),(cf,InputRole.STRUCTURAL),(cr,InputRole.STRUCTURAL),
             (camp,InputRole.CATALYST),(cdna_program,InputRole.CONDITION)),
            (cdna,),geometry=PCRGeometry.unavailable(rna.state,reason="The allocated cDNA preparation carries products of shared pre-amplification. "
                   "The linked PN-2000089 oligos match the representative regions. Native occupied sites "
                   "on the mixed precursor remain open."),source=cdna_pcr_source)
    def double_sided_selection(prefix, material_label, sample, section, second_cut, output_kind):
        source = f"CG000338 Rev G §{section}, double-sided SPRIselect"
        first = g.input(prefix + "_first_beads", "SPRIselect, first 0.6× cut",
                        MaterialKind.SELECTION, source=source)
        transferred = g.product(prefix + "_first_supernatant", f"{material_label} first-cut supernatant",
                                MaterialKind.MOLECULAR, state=sample.state)
        pellet = g.product(prefix + "_first_pellet", "First-cut beads left behind", MaterialKind.WASTE)
        g.react(prefix + "_first_cut", f"Transfer the {material_label} supernatant from the first bead cut",
                StepKind.SELECTION, ((sample, InputRole.TEMPLATE), (first, InputRole.SELECTION)),
                (transferred, pellet), source=source, changes_molecule=False)
        g.discard(pellet, "Left behind during the first supernatant transfer.")
        second = g.input(prefix + "_second_beads", f"SPRIselect, second {second_cut} cut",
                         MaterialKind.SELECTION, source=source)
        selected = g.product(prefix + "_selected_library", f"Size-selected {material_label}",
                             output_kind, state=sample.state)
        liquid = g.product(prefix + "_second_waste", "Second-cut supernatant and washes",
                           MaterialKind.WASTE)
        g.react(prefix + "_second_cut", f"Recover {material_label} from the second bead cut",
                StepKind.SELECTION, ((transferred, InputRole.TEMPLATE), (second, InputRole.SELECTION)),
                (selected, liquid), source=source, changes_molecule=False)
        g.discard(liquid, "Removed while the retained beads are washed and the library is eluted.")
        g.declare_reviewed_scope((first.id, prefix + "_first_cut",
                                  second.id, prefix + "_second_cut", selected.id), source)
        return selected

    kapa_source = "Roche KAPA Library Quantification KR0405 v8.17 (January 2017), pp. 1–2, KK4824."
    premix = g.input("kapa_primer_premix", "KK4824 Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = g.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = g.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    g.react("inventory_kapa_primers", "Identify the two primer components in the supplied premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=kapa_source)
    master_mix = g.input("kapa_master_mix", "KK4824 Universal SYBR FAST qPCR Master Mix",
                         MaterialKind.CATALYST, source=kapa_source)
    standards = g.input("kapa_calibration_standards", "KK4824 DNA standards for separate reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = g.product("kapa_standard_curve", "Separate calibration curve",
                               MaterialKind.CONDITION)
    analyzed_standards = g.product("kapa_assayed_standards", "Assayed KAPA standards", MaterialKind.QC)
    g.react("kapa_calibration", "Obtain the standard curve from the independent reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, analyzed_standards),
            changes_molecule=False, source=kapa_source)
    g.mark_terminal(Terminal(analyzed_standards.id, Disposition.QC, "Independent reference wells."))
    g.declare_reviewed_scope((premix.id, "inventory_kapa_primers", master_mix.id, standards.id,
                              "kapa_calibration"), kapa_source)
    def allocate_library_qc(prefix, selected, section, sizing_label):
        source = (f"CG000338 Rev G §{section}, Post Library Construction QC, "
                  "and Appendix, Post Library Construction Quantification")
        sizing = g.product(prefix + "_sizing_aliquot", sizing_label,
                           MaterialKind.QC, state=selected.state)
        assay = g.product(prefix + "_quantification_aliquot",
                          "2 µL library stock for KAPA qPCR quantification",
                          MaterialKind.QC, state=selected.state)
        retained = g.product(prefix + "_retained_library", "Size-selected library retained for sequencing",
                             MaterialKind.LIBRARY, state=selected.state)
        step = prefix + "_allocate_library_qc"
        g.react(step, "Allocate library material for sizing and quantification", StepKind.SPLIT,
                ((selected, InputRole.TEMPLATE),), (sizing, assay, retained),
                changes_molecule=False, source=source)
        instrument = g.input(prefix + "_sizing_instrument", "Agilent Bioanalyzer High Sensitivity chip",
                             MaterialKind.CONDITION, source=source)
        analyzed = g.product(prefix + "_sizing_analyzed", "Analyzed fragment-size aliquot",
                             MaterialKind.QC)
        average_size = g.product(prefix + "_average_fragment_size", "Average fragment size from the trace",
                                 MaterialKind.CONDITION)
        sizing_step = prefix + "_measure_fragment_size"
        g.react(sizing_step, "Measure average fragment size for KAPA calculation",
                StepKind.GENERIC, ((sizing, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (analyzed, average_size), changes_molecule=False, source=source)
        g.mark_terminal(Terminal(analyzed.id, Disposition.QC, "Independent analytical material."))
        water = g.input(prefix + "_quantification_diluent", "Deionized water for analytical dilution",
                        MaterialKind.CONDITION, source=source)
        diluted = g.product(prefix + "_diluted_quantification_sample", "Diluted library aliquot for KAPA qPCR",
                            MaterialKind.QC, state=assay.state)
        dilute_step = prefix + "_dilute_quantification_sample"
        g.react(dilute_step, "Dilute the withdrawn library sample for the quantification range",
                StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=source)
        amplified_qc = g.product(f"{prefix}_kapa_qpcr_product", "Amplified analytical aliquot",
                                 MaterialKind.MOLECULAR, state=diluted.state)
        g.react(f"{prefix}_library_quantification_pcr", "Amplify the separate library aliquot for quantification",
                StepKind.PCR, ((diluted, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                               (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
                (amplified_qc,), geometry=PCRGeometry.exact(
                    diluted.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                    PCRPrimer("KAPA Primer 2", p7_sequence),
                    statement="Both KK4824 primer components match the represented P5 and P7 ends."),
                relations=(MolecularRelation.PCR_PRODUCT,),
                source=source)
        measured = g.product(f"{prefix}_kapa_measured_qc", "Analyzed KAPA qPCR aliquot", MaterialKind.QC)
        g.react(f"{prefix}_measure_library_concentration", "Estimate concentration against the separate standard curve",
                StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION),
                                   (average_size, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical material."))
        g.declare_reviewed_scope((f"{prefix}_library_quantification_pcr", f"{prefix}_measure_library_concentration",
                                  step, retained.id, instrument.id, sizing_step, water.id, dilute_step), source)
        return retained

    cdna_cleanup_source = "CG000338 Rev G §§6.2–6.3 and §7.1"
    cdna_beads = g.input("cdna_cleanup_beads", "0.6× SPRIselect for amplified cDNA cleanup with 40 µL recovery",
                         MaterialKind.SELECTION, source=cdna_cleanup_source)
    cdna_eluate = g.product("cdna_eluate", "Recovered amplified cDNA",
                            MaterialKind.MOLECULAR, state=cdna.state)
    cdna_waste = g.product("cdna_cleanup_waste", "Amplified cDNA cleanup supernatant and washes",
                           MaterialKind.WASTE)
    g.react("clean_cdna", "Purify and recover amplified cDNA before GEX construction",
            StepKind.CLEANUP, ((cdna, InputRole.TEMPLATE), (cdna_beads, InputRole.SELECTION)),
            (cdna_eluate, cdna_waste), changes_molecule=False, source=cdna_cleanup_source)
    g.discard(cdna_waste, "Removed while purifying the amplified cDNA.")
    gex_input = g.product("gex_fragmentation_input", "cDNA aliquot for the gene-expression library",
                          MaterialKind.MOLECULAR, state=cdna_eluate.state)
    cdna_remaining = g.product("cdna_remaining", "Remaining cDNA outside the GEX input",
                               MaterialKind.MOLECULAR, state=cdna_eluate.state)
    cdna_sample = g.product("cdna_qc_sample", "Amplified cDNA aliquot for Bioanalyzer quantification",
                            MaterialKind.MOLECULAR, state=cdna_eluate.state)
    gex_allocation = g.input(
        "gex_cdna_allocation", "Allocate 10 µL to gene-expression library construction and 1 µL to Bioanalyzer quantification.",
        MaterialKind.CONDITION, source=cdna_cleanup_source,
    )
    g.react("allocate_gex_cdna", "Separate the GEX input, analytical sample and remaining cDNA",
            StepKind.SPLIT, ((cdna_eluate, InputRole.TEMPLATE), (gex_allocation, InputRole.CONDITION)),
            (gex_input, cdna_sample, cdna_remaining),
            changes_molecule=False, source=cdna_cleanup_source)
    g.mark_terminal(Terminal(cdna_remaining.id, Disposition.UNRESOLVED,
                             "The guide permits storage. Actual use of remaining cDNA is unassigned."))
    cdna_chip = g.input("cdna_qc_chip", "Agilent Bioanalyzer High Sensitivity chip",
                        MaterialKind.CONDITION, source=cdna_cleanup_source)
    measured_cdna = g.product("measured_cdna_qc", "Analyzed cDNA aliquot", MaterialKind.QC)
    gex_cycles = g.product("gex_cycle_recommendation", "Recommended indexing cycles from the 25% cDNA yield",
                           MaterialKind.CONDITION)
    g.react("assess_cdna_yield", "Measure cDNA yield and determine GEX index-PCR cycle recommendation",
            StepKind.GENERIC, ((cdna_sample, InputRole.TEMPLATE), (cdna_chip, InputRole.CONDITION)),
            (measured_cdna, gex_cycles), changes_molecule=False, source=cdna_cleanup_source)
    g.mark_terminal(Terminal(measured_cdna.id, Disposition.QC, "Independent analytical cDNA sample."))
    g.declare_reviewed_scope((cdna_beads.id, "clean_cdna", gex_allocation.id, "allocate_gex_cdna", cdna_chip.id,
                              "assess_cdna_yield"), cdna_cleanup_source)
    fragmentation_source = "CG000338 Rev G §7.1, GEX fragmentation and end preparation"
    frag = g.input("fragmentase", "Fragmentation Enzyme PN-2000090/2000104",
                   MaterialKind.CATALYST, source=fragmentation_source)
    frag_buffer = g.input("fragmentation_buffer", "Fragmentation Buffer PN-2000091",
                          MaterialKind.CONDITION, source=fragmentation_source)
    eb = g.input("fragmentation_eb", "Buffer EB for the carried-forward cDNA",
                 MaterialKind.CONDITION, source=fragmentation_source)
    fragment = Construct(GEX_BARCODED.segments[:-1],
                         name="Barcode-retaining cDNA fragment after loss of distal TSO region")
    prepared = dA_tailed_scene(repair_and_dA_tail(fragment), "End-prepared cDNA duplex")
    tailed = g.product("tailed", "fragmented, end-repaired, A-tailed cDNA",
                       MaterialKind.MOLECULAR, state=prepared)
    g.react("frag_er_at", "Fragmentation, end repair and A-tailing (one reaction)",
            StepKind.FRAGMENTATION,
            ((gex_input, InputRole.TEMPLATE), (frag, InputRole.CATALYST),
             (frag_buffer, InputRole.CONDITION), (eb, InputRole.CONDITION)),
            (tailed,), source=fragmentation_source)
    g.declare_reviewed_scope((frag_buffer.id, eb.id), fragmentation_source)
    selected_cdna = double_sided_selection("gex_preligation", "end-prepared cDNA", tailed,
                                           "7.2", "0.8×", MaterialKind.MOLECULAR)
    adaptor = g.input("adaptor", "Adaptor Oligos PN-2000094", MaterialKind.ADAPTER,
                      state=gex_adapter_stock(), inferred=True, source=GEX_ADAPTER_SOURCE)
    ligase=g.input("ligase","DNA Ligase PN-220110",MaterialKind.CATALYST)
    ligation_geometry, sealed, reference = gex_ligation(selected_cdna.state, adaptor.state)
    adapted=g.product("adapted","adaptor-ligated cDNA fragments",MaterialKind.MOLECULAR,
                      state=sealed, chemical_state=reference, inferred=True,
                      source=GEX_ADAPTER_SOURCE)
    g.react("ligate","Ligate the Read 2 adaptor to the dA-tailed cDNA end",StepKind.LIGATION,
            ((selected_cdna,InputRole.TEMPLATE),(adaptor,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
            (adapted,),geometry=ligation_geometry)
    ligation_cleanup_source = "CG000338 Rev G §7.4, Post Ligation Cleanup"
    ligation_beads = g.input("gex_postligation_beads", "SPRIselect for the ligation cleanup",
                             MaterialKind.SELECTION, source=ligation_cleanup_source)
    cleaned_adapter_dna = g.product("gex_postligation_eluate", "Recovered adapter-ligated cDNA",
                                    MaterialKind.MOLECULAR, state=adapted.state,
                                    chemical_state=reference, inferred=True)
    ligation_waste = g.product("gex_postligation_waste", "Post-ligation supernatant and washes",
                              MaterialKind.WASTE)
    g.react("clean_gex_ligation", "Wash and elute adapter-ligated cDNA before indexing",
            StepKind.CLEANUP, ((adapted, InputRole.TEMPLATE), (ligation_beads, InputRole.SELECTION)),
            (cleaned_adapter_dna, ligation_waste), source=ligation_cleanup_source,
            changes_molecule=False)
    g.discard(ligation_waste, "Removed while recovering DNA from the retained beads.")
    g.declare_reviewed_scope((ligation_beads.id, "clean_gex_ligation"), ligation_cleanup_source)
    reviewed=["nucleus","transposome","tn5","tagment","droplets","gel_beads_a","partition","rt_primer","rt","tso","atac_bead","quench","quench_gem","recovery_agent","recover_aqueous","gem_waste",
              "silane","recover_silane","gem_spri","recover","preamp_primers","preamp_primers_2","preamp_mix","preamp_fill","preamp_pcr","split","cdna_forward","cdna_reverse","cdna_amp","cdna_amplification","fragmentase","frag_er_at","adaptor","ligase","ligate"]
    # Guide-specific index PCR declarations use the actual precursor states.
    # A complete final-library arm cannot supply an unassigned pre-PCR primer site.
    gex_f, gex_r = primer_stock("gex_primer_stock", "one Dual Index TT Set A well",
                                "gex_forward", "gex_reverse", "Step 7.5",
                                assigned=(GEX_TT_I5, GEX_TT_I7, TT_PRIMER_SOURCE))
    gex_pol=g.input("gex_polymerase","Amp Mix PN-2000047/2000131",MaterialKind.CATALYST)
    gex_library=g.product("gex_library","gene-expression indexing PCR products",MaterialKind.MOLECULAR,state=GEX)
    g.react("gex_pcr","Sample Index PCR with one Dual Index TT Set A pair (§7.5)",StepKind.PCR,
        ((cleaned_adapter_dna,InputRole.TEMPLATE),(gex_f,InputRole.STRUCTURAL),(gex_r,InputRole.STRUCTURAL),
         (gex_pol,InputRole.CATALYST),(gex_cycles,InputRole.CONDITION)),(gex_library,),
        geometry=gex_index_geometry(reference))
    gex_selected = double_sided_selection("gex", "gene-expression library", gex_library, "7.6", "0.8×", MaterialKind.MOLECULAR)
    g.sequence(allocate_library_qc("gex", gex_selected, "7.7",
        "1 µL of 1:3 diluted gene-expression library for Bioanalyzer sizing"),SequencingPlan(library=GEX,primers=GEX_PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),read_lengths=GEX_READ_LENGTHS, read_length_basis="recommended",
        read_uses={"Read 1": "extract", "Read 2": "include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
        limitation="Rev G recommends 28/10/10/90 cycles and permits compatible gene-expression pools based on cell numbers and "
                   "per-cell depth. Reused sample indexes require separate lanes."))
    atac_f=g.input("atac_forward","SI-PCR Primer B PN-2000128 (catalog-linked)",MaterialKind.OLIGO,
        state=Construct([seg("SI-PCR PrimerB",SI_PCR_PRIMER_B)]),
        source="CG000338 RevG PN-2000128; same-PN oligo printed in CG000168 RevA Appendix")
    atac_r=g.input("atac_reverse",ATAC_N_I7.name,MaterialKind.OLIGO,
                   state=ATAC_N_I7,inferred=True,source=ATAC_PRIMER_SOURCE)
    atac_pol=g.input("atac_polymerase","Amp Mix PN-2000047/2000103",MaterialKind.CATALYST)
    atac_cycle_source = "CG000338 Rev G §5.1, Sample Index PCR"
    atac_program = g.input(
        "atac_program", "98 °C for 45 s, then cycles of 98 °C for 20 s, 67 °C for 30 s "
        "and 72 °C for 20 s, then 72 °C for 1 min. Starting cycle count uses nuclei recovery.",
        MaterialKind.CONDITION, source=atac_cycle_source,
    )
    g.declare_reviewed_scope((atac_program.id,), atac_cycle_source)
    atac_library=g.product("atac_library","ATAC indexing PCR products",MaterialKind.MOLECULAR,state=ATAC)
    g.react("atac_pcr","Sample Index PCR with SI-PCR PrimerB and Single Index N SetA (§5.1)",StepKind.PCR,
        ((atac,InputRole.TEMPLATE),(atac_f,InputRole.STRUCTURAL),(atac_r,InputRole.STRUCTURAL),
         (atac_pol,InputRole.CATALYST),(atac_program,InputRole.CONDITION)),(atac_library,),geometry=PCRGeometry.unavailable(atac.state,
            reason="Both primer families are catalogue-linked. The N Set A well supplies four i7 sequences in the eight-base window. Their occupied sites on the preamplified ATAC precursor remain open."))
    atac_selected = double_sided_selection("atac", "ATAC library", atac_library, "5.2", "1.55×", MaterialKind.MOLECULAR)
    g.sequence(allocate_library_qc("atac", atac_selected, "5.3",
        "1 µL ATAC library for Bioanalyzer sizing"),SequencingPlan(library=ATAC,primers=ATAC_PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),read_lengths=ATAC_READ_LENGTHS, read_length_basis="recommended",
        read_uses={"Read 1": "include", "Read 2": "include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "extract"},
        limitation=("Rev G recommends 50/8/24/49 cycles. " + ATAC_INDEX2_RECIPE +
                    " The executed instrument is unassigned. Rev G permits pooling "
                    "with other ATAC libraries only under the forward-strand Illumina workflow.")))
    reviewed.extend(("gex_forward","gex_reverse","gex_polymerase","gex_pcr","gex_library",
                     "atac_forward","atac_reverse","atac_polymerase","atac_pcr","atac_library"))
    g.annotate(SourceDiscrepancy(
        "gex_library", "CG000338 Rev B omits four P5 bases in its gene-expression layout",
        (SourceClaim("CG000338 Rev B, Appendix p. 80, Gene Expression Library",
                     "The 5′ P5 arm is printed as AATGATACGGCGACCACCGAGATCT before the N10 i5 index."),
         SourceClaim("CG000338 Rev B, Appendix p. 80, ATAC gel bead and library; "
                     "Rev F/G, Appendix pp. 80–81, Gene Expression Library",
                     "The P5 arm is printed as AATGATACGGCGACCACCGAGATCTACAC before the index or barcode.")),
        "The gene-expression construct uses the full P5 arm ending ACAC, as printed in Rev F/G.",
        "Rev B's own ATAC layout and later guide revisions agree on the full P5 arm; "
        "the canonical Illumina P5 sequence agrees as well.",
        "Whether Rev B's shortened gene-expression line was a diagram error or represented "
        "a reagent variant is not stated by 10x."))
    g.declare_reviewed_scope(reviewed,SOURCE)
    return g.require_publishable()
