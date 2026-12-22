"""UDA-seq universal droplet-first combinatorial indexing.

The graph follows the representative Multiome (sn3'-RNA + ATAC) UDA-seq workflow of the
published Methods (Wang et al., Nature Methods 2025, PMC12165859): "i7-only Tn5
transposome assembly", "Multiome (sn3'-RNA and ATAC-seq) UDA-seq" and its subsections,
and the shared "sc-RNA-seq library construction".  Oligos are transcribed from
Supplementary Table 7 (MOESM8, sheet "primer summary"). The selected ATAC bead
oligo is from CG000338 Rev B. Its native UDA product placement is inferred.
"""
from copy import deepcopy

import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import role
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind, Terminal)

TITLE="UDA-seq — droplet-first combinatorial indexing"
NOTES="01_uda-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41592-024-02586-y">Wang et al., <i>Nature Methods</i> (2025)</a>.'
SUMMARY=("Fixed cells or nuclei are intentionally overloaded into 10x droplets for the first "
         "(droplet) barcode, released intact, redistributed into a 96-well plate and given a "
         "second, well-specific index by PCR. The barcode pair resolves cells for several "
         "droplet-compatible modalities; this page draws the published Multiome RNA + ATAC route.")
CAVEAT=("UDA-seq wraps several 10x assay chemistries (3′/5′ RNA, VDJ, CRISPR, Multiome). This "
        "graph draws the Multiome route. Supplementary Table 7 prints the UDA index primers and "
        "the RNA-route i7-only Tn5 cassette. The matching 10x kit guide prints the ATAC bead oligo "
        "and its spacer. Its placement in the UDA precursor is inferred. The native ATAC "
        "ligation junction and its splint remain open. Sequencing was on "
        "MGISeq-T7; no library conversion or read primers are described in the inspected text, "
        "so read contents are derived from the drawn construct rather than primer landings.")

AUTH="https://doi.org/10.1038/s41592-024-02586-y"
KIT=AUTH+" (kit-derived regions and study implementation)"
ATAC_KIT="10x Genomics CG000338 Rev B Appendix, Multiome Gel Beads A (PN-2000261)"
ATAC_SPACER="CGCGTCTG"
PARTIAL_P5_SOURCE = (
    "Published Multiome Methods; Supplementary Table 7 P5 primer; "
    "UDA-Multiome protocol v1 steps 7, 11, 13, 15 and 17"
)

# Supplementary Table 7, sheet "primer summary".
P5_PRIMER=il.P5[:22]                   # "P5 primer" AATGATACGGCGACCACCGAGA
P7_PRIMER=il.P7                        # "P7 primer"
PARTIAL_TSO=rt.SMART_HANDLE[:-1]       # "Partial TSO" AAGCAGTGGTATCAACGCAGAG
I5_P5_PART=il.P5[:25]                  # 5' part of every Truseq-i5 index primer, as printed


def seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


def well_feature(part_name):
    return feature("cell_well", "cell_barcode", "combinatorial", group="cell_id", part="well")


def droplet_feature():
    return feature("cell_droplet", "cell_barcode", "whitelist",
                   whitelist="10x Multiome gel-bead whitelist", group="cell_id", part="droplet")


def truseq_i5_index_primer():
    """Truseq-i5 index primer (96 versions; well-unique); 3' C-s-T phosphorothioate."""
    return [seg("P5 (as printed, no ACAC)", I5_P5_PART, "p5"),
            seg("well index (round 2)", "N"*8, "cbc", placeholder=True, feature=well_feature("i5")),
            seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1")]


def nextera_i7_index_primer(role="well"):
    feat = (well_feature("i7") if role == "well" else
            feature("sample_i7", "sample_index", "whitelist",
                    whitelist="Supplementary Table 7 Nextera-i7 index set"))
    return [seg("P7", il.P7, "p7"),
            seg("well index (round 2)" if role == "well" else "sample i7 index", "N"*8, "cbc",
                placeholder=True, feature=feat),
            seg("Nextera s7", nx.S7, "s7")]


def tn5_top():
    return [seg("Tn5-top_ME [5Phos]…[3ddC]", nx.ME_RC, "me")]


def tn5_bottom():
    return [seg("Read 2N (s7)", nx.S7, "s7"), seg("mosaic end", nx.ME, "me")]


def rna_tn5_cassette():
    """Local pairing of the two published i7-only Tn5 orders."""
    long = tn5_bottom()
    short = tn5_top()
    scene = Scene()
    scene.strand("transferred", long, label="Table 7 Tn5-bottom_Read2N")
    scene.anneal("blocked", short, to="transferred", pair=(short[0].name, long[-1].name),
                 label="Table 7 Tn5-top_ME", mod5="5′ phosphate", mod3="3′ ddC block")
    return scene


def rna_transferred_end():
    """One local transferred end on the retained RNA-derived cDNA class."""
    scene = Scene()
    scene.strand("transferred", [*tn5_bottom(), role("retained cDNA tract", inferred=True)],
                 label="INFERRED — RNA-derived cDNA at one i7-only Tn5 end")
    scene.junction("transferred", "mosaic end", "retained cDNA tract",
                   "Inferred transfer boundary")
    return scene


def rna_i7_copy_contact():
    """Checked contact on a conditional copied end."""
    template = Construct([
        seg("copied mosaic end", nx.ME_RC, "me", inferred=True),
        seg("copied s7", nx.S7_RC, "s7", inferred=True),
    ], name="INFERRED — copied Tn5 end of one RNA-derived template")
    primer = Construct(nextera_i7_index_primer("sample"),
                       name="Table 7 Nextera-i7 library PCR primer")
    return PrimerExtension(template, primer, len(nx.S7),
                           "The primer's 3′ s7 pairs with its copied complement. "
                           "P7 and the sample index extend beyond the paired site.")


def oligos():
    def show(name, parts, mods=""):
        text = "".join(p.top for p in parts)
        return f"<b>{name}</b> (Supplementary Table 7, 5′→3′): <code>{mods}{text}</code>"
    return [show("Truseq-i5 index primer (C-s-T 3′ phosphorothioate)", truseq_i5_index_primer()),
            show("Nextare-i7 index primer", nextera_i7_index_primer()),
            show("P5 primer (also the inferred Partial P5 candidate)", [seg("", P5_PRIMER)]),
            show("P7 primer", [seg("", P7_PRIMER)]),
            show("Partial TSO (Bio-Partial TSO is 5′-biotinylated)", [seg("", PARTIAL_TSO)]),
            f"<b>Tn5-top_ME</b> (Supplementary Table 7): <code>[5Phos]{nx.ME_RC}[3ddC]</code>",
            show("Tn5-bottom_Read2N", tn5_bottom())]


def rna_library():
    """Representative Multiome GEX UDA-seq library, P5 to P7'."""
    return Construct([
        seg("P5 (Truseq-i5 primer)", I5_P5_PART, "p5"),
        seg("well index (round 2)", "N"*8, "cbc", placeholder=True, feature=well_feature("i5")),
        seg("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
        seg("10x droplet barcode (round 1)", "N"*16, "cbc", placeholder=True, inferred=True,
            feature=droplet_feature()),
        seg("UMI", "N"*12, "umi", placeholder=True, inferred=True,
            feature=feature("umi", "umi", "random")),
        seg("poly(dT)", "T"*30, inferred=True),
        seg("cDNA", "X"*34, placeholder=True),
        seg("mosaic end (rc)", nx.ME_RC, "me"),
        seg("s7 (rc)", nx.S7_RC, "s7"),
        seg("sample i7 index", "N"*8, "cbc", placeholder=True,
            feature=feature("sample_i7", "sample_index", "whitelist",
                            whitelist="Supplementary Table 7 Nextera-i7 index set")),
        seg("P7 (rc)", il.P7_RC, "p7"),
    ], name="UDA-seq Multiome RNA library")


def atac_bead_parts():
    """Vendor-printed stock oligo; the study does not identify a bead member."""
    return [
        seg("P5", il.P5, "p5"),
        seg("10x droplet barcode (round 1)", "N" * 16, "cbc", placeholder=True,
            feature=droplet_feature()),
        seg("10x ATAC spacer", ATAC_SPACER),
    ]


def atac_bead_scene():
    scene = Scene()
    scene.strand("bead", atac_bead_parts(), label="10x guide Multiome ATAC bead oligo")
    scene.note("bead", "The printed spacer is the barcode-side terminal interval. "
               "Its native bond to tagmented DNA and the paired splint are unresolved.")
    return scene


def atac_transferred_ends():
    """Representative unlike-ended fragment inferred from the Multiome library."""
    core = seg("genomic insert", "X" * 24, placeholder=True)
    scene = Scene()
    scene.strand("atac", [
        seg("S5", nx.S5, "s5", inferred=True),
        seg("mosaic end", nx.ME, "me", inferred=True),
        seg("left stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        core,
    ], label="")
    scene.anneal("opposite", [
        seg("S7", nx.S7, "s7", inferred=True),
        seg("mosaic end", nx.ME, "me", inferred=True),
        seg("right stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        *complement_segments([core]),
    ], to="atac", pair=("genomic insert'", "genomic insert"), label="")
    return scene


def atac_barcode_product(substrate, barcode):
    """Add the barcode to the S5-side strand while retaining the other strand."""
    scene = Scene()
    scene.strand("atac", [*barcode.strands["bead"].segs, *substrate.strands["atac"].segs],
                 label="")
    scene.anneal("opposite", substrate.strands["opposite"].segs, to="atac",
                 pair=("genomic insert'", "genomic insert"), label="")
    scene.footer("Inferred spacer-to-S5 junction", "atac", "10x ATAC spacer")
    return scene


def atac_library():
    """Representative Multiome ATAC UDA-seq library, P5 to P7'."""
    return Construct([
        seg("P5", il.P5, "p5", inferred=True),
        seg("10x droplet barcode (round 1)", "N"*16, "cbc", placeholder=True, inferred=True,
            feature=droplet_feature()),
        seg("10x ATAC spacer", ATAC_SPACER),
        seg("s5", nx.S5, "s5", inferred=True),
        seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X"*34, placeholder=True),
        seg("mosaic end (rc)", nx.ME_RC, "me"),
        seg("s7 (rc)", nx.S7_RC, "s7", inferred=True),
        seg("well index (round 2)", "N"*8, "cbc", placeholder=True, feature=well_feature("i7")),
        seg("P7 (rc)", il.P7_RC, "p7"),
    ], name="UDA-seq Multiome ATAC library")


RNA=rna_library()
ATAC=atac_library()
SEQ_LIMIT=("Sequenced on MGISeq-T7 (RNA PE150, ATAC PE100). The inspected Methods describe no "
           "Illumina-to-MGI library conversion and no sequencing primers, and index-read lengths "
           "are not stated; read contents are derived from the drawn construct.")
FINAL_LIBRARIES=(
    ("Representative Multiome RNA library",RNA,(),
     "INFERRED — 10x bead-derived droplet barcode, UMI and poly(dT) regions; well index from the Truseq-i5 primer, sample i7 from the Nextera-i7 primer.",
     "RNA branch"),
    ("Representative Multiome ATAC library",ATAC,(),
     "INFERRED — UDA product places the vendor-printed 10x ATAC spacer directly before s5. The well index comes from the Nextera-i7 index primer.",
     "ATAC branch"),
)
READ_SPECS={
    "Representative Multiome RNA library":(
        sp.read_spec("Read 1",150,"10x droplet barcode (16) + UMI (12), then poly(dT)/cDNA (derived from construct)","extract"),
        sp.read_spec("Index 2 (i5)",None,"8-bp well index (round-2 'post-index'; FASTQs grouped by it)","extract_and_demultiplex"),
        sp.read_spec("Index 1 (i7)",None,"8-bp library sample index (Nextera-i7 primer)","demultiplex"),
        sp.read_spec("Read 2",150,"cDNA from the Tn5 end","include")),
    "Representative Multiome ATAC library":(
        sp.read_spec("Read 1",100,"accessible genomic DNA","include"),
        sp.read_spec("Index 2 (i5)",None,"8-bp spacer and 16-bp 10x droplet barcode interval on the inferred library; actual MGI index-read layout unassigned","extract"),
        sp.read_spec("Index 1 (i7)",None,"8-bp well index (round 2)","extract_and_demultiplex"),
        sp.read_spec("Read 2",100,"accessible genomic DNA","include")),
}


def _pcr(g, ident, label, template, primers, polymerase, product, reason, *, program):
    condition = g.input(ident + "_program", program, MaterialKind.CONDITION)
    g.react(ident, label, StepKind.PCR,
            ((template,InputRole.TEMPLATE),*((p,InputRole.STRUCTURAL) for p in primers),
             (polymerase,InputRole.CATALYST),(condition,InputRole.CONDITION)),(product,),
            geometry=PCRGeometry.unavailable(template.state or Scene(), reason=reason))


def _cleanup(g, ident, label, template, kept, waste_label, *, condition):
    workup = g.input(ident + "_condition", condition, MaterialKind.CONDITION)
    waste=g.product(ident+"_waste",waste_label,MaterialKind.WASTE)
    g.react(ident,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(workup,InputRole.CONDITION)),(kept,waste))
    g.discard(waste,"removed by the bead cleanup")


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTH)
    O=MaterialKind.OLIGO
    sample=g.input("sample","isolated nuclei",MaterialKind.BIOLOGICAL,primary=True)
    fixative=g.input("fixative","formaldehyde 1% (cell lines) or 1.5% (tissue), RT 10 min",MaterialKind.CONDITION)
    fixation_source = AUTH + ", Fixation of nuclei"
    fixed = g.product("fixed_suspension", "Fixed nuclei still in fixation liquid",
                      MaterialKind.MOLECULAR)
    g.react("fix", "Fix nuclei with formaldehyde", StepKind.CROSS_LINKING,
            ((sample,InputRole.TEMPLATE),(fixative,InputRole.CONDITION)),(fixed,),
            source=fixation_source)
    pellet = g.product("fixed_pellet", "Fixed nuclei collected by centrifugation",
                       MaterialKind.MOLECULAR)
    fix_waste = g.product("fixation_supernatant", "Removed fixation supernatant",
                          MaterialKind.WASTE)
    g.react("pellet_fixed_nuclei", "Pellet the fixed nuclei and remove the fixation supernatant",
            StepKind.CLEANUP, ((fixed, InputRole.TEMPLATE),), (pellet, fix_waste),
            source=fixation_source)
    g.discard(fix_waste, "Removed after pelleting the fixed nuclei.")
    wash_buffer = g.input("fixation_wash_buffer", "PBS–BSA with RNase inhibitor",
                          MaterialKind.CONDITION)
    washed = g.product("washed_fixed_pellet", "Fixed nucleus pellet after two washes",
                       MaterialKind.MOLECULAR)
    wash_waste = g.product("fixation_wash_waste", "Removed PBS–BSA wash liquids",
                           MaterialKind.WASTE)
    g.react("wash_fixed_nuclei", "Wash the fixed pellet twice in PBS–BSA with RNase inhibitor",
            StepKind.CLEANUP, ((pellet, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
            (washed, wash_waste), source=fixation_source)
    g.discard(wash_waste, "Removed after the two pellet washes.")
    nuclei_buffer = g.input("fixed_nuclei_buffer", "Chilled diluted 10x nuclei buffer (PN-2000153)",
                            MaterialKind.CONDITION)
    fixed = g.product("fixed", "Washed fixed nuclei in chilled diluted nuclei buffer",
                      MaterialKind.MOLECULAR)
    g.react("resuspend_fixed_nuclei", "Resuspend the washed fixed nuclei in chilled nuclei buffer",
            StepKind.GENERIC, ((washed, InputRole.TEMPLATE), (nuclei_buffer, InputRole.CONDITION)),
            (fixed,), changes_molecule=False, source=fixation_source)

    atac_tn5=g.input("atac_transposome","10x ATAC enzyme B",
                     MaterialKind.ADAPTER,inferred=True,source=KIT)
    atac_tn5_enzyme=g.input("atac_tn5","Tn5 transposase in ATAC enzyme B",MaterialKind.CATALYST)
    tagged=g.product("tagged","fixed nuclei with tagmented chromatin",MaterialKind.MOLECULAR,
                     state=atac_transferred_ends(), inferred=True, source=ATAC_KIT)
    tag_waste=g.product("tagment_waste","fragments outside the bead-ligatable end-pair class",MaterialKind.MOLECULAR)
    g.react("tagment","Tagment chromatin in nuclei before loading (7 µL ATAC buffer B + 3 µL "
            "ATAC enzyme B, 37 °C 60 min)",StepKind.TAGMENTATION,
            ((fixed,InputRole.TEMPLATE),(atac_tn5,InputRole.STRUCTURAL),
             (atac_tn5_enzyme,InputRole.CATALYST)),(tagged,tag_waste))

    bead=g.input("gel_bead","10x Multiome gel-bead oligos (GEX and ATAC barcodes)",O,
                 inferred=True,source=KIT)
    loading=g.input("overload","overloaded Chromium Controller loading (Multiome kit PN-1000283)",
                    MaterialKind.CONDITION)
    droplets=g.product("droplets","overloaded GEMs with several nuclei per bead",MaterialKind.MOLECULAR)
    empty=g.product("droplet_waste","partitioning oil and unloaded droplets",MaterialKind.WASTE)
    g.react("partition","Overload nuclei into 10x Multiome GEMs",StepKind.PARTITION,
            ((tagged,InputRole.TEMPLATE),(tag_waste,InputRole.TEMPLATE),(loading,InputRole.CONDITION)),(droplets,empty))
    g.discard(empty,"partitioning oil is removed at droplet release")
    gem_source = "Wang et al. PMC12165859 JATS line 371, UDA Multiome preparation"
    enzymes = g.input("gem_enzymes", "Source in-GEM reverse transcriptase and ligase inventory",
                      MaterialKind.MOLECULAR, source=gem_source)
    rna = g.product("gem_rna", "RNA contribution within the same GEMs", MaterialKind.MOLECULAR)
    atac = g.product("gem_atac", "Tagmented DNA contribution within the same GEMs",
                     MaterialKind.MOLECULAR, state=tagged.state, inferred=True, source=ATAC_KIT)
    gex_source = "10x CG000338 Rev B Appendix, Multiome Gel Beads A (PN-2000261), GEX oligo"
    gex_stock = Scene()
    gex_parts = [
        seg("GEX partial Read 1", il.TRUSEQ_READ1[-22:], "r1", inferred=True),
        seg("GEX droplet barcode", "N" * 16, "cbc", placeholder=True, feature=droplet_feature()),
        seg("GEX UMI", "N" * 12, "umi", placeholder=True, feature=feature("umi", "umi", "random")),
        seg("GEX poly(dT)", "T" * 30, inferred=True),
        seg("VN anchor", "VN", placeholder=True),
    ]
    gex_stock.strand("released GEX primer", gex_parts,
                     label="INFERRED — guide-reference poly(dT) GEX oligo")
    rt_primer = g.product("gem_rt_primer", "GEX priming oligo contribution from the gel bead",
                          MaterialKind.OLIGO, state=gex_stock, inferred=True, source=gex_source)
    atac_bead = g.product("gem_atac_oligo", "ATAC barcode oligo contribution from the gel bead",
                          MaterialKind.ADAPTER, state=atac_bead_scene(), inferred=True, source=ATAC_KIT)
    rt = g.product("gem_reverse_transcriptase", "In-GEM reverse transcriptase contribution",
                   MaterialKind.CATALYST)
    ligase = g.product("gem_barcode_ligase", "In-GEM ATAC barcode ligase contribution",
                       MaterialKind.CATALYST)
    g.react("describe_gem_constituents", "Identify the two substrate and reagent groups inside each GEM",
            StepKind.GENERIC, ((droplets, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                               (enzymes, InputRole.STRUCTURAL)),
            (rna, atac, rt_primer, atac_bead, rt, ligase), source=gem_source,
            changes_molecule=False,
            reason="These views describe co-present contributions. The droplets remain intact.")
    cdna_view = Scene()
    primer_parts = rt_primer.state.strands["released GEX primer"].segs
    cdna_view.strand("gex", [*primer_parts, role("endogenous cDNA tract and switch end", inferred=True)],
                     label="INFERRED — RNA-derived copy bearing the GEX primer interval")
    cdna = g.product("gem_cdna", "Barcoded cDNA within the reacted GEMs", MaterialKind.MOLECULAR,
                     state=cdna_view, inferred=True, source=gem_source + "; " + gex_source)
    g.react("gem_reverse_transcription", "Reverse-transcribe the RNA in the GEMs",
            StepKind.REVERSE_TRANSCRIPTION, ((rna, InputRole.TEMPLATE),
            (rt_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (cdna,), source=gem_source)
    g.declare_reviewed_scope((rt_primer.id, cdna.id), gex_source)
    tagged_atac = g.product("gem_barcoded_atac", "ATAC barcode-bearing fragments within the same reacted GEMs",
                            MaterialKind.MOLECULAR, state=atac_barcode_product(atac.state, atac_bead.state),
                            inferred=True, source=ATAC_KIT)
    g.react("gem_rt_ligation", "Ligate the ATAC barcode in the GEMs",
            StepKind.LIGATION, ((atac, InputRole.TEMPLATE), (atac_bead, InputRole.STRUCTURAL),
            (ligase, InputRole.CATALYST)), (tagged_atac,), source=gem_source,
            geometry=AdapterLigationGeometry.unavailable(
                "ATAC barcode ligation receives the tagmented genomic DNA already present in the GEM. "
                "The native splint, terminal contacts and occupied junction remain open.",
                atac.state, atac_bead.state))
    precursor = deepcopy(tagged_atac.state)
    gex_product = cdna.state.strands["gex"]
    precursor.strand("gex", gex_product.segs, label=gex_product.label)
    barcoded = g.product("droplet_barcoded", "Nuclei with barcoded cDNA and ATAC fragments",
                         MaterialKind.MOLECULAR, state=precursor, inferred=True, source=ATAC_KIT)
    # Follow the RNA-derived strand in the primary view of the co-carried products.
    g.react("account_reacted_gem_contents", "Account for both products in the same reacted GEMs",
            StepKind.GENERIC, ((cdna, InputRole.TEMPLATE), (tagged_atac, InputRole.TEMPLATE)),
            (barcoded,), source=gem_source, changes_molecule=False,
            reason="The GEX primer is incorporated by reverse transcription. The ligase serves "
                   "the tagmented genomic DNA branch. Both reactions share one GEM program.")
    g.annotate(DetailView("gem_rt_ligation", "10x guide ATAC bead oligo",
                          "CG000338 Rev B prints the P5, N16 barcode window and eight-base spacer for PN-2000261. The occupied ligation geometry remains unassigned.",
                          state=atac_bead_scene()))

    quench = g.input("gem_quench_agent", "Quenching Agent added before GEM cleanup", MaterialKind.CONDITION)
    quenched = g.product("quenched_gems", "Barcoded GEMs after reaction stop",
                         MaterialKind.MOLECULAR, state=barcoded.state)
    g.react("quench_gems", "Stop the in-GEM reactions before breaking the emulsion",
            StepKind.QUENCHING, ((barcoded, InputRole.TEMPLATE), (quench, InputRole.CONDITION)),
            (quenched,), changes_molecule=False,
            source="Cited UDA Multiome protocols.io v1, steps 4.1–4.2")
    recovery=g.input("recovery_agent","125 µL recovery agent; oil removed; 120 µL PBS added",
                     MaterialKind.CONDITION)
    released=g.product("released","released intact droplet-barcoded nuclei",MaterialKind.MOLECULAR,
                       state=quenched.state, inferred=True, source=ATAC_KIT)
    oil=g.product("recovery_waste","recovery agent/partitioning oil phase",MaterialKind.WASTE)
    g.react("release","Break the emulsion and keep the aqueous phase with intact nuclei",
            StepKind.EXTRACTION,((quenched,InputRole.TEMPLATE),(recovery,InputRole.CONDITION)),
            (released,oil),changes_molecule=False)
    g.discard(oil,"pink oil phase removed from the bottom of the tube and discarded")
    well=g.product("well","representative well (2 µL of nuclei)",MaterialKind.MOLECULAR,
                   state=released.state, inferred=True, source=ATAC_KIT)
    recovery_source = "Wang et al. published Methods, Release of cells from droplets and splitting"
    other=g.product("other_wells","other wells of the 96-well plate",
                    MaterialKind.MOLECULAR, state=released.state,
                    source=recovery_source)
    dispense = g.input("well_dispense", "2 µL per well", MaterialKind.CONDITION, source=recovery_source)
    g.react("redistribute","Redistribute nuclei into a 96-well plate",StepKind.SPLIT,
            ((released,InputRole.TEMPLATE),(dispense,InputRole.CONDITION)),(well,other),changes_molecule=False,
            source=recovery_source)
    g.mark_terminal(Terminal("other_wells",Disposition.UNRESOLVED,
        "Independent well contributions carry the same pre-indexing molecular classes. "
        "Exact droplet identifiers may vary across molecules, and well-specific primers are added later."))

    pk = g.input("proteinase_k", "Proteinase K (1 µL per well)", MaterialKind.CATALYST,
                 source=recovery_source)
    eb = g.input("well_digest_eb", "EB buffer (5 µL per well)", MaterialKind.CONDITION,
                 source=recovery_source)
    digested = g.product("digested", "Nucleic acids in the deproteinized well", MaterialKind.MOLECULAR,
                         state=well.state, inferred=True, source=ATAC_KIT)
    g.react("deproteinize", "Digest proteins in the reallocated well", StepKind.DEPROTEINIZATION,
            ((well, InputRole.TEMPLATE), (pk, InputRole.CATALYST), (eb, InputRole.CONDITION)),
            (digested,), source=recovery_source)
    pk_heat = g.input("proteinase_k_stop", "85 °C treatment followed by a cold hold",
                      MaterialKind.CONDITION, source=recovery_source)
    heat_treated = g.product("deproteinized_input", "Heat-treated well contents for SILANE recovery",
                             MaterialKind.MOLECULAR, state=digested.state, inferred=True, source=ATAC_KIT)
    g.react("heat_well_digest", "Heat the digest before recovering nucleic acids",
            StepKind.THERMAL_TREATMENT,
            ((digested, InputRole.TEMPLATE), (pk_heat, InputRole.CONDITION)), (heat_treated,),
            changes_molecule=False, source=recovery_source)
    purified=g.product("purified","SILANE-purified nucleic acids (10 µL EB)",MaterialKind.MOLECULAR,
                       state=heat_treated.state, inferred=True, source=ATAC_KIT)
    _cleanup(g,"silane","Recover the well preparation",heat_treated,purified,
             "SILANE supernatant and washes", condition="Dynabeads SILANE purification")

    mix_source = "Published Methods, post-indexing PCR for both modalities; Table 7"
    well_pcr_mix = g.input("well_index_pcr_mix", "Well-specific combined index PCR stock",
                           MaterialKind.MOLECULAR, source=mix_source)
    i5=g.product("truseq_i5","Truseq-i5 index primer (well-unique)",O,state=tuple(truseq_i5_index_primer()))
    i7w=g.product("nextera_i7_well","Nextare-i7 index primer (well-unique)",O,state=tuple(nextera_i7_index_primer()))
    p5=g.product("p5_primer","P5 primer",O,state=(seg("P5 primer",P5_PRIMER,"p5"),))
    tso=g.product("partial_tso","Partial TSO (Methods: Partial TSO/IS)",O,state=(seg("Partial TSO",PARTIAL_TSO,"tso"),))
    q5=g.product("q5","Polymerase from NEBNext Ultra II Q5 Master Mix M0544L",
                 MaterialKind.CATALYST)
    q5_nt=g.product("well_pcr_nucleotides","Nucleotides from the same Q5 master mix",
                     MaterialKind.MOLECULAR)
    q5_buffer=g.product("well_pcr_buffer","Buffer from the same Q5 master mix",
                         MaterialKind.CONDITION)
    g.react("well_index_pcr_components", "Identify contributions of one well-specific PCR mix",
            StepKind.GENERIC, ((well_pcr_mix,InputRole.TEMPLATE),), (i5,i7w,p5,tso,q5,q5_nt,q5_buffer),
            changes_molecule=False, source=mix_source)
    indexed_windows = Scene()
    indexed_windows.strand("rna", [*truseq_i5_index_primer(), role("rest of well-indexed cDNA")],
                           label="RNA well-indexed end")
    indexed_windows.strand("atac", [*atac_bead_parts(), role("rest of well-indexed ATAC DNA")],
                           label="Retained ATAC droplet-barcode end")
    indexed=g.product("well_indexed","well-indexed cDNA and ATAC products",MaterialKind.MOLECULAR,
                      state=indexed_windows,inferred=True,source=mix_source)
    well_program = g.input("well_pcr_program", "72 °C 5 min, 98 °C 3 min, 7 × 98 °C 20 s / "
                           "63 °C 30 s / 72 °C 1 min, 72 °C 1 min", MaterialKind.CONDITION)
    g.react("well_pcr","Add well indexes to both molecule classes",StepKind.PCR,
            ((purified,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),
             (p5,InputRole.STRUCTURAL),(i7w,InputRole.STRUCTURAL),(q5,InputRole.CATALYST),
             (q5_nt,InputRole.STRUCTURAL),(q5_buffer,InputRole.CONDITION),(well_program,InputRole.CONDITION)),(indexed,),
            geometry=PCRGeometry.unavailable(
                purified.state, reason="This pre-PCR view tracks the barcode-bearing ATAC strand and co-carried cDNA. "
                "10x CG000338 does not print its ATAC Tn5 adapter, Multiome TSO or gel-bead RNA "
                "oligo, so the opposite ATAC end and the cDNA primer sites are not drawn here."))
    pool_input = g.product("pool_input", "Selected half-volume per indexed well",
                           MaterialKind.MOLECULAR,state=indexed.state)
    unpooled = g.product("unpooled_half", "Other half of each indexed well",
                         MaterialKind.MOLECULAR,state=indexed.state)
    g.react("select_pool_aliquots", "Allocate half of each indexed well to the plate pool",
            StepKind.SPLIT, ((indexed, InputRole.TEMPLATE),), (pool_input, unpooled))
    g.mark_terminal(Terminal(unpooled.id, Disposition.STORED,
                             "Unpooled half outside the described library construction"))
    combined = g.product("combined_well_products", "Combined indexed well aliquots",
                         MaterialKind.MOLECULAR,state=pool_input.state)
    # The representative well branch summarizes the collection of indexed wells.
    g.react("pool_wells", "Combine selected indexed aliquots from the 96-well plate",
            StepKind.GENERIC, ((pool_input, InputRole.TEMPLATE),), (combined,),
            changes_molecule=False)
    pooled = g.product("pooled", "Purified well-indexed pool",
                       MaterialKind.MOLECULAR,state=combined.state)
    xp = g.input("xp_beads", "AMPure XP beads at 1.6×", MaterialKind.SELECTION)
    pool_waste = g.product("pool_waste", "Excluded bead cleanup supernatant and wash fractions",
                           MaterialKind.WASTE)
    pool_elution = g.input("pool_elution", "Elute in 160 µL EB", MaterialKind.CONDITION)
    g.react("pool_purify", "Recover the combined indexed products",
            StepKind.SELECTION, ((combined, InputRole.TEMPLATE), (xp, InputRole.SELECTION), (pool_elution, InputRole.CONDITION)),
            (pooled, pool_waste))
    g.discard(pool_waste, "Removed by the bead cleanup")
    atac_in=g.product("atac_input","Post-indexing aliquot for ATAC",MaterialKind.MOLECULAR,state=indexed.state)
    rna_in=g.product("rna_input","Post-indexing aliquot for cDNA",MaterialKind.MOLECULAR,state=indexed.state)
    allocation = g.input("modality_allocation", "40 µL per modality", MaterialKind.CONDITION)
    g.react("split_modalities","Allocate separate aliquots for ATAC and cDNA",StepKind.SPLIT,
            ((pooled,InputRole.TEMPLATE),(allocation,InputRole.CONDITION)),(atac_in,rna_in),changes_molecule=False)

    partial_p5 = g.input(
        "enrichment_partial_p5", "INFERRED Partial P5 candidate (Table 7 P5 primer)",
        O, state=(seg("Partial P5 candidate", P5_PRIMER, "p5", inferred=True),),
        inferred=True, source=PARTIAL_P5_SOURCE,
    )
    kapa=g.input("kapa","KAPA HiFi HotStart ReadyMix",MaterialKind.CATALYST)
    p7=g.input("p7_primer","P7 primer",O,state=(seg("P7 primer",P7_PRIMER,"p7"),))
    atac_amp=g.product("atac_amplified","amplified ATAC library",MaterialKind.MOLECULAR,
                       state=ATAC,inferred=True,source=KIT)
    _pcr(g,"atac_pcr","Enrich the ATAC library with Partial P5 and P7",
         atac_in,(partial_p5,p7),kapa,atac_amp,
         "The 22-base Table 7 P5 order is a candidate for Partial P5. "
         "Its site on the post-indexing precursor is inferred from the shared P5 end.",
         program="98 °C 45 s, 7–9 × 98 °C 20 s / 67 °C 30 s / 72 °C 20 s, 72 °C 1 min")
    atac_lib=g.product("atac_library",ATAC.name,MaterialKind.LIBRARY,state=ATAC,inferred=True,source=KIT)
    atac_size_waste=g.product("atac_size_waste","fragments outside 0.5–1.4× XP",MaterialKind.WASTE)
    atac_selection = g.input("atac_size_condition", "0.5–1.4× XP; 25.5 µL EB", MaterialKind.CONDITION)
    g.react("atac_size","Select library fragments by size",StepKind.SELECTION,
            ((atac_amp,InputRole.TEMPLATE),(xp,InputRole.SELECTION),(atac_selection,InputRole.CONDITION)),(atac_lib,atac_size_waste))
    g.discard(atac_size_waste,"removed by double-sided bead size selection")
    g.sequence(atac_lib,SequencingPlan(library=ATAC,limitation=SEQ_LIMIT))

    bio_tso=g.input("bio_partial_tso","Bio-Partial TSO (Methods: Bio-Tso/ISPCR)",O,
                    state=(seg("Bio-Partial TSO (5′ biotin)",PARTIAL_TSO,"tso"),))
    capture_state = Scene()
    capture_state.strand(
        "biotinylated cDNA", [seg("Bio-Tso/ISPCR-derived end", PARTIAL_TSO, "tso"),
                             role("Remainder of cDNA")],
        mod5="biotin", label="Bio-Tso/ISPCR-derived 5′ end")
    biotin_cdna=g.product("biotin_cdna","5′-biotinylated amplified cDNA",MaterialKind.MOLECULAR,
                         state=capture_state,inferred=True,source=KIT)
    _pcr(g,"cdna_bio_pcr","Enrich cDNA with Partial P5 and biotinylated Bio-Tso/ISPCR",
         rna_in,(partial_p5,bio_tso),kapa,biotin_cdna,
         "The Table 7 P5 order is the inferred candidate. 10x does not print the Multiome "
         "TSO, so the Bio-Partial TSO contact rests only on the Table 7 primer sequence.",
         program="98 °C 3 min, 4–5 × 98 °C 15 s / 63 °C 20 s / 72 °C 1 min")
    capture_source = "Published UDA-seq Methods, cDNA enrichment"
    c1 = g.input("streptavidin_c1", "Prepared Dynabeads MyOne Streptavidin C1 in 2× B&W buffer",
                 MaterialKind.SELECTION, source=capture_source)
    captured = g.product("captured_cdna", "Streptavidin-captured cDNA", MaterialKind.MOLECULAR,
                         inferred=True, source=capture_source, state=capture_state)
    unbound = g.product("unbound", "Non-biotinylated and unretained species", MaterialKind.WASTE)
    g.react("capture", "Capture biotinylated cDNA on streptavidin beads", StepKind.AFFINITY_CAPTURE,
            ((biotin_cdna, InputRole.TEMPLATE), (c1, InputRole.SELECTION)), (captured, unbound),
            source=capture_source)
    g.discard(unbound, "Excluded with the magnetic separation supernatant.")
    capture_cleanup = g.input("cdna_capture_workup", "B&W and EB washes, then 40 µL water",
                              MaterialKind.CONDITION, source=capture_source)
    prepared_cdna = g.product("washed_captured_cdna", "Washed C1 beads resuspended with the captured cDNA",
                              MaterialKind.MOLECULAR, state=captured.state)
    washes = g.product("cdna_capture_washes", "Separated bead wash fractions", MaterialKind.WASTE)
    g.react("recover_captured_cdna", "Wash the captured cDNA and resuspend the retained beads",
            StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (capture_cleanup, InputRole.CONDITION)),
            (prepared_cdna, washes), changes_molecule=False, source=capture_source)
    g.discard(washes, "Separated washes preceding on-bead PCR.")
    cdna_window = Construct([seg("Tso/ISPCR-derived end", PARTIAL_TSO, "tso"), role("Remainder of cDNA")],
                            name="Tso/ISPCR-PCR product window")
    cdna_amp=g.product("cdna_amplified","on-bead amplified cDNA",MaterialKind.MOLECULAR,
                       state=cdna_window,inferred=True,source=KIT)
    _pcr(g,"cdna_pcr","Amplify the bead-bound cDNA with Partial P5 and Tso/ISPCR",
         prepared_cdna,(partial_p5,tso),kapa,cdna_amp,
         "The Table 7 P5 order is the inferred candidate. 10x does not print the Multiome "
         "TSO, so the captured cDNA's Partial TSO site is inferred from the primer itself.",
         program="4–5 cycles")
    cdna=g.product("cdna","Purified cDNA for tagmentation",MaterialKind.MOLECULAR,
                   state=cdna_amp.state,inferred=True,source=KIT)
    _cleanup(g,"cdna_cleanup","Recover the amplified cDNA",cdna_amp,cdna,"0.6× XP supernatant",
             condition="0.6× XP; 40 µL EB")

    top=g.input("tn5_top","Tn5-top_ME [5Phos]…[3ddC]",O,state=tuple(tn5_top()))
    bottom=g.input("tn5_bottom","Tn5-bottom_Read2N (Methods: TN5_R2_index)",O,state=tuple(tn5_bottom()))
    cassette=g.product("tn5_cassette","annealed i7-only oligonucleotide cassette",MaterialKind.ADAPTER,
                       state=rna_tn5_cassette(), inferred=True)
    g.react("anneal_cassette","Anneal 1:1 at 10 µM (75 °C 15 min, 60/50/40 °C 10 min each, 25 °C 30 min)",
            StepKind.HYBRIDIZATION,((bottom,InputRole.TEMPLATE),(top,InputRole.STRUCTURAL)),(cassette,))
    truprep=g.input("trueprep_tn5","TruePrep Tagment Enzyme (Vazyme S601-01) + coupling buffer",MaterialKind.CATALYST)
    i7_tn5=g.product("i7_only_tn5","assembled i7-only Tn5 transposome",MaterialKind.ADAPTER,
                     state=cassette.state, inferred=True)
    g.react("assemble_tn5","Couple 14 µL cassette with 8 µL Tn5 in 78 µL coupling buffer (30 °C 1 h)",
            StepKind.GENERIC,((cassette,InputRole.TEMPLATE),(truprep,InputRole.CATALYST)),(i7_tn5,),
            changes_molecule=False,reason="Non-covalent loading of the annealed cassette onto Tn5.")
    frag=g.product("tagmented_cdna","i7-only-tagmented cDNA before bead recovery",MaterialKind.MOLECULAR,
                   state=rna_transferred_end(), inferred=True, source=AUTH)
    frag_waste=g.product("cdna_tag_waste","internal fragments with s7 ends only",MaterialKind.MOLECULAR)
    tagment_condition = g.input("cdna_tagmentation_condition", "50 ng cDNA; 55 °C for 10 min",
                                MaterialKind.CONDITION)
    g.react("tagment_cdna","Tagment the cDNA with i7-only Tn5",
            StepKind.TAGMENTATION,((cdna,InputRole.TEMPLATE),(i7_tn5,InputRole.STRUCTURAL),
                                   (truprep,InputRole.CATALYST),(tagment_condition,InputRole.CONDITION)),
            (frag,frag_waste),
            reason="The retained view follows the source-supported s7 transfer strand; "
                   "the opposite cDNA end remains unresolved.")
    recovered_fragments=g.product("recovered_cdna_fragments",
                                  "Bead-recovered tagmented cDNA preparation",
                                  MaterialKind.MOLECULAR,state=frag.state)
    excluded_fragments=g.product("cdna_cleanup_excluded","Non-retained 0.8× XP fractions",
                                 MaterialKind.WASTE)
    g.react("recover_tagmented_cdna","Recover tagmented cDNA with 0.8× XP beads",
            StepKind.CLEANUP,((frag,InputRole.TEMPLATE),(frag_waste,InputRole.TEMPLATE),
                              (xp,InputRole.SELECTION)),(recovered_fragments,excluded_fragments))
    g.discard(excluded_fragments,"Physical bead-cleanup fractions; recovery by end class is unassigned.")
    i7s=g.input("nextera_i7_sample","Nextare-i7 index primer (library sample index)",O,
                state=tuple(nextera_i7_index_primer("sample")))
    g.annotate(DetailView("anneal_cassette", "Published i7-only Tn5 oligos",
                          "Table 7 prints both orders. Their complementary mosaic ends define this "
                          "inferred cassette register. The s7 segment extends beyond the blocked strand.",
                          state=cassette.state))
    rna_amp=g.product("rna_amplified","amplified RNA library",MaterialKind.MOLECULAR,
                      state=RNA,inferred=True,source=KIT)
    _pcr(g,"rna_pcr","Add the sample index and amplify the RNA library with Partial P5",
         recovered_fragments,(partial_p5,i7s),q5,rna_amp,
         "The Table 7 P5 order is the inferred candidate. A conditional copied s7 "
         "contact is shown separately. Native occupied PCR geometry remains open.",
         program="72 °C 5 min, 98 °C 45 s, 8–9 × 98 °C 20 s / 60 °C 30 s / 72 °C 1 min, 72 °C 5 min")
    i7_contact = rna_i7_copy_contact()
    g.annotate(DetailView("rna_pcr", "Conditional Nextera-i7 contact on a copied cDNA end",
                          i7_contact.statement + " This local view leaves the initial gap, opposite "
                          "template end and Partial P5 contact unassigned.",
                          state=i7_contact.rows()))
    rna_lib=g.product("rna_library",RNA.name,MaterialKind.LIBRARY,state=RNA,inferred=True,source=KIT)
    rna_size_waste=g.product("rna_size_waste","fragments outside 0.6–0.8× XP",MaterialKind.WASTE)
    rna_selection = g.input("rna_size_condition", "0.6–0.8× XP; 25.5 µL EB", MaterialKind.CONDITION)
    g.react("rna_size","Select library fragments by size",StepKind.SELECTION,
            ((rna_amp,InputRole.TEMPLATE),(xp,InputRole.SELECTION),(rna_selection,InputRole.CONDITION)),(rna_lib,rna_size_waste))
    g.discard(rna_size_waste,"removed by double-sided bead size selection")
    g.sequence(rna_lib,SequencingPlan(library=RNA,limitation=SEQ_LIMIT))

    g.annotate(SourceDiscrepancy("rna_pcr","Primer names differ between Methods and Supplementary Table 7",(
        SourceClaim("Methods, Multiome sc-ATAC/cDNA enrichment and sc-RNA library construction",
                    "'Partial P5', 'Partial TSO/IS', 'Bio-Tso/ISPCR', 'Tso/ISPCR' and 'TN5_R2_index'"),
        SourceClaim("Supplementary Table 7, primer summary",
                    "only 'P5 primer' AATGATACGGCGACCACCGAGA, 'Partial TSO', 'Bio-Partial TSO' and 'Tn5-bottom_Read2N'")),
        model_choice="The separately supplied downstream Partial P5 uses the Table 7 P5 order as an inferred candidate.",
        evidence="Multiome protocol v1 uses the same naming distinction. The printed 22-base P5 order "
                 "matches the retained P5 end of both representative libraries.",
        uncertainty="Exact equivalence of the two named orders and native occupied contacts remain unresolved."))
    g.annotate(Highlight("truseq_i5","Truseq-i5 primer as printed",
        f"Every Truseq-i5 index primer joins {I5_P5_PART} directly to the 8-bp index, without the "
        "ACAC that precedes the i5 index in standard dual-index P5 adapters; the model keeps the printed sequence.",
        slot=AnnotationSlot.SEQUENCING))

    reviewed=[k for k in g.steps]+[k for k in g.materials if k not in g._producer]+["atac_library","rna_library"]
    g.declare_reviewed_scope(tuple(dict.fromkeys(reviewed)),AUTH)
    return g.require_publishable()
