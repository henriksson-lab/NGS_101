"""Slide-seqV2 bead-puck capture and library architecture."""
from __future__ import annotations
import sys
from dataclasses import replace
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Row, Scene, Segment, feature, revcomp
from multimodal_spatial import surface_capture_rows
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from assembly_geometry import pcr_product
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)

TITLE="Slide-seqV2"
NOTES="01_slide-seqv2.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41587-020-0739-1">Stickels et al., <i>Nature Biotechnology</i> (2021)</a>.'
SUMMARY="A lawn of randomly positioned 10-µm beads captures tissue mRNA. Each bead carries a 15-base split-pool barcode that is decoded in situ, an 8-base UMI and oligo-dT; template switching plus second-strand synthesis increases recovery before Nextera library preparation."
CAVEAT="The Methods print Chemgenes and two custom bead-oligo versions. This schematic represents the Chemgenes J8–bridge–J7–UMI–oligo-dT core; the full bead oligos are listed below. The final duplex is the source-defined mixed endpoint (Truseq5 P5/TruSeq Read 1 arm on the bead end, Nextera XT mosaic end with an N7xx index on the tagmented end) with a variable transcript insert, so it is not a literal transcription of one sequenced molecule."
BEAD_CHEMGENES="TTTTTTTTCTACACGACGCTCTTCCGATCTJJJJJJJJTCTTCAGCGTTCCCGAGAJJJJJJJNNNNNNNNT30"
BEAD_CUSTOM_V1="TTT_PC_GCCGGTAATACGACTCACTATAGGGCTACACGACGCTCTTCCGATCTJJJJJJJJTCTTCAGCGTTCCCGAGAJJJJJJJTCNNNNNNNNT25"
BEAD_CUSTOM_V2="TTT_PC_GCCGGTAATACGACTCACTATAGGGCTACACGACGCTCTTCCGATCTJJJJJJJJTCTTCAGCGTTCCCGAGAJJJJJJNNNNNNNVVT30"
TSO="AAGCAGTGGTATCAACGCAGAGTGAATrG+GrG"
SECOND_STRAND="AAGCAGTGGTATCAACGCAGAGTGANNNGGNNNB"
TRUSEQ_PCR="CTACACGACGCTCTTCCGATCT"
SMART_PCR="AAGCAGTGGTATCAACGCAGAGT"
TRUSEQ_P5="AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
SPATIAL=feature("spatial_barcode","spatial_barcode","combinatorial")
UMI_FEATURE=feature("umi","umi","random")

BEAD_BRIDGE="TCTTCAGCGTTCCCGAGA"


def preamp_second_strand():
    """Representative Klenow daughter that copied through the bead primer site."""
    if not SECOND_STRAND.startswith(SMART_PCR):
        raise ValueError("The source second-strand oligo must supply the SMART PCR site.")
    return Construct([
        Segment("SMART PCR site", SMART_PCR),
        Segment("dN-SMRT priming tract", SECOND_STRAND[len(SMART_PCR):], placeholder=True),
        Segment("Copied tissue transcript", "[transcript]", placeholder=True),
        Segment("Copied oligo-dT", "A" * 30),
        Segment("Copied UMI", "N" * 8, placeholder=True, feature=UMI_FEATURE),
        Segment("Copied second bead barcode", "J" * 7, placeholder=True, feature=SPATIAL),
        Segment("Copied bead bridge", revcomp(BEAD_BRIDGE)),
        Segment("Copied first bead barcode", "J" * 8, placeholder=True, feature=SPATIAL),
        Segment("Complementary TruSeq PCR site", revcomp(TRUSEQ_PCR)),
    ], name="Representative dN-SMRT-initiated second strand")


def _final_library():
    """Truseq5 x Nextera N7xx endpoint (Online Methods 'PCR cleanup and Nextera Tagmentation')."""
    lib=Construct([
        seg("P5 (Truseq5 primer 5' part)", il.P5[:-4], "p5"),
        seg("TruSeq Read 1 arm (bead PCR handle at its 3' end)", il.TRUSEQ_READ1, "r1"),
        seg("bead barcode block 1", "J"*8, "cbc", placeholder=True, feature=SPATIAL),
        seg("bead constant (UP site)", BEAD_BRIDGE),
        seg("bead barcode block 2", "J"*7, "cbc", placeholder=True, feature=SPATIAL),
        seg("UMI", "N"*8, "umi", placeholder=True, feature=UMI_FEATURE),
        seg("poly(dT)", "T"*30),
        seg("captured cDNA", "X"*36, placeholder=True),
        seg("Nextera mosaic end reverse complement", nx.ME_RC, "me"),
        seg("S7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 reverse complement (N7xx)", "I"*8, "cbc", placeholder=True,
            feature=feature("slide_seqv2.i7", "sample_index", "whitelist",
                            whitelist="Nextera N700 index primers")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="Slide-seqV2 library")
    if il.P5[:-4]+il.TRUSEQ_READ1!=TRUSEQ_P5:
        raise AssertionError("bead-end arm differs from the published Truseq P5 primer")
    primers=(sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.NEXTERA["R2"])
    problems=sp.verify(lib, primers, required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if problems:
        raise ValueError("invalid Slide-seqV2 endpoint: "+"; ".join(problems))
    return lib, primers


LIB, PRIMERS=_final_library()
READ_LENGTHS={"Read 1": 44, "Index 1 (i7)": 8, "Read 2": 50}
READ_USES={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"}
FINAL_LIBRARIES=(("Final Slide-seqV2 library",LIB,PRIMERS,
                  "TruSeq Read 1 (44 cycles) reads the bead barcode blocks, constant and UMI; Nextera Read 2 (50 cycles) enters transcript sequence from the tagmented end; i7 (8 cycles) reads the N7xx sample index. These cycles follow the Version of Record. The earlier PMC author manuscript gives 42 Read 1 bases.",
                  "The final duplex shows the Illumina primer sites used to read bead identity and transcript sequence."),)

def oligos():
    return [
        "<b>Chemgenes bead capture oligo</b> — 5′-"+BEAD_CHEMGENES+"-3′ (J: split-pool barcode; N: UMI)",
        "<b>Custom bead capture oligo vs1</b> — 5′-"+BEAD_CUSTOM_V1+"-3′ (PC: photocleavable linker)",
        "<b>Custom bead capture oligo vs2</b> — 5′-"+BEAD_CUSTOM_V2+"-3′ (V: A/C/G)",
        "<b>Template-switch oligo</b> — 5′-"+TSO+"-3′",
        "<b>Second-strand dN-SMRT oligo</b> — 5′-"+SECOND_STRAND+"-3′",
        "<b>TruSeq PCR handle</b> — 5′-"+TRUSEQ_PCR+"-3′",
        "<b>SMART PCR primer</b> — 5′-"+SMART_PCR+"-3′",
        "<b>Truseq P5 (Truseq5) library primer</b> — 5′-"+TRUSEQ_P5+"-3′ (with Nextera XT N700 index primers)",
    ]

def sections():
    return [
        ("Decode the randomly packed bead puck",
         [Row(chunks=[("10-µm bead lawn:  ● ● ● ● ●", "cbc", False)]),
          Row(chunks=[("in-situ ligation sequencing → each 15-base bead barcode gets an (x,y) coordinate", None, False)])],
         "Fourteen of the fifteen split-pool barcode bases are decoded on the puck and mapped to bead coordinates."),
        ("Capture tissue RNA on spatially decoded beads",
         surface_capture_rows("bead", "15-base bead barcode", "tissue mRNA"),
         "Oligo-dT captures polyadenylated RNA at the bead beneath the tissue; the same oligo contributes bead barcode and UMI."),
        ("Copy, add the distal handle and amplify",
         [Row(chunks=[("first-strand RT + template switch → tissue digestion → bead recovery", None, False)]),
          Row(chunks=[("→ second-strand synthesis → PCR → Nextera tagmentation", "me", False)])],
         "Slide-seqV2 adds bead-bound second-strand synthesis after RT, then amplifies and converts cDNA to an Illumina library."),
    ]


def protocol_graph():
    final,primers=LIB,PRIMERS
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    puck=graph.input("puck","randomly deposited 10-µm barcoded bead puck",
                     MaterialKind.BIOLOGICAL,primary=True)
    decoders=graph.input("decoders","TruSeq/UP hybridization primer series and 5(base)/3(base) "
                         "fluorescent ligation oligos (Supplementary Table 6); T4 DNA ligase",
                         MaterialKind.OLIGO,source=SOURCE+" Online Methods 'Puck Sequencing'; Supplementary Table 6")
    mapped=graph.product("mapped_puck","bead puck with 14 of 15 barcode bases mapped to x–y",
                         MaterialKind.MOLECULAR)
    graph.react("decode","Decode bead barcodes by 8 five-prime, 3 three-prime and 3 SEDAL "
                "ligations, formamide-stripping between primers",StepKind.HYBRIDIZATION,
                ((puck,InputRole.TEMPLATE),(decoders,InputRole.STRUCTURAL)),(mapped,),
                changes_molecule=False)
    bead_parts = [
        Segment("TruSeq primer site", TRUSEQ_PCR),
        Segment("First bead barcode", "J" * 8, placeholder=True, feature=SPATIAL),
        Segment("Bead bridge", BEAD_BRIDGE),
        Segment("Second bead barcode", "J" * 7, placeholder=True, feature=SPATIAL),
        Segment("UMI", "N" * 8, placeholder=True, feature=UMI_FEATURE),
        Segment("oligo-dT", "T" * 30),
    ]
    rna_parts = [
        Segment("Tissue RNA", "[transcript RNA]", placeholder=True),
        Segment("Representative poly(A) contact", "A" * 30, inferred=True),
    ]
    capture = Scene()
    capture.strand("bead oligo", bead_parts, label="Chemgenes capture region on the bead")
    capture.anneal("original RNA", rna_parts, "bead oligo",
                   pair=("Representative poly(A) contact", "oligo-dT"),
                   unpaired=("Tissue RNA",), label="Tissue RNA with an inferred poly(A) contact")
    capture.note("original RNA", "One supported local poly(A)/oligo-dT contact. "
                 "Actual RNA tail length and pairing register remain open.")
    rna=graph.input("tissue_rna","polyadenylated RNA from the 10-µm tissue section",
                    MaterialKind.MOLECULAR)
    hyb=graph.input("hyb_buffer","6× SSC, 2 U/µl RNase inhibitor, 30 min room temperature",
                    MaterialKind.CONDITION)
    captured=graph.product("captured","bead-captured tissue mRNA",MaterialKind.MOLECULAR,
                           state=capture, inferred=True)
    graph.react("capture","Hybridize tissue mRNA to spatially decoded bead oligo-dT",
                StepKind.HYBRIDIZATION,
                ((mapped,InputRole.TEMPLATE),(rna,InputRole.STRUCTURAL),
                 (hyb,InputRole.CONDITION)),(captured,))
    rt=graph.input("reverse_transcriptase","Maxima H− RT in Maxima RT buffer, dNTPs, RNase "
                   "inhibitor; 1.5 h at 52 °C",MaterialKind.CATALYST)
    bead=graph.input("bead_oligo","bead-tethered barcode–UMI–oligo-dT capture oligo (RT primer)",
                     MaterialKind.OLIGO, state=Construct(bead_parts))
    first_parts = [*bead_parts, Segment("Copied tissue RNA", "[transcript cDNA]", placeholder=True)]
    first_view = Scene()
    first_view.strand("bead cDNA", first_parts, label="Bead-associated first-strand cDNA")
    first_view.strand("original RNA", rna_parts, label="Original RNA, exact occupancy open")
    cdna=graph.product("cdna","bead-barcode- and UMI-bearing first-strand cDNA",
                       MaterialKind.MOLECULAR, state=first_view)
    graph.react("reverse_transcribe","Copy bead-captured tissue RNA from the bead oligo-dT",
                StepKind.REVERSE_TRANSCRIPTION,
                ((captured,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(cdna,))
    if not TSO.startswith(SMART_PCR):
        raise ValueError("The published template-switch oligo must supply the SMART region.")
    tso_tract = TSO[len(SMART_PCR):]
    tso_state = Construct([
        Segment("SMART interval", SMART_PCR),
        Segment("Remaining TSO bases", tso_tract.replace("r", "").replace("+", ""),
                note="Published ordering notation: " + tso_tract),
    ])
    tso=graph.input("tso","Slide-seqV2 template-switch oligo "+TSO+" (50 µM, 10 µl in 200 µl RT)",
                    MaterialKind.OLIGO,state=tso_state,source=SOURCE+" Supplementary Table 6")
    switched_parts = [*first_parts,
                      Segment("Template-switch junction", "[switch junction]", placeholder=True),
                      Segment("Copied SMART interval", revcomp(SMART_PCR), inferred=True)]
    switched_view = Scene()
    switched_view.strand("bead cDNA", switched_parts, label="Selected template-switched cDNA")
    switched_view.strand("original RNA", cdna.state.strands["original RNA"].segs)
    switched_view.note("bead cDNA", "INFERRED — the fixed SMART sequence is copied from the "
                      "printed template-switch oligo. The native switch junction remains open.")
    switched=graph.product("switched","template-switched spatial cDNA (where switching succeeded)",
                           MaterialKind.MOLECULAR, state=switched_view)
    graph.react("template_switch","Install the distal SMART handle in the same RT reaction",
                StepKind.TEMPLATE_SWITCHING,
                ((cdna,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(switched,))
    digest=graph.input("tissue_digestion","2× tissue digestion buffer (SDS, EDTA, proteinase K), "
                       "37 °C 30 min",MaterialKind.CATALYST)
    digested=graph.product("digested","bead cDNA in digested tissue/RT mixture",
                           MaterialKind.MOLECULAR, state=switched.state)
    graph.react("digest_tissue","Digest the tissue in the RT mixture",StepKind.DEPROTEINIZATION,
                ((switched,InputRole.TEMPLATE),(digest,InputRole.CATALYST)),(digested,),
                changes_molecule=False)
    wash1=graph.input("bead_washes","beads pipetted off, glass discarded; three wash-buffer "
                      "spins at 3000 RCF",MaterialKind.SELECTION)
    washed=graph.product("washed","washed cDNA-bearing beads",MaterialKind.MOLECULAR,
                         state=digested.state)
    wash_waste=graph.product("wash_waste","glass substrate, digested tissue and RT reagents",
                             MaterialKind.WASTE)
    graph.react("wash_beads","Release beads and wash by centrifugation",StepKind.CLEANUP,
                ((digested,InputRole.TEMPLATE),(wash1,InputRole.SELECTION)),(washed,wash_waste))
    graph.discard(wash_waste,"glass discarded and supernatants removed")
    exo=graph.input("exo_i","Exonuclease I (NEB M0568) in ExoI buffer, 37 °C 50 min, then three washes",
                    MaterialKind.CATALYST)
    exo_beads=graph.product("exo_beads","ExoI-treated cDNA beads",MaterialKind.MOLECULAR,
                            state=washed.state)
    exo_waste=graph.product("exo_waste","ExoI digestion products and washes",MaterialKind.WASTE)
    graph.react("exo_digest","Treat beads with Exonuclease I",StepKind.DIGESTION,
                ((washed,InputRole.TEMPLATE),(exo,InputRole.CATALYST)),(exo_beads,exo_waste))
    graph.discard(exo_waste,"removed in the three post-ExoI wash spins")
    naoh=graph.input("naoh","0.1 N NaOH, 5 min room temperature; quenched with wash buffer, three washes",
                     MaterialKind.CONDITION)
    first_strand_only = Scene()
    first_strand_only.strand("bead cDNA", exo_beads.state.strands["bead cDNA"].segs,
                             label="Retained bead-bound first-strand DNA")
    ss_beads=graph.product("ss_beads","bead-bound single-stranded first-strand cDNA",
                           MaterialKind.MOLECULAR, state=first_strand_only)
    released=graph.product("released","released RNA template and non-covalently paired strands",
                           MaterialKind.WASTE)
    graph.react("denature","Denature with NaOH and wash",StepKind.STRAND_SEPARATION,
                ((exo_beads,InputRole.TEMPLATE),(naoh,InputRole.CONDITION)),(ss_beads,released))
    graph.discard(released,"removed with the quench and wash supernatants")
    second_primer=graph.input("second_primer","dN-SMRT second-strand oligo "+SECOND_STRAND+
                              " (2 µl of 1 mM in 200 µl)",
                              MaterialKind.OLIGO,state=Construct([Segment("dN-SMRT SMART part", SMART_PCR),
                                  Segment("dN-SMRT degenerate part", SECOND_STRAND[len(SMART_PCR):],
                                          placeholder=True)]),
                              source=SOURCE+" Supplementary Table 6")
    second_pol=graph.input("second_polymerase","Klenow fragment (NEB M0210) in Maxima RT buffer "
                           "with dNTPs, 37 °C 1 h",MaterialKind.CATALYST)
    native_second=preamp_second_strand()
    daughter_scene=Scene()
    daughter_scene.strand("Klenow daughter",list(native_second),label=native_second.name)
    second_inventory=MolecularState("Bead-associated cDNA plus Klenow daughter",(
        *daughter_scene.rows(),
        Row(chunks=[("The strand view shows one copying class; original strands remain in the tube.",None,False)]),
    ))
    duplex=graph.product("duplex","bead-associated cDNA after dN-SMRT second-strand synthesis",
                         MaterialKind.MOLECULAR,state=second_inventory,chemical_state=native_second)
    graph.react("second_strand","Randomly prime and extend the bead-bound second strand",
                StepKind.EXTENSION,
                ((ss_beads,InputRole.TEMPLATE),(second_primer,InputRole.STRUCTURAL),
                 (second_pol,InputRole.CATALYST)),(duplex,))
    wash_source = SOURCE + " Methods, Second Strand Synthesis and Library Amplification"
    wash_buffer=graph.input("post_second_wash_buffer", "Wash Buffer after Klenow",
                            MaterialKind.SELECTION, source=wash_source)
    washed=graph.product("washed_second_strand", "Washed bead-associated cDNA before preamplification",
                         MaterialKind.MOLECULAR,state=duplex.state,chemical_state=duplex.chemical_state)
    wash_waste=graph.product("post_second_supernatant", "Removed post-Klenow wash fractions",
                             MaterialKind.WASTE)
    graph.react("wash_after_second_strand", "Wash and retain the second-strand bead pellet",
                StepKind.CLEANUP, ((duplex,InputRole.TEMPLATE),(wash_buffer,InputRole.SELECTION)),
                (washed,wash_waste), source=wash_source, changes_molecule=False)
    graph.discard(wash_waste, "The removed source supernatant is separate from the retained bead pellet.")
    graph.declare_reviewed_scope((wash_buffer.id,"wash_after_second_strand"),wash_source)
    tru_body=Construct([Segment("TruSeq PCR primer",TRUSEQ_PCR)],name="TruSeq PCR primer")
    sm_body=Construct([Segment("SMART PCR primer",SMART_PCR)],name="SMART PCR primer")
    fwd=graph.input("preamp_forward","TruSeq PCR primer stock",MaterialKind.OLIGO,state=tru_body,
                    source=SOURCE+" Supplementary Table 6")
    rev=graph.input("preamp_reverse","SMART PCR primer",MaterialKind.OLIGO,state=sm_body,
                    source=SOURCE+" Supplementary Table 6")
    preamp_pol=graph.input("preamp_polymerase","Terra PCR Direct polymerase mix (Takara 639270); "
                           "95 °C 3 min, 4 cycles (65 °C anneal), 9 cycles (67 °C anneal), 72 °C 5 min",
                           MaterialKind.CATALYST)
    extension=PrimerExtension(washed.chemical_state,tru_body,len(TRUSEQ_PCR),
        "After initial denaturation, the TruSeq primer can copy the dN-SMRT daughter "
        "from its complementary bead-derived site.")
    first_reference=extension.product("First TruSeq-primed PCR copy")
    paired_view=Scene()
    paired_view.strand("Klenow daughter",list(native_second),label=native_second.name)
    drawn_copy=[replace(part,top=part.top.lower())
                if part.placeholder and not part.is_role_token() else part for part in first_reference]
    paired_view.anneal("TruSeq copy",drawn_copy,to="Klenow daughter",
                       pair=(first_reference.segments[0].name,native_second.segments[-1].name),
                       unpaired=tuple(part.name for part in first_reference if part.is_role_token()))
    paired=graph.product("paired_preamp_input","Representative paired cDNA within preamplification",
                        MaterialKind.MOLECULAR,state=paired_view,chemical_state=first_reference)
    participants = ((fwd, InputRole.STRUCTURAL), (rev, InputRole.STRUCTURAL),
                    (preamp_pol, InputRole.CATALYST))
    remaining_mix = tuple(
        (graph.product("carried_" + material.id, "In the same Terra reaction: " + material.label,
                       material.kind, state=material.state), role_)
        for material, role_ in participants
    )
    graph.react("preamp_first_copy","Copy a dN-SMRT daughter within the source PCR program",
                StepKind.EXTENSION, ((washed, InputRole.TEMPLATE), *participants),
                (paired, *(material for material, _ in remaining_mix)), geometry=extension,
                source=SOURCE + " Published Online Methods, tissue removal and PCR")
    founder=graph.product("paired_pcr_founder", "Paired PCR input viewed from the Klenow strand",
                          MaterialKind.MOLECULAR, state=paired.state, chemical_state=washed.chemical_state)
    graph.react("track_paired_pcr_founder", "Track the paired cDNA after the first PCR copy",
                StepKind.GENERIC, ((paired,InputRole.TEMPLATE),), (founder,),
                source=wash_source, changes_molecule=False)
    graph.declare_reviewed_scope(("track_paired_pcr_founder",),wash_source)
    geometry=PCRGeometry.exact(founder.chemical_state,
        PCRPrimer("SMART PCR primer",SMART_PCR,anneal_nt=len(SMART_PCR)),
        PCRPrimer("TruSeq PCR primer",TRUSEQ_PCR,anneal_nt=len(TRUSEQ_PCR)),
        statement="The SMART site comes from the source second-strand primer, and its "
                  "opposite site from copying the bead capture oligo. Transcript and identifiers "
                  "are symbolic.",amplicon_id="amplified")
    product=pcr_product(geometry,sm_body,tru_body,
        name="Representative amplified spatial cDNA",whole_placeholders=True)
    amplified=graph.product("amplified","amplified spatial cDNA",
                            MaterialKind.MOLECULAR,state=product)
    graph.react("preamp","Amplify the paired cDNA within the source Terra PCR program",
                StepKind.PCR,
                ((founder, InputRole.TEMPLATE), *remaining_mix),
                (amplified,),geometry=geometry)
    current = amplified
    cdna_cleanup_scope = []
    for repeat, elution_volume in ((1, 50), (2, 10)):
        step = f"cdna_cleanup_{repeat}"
        beads = graph.input(f"ampure_cdna_{repeat}", f"0.6× AMPure XP for pass {repeat}",
                            MaterialKind.SELECTION)
        eluate = graph.product(f"clean_cdna_{repeat}", f"Amplified cDNA recovered in {elution_volume} µL",
                               MaterialKind.MOLECULAR,state=amplified.state)
        excluded = graph.product(f"ampure_cdna_waste_{repeat}", "AMPure supernatant and washes",
                                  MaterialKind.WASTE)
        graph.react(step, f"Purify amplified cDNA by AMPure pass {repeat}", StepKind.CLEANUP,
                    ((current,InputRole.TEMPLATE),(beads,InputRole.SELECTION)), (eluate,excluded))
        graph.discard(excluded, "Physical supernatant and washes.")
        cdna_cleanup_scope.extend((step, beads.id))
        current = eluate
    cdna_qc_source = "Stickels et al. published Methods, Slide-seqV2 cDNA library preparation"
    qc_cdna = graph.product("cdna_assay", "One microlitre for Bioanalyzer quantification",
                            MaterialKind.QC, state=current.state)
    stock = graph.product("cdna_stock_after_qc", "Unassayed amplified cDNA stock",
                          MaterialKind.MOLECULAR, state=current.state)
    graph.react("allocate_clean_cdna", "Reserve the separate Bioanalyzer sample",
                StepKind.SPLIT, ((current,InputRole.TEMPLATE),), (qc_cdna,stock),
                changes_molecule=False)
    cdna_analyzer = graph.input("cdna_bioanalyzer", "Bioanalyzer High Sensitivity DNA chip",
                                MaterialKind.CONDITION, source=cdna_qc_source)
    assayed = graph.product("cdna_assayed", "Assayed cDNA aliquot", MaterialKind.QC)
    concentration = graph.product("cdna_concentration", "Measured cDNA concentration",
                                  MaterialKind.CONDITION)
    graph.react("quantify_amplified_cdna", "Quantify the separate amplified cDNA aliquot",
                StepKind.GENERIC, ((qc_cdna,InputRole.TEMPLATE),(cdna_analyzer,InputRole.CONDITION)),
                (assayed,concentration), changes_molecule=False, source=cdna_qc_source)
    graph.mark_terminal(Terminal(assayed.id,Disposition.QC,"Source pre-tagmentation concentration check."))
    clean = graph.product("clean_cdna", "Purified amplified cDNA portion for tagmentation",
                          MaterialKind.MOLECULAR,state=stock.state)
    rest = graph.product("clean_cdna_remainder", "Remaining purified cDNA", MaterialKind.MOLECULAR,
                         state=stock.state)
    input_amount = graph.input("tagmentation_input_amount", "600 pg cDNA tagmentation input",
                               MaterialKind.CONDITION, source=cdna_qc_source)
    graph.react("withdraw_tagmentation_cdna", "Withdraw the tagmentation input by measured concentration",
                StepKind.SPLIT, ((stock,InputRole.TEMPLATE),(concentration,InputRole.CONDITION),
                                 (input_amount,InputRole.CONDITION)),
                (clean,rest), changes_molecule=False, source=cdna_qc_source)
    graph.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,"Subsequent use is unassigned."))
    graph.declare_reviewed_scope((cdna_analyzer.id,"quantify_amplified_cdna","withdraw_tagmentation_cdna",input_amount.id),
                                 cdna_qc_source)
    transposome=graph.input("transposome","Nextera XT tagmentation reagent (FC-131-1096)",
                            MaterialKind.ADAPTER)
    tn5=graph.input("tn5","Tn5 transposase (in Nextera XT)",MaterialKind.CATALYST)
    tagged_view = Scene()
    bead_end = preamp_second_strand().slice("Copied UMI", "Complementary TruSeq PCR site")
    tagged_view.strand(
        "candidate retaining the bead handle", [
            Segment("Nextera XT B (S7) adapter, transferred strand", nx.S7, "s7", inferred=True),
            Segment("Tn5 mosaic end", nx.ME, "me", inferred=True),
            Segment("tagmented cDNA", "[cDNA]", placeholder=True),
            *bead_end,
        ], label="INFERRED — bead-end fragment carrying the Nextera XT S7 adapter at its tagmented end")
    tagged_view.strand("other fragments", [
        Segment("internal and SMART-end fragments", "[unknown fragments]", placeholder=True),
    ], label="Independent fragments in the same tagmentation preparation")
    tagged = graph.product("tagged", "Tagmented spatial cDNA preparation",
                           MaterialKind.MOLECULAR, state=tagged_view)
    graph.react("tagment","Tagment the amplified cDNA with Nextera XT",
                StepKind.TAGMENTATION,
                ((clean,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,))
    p5=graph.input("p5_primer","Truseq P5 primer",MaterialKind.OLIGO,
                   state=Construct([Segment("Truseq P5", TRUSEQ_P5)], name="Truseq P5"),
                   source=SOURCE+" Supplementary Table 6")
    index_source = SOURCE + " Methods, PCR cleanup and Nextera tagmentation"
    i7_state = Construct([
        Segment("P7 (N7xx 5′ part)", il.P7, "p7", inferred=True),
        Segment("N7xx i7 index (members not reported)", "N" * 8, "cbc", placeholder=True,
                feature=feature("slide_seqv2.i7", "sample_index", "whitelist",
                                whitelist="Nextera N700 index primers")),
        Segment("S7 (N7xx 3′ part)", nx.S7, "s7", inferred=True),
    ], name="Nextera XT N7xx index primer family")
    if i7_state.top().replace("N" * 8, "") != nx.n7xx_primer(""):
        raise AssertionError("N7xx family must follow the Nextera XT primer architecture")
    i7 = graph.input("i7_primer", "Nextera N7xx i7 index primer (inferred standard architecture)",
                     MaterialKind.OLIGO, state=i7_state, inferred=True, source=index_source)
    index_pol = graph.input("index_polymerase",
                            "PCR polymerase mix (not named in the Methods)",
                            MaterialKind.CATALYST, source=index_source)
    index_program = graph.input("index_pcr_program", "72 °C 3 min; 95 °C 30 s; 12 cycles of 95/55/72 °C; 72 °C 5 min",
                                MaterialKind.CONDITION, source=index_source)
    pcr_lib=graph.product("pcr_library","amplified Slide-seqV2 library before cleanup",
                          MaterialKind.MOLECULAR,state=final)
    graph.react("index_pcr","Fill tagmentation gaps and amplify with TruSeq P5 and N7xx",
                StepKind.PCR,
                ((tagged,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                 (i7,InputRole.STRUCTURAL),(index_pol,InputRole.CATALYST),
                 (index_program,InputRole.CONDITION)),
                (pcr_lib,),geometry=StrandPCRGeometry(
                    tagged.state, (PCRStrandContact(
                        "candidate retaining the bead handle", p5.id,
                        p5.state, len(TRUSEQ_PCR),
                    ),),
                    "The published Truseq P5 primer has a checked contact on the "
                    "representative copied bead-end strand in the unsorted tagmented mixture. "
                    "The N7xx S7 3′ end matches the transferred Nextera XT B adapter and anneals "
                    "only to its complement, made when the initial hold fills the tagmentation gap "
                    "and P5 extension copies the fragment; that strand is not drawn here. The "
                    "Methods do not report which N7xx members were used.",
                ), source=index_source)
    ampure2=graph.input("ampure_library","AMPure XP beads at 0.6×",
                        MaterialKind.SELECTION)
    library_water=graph.input("library_elution_water","10 µl water for resuspension",
                              MaterialKind.CONDITION, source=index_source)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final)
    lib_waste=graph.product("library_ampure_waste","0.6× AMPure supernatant, primers and washes",
                            MaterialKind.WASTE)
    graph.react("library_cleanup","Purify the library with 0.6× AMPure XP",StepKind.CLEANUP,
                ((pcr_lib,InputRole.TEMPLATE),(ampure2,InputRole.SELECTION),
                 (library_water,InputRole.CONDITION)),(library,lib_waste))
    graph.discard(lib_waste,"removed with the bead supernatant")
    qc=graph.product("library_quantification_aliquot","Bioanalyzer library quantification aliquot",MaterialKind.QC)
    retained=graph.product("measured_library","Purified library stock reserved for normalization",
                           MaterialKind.LIBRARY,state=final)
    graph.react("allocate_library_qc","Reserve a Bioanalyzer quantification sample",StepKind.SPLIT,
                ((library,InputRole.TEMPLATE),),(qc,retained),changes_molecule=False)
    quant_source = "Stickels et al., published Online Methods, Library preparation and sequencing"
    instrument = graph.input("library_bioanalyzer", "Bioanalyzer library quantification",
                             MaterialKind.CONDITION, source=quant_source)
    assayed = graph.product("assayed_library_aliquot", "Assayed library aliquot", MaterialKind.QC)
    estimate = graph.product("library_concentration_estimate", "Measured library concentration",
                             MaterialKind.CONDITION)
    graph.react("measure_library_concentration", "Measure the library aliquot by Bioanalyzer",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (assayed, estimate), changes_molecule=False, source=quant_source)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical aliquot."))
    graph.declare_reviewed_scope((instrument.id, "measure_library_concentration"), quant_source)
    graph.declare_reviewed_scope(("index_pcr_program", "library_elution_water"), index_source)
    diluent=graph.input("sequencing_diluent","Diluent for 4 nM normalization",MaterialKind.CONDITION)
    loaded=graph.product("normalized_library","Library normalized to 4 nM for sequencing",
                         MaterialKind.LIBRARY,state=final)
    graph.react("normalize_library","Dilute the measured library to 4 nM",StepKind.GENERIC,
                ((retained, InputRole.TEMPLATE), (diluent, InputRole.CONDITION),
                 (estimate, InputRole.CONDITION)), (loaded,),
                changes_molecule=False)
    graph.sequence(loaded,SequencingPlan(library=final,primers=tuple(primers),
                                          acquired_roles=tuple(READ_LENGTHS),
                                          read_lengths=READ_LENGTHS,read_uses=READ_USES))
    graph.annotate(SourceDiscrepancy("decode","Custom bead version 2 barcode length",
        (SourceClaim("Version of Record, Online Methods 'Barcoded beads' (vs2 oligo)",
                     "JJJJJJJJ…JJJJJJ: 8 + 6 split-pool J bases, then 7 N and VV before T30"),
         SourceClaim("Version of Record, Online Methods 'Bead synthesis'",
                     "split-pool procedure repeated 15 times (two blocks of 8 and 7 cycles)")),
        "Model only the Chemgenes oligo (J8 + J7); vs1/vs2 are listed as printed.",
        "The publisher PDF and PMC manuscript agree on the printed barcode sequences. "
        "The Chemgenes and vs1 oligos have 8 + 7 J.",
        "The discrepancy leaves the as-made architecture of the custom vs2 bead open."))
    graph.declare_reviewed_scope((
        "puck","decoders","decode","tissue_rna","hyb_buffer","capture","bead_oligo","reverse_transcriptase",
        "reverse_transcribe","tso","template_switch","tissue_digestion","digest_tissue",
        "bead_washes","wash_beads","exo_i","exo_digest","naoh","denature","second_primer",
        "second_polymerase","second_strand","preamp_forward","preamp_reverse",
        "preamp_polymerase","preamp_first_copy","preamp",*cdna_cleanup_scope,"allocate_clean_cdna","transposome","tn5","tagment",
        "p5_primer","i7_primer","index_polymerase","index_pcr","ampure_library",
        "library_cleanup","library","allocate_library_qc",diluent.id,"normalize_library",loaded.id),SOURCE)
    return graph.require_publishable()
