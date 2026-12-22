"""scCAT-seq physical RNA/nucleus separation."""
from dataclasses import replace

import nextera as nx
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "smart-seq2__10.1038+nmeth.2639" / "tools"))
import smartseq2 as ss2
from chemdraw import Construct, Row, Scene, Segment, complement_segments, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from tagmentation import compact_gapped_duplex
from circular import CircularizationGeometry
from protocol_model import closed_circle, role
from protocol_extensions import analyte_split
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
TITLE="scCAT-seq — transcriptome and chromatin accessibility"
NOTES="01_sccat-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41467-018-08205-7">Liu et al., <i>Nature Communications</i> (2019)</a>.'
SUMMARY = ("Separate paired-end 50-base libraries report the transcriptome from the "
           "cytoplasm and accessible chromatin from the nucleus of the same cell. "
           "Both use the BGISEQ-500. Native primer placement remains unassigned.")
SOURCE_METHODS=SOURCE+" Methods, scCAT-seq library preparation and sequencing (PMC6349937 JATS paragraphs 219–229)"
PCR_PRIMER_EXCEPTIONS = {
    "rna_pcr": (
        "Liu et al. delegate the tagmented cDNA PCR to Smart-seq2. The cited procedure "
        "prints compatible indexed primer families. The scCAT RNA-branch Tn5 stock "
        "and the selected primer members remain unassigned."
    ),
    "atac_final_pcr": (
        "Liu et al. scCAT-seq Methods name a universal primer and a barcode primer "
        "for the 10–16-cycle PCR of preamplified tagged genomic DNA. The orders, "
        "barcode position and occupied sites remain unassigned."
    ),
}

def _core(name, *, inferred):
    """Tn5-adapter-flanked fragment after 72 °C gap fill; insert is a placeholder."""
    return Construct((Segment("transposase adapter 1 (S5)",nx.S5,"s5",inferred=inferred),
                      Segment("mosaic end",nx.ME,"me",inferred=inferred),
                      Segment("accessible or cDNA insert","X"*34,placeholder=True),
                      Segment("mosaic end reverse complement",nx.ME_RC,"me",inferred=inferred),
                      Segment("transposase adapter 2 reverse complement (S7)",nx.S7_RC,"s7",inferred=inferred)),name=name)

def selected_tn5_fragment(label):
    """Illustrate a conditional mixed-end class before the two gaps are filled."""
    gap = nx.TAGMENTATION_GAP
    shared_insert = Segment("shared insert", "X" * (34 - 2 * gap), placeholder=True)
    top = [
        Segment("s5", nx.S5, "s5", inferred=True),
        Segment("left ME", nx.ME, "me", inferred=True),
        Segment("left recessed interval", "X" * gap, placeholder=True),
        shared_insert,
    ]
    bottom = [
        Segment("s7", nx.S7, "s7", inferred=True),
        Segment("right ME", nx.ME, "me", inferred=True),
        Segment("right recessed interval", "X" * gap, placeholder=True),
        *complement_segments([shared_insert]),
    ]
    scene = Scene()
    scene.strand("top", top, label=label)
    scene.anneal("bottom", bottom, to="top", pair=("shared insert'", "shared insert"), label=label)
    scene.anneal("left ME bottom", [Segment("left ME'", nx.ME_RC, "me", inferred=True)],
                 to="top", pair=("left ME'", "left ME"), above=True)
    scene.anneal("right ME bottom", [Segment("right ME'", nx.ME_RC, "me", inferred=True)],
                 to="bottom", pair=("right ME'", "right ME"))
    return compact_gapped_duplex(scene, top="top", bottom="bottom",
                                 left_short="left ME bottom", right_short="right ME bottom",
                                 gap_nt=gap)



ATAC=_core("scCAT-seq ATAC adapter-flanked core (endpoint tails and BGISEQ circle not drawn)",inferred=False)
RNA=_core("scCAT-seq RNA adapter-flanked core (endpoint tails and BGISEQ circle not drawn)",inferred=True)
ENDPOINT_LIMITATION=("All scCAT-seq libraries were converted into BGISEQ-500 ssDNA circles and "
    "DNA nanoballs and sequenced paired-end 50 bp (Methods). The circle/DNB oligos, the "
    "endpoint primers and the BGISEQ sequencing-primer sites are not given in the defining "
    "paper. The study's BGISEQ primer landing and adapter junction remain unresolved.")
SEQUENCING_UNAVAILABLE = ENDPOINT_LIMITATION
ATAC_PREAMP_FORWARD=nx.READ1_PRIMER
ATAC_PREAMP_REVERSE=nx.READ2_PRIMER

H9_BGI_FORWARD = "GAACGACATGGCTACGATCCGACTT"
H9_BGI_REVERSE = "TGTGAGCCAAGGAGTTGTTGTCTTC"
PLATELET_SPLINT = "GCCATGTCGTTCTGTGAGCCAAGG"
AD153_READ1 = "GCTCACAGAACGACATGGCTACGATCCGACTT"
AD153_READ2 = "TTGTCTTCCTAAGACCGCTTGGCCTCCGACTT"
H9_SOURCE = "Liu et al. MGI application US20190338279A1, H9 worked example §3.6."
SPLINT_SOURCE = "BGI application CN109930206A, platelet example §6 and SEQ ID NO. 9."
READ_THROUGH_SOURCE = "CNP0000213 HCT116 cell 24, technical paired read-through recheck."
HCT116_RUNS = {"atac": "CNR0027082", "rna": "CNR0027800"}
HCT116_EXPERIMENTS = {"atac": "CNX0022468", "rna": "CNX0023185"}
HCT116_EXPERIMENT_ENDPOINT = "https://db.genomics.cn/cnsa/ajax/experiment/public_view/?q="
HCT116_FILE_INVENTORY = (
    "https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0000213/data_download_links_CNP0000213_ftp.txt"
)


def outer_readthrough(core, read1_extension, read2_extension):
    """Retain the short matched intervals with unassigned sequence beyond them."""
    left = role("Unassigned outer sequence toward s5", inferred=True)
    right = role("Unassigned outer sequence toward s7", inferred=True)
    parts = [left]
    if read2_extension:
        parts.append(Segment("s5-side read-through window", revcomp(read2_extension),
                             inferred=True, note=READ_THROUGH_SOURCE))
    parts.extend(core)
    if read1_extension:
        parts.append(Segment("s7-side read-through window", read1_extension,
                             inferred=True, note=READ_THROUGH_SOURCE))
    parts.append(right)
    return Scene.duplex(
        parts, label="INFERRED — regional linear library with short observed outer-arm windows",
        unpaired=(left.name + "'", right.name + "'"),
    )


def patent_atac_indexing():
    """Trace the H9 example's exact fixed arms and its variable barcode."""
    forward = Construct([
        Segment("H9 phosphorylated outer arm", H9_BGI_FORWARD, "p5"),
        Segment("S5 contact", nx.S5, "s5"),
    ], name="H9 universal N5 primer")
    reverse = Construct([
        Segment("H9 opposite outer arm", H9_BGI_REVERSE, "p7"),
        Segment("H9 example barcode position", "N" * 10, "cbc", placeholder=True),
        Segment("S7 contact", nx.S7, "s7"),
    ], name="H9 barcode N7 primer")
    first = PrimerExtension(ATAC, reverse, len(nx.S7), H9_SOURCE)
    second = PrimerExtension(first.product(), forward, len(nx.S5), H9_SOURCE, primer_mod5="P")
    return second.product(name="H9 ATAC primer-completed reference strand")


def patent_splint_contact():
    """Check separately printed splint arms against the compatible PCR ends."""
    indexed = patent_atac_indexing()
    half = len(PLATELET_SPLINT) // 2
    splint_p, splint_oh = PLATELET_SPLINT[:half], PLATELET_SPLINT[half:]
    scene = Scene()
    scene.strand("platelet splint", [
        Segment("Splint 5′ half", splint_p, "r1"),
        Segment("Splint 3′ half", splint_oh, "r2"),
    ], label="Platelet reference splint, SEQ ID NO. 9")
    scene.anneal("5′ end", [Segment("Phosphorylated end of library strand", indexed.top()[:half])],
                 to="platelet splint", pair=("Phosphorylated end of library strand", "Splint 5′ half"),
                 mod5="P", label="5′ end of the compatible reference strand")
    scene.anneal("3′ end", [Segment("3′ end of library strand", indexed.top()[-half:])],
                 to="platelet splint", pair=("3′ end of library strand", "Splint 3′ half"),
                 mod3="OH", label="3′ end of the same reference strand")
    return scene



def oligos(): return [
    "<b>Modified oligo-dT primer</b> — 5′-"+ss2.OLIGO_DT+"-3′",
    # The defining paper's Methods print this oligo in full, ACAT linker included, so the
    # shared SMART-seq2 model supplies the bases rather than a second transcription.
    "<b>Template-switching oligo</b> — 5′-"+ss2.TSO+"-3′",
    "<b>cDNA PCR primer</b> — 5′-"+ss2.ISPCR+"-3′",
    "<b>transposase adapter 1 / ATAC preamp forward</b> — 5′-"+ATAC_PREAMP_FORWARD+"-3′",
    "<b>transposase adapter 2 / ATAC preamp reverse</b> — 5′-"+ATAC_PREAMP_REVERSE+"-3′",
    "<b>ATAC universal and barcode primers</b> — named in Methods without bases",
]
def sections(): return [
 ("Lyse one cell without disrupting its nucleus",[Row(chunks=[("cell → cytoplasmic RNA + intact nucleus","r1",False)])],"The nucleus is physically retained while cytoplasmic RNA enters the supernatant."),
 ("Separate the matched analytes",analyte_split("cytoplasmic RNA → Smart-seq2","nucleus → scATAC-seq"),"The two branches retain common cell provenance, not a covalent barcode."),
 ("Build the RNA branch",[Row(chunks=[("oligo(dT) RT → template switching → cDNA PCR → tagmentation","tso",False)])],"Smart-seq2 produces the transcriptome library."),
 ("Build the chromatin branch",[Row(chunks=[("nuclear chromatin → Tn5 tagmentation → indexed PCR","me",False)])],"The intact matched nucleus produces the accessibility library."),]


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cell=g.input("cell","one intact cell",MaterialKind.BIOLOGICAL,primary=True)
    cytoplasm=g.product("cytoplasm","RNA-containing cytoplasmic supernatant",MaterialKind.MOLECULAR,state=analyte_split("cytoplasmic RNA → Smart-seq2","nucleus → scATAC-seq")[:1])
    nucleus=g.product("nucleus","matched intact nucleus",MaterialKind.MOLECULAR,state=analyte_split("cytoplasmic RNA → Smart-seq2","nucleus → scATAC-seq")[1:])
    g.react("separate","Gently lyse the cell and separate cytoplasm from its nucleus",StepKind.SPLIT,((cell,InputRole.TEMPLATE),),(cytoplasm,nucleus),changes_molecule=False)

    oligo_dt=g.input("oligo_dt","published Smart-seq2 anchored oligo(dT) primer",MaterialKind.OLIGO,
                     state=Construct((Segment("anchored oligo(dT)",ss2.OLIGO_DT,
                                              placeholder=True),)))
    rt=g.input("reverse_transcriptase","template-switching reverse transcriptase",MaterialKind.CATALYST)
    ercc = g.input("ercc_spike_in", "ERCC RNA spike-in in the transferred supernatant",
                   MaterialKind.MOLECULAR, source=SOURCE_METHODS)
    duplex_reference = ss2.preamp_template(linker_inferred=False)
    first_strand_reference = Construct(complement_segments(tuple(duplex_reference)[3:]),
                                       name="Representative first-strand cDNA before switching")
    first_view = Scene()
    first_view.strand("first-strand cDNA", first_strand_reference, label=first_strand_reference.name)
    first_strand = g.product("first_strand", "Oligo(dT)-primed cytoplasmic first-strand cDNA",
                             MaterialKind.MOLECULAR, state=first_view, inferred=True)
    g.react("reverse_transcribe", "Prime and copy poly(A) RNA in the transferred supernatant",
            StepKind.REVERSE_TRANSCRIPTION,
            ((cytoplasm, InputRole.TEMPLATE), (ercc, InputRole.SPIKE_IN),
             (oligo_dt, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (first_strand,),
            reason="The drawing tracks endogenous cDNA. ERCC RNA is a separate input population.")
    tso=g.input("tso","published Smart-seq2 template-switch oligo",MaterialKind.OLIGO,
                state=Construct((Segment("scCAT template-switch oligo",
                                         ss2.ISPCR+ss2.TSO_LINKER+"GGG",
                                         placeholder=True),)))
    switched_reference = Construct(complement_segments(tuple(duplex_reference)),
                                  name="Representative switched first-strand cDNA")
    switched_view = Scene()
    switched_view.strand("first-strand cDNA", switched_reference,
                         label="INFERRED representative switched first-strand cDNA")
    switched=g.product("switched","template-switched first-strand cDNA",MaterialKind.MOLECULAR,
                       state=switched_view,chemical_state=switched_reference,inferred=True)
    g.react("template_switch","Copy the template-switch oligo onto the first-strand cDNA 3′ end",StepKind.TEMPLATE_SWITCHING,((first_strand,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(switched,))
    ispcr=g.input("ispcr","Published SMART/ISPCR primer",MaterialKind.OLIGO,
                  state=Construct((Segment("ISPCR",ss2.ISPCR),)))
    preamp_pol=g.input("preamp_polymerase","KAPA HiFi HotStart ReadyMix",MaterialKind.CATALYST)
    first_ispcr = PrimerExtension(
        switched_reference, ispcr.state, len(ss2.ISPCR),
        statement="The published ISPCR oligo binds the terminal copy of the complete SMART handle.")
    complementary_cdna = first_ispcr.product("Complement copied by ISPCR")
    duplex = Scene()
    duplex.strand("ISPCR copy", complementary_cdna, label=complementary_cdna.name)
    duplex.anneal("original", switched_reference, to="ISPCR copy",
                  pair=(tuple(switched_reference)[-1].name, tuple(complementary_cdna)[0].name),
                  label=switched_reference.name)
    founding = g.product("ispcr_duplex", "Representative founding ISPCR duplex",
                         MaterialKind.MOLECULAR, state=duplex,
                         chemical_state=complementary_cdna, inferred=True)
    ispcr_reagents = ((ispcr, InputRole.STRUCTURAL), (preamp_pol, InputRole.CATALYST))
    g.react("first_ispcr_copy", "INFERRED within preamplification — copy the switched first strand",
            StepKind.EXTENSION, ((switched, InputRole.TEMPLATE), *ispcr_reagents),
            (founding,), geometry=first_ispcr)
    amplified = g.product("amplified_cdna", "Preamplified full-length transcript cDNA",
                          MaterialKind.MOLECULAR, state=duplex, inferred=True)
    g.react("preamp", "Continue the 18-cycle cDNA preamplification with the same ISPCR stock",
            StepKind.PCR, ((founding, InputRole.TEMPLATE), *ispcr_reagents),
            (amplified,), geometry=ss2.ispcr_geometry(complementary_cdna))
    rna_xp = g.input("rna_xp_beads", "AMPure XP beads, 1:1 on KingFisher Flex",
                     MaterialKind.SELECTION)
    cleaned_cdna = g.product("cleaned_cdna", "Preamplified cDNA recovered in water",
                             MaterialKind.MOLECULAR, state=duplex, inferred=True)
    cDNA_waste = g.product("rna_preamp_waste", "Nonretained bead cleanup material",
                           MaterialKind.WASTE)
    g.react("clean_cdna", "Recover amplified cDNA with 1× XP beads and elute in water",
            StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (rna_xp, InputRole.SELECTION)),
            (cleaned_cdna, cDNA_waste), changes_molecule=False)
    g.discard(cDNA_waste, "Removed during the source bead cleanup.")
    rna_aliquot = g.product("rna_tagment_input", "Selected 2-ng amplified cDNA aliquot",
                            MaterialKind.MOLECULAR, state=cleaned_cdna.state)
    unused_cdna = g.product("rna_cdna_remainder", "Amplified cDNA outside the selected aliquot",
                            MaterialKind.MOLECULAR, state=cleaned_cdna.state)
    g.react("allocate_rna_tagmentation", "Take 2 ng of recovered cDNA for tagmentation",
            StepKind.SPLIT, ((cleaned_cdna, InputRole.TEMPLATE),), (rna_aliquot, unused_cdna),
            changes_molecule=False, source=SOURCE_METHODS)
    g.mark_terminal(Terminal(unused_cdna.id, Disposition.UNRESOLVED,
                             "The subsequent fate of any remaining cDNA is unassigned."))
    rna_adapter=g.input("rna_transposome","in-house Tn5 transposome for 2 ng amplified cDNA (loaded adapters not stated for this branch)",MaterialKind.ADAPTER,inferred=True,source=SOURCE_METHODS)
    rna_tn5=g.input("rna_tn5","in-house Tn5 transposase, 0.3 µl in 1x TAG buffer",MaterialKind.CATALYST)
    rna_tagged_state = selected_tn5_fragment("INFERRED — cDNA with Smart-seq2-compatible ends")
    rna_tagged_state.note("top", "The RNA-branch Tn5 order remains unassigned. "
                          "The candidate arms fit the cited Smart-seq2 amplification family.")
    rna_tagged = g.product("rna_tagged", "Tagmented cDNA in the source reaction mixture",
                           MaterialKind.MOLECULAR, state=rna_tagged_state, inferred=True)
    g.react("tagment_rna", "Tagment the selected cDNA aliquot", StepKind.TAGMENTATION,
            ((rna_aliquot, InputRole.TEMPLATE), (rna_adapter, InputRole.STRUCTURAL),
             (rna_tn5, InputRole.CATALYST)), (rna_tagged,))
    sds = g.input("rna_tn5_stop", "SDS treatment to release Tn5", MaterialKind.CONDITION)
    rna_template = g.product("rna_template", "Tagmented cDNA mixture after SDS release of Tn5",
                             MaterialKind.MOLECULAR, state=rna_tagged_state, inferred=True)
    g.react("release_rna_tn5", "Release Tn5 from tagged cDNA with SDS", StepKind.QUENCHING,
            ((rna_tagged, InputRole.TEMPLATE), (sds, InputRole.CONDITION)), (rna_template,))

    atac_adapter=g.input("atac_transposome","in-house Tn5 transposome whose adapters match the published preamp primers",MaterialKind.ADAPTER)
    atac_tn5=g.input("atac_tn5","in-house Tn5 transposase, 0.3 µl in 1x TAG buffer",MaterialKind.CATALYST)
    atac_tagged_state = selected_tn5_fragment("INFERRED — tagged genomic DNA matching printed primer arms")
    atac_tagmented = g.product("atac_tagmented", "Tagmented chromatin and other co-present products",
                               MaterialKind.MOLECULAR, state=atac_tagged_state, inferred=True)
    g.react("tagment_atac", "Tagment the matched nucleus for 15 min at 37 °C", StepKind.TAGMENTATION,
            ((nucleus, InputRole.TEMPLATE), (atac_adapter, InputRole.STRUCTURAL),
             (atac_tn5, InputRole.CATALYST)), (atac_tagmented,))
    edta = g.input("atac_tn5_stop", "EDTA/Tris stop at 50 °C", MaterialKind.CONDITION)
    stopped_atac = g.product("atac_stopped", "Stopped chromatin tagmentation mixture",
                             MaterialKind.MOLECULAR, state=atac_tagged_state, inferred=True)
    g.react("stop_atac_tn5", "Stop chromatin tagmentation with EDTA", StepKind.QUENCHING,
            ((atac_tagmented, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (stopped_atac,))
    carrier=g.input("carrier_plasmid","30 ng carrier plasmid DNA added with RLT Plus buffer",MaterialKind.MOLECULAR)
    rlt = g.input("atac_lysis_buffer", "3 µL RLT Plus buffer", MaterialKind.CONDITION)
    lysed = g.product("atac_lysate", "Lysed nuclear mixture containing transposed DNA and carrier",
                     MaterialKind.MOLECULAR, state=atac_tagged_state, inferred=True)
    debris = g.product("atac_lysis_debris", "Residual insoluble material in the lysis mixture",
                       MaterialKind.MOLECULAR)
    g.react("lyse_atac", "Lyse stopped nuclei in RLT Plus with carrier DNA",
            StepKind.SOLUBILIZATION,
            ((stopped_atac, InputRole.TEMPLATE), (carrier, InputRole.SPIKE_IN), (rlt, InputRole.CONDITION)),
            (lysed, debris))
    beads18=g.input("xp_beads_18","AMPure XP beads, 1:1.8 on KingFisher Flex",MaterialKind.SELECTION)
    atac_clean=g.product("atac_clean", "Purified transposed DNA with carrier plasmid",
                         MaterialKind.MOLECULAR, state=atac_tagged_state, inferred=True)
    atac_clean_waste=g.product("atac_clean_waste","bead supernatant: protein, buffer and unbound material",MaterialKind.WASTE)
    g.react("purify_atac", "Purify DNA with 1.8× XP beads and elute in water", StepKind.CLEANUP,
            ((lysed, InputRole.TEMPLATE), (debris, InputRole.TEMPLATE), (beads18, InputRole.SELECTION)),
            (atac_clean, atac_clean_waste))
    g.discard(atac_clean_waste, "Removed bead supernatant.")
    ad1=g.input("atac_adapter1","published transposase adapter 1 primer",MaterialKind.OLIGO,state=Construct((Segment("adapter 1",ATAC_PREAMP_FORWARD),)))
    ad2=g.input("atac_adapter2","published transposase adapter 2 primer",MaterialKind.OLIGO,state=Construct((Segment("adapter 2",ATAC_PREAMP_REVERSE),)))
    neb=g.input("atac_preamp_polymerase","NEBNext High-Fidelity 2x PCR Master Mix",MaterialKind.CATALYST)
    preamp_reagents = ((ad1, InputRole.STRUCTURAL), (ad2, InputRole.STRUCTURAL),
                       (neb, InputRole.CATALYST))
    filled = g.product("atac_filled", "Representative filled ATAC target in the carrier-containing mixture",
                       MaterialKind.MOLECULAR, state=ATAC, inferred=True, source=SOURCE_METHODS)
    g.react("atac_initial_hold", "INFERRED — fill selected transposed ends during the 72 °C hold",
            StepKind.EXTENSION, ((atac_clean, InputRole.TEMPLATE), *preamp_reagents),
            (filled,), source=SOURCE_METHODS)
    geometry = PCRGeometry.exact(
        filled.state,
        PCRPrimer("transposase adapter 1", ATAC_PREAMP_FORWARD,
                  anneal_nt=len(ATAC_PREAMP_FORWARD)),
        PCRPrimer("transposase adapter 2", ATAC_PREAMP_REVERSE,
                  anneal_nt=len(ATAC_PREAMP_REVERSE)),
        statement="Both published primers face inward on the representative gap-filled target.")
    g.annotate(DetailView(filled.id, "INFERRED — both ATAC preamplification primer sites",
                          geometry.statement, state=geometry.rows()))
    cycled = g.product("atac_cycled", "ATAC preamplification mixture after eight cycles",
                           MaterialKind.MOLECULAR, state=filled.state)
    g.react("atac_preamp", "Preamplify for eight cycles in the same reaction mix",
            StepKind.PCR, ((filled, InputRole.TEMPLATE), *preamp_reagents),
            (cycled,), geometry=geometry, source=SOURCE_METHODS)
    beads = g.input("xp_beads_10", "AMPure XP beads, 1:1 on KingFisher Flex",
                    MaterialKind.SELECTION)
    atac_pcr_input = Scene.duplex(
        cycled.state.segments,
        label="INFERRED — recovered preamplified ATAC daughter carrying both earlier adapter intervals",
    )
    atac_pcr_input.strand(
        "co-carried classes",
        [Segment("Unresolved earlier templates, carrier and side products",
                 "[earlier template and carrier recovery open]", placeholder=True)],
    )
    atac_pre = g.product("atac_preamplified", "Recovered ATAC preamplification material",
                         MaterialKind.MOLECULAR, state=atac_pcr_input, inferred=True)
    waste = g.product("preamp_cleanup_waste", "Nonretained bead cleanup material",
                      MaterialKind.WASTE)
    g.react("cleanup_atac_preamp", "Recover preamplified material with 1× XP beads",
            StepKind.CLEANUP, ((cycled, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (atac_pre, waste), changes_molecule=False, source=SOURCE_METHODS)
    g.discard(waste, "Nonretained cleanup material; native molecular partition remains unassigned")

    reviewed=["cell","separate","oligo_dt","reverse_transcriptase","reverse_transcribe","tso","template_switch","ispcr","preamp_polymerase","first_ispcr_copy","preamp","rna_xp_beads","clean_cdna","rna_transposome","rna_tn5","tagment_rna","rna_tn5_stop","release_rna_tn5","atac_transposome","atac_tn5","tagment_atac","atac_tn5_stop","stop_atac_tn5","carrier_plasmid","atac_lysis_buffer","lyse_atac","xp_beads_18","purify_atac","atac_adapter1","atac_adapter2","atac_preamp_polymerase","atac_initial_hold","atac_preamp","xp_beads_10","cleanup_atac_preamp","atac_preamplified"]
    reviewed.extend((ercc.id, "allocate_rna_tagmentation", rna_aliquot.id))
    def convert_for_bgiseq(prefix, linear, label):
        reference = ('Liu et al. sequencing Methods; Huang et al. 2017, Fig. 1 and '
                     'Sequencing library preparation, with the 2018 correction DOI 10.1093/gigascience/giy144.')
        qc = g.product(prefix + "_qubit_sample", "Library concentration sample for Qubit", MaterialKind.QC)
        measured = g.product(prefix + "_quantified_stock", "Linear library retained after quantification",
                             MaterialKind.MOLECULAR,state=linear.state)
        g.react(prefix + "_allocate_qubit", "Reserve a Qubit concentration sample",
                StepKind.SPLIT,((linear,InputRole.TEMPLATE),),(qc,measured),changes_molecule=False,
                source=SOURCE_METHODS)
        qubit = g.input(prefix + "_qubit_assay", "Qubit concentration assay",
                        MaterialKind.CONDITION, source=SOURCE_METHODS)
        quantity = g.product(prefix + "_qubit_result", "Measured library concentration",
                             MaterialKind.QC)
        concentration = g.product(prefix + "_measured_concentration", "Concentration of the selected library",
                                  MaterialKind.CONDITION)
        g.react(prefix + "_measure_qubit", "Measure the reserved linear-library aliquot",
                StepKind.GENERIC,((qc,InputRole.TEMPLATE),(qubit,InputRole.CONDITION)),
                (quantity, concentration),changes_molecule=False,source=SOURCE_METHODS)
        g.mark_terminal(Terminal(quantity.id,Disposition.QC,"Published concentration observation."))
        reviewed.extend((qubit.id,prefix + "_measure_qubit"))
        other = g.input(prefix + "_pool_companions", "Other contributions to the reported pool; membership open",
                        MaterialKind.MOLECULAR)
        pool = g.product(prefix + "_pool", "Pooled input containing the selected library",
                         MaterialKind.MOLECULAR, state=measured.state)
        g.react(prefix + "_pool_libraries", "Trace the selected library into the sequencing pool",
                StepKind.POOL, ((measured, InputRole.TEMPLATE), (other, InputRole.TEMPLATE),
                                 (concentration, InputRole.CONDITION)),
                (pool,), source=SOURCE_METHODS)
        aliquot = g.product(prefix + "_circle_aliquot", "2 pmol pooled input for circularization",
                            MaterialKind.MOLECULAR, state=pool.state)
        remainder = g.product(prefix + "_pool_remainder", "Pooled stock outside the circularization allocation, if any",
                              MaterialKind.MOLECULAR)
        g.react(prefix + "_allocate_circle_input","Select the pooled circularization input",
                StepKind.SPLIT,((pool,InputRole.TEMPLATE),),(aliquot,remainder),
                changes_molecule=False,source=SOURCE_METHODS)
        g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"Outside the traced allocation."))
        denaturation = g.input(prefix + "_denaturation", "Benchmark strand-separation condition",
                               MaterialKind.CONDITION, source="Huang et al. BGISEQ-500 WGS protocol, step 9")
        circle_parts = tuple(replace(part, inferred=True) for part in aliquot.state.strands["top"].segs)
        linear_candidate = g.product(
            prefix + "_circle_strand", "Conditional single-strand circle substrate",
            MaterialKind.MOLECULAR, state=Construct(circle_parts), inferred=True,
        )
        other_strand = g.product(
            prefix + "_other_strand", "Co-present complementary strand with unresolved fate",
            MaterialKind.MOLECULAR,
            state=Construct(aliquot.state.strands["bottom"].segs), inferred=True,
        )
        g.react(prefix + "_separate_strands", "INFERRED — expose the two linear strands before circle closure",
                StepKind.STRAND_SEPARATION, ((aliquot, InputRole.TEMPLATE),
                                             (denaturation, InputRole.CONDITION)),
                (linear_candidate, other_strand), source=reference)
        g.mark_terminal(Terminal(other_strand.id, Disposition.UNRESOLVED,
                                 "Co-present during the modeled separation. Native strand selection remains open."))
        ligase = g.input(prefix + "_circle_ligase", "BGISEQ circularization ligase", MaterialKind.CATALYST)
        splint = g.input(prefix + "_circle_splint", "Benchmark ligation splint with unresolved scCAT sequence",
                         MaterialKind.OLIGO, inferred=True, source=reference)
        circular = g.product(
            prefix + "_circle", "Closed ssDNA library from the selected pool",
            MaterialKind.MOLECULAR, inferred=True,
            state=closed_circle("INFERRED — selected library strand in the ssDNA circle",
                                circle_parts, closure_label="Native closure sequence unresolved"),
        )
        g.react(prefix + "_bgiseq", "Make ssDNA circles from the 2 pmol pooled input",
                StepKind.CIRCULARIZATION, ((linear_candidate, InputRole.TEMPLATE), (ligase, InputRole.CATALYST),
                                           (splint, InputRole.STRUCTURAL)),
                (circular,), geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The study reports ssDNA circles. The cited reference uses a splint; "
                              "its order and the actual study junction remain open."),
                source=reference)
        digestion_mix = g.input(prefix + "_post_ligation_digest", "Benchmark post-ligation digestion mix",
                                MaterialKind.CATALYST, inferred=True, source=reference)
        digest_source = "Huang et al., corrected BGISEQ-500 WGS library construction, steps 10–11"
        digested = g.product(prefix + "_circle_digest", "Circle retained in the benchmark digestion mixture",
                             MaterialKind.MOLECULAR, state=circular.state, inferred=True, source=digest_source)
        g.react(prefix + "_digest_circle_mix", "INFERRED — digest residual linear material after circularization",
                StepKind.DIGESTION, ((circular, InputRole.TEMPLATE), (digestion_mix, InputRole.CATALYST)),
                (digested,), changes_molecule=False, source=digest_source)
        stop_digest = g.input(prefix + "_circle_digest_stop", "Benchmark Digestion Stop Buffer",
                              MaterialKind.CONDITION, inferred=True, source=digest_source)
        stopped_digest = g.product(prefix + "_stopped_circle_digest",
                                   "Closed circle in the stopped benchmark digest",
                                   MaterialKind.MOLECULAR, state=digested.state, inferred=True,
                                   source=digest_source)
        g.react(prefix + "_quench_circle_digest", "INFERRED — stop the digest before bead recovery",
                StepKind.QUENCHING, ((digested, InputRole.TEMPLATE), (stop_digest, InputRole.CONDITION)),
                (stopped_digest,), changes_molecule=False, source=digest_source)
        purification = g.input(prefix + "_circle_beads", "Benchmark AMPure XP recovery and TE elution",
                               MaterialKind.SELECTION, inferred=True, source=digest_source)
        retained = g.product(prefix + "_retained_circle", "Purified circle available for DNB synthesis",
                             MaterialKind.MOLECULAR, state=circular.state, inferred=True)
        digest_waste = g.product(prefix + "_digest_waste", "Material removed by digestion and cleanup",
                                 MaterialKind.WASTE, inferred=True)
        g.react(prefix + "_recover_circle", "INFERRED — recover the circle in the cleared bead eluate",
                StepKind.CLEANUP, ((stopped_digest, InputRole.TEMPLATE), (purification, InputRole.SELECTION)),
                (retained, digest_waste), changes_molecule=False, source=digest_source)
        g.discard(digest_waste, "Removed from the retained benchmark circle fraction.")
        g.declare_reviewed_scope(
            (digestion_mix.id, digested.id, prefix + "_digest_circle_mix", stop_digest.id, stopped_digest.id,
             prefix + "_quench_circle_digest", purification.id, retained.id, prefix + "_recover_circle"),
            digest_source,
        )
        sequencing_reference = "Huang et al., corrected BGISEQ-500 Sequencing protocol, p. 3, steps 1–6 and RCA diagram."
        circle_qc = g.product(prefix + "_circle_qc_sample", "Purified circle sample for the benchmark Qubit check",
                              MaterialKind.MOLECULAR, state=retained.state, inferred=True)
        circle_stock = g.product(prefix + "_circle_stock", "Purified circles retained after QC sampling",
                                 MaterialKind.MOLECULAR, state=retained.state, inferred=True)
        g.react(prefix + "_allocate_circle_qc", "INFERRED — reserve a sample of the recovered circles for QC",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE),), (circle_qc, circle_stock),
                changes_molecule=False, source=sequencing_reference)
        circle_assay = g.input(prefix + "_circle_qc_assay", "Benchmark Qubit ssDNA assay for the purified circles",
                               MaterialKind.CONDITION, inferred=True, source=sequencing_reference)
        circle_quantity = g.product(prefix + "_circle_qc_result", "Measured circle concentration",
                                    MaterialKind.CONDITION, inferred=True)
        g.react(prefix + "_measure_circle_qc", "INFERRED — measure the purified circle concentration",
                StepKind.GENERIC, ((circle_qc, InputRole.ANALYTE), (circle_assay, InputRole.CONDITION)),
                (circle_quantity,), changes_molecule=False, source=sequencing_reference)
        rca_input = g.product(prefix + "_rca_aliquot", "6 ng of purified circles for benchmark RCA",
                              MaterialKind.MOLECULAR, state=circle_stock.state, inferred=True)
        circle_remainder = g.product(prefix + "_circle_remainder", "Purified circle stock outside the RCA allocation",
                                     MaterialKind.MOLECULAR, state=circle_stock.state, inferred=True)
        g.react(prefix + "_allocate_rca_input", "INFERRED — allocate the purified circles for rolling-circle synthesis",
                StepKind.SPLIT, ((circle_stock, InputRole.TEMPLATE), (circle_quantity, InputRole.CONDITION)),
                (rca_input, circle_remainder), changes_molecule=False, source=sequencing_reference)
        g.mark_terminal(Terminal(circle_remainder.id, Disposition.UNRESOLVED,
                                 "Any remaining circles are outside the traced benchmark allocation."))
        rca_primer = g.input(prefix + "_dnb_primer", "Benchmark RCA primer (order and contact open)",
                             MaterialKind.OLIGO, inferred=True, source=sequencing_reference)
        polymerase = g.input(prefix + "_dnb_polymerase", "DNB polymerase", MaterialKind.CATALYST)
        concatemer = Scene()
        repeat = complement_segments(circle_parts)
        concatemer.strand("DNB copy", repeat, repeat_template=True,
                          label="INFERRED — one representative repeat in the rolling-circle daughter")
        observed_windows = {
            "s7-side read-through window'": "Read 1-supported region",
            "s5-side read-through window'": "Read 2-supported region",
        }
        for segment in repeat:
            if segment.name in observed_windows:
                concatemer.mark("DNB copy", segment.name, observed_windows[segment.name])
        concatemer.note("DNB copy", "The illustrated repeat is complementary to the conditional "
                        "circle strand. The marks locate supported read-through regions. Native strand "
                        "selection, repeat count, closure sequence and sequencing sites remain open.")
        library = g.product(prefix + "_library", label + " BGISEQ-500 DNA nanoballs",
                            MaterialKind.LIBRARY, state=concatemer)
        g.react(prefix + "_dnb", "Generate DNA nanoballs by rolling-circle replication",
                StepKind.EXTENSION, ((rca_input, InputRole.TEMPLATE), (rca_primer, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)),
                (library,), source=sequencing_reference)
        stop = g.input(prefix + "_dnb_stop_buffer", "Benchmark DNB stopping buffer",
                       MaterialKind.CONDITION, inferred=True, source=sequencing_reference)
        completed = g.product(prefix + "_stopped_dnb", label + " nanoballs after RCA is stopped",
                              MaterialKind.LIBRARY, state=library.state, inferred=True)
        g.react(prefix + "_stop_dnb", "INFERRED — stop the nanoball amplification",
                StepKind.QUENCHING,
                ((library, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (completed,), changes_molecule=False, source=sequencing_reference)
        dnb_sample = g.product(prefix + "_dnb_qc_sample", "DNB sample for the benchmark concentration check",
                               MaterialKind.QC, inferred=True)
        dnb_stock = g.product(prefix + "_dnb_stock", label + " stopped nanoballs retained for loading",
                              MaterialKind.LIBRARY, state=completed.state, inferred=True)
        g.react(prefix + "_allocate_dnb_qc", "INFERRED — reserve a sample and retain the stopped nanoballs",
                StepKind.SPLIT, ((completed, InputRole.TEMPLATE),), (dnb_sample, dnb_stock),
                changes_molecule=False, source=sequencing_reference)
        dnb_assay = g.input(prefix + "_dnb_qc_assay", "Benchmark Qubit ssDNA assay",
                            MaterialKind.CONDITION, inferred=True, source=sequencing_reference)
        dnb_measurement = g.product(prefix + "_dnb_qc_result", "Measured nanoball concentration",
                                    MaterialKind.QC, inferred=True)
        loading_gate = g.product(prefix + "_dnb_loading_gate", "Benchmark loading criterion above 10 ng/µL",
                                 MaterialKind.CONDITION, inferred=True, source=sequencing_reference)
        g.react(prefix + "_measure_dnb_qc", "INFERRED — check the stopped nanoball concentration",
                StepKind.GENERIC, ((dnb_sample, InputRole.TEMPLATE), (dnb_assay, InputRole.CONDITION)),
                (dnb_measurement, loading_gate), changes_molecule=False, source=sequencing_reference)
        g.mark_terminal(Terminal(dnb_measurement.id, Disposition.QC, "Benchmark DNB concentration check."))
        loading_buffer = g.input(prefix + "_dnb_load_buffer", "Benchmark DNB loading buffer",
                                 MaterialKind.CONDITION, inferred=True, source=sequencing_reference)
        patterned = g.input(prefix + "_patterned_array", "Patterned array on the BGISEQ-500",
                            MaterialKind.CONDITION, source=SOURCE_METHODS)
        loaded = g.product(prefix + "_loaded_library", label + " DNA nanoballs on the patterned array",
                            MaterialKind.LIBRARY, state=dnb_stock.state)
        g.react(prefix + "_load_library", "Load the library nanoballs onto the patterned array",
                StepKind.GENERIC, ((dnb_stock, InputRole.TEMPLATE), (patterned, InputRole.CONDITION),
                                   (loading_gate, InputRole.CONDITION), (loading_buffer, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=SOURCE_METHODS + "; " + sequencing_reference)
        g.declare_reviewed_scope((patterned.id, prefix + "_load_library", loaded.id), SOURCE_METHODS)
        g.declare_reviewed_scope((prefix + "_allocate_circle_qc", circle_assay.id, prefix + "_measure_circle_qc",
                                  prefix + "_allocate_rca_input", rca_input.id,
                                  rca_primer.id, stop.id, completed.id, loading_buffer.id, dnb_sample.id,
                                  dnb_stock.id, dnb_assay.id, dnb_measurement.id, loading_gate.id, prefix + "_stop_dnb",
                                  prefix + "_allocate_dnb_qc", prefix + "_measure_dnb_qc"), sequencing_reference)
        deposited = DepositedReadLayout(
            HCT116_RUNS[prefix], (("Read 1", 50), ("Read 2", 50)), HCT116_FILE_INVENTORY,
        )
        g.sequence(loaded, SequencingPlan(acquired_roles=("Read 1", "Read 2"),
            read_lengths={"Read 1": 50, "Read 2": 50}, limitation=ENDPOINT_LIMITATION,
            deposited_reads=(deposited,)))
        g.declare_reviewed_scope(tuple(prefix + suffix for suffix in (
            "_allocate_qubit", "_pool_companions", "_pool", "_pool_libraries", "_allocate_circle_input", "_circle_ligase", "_circle",
            "_denaturation", "_separate_strands", "_circle_splint", "_bgiseq",
            "_digest_waste",
            "_dnb_polymerase", "_dnb", "_library",
        )), reference)

    endpoint_src=SOURCE_METHODS+" (endpoint primer sequence not published in the defining paper)"
    def endpoint(prefix,template,state,label,pcr_label,pcr_reason,polymerase_label):
        f=g.input(prefix+"_forward",label+" forward endpoint primer",MaterialKind.OLIGO,inferred=True,source=endpoint_src)
        r=g.input(prefix+"_reverse",label+" reverse endpoint primer",MaterialKind.OLIGO,inferred=True,source=endpoint_src)
        pol=g.input(prefix+"_polymerase",polymerase_label,MaterialKind.CATALYST)
        linear=g.product(prefix+"_linear",label+" linear double-stranded library before BGISEQ conversion",MaterialKind.MOLECULAR,state=state,inferred=True,source=endpoint_src)
        g.react(prefix+"_pcr",pcr_label,StepKind.PCR,((template,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(linear,),geometry=PCRGeometry.unavailable(template.state,reason=pcr_reason))
        convert_for_bgiseq(prefix, linear, label)
        reviewed.extend((f.id, r.id, pol.id, prefix + "_pcr", linear.id))
    rna_linear_state = outer_readthrough(RNA, read1_extension="", read2_extension="A")
    endpoint("rna",rna_template,rna_linear_state,"scCAT-seq transcriptome","PCR-amplify tagmented cDNA as in Smart-seq2",
             "The cited Smart-seq2 protocol specifies N5xx/N7xx. The scCAT-seq RNA-branch Tn5 "
             "adapter stock, selected primers and occupied sites remain unresolved.",
             "RNA-branch library PCR polymerase (not named)")
    rna_reference = ss2.nextera_index_geometry(RNA)
    g.annotate(DetailView(rna_template.id, "INFERRED — RNA-library primer contacts from cited Smart-seq2",
                          rna_reference.statement, state=rna_reference.rows()))
    sel=g.input("xp_size_select","AMPure XP size selection for 150–700 bp fragments",MaterialKind.SELECTION)
    indexed_atac_state = outer_readthrough(
        atac_pre.state.strands["top"].segs, read1_extension="GTC", read2_extension="AAG")
    indexed_atac_state.note("top", "Matched HCT116 read-through supports these short proximal windows. "
                                  "The full primer orders and exact barcode remain open.")
    atac_amp=g.product("atac_amplified","10–16-cycle universal/barcode-primer PCR product",
                       MaterialKind.MOLECULAR,state=indexed_atac_state,inferred=True,source=endpoint_src)
    u=g.input("atac_universal","ATAC universal primer, sequence unresolved",MaterialKind.OLIGO,inferred=True,source=endpoint_src)
    b=g.input("atac_barcode","ATAC barcode primer, sequence unresolved",MaterialKind.OLIGO,inferred=True,source=endpoint_src)
    stock = g.input("atac_final_master_mix", "25 µl NEBNext High-Fidelity 2× PCR Master Mix",
                    MaterialKind.MOLECULAR, source=SOURCE_METHODS)
    neb2 = g.product("atac_final_polymerase", "Polymerase in the supplied master mix",
                     MaterialKind.CATALYST)
    mix_components = g.product("atac_final_mix_components", "Other components of the same master mix",
                               MaterialKind.MOLECULAR)
    g.react("atac_final_mix_inventory", "Identify co-present master mix contributions",
            StepKind.GENERIC, ((stock,InputRole.TEMPLATE),), (neb2,mix_components),
            changes_molecule=False, source=SOURCE_METHODS)
    g.declare_reviewed_scope((stock.id, "atac_final_mix_inventory"), SOURCE_METHODS)
    g.react("atac_final_pcr","Amplify 10–16 more cycles with 20 µM universal and barcode primers (15 for one cell)",StepKind.PCR,((atac_pre,InputRole.TEMPLATE),(u,InputRole.STRUCTURAL),(b,InputRole.STRUCTURAL),(neb2,InputRole.CATALYST),(mix_components,InputRole.STRUCTURAL)),(atac_amp,),
            geometry=PCRGeometry.unavailable(atac_pre.state,reason="The recovered representative daughter carries the two printed preamplification "
                "adapter intervals. The oligo orders of the later universal and barcode primers "
                "are unresolved, so their occupied sites and added tails cannot be assigned."))
    g.annotate(DetailView(
        "atac_final_pcr", "Reference — H9 BGISEQ-500 indexing orders",
        "This same-author application has the two published ATAC preamplification "
        "orders and prints the fixed parts of the later universal and barcode primers. "
        "Its H9 example uses different reaction conditions. Its full orders and barcode "
        "remain unassigned for HCT116.", state=patent_atac_indexing()))
    atac_linear=g.product("atac_linear","size-selected ATAC library before BGISEQ conversion",MaterialKind.MOLECULAR,state=atac_amp.state,inferred=True,source=endpoint_src)
    atac_sel_waste=g.product("atac_size_waste","fragments outside 150–700 bp",MaterialKind.WASTE)
    g.react("atac_size_select","Size-select 150–700 bp with XP beads; elute in TE",StepKind.SELECTION,((atac_amp,InputRole.TEMPLATE),(sel,InputRole.SELECTION)),(atac_linear,atac_sel_waste));g.discard(atac_sel_waste,"removed by bead size selection")
    convert_for_bgiseq("atac", atac_linear, "scCAT-seq chromatin accessibility")
    g.annotate(DetailView(
        "atac_bgiseq", "Reference — splint pairing on compatible BGISEQ-500 tails",
        "A separate platelet application and the later MGI Ad153 sheet print this 24-base "
        "splint. Each half pairs with 12 bases of the same-author H9 strand. The Ad153 "
        "Read 1 primer also spans this reference seam. Its Read 2 primer lacks a full "
        "match on either strand. Native HCT116 seam and sequencing contacts remain open.",
        state=patent_splint_contact()))
    reviewed.extend(("xp_size_select", "atac_amplified", "atac_universal", "atac_barcode",
                     "atac_final_polymerase", "atac_final_pcr", "atac_linear", "atac_size_select"))
    g.declare_reviewed_scope(reviewed,SOURCE)
    return g.require_publishable()
