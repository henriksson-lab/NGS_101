"""Cao et al. sci-CAR RNA/ATAC co-assay."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, revcomp
seg=Segment
import illumina as il
import nextera as nx
import seqprimers as sp
from protocol_graph import DetailView, Disposition, Terminal
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import Drawing
from copy import deepcopy

TITLE="sci-CAR-seq — joint combinatorial RNA and ATAC profiling"
NOTES="01_sci-car-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1126/science.aau0730">Cao et al., <i>Science</i> (2018)</a>.'
SUMMARY="One intact nucleus receives a barcoded poly(dT) RT primer and a separately barcoded Tn5 adapter in the first plate; FACS redistribution supplies a second well index while RNA and ATAC aliquots become separate libraries."
CAVEAT=("<b>Source scope and inferred adapter sequences.</b> Step order, reagents, conditions, the RT primer (Read 1 partial arm, 8-N UMI, 10-bp RT index, T30VN), the RNA and ATAC P5/P7 PCR primers, the cycle numbers and the RNA read recipe come from the published Supplementary Materials (Materials and Methods, &#8216;Sample processing for cultured cells&#8217;, pp. 16&#8211;18); the article&#8217;s Fig. 1 legend assigns each identifier to a read. The supplementary table workbook (Tables S1&#8211;S13) holds analysis results, not oligos. Dotted segments remain inferred: the mosaic end of the &#8216;i7 only TDE1&#8217; adaptor on the RNA cDNA end (the P7 primer establishes only S7), the interior of the &#8216;indexed TDE1&#8217; ATAC transposons, which follows the Amini 2014 Table 4 architecture (connector, 8-nt index, extended mosaic end) because the article attributes transposase-complex preparation to that reference; the ATAC P5/P7 primers establish only the S5/S7 ends. ATAC libraries were read 51 + 51 with a custom recipe and &#8216;custom primers as previously described&#8217; (Cusanovich 2018, Methods p. 8). The predecessor specifies 50-base mates and both classes of barcode. Sci-CAR specifies 51-base mates. Cusanovich 2018 Supplementary Table S12 prints the four custom sequencing primers (Amini-based) used here; neither paper prints the ATAC index-read cycle counts. "
        "The initial 72 °C holds are drawn as inferred local gap-fill transitions during the reported PCR programs. Local end crops show gap filling. The primer view pairs both printed 3′ arms on one representative filled target per modality. The insert sequence and native end-class occupancy remain unassigned. "
        "RNA and ATAC first-round indexes are chemically distinct but map to the same first well; their second-round PCR indexes (carried by both PCR primers of each branch) likewise map to the same FACS well. "
        "<b>Variants not drawn:</b> PFA-fixed mouse-kidney nuclei are reverse-crosslinked (SDS, proteinase K, 65 &#176;C 16 h) after sorting and split before second-strand synthesis, which is then done on the AMPure-purified RNA portion only; &#8216;sci-RNA-seq only&#8217; and &#8216;sci-ATAC-seq only&#8217; control branches. "
        "<b>Published predecessor correction:</b> <a href=\"https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fng.3119/MediaObjects/41588_2014_BFng3119_MOESM2_ESM.xlsx\">Amini 2014 Supplementary Table 4</a>, Correction Notice and corrected rows 1–5, says the first five indexed Tn5 oligo rows were omitted from the original online table and restored on 20 May 2015. Their corrected 8-base i5 values are TATAGCCT, ATAGAGGC, CCTATCCT, GGCTCTGA and AGGCGAAG. This model uses generic index placeholders and does not assign those Amini members to sci-CAR; the inspected Cao 2018 supplementary materials print no barcode lists.")
RNA1=feature("rna_rt_well","cell_barcode","combinatorial",group="cell_id",part="RT well",whitelist="published sci-CAR RT primer plate")
ATAC1=feature("atac_tn5_well","cell_barcode","combinatorial",group="cell_id",part="Tn5 well (P5 side)",whitelist="published sci-CAR Tn5 plate")
UMI=feature("rna_umi","umi","random")
# Fig. 1 legend (PMC6571013 JATS line 475): RNA -- index 2 and read 1 cover the i5
# index, UMI and RT barcode; index 1 and read 2 cover the i7 index and cDNA.
# ATAC -- reads 1 and 2 cover genomic DNA; indices 1 and 2 cover the Tn5 and PCR
# barcodes.  Line 78: both PCR primers of each branch carry the second (PCR-well)
# index.  The published Supplementary Materials (NIHMS1033869-supplement-1.pdf,
# 'Sample processing for cultured cells', pp. 16-18; text twin lines 62-243) print
# the same primers, enzymes and cycles as the earlier-read GEO text, plus the steps
# GEO truncated (RNA/ATAC cleanups, ATAC sequencing recipe).  GEO GSE117089
# sample extraction protocol (author-deposited; identical in GSM3271040-45,
# geo-GSE117089-all-full.txt line 344488) prints the RT primer
# ACGACGCTCTTCCGATCT-N8-[10bp index]-T30VN, RNA P5 primer
# P5-[i5]-ACACTCTTTCCCTACACGACGCTCTTCCGATCT, ATAC P5 primer P5-[i5]-TCGTCGGCAGCGTC,
# P7 primer CAAGCAGAAGACGGCATACGAGAT-[i7]-GTCTCGTGGGCTCGG (both branches),
# 'i7 only TDE1' for cDNA tagmentation and the cycle numbers below.
GEO="GEO GSE117089 sample extraction protocol (author-deposited; GSM3271040-GSM3271045)"
SM="Cao 2018 Supplementary Materials, Materials and Methods, 'Sample processing for cultured cells' (NIHMS1033869-supplement-1.pdf pp. 16-18)"
AMINI = "Amini 2014 Supplementary Table 4 (doi:10.1038/ng.3119), cited by Cao 2018 line 140 for transposase-complex preparation"
# Amini Table 4 transposon architecture: S5 + connector A + 8-nt index + extension A + ME;
# S7 + connector B + 8-nt index + extension B + ME.
CONNECTOR_A="TCCACGC"; EXT_A="GCGATCGAGGACGGC"
CONNECTOR_B="CTGTCCCTGTCC"; EXT_B="CACCGTCTCCGCCTC"
# Cusanovich et al. 2018 Nature 555:538 (PMC5866720), Supplementary Table S12, is ref 29,
# which Cao 2018 cites for the ATAC "custom primers" and recipe.  Its "Sequencing Primers"
# sheet prints all four custom primers and its "Trasposon Oligos" sheet reprints the Amini
# indexed transposon oligos.  Its P5/P7 PCR-primer sheets use the same layouts as the
# sci-CAR primers, P5-[Barcode]-TCGTCGGCAGCGTC and P7-[Barcode]-GTCTCGTGGGCTCGG, with
# 10-nt barcodes.
CUSANOVICH = ("Cusanovich 2018 Supplementary Table S12 (doi:10.1038/nature25981, PMC5866720), "
              "cited by Cao 2018 (ref 29) for the ATAC custom sequencing primers")
PCR_INDEX_NT = 10
ATAC_R1=EXT_A+nx.ME
ATAC_R2=EXT_B+nx.ME
ATAC_PRIMERS=(
 sp.custom("Read 1","Read 1 sequencing primer (extended mosaic end A)",ATAC_R1,CUSANOVICH),
 sp.custom("Index 1 (i7)","Index 1 sequencing primer (reverse complement of extended mosaic end B)",revcomp(ATAC_R2),CUSANOVICH),
 sp.custom("Index 2 (i5)","Index 2 sequencing primer (reverse complement of extended mosaic end A)",revcomp(ATAC_R1),CUSANOVICH),
 sp.custom("Read 2","Read 2 sequencing primer (extended mosaic end B)",ATAC_R2,CUSANOVICH),
)

def _pcr_index(name,feat):
 """10-nt PCR-well index: inferred from the RNA 10/10 index cycles and the ref 29 plates."""
 return seg(name,"N"*PCR_INDEX_NT,"cbc",placeholder=True,inferred=True,feature=feat)

def rna_library():
 i5=feature("rna_pcr_i5","cell_barcode","combinatorial",group="cell_id",part="FACS/PCR well (i5)",whitelist="published sci-CAR PCR plate")
 i7=feature("rna_pcr_i7","cell_barcode","combinatorial",group="cell_id",part="FACS/PCR well (i7)",whitelist="published sci-CAR PCR plate")
 lib=Construct([seg("P5",il.P5,"p5"),_pcr_index("RNA PCR i5",i5),
  seg("TruSeq Read 1 arm (P5 primer tail + RT primer 18 nt)",il.TRUSEQ_READ1,"r1"),
  seg("UMI","U"*8,"umi",placeholder=True,feature=UMI),
  seg("RT well index","A"*10,"cbc",placeholder=True,feature=RNA1),
  seg("oligo(dT) and 3-prime cDNA tag","X"*38,placeholder=True),
  seg("unindexed Tn5 mosaic end",nx.ME_RC,"me",inferred=True),
  seg("Tn5 adaptor S7 (P7 primer 3' end)",nx.S7_RC,"s7"),
  Segment("RNA PCR i7'","N"*PCR_INDEX_NT,"cbc",True,inferred=True,feature=i7),
  seg("P7'",il.P7_RC,"p7")],name="sci-CAR RNA library")
 primers=(sp.TRUSEQ["R1"],sp.NEXTERA["I1"],sp.TRUSEQ["I2"],sp.NEXTERA["R2"])
 errors=sp.verify(lib,primers)
 if errors: raise ValueError("invalid sci-CAR RNA library: "+"; ".join(errors))
 return lib,primers

def atac_library():
 i5=feature("atac_pcr_i5","cell_barcode","combinatorial",group="cell_id",part="FACS/PCR well (i5)",whitelist="published sci-CAR PCR plate")
 i7=feature("atac_pcr_i7","cell_barcode","combinatorial",group="cell_id",part="FACS/PCR well (i7)",whitelist="published sci-CAR PCR plate")
 tn5_b=feature("atac_tn5_well_b","cell_barcode","combinatorial",group="cell_id",part="Tn5 well (P7 side)",whitelist="published sci-CAR Tn5 plate")
 lib=Construct([seg("P5",il.P5,"p5"),_pcr_index("ATAC PCR i5",i5),
  seg("S5 (ATAC P5 primer 3' end)",nx.S5,"s5"),seg("connector A",CONNECTOR_A,"r2",inferred=True),
  seg("Tn5 well index (P5 side)","A"*8,"cbc",placeholder=True,inferred=True,feature=ATAC1),
  seg("extension A",EXT_A,"r1",inferred=True),seg("ME",nx.ME,"me",inferred=True),
  seg("accessible DNA","X"*38,placeholder=True),
  seg("ME'",nx.ME_RC,"me",inferred=True),seg("extension B'",revcomp(EXT_B),"r1",inferred=True),
  Segment("Tn5 well index (P7 side)'","B"*8,"cbc",True,inferred=True,feature=tn5_b),
  seg("connector B'",revcomp(CONNECTOR_B),"r3",inferred=True),seg("S7' (P7 primer 3' end)",nx.S7_RC,"s7"),
  Segment("ATAC PCR i7'","N"*PCR_INDEX_NT,"cbc",True,inferred=True,feature=i7),
  seg("P7'",il.P7_RC,"p7")],name="sci-CAR ATAC library")
 errors=sp.verify(lib,ATAC_PRIMERS)
 if errors: raise ValueError("invalid sci-CAR ATAC library: "+"; ".join(errors))
 return lib,ATAC_PRIMERS

RNA,RNA_P=rna_library()
ATAC,ATAC_P=atac_library()
FINAL_LIBRARIES=(("RNA library",RNA,RNA_P,"INFERRED — the cDNA-end mosaic end (vendor 'i7 only TDE1' adaptor) and the 10-nt PCR-index windows (RNA 10/10 index cycles; ref 29 plates); P5/P7 primers, Read 1 arm, 8-N UMI and 10-bp RT index follow the published Supplementary Materials (pp. 16-17).","Fig. 1 legend: Read 1 covers the UMI and RT barcode, Index 2 the i5 PCR index, Index 1 the i7 PCR index and Read 2 the cDNA."),("ATAC library",ATAC,ATAC_P,"INFERRED — transposon interior (connector, Tn5 index, extended mosaic end) follows Amini 2014 Table 4 (the cited transposase-complex method); the supplementary materials call it 'indexed TDE1 enzyme (Illumina)' without bases. S5/S7 ends follow the printed PCR primers (Supplementary Materials p. 18).","Fig. 1 legend: Reads 1 and 2 cover genomic DNA; Index 1 and Index 2 each cover a Tn5 barcode and a PCR barcode."))
# Supplementary Materials p. 17 (and GEO GSE117089): RNA "Read 1: 18 cycles, Read 2: 52 cycles, Index 1: 10
# cycles, Index 2: 10 cycles" (NextSeq V2 75-cycle kit); ATAC p. 18 "paired end 51 bp
# reads with index reads that covered both the Tn5 barcode and the library amplification
# barcode", custom recipe and primers from ref 29 (index cycles not stated).
READ_LENGTHS={"RNA library":{"Read 1":18,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":52},"ATAC library":{"Read 1":51,"Read 2":51}}

def _rt_parts():
 return [seg("RT handle","ACGACGCTCTTCCGATCT"),seg("UMI","N"*8,"umi",placeholder=True,feature=UMI),seg("RT-well barcode","N"*10,"cbc",placeholder=True,feature=RNA1),seg("oligo(dT)VN","T"*30+"VN",placeholder=True),seg("native cDNA extent unassigned","[cDNA]",placeholder=True)]

def population(*, copied=False, tagged=False, ds=False, rna_tagged=False):
 sc=Scene()
 dna=[seg("genomic DNA","[chromatin DNA]",placeholder=True)]
 if tagged:
  # P5-side indexed transposon, Amini 2014 / Cusanovich 2018 Table S12 architecture.
  dna=[seg("Tn5 adaptor S5",nx.S5,"s5",inferred=True),seg("connector A",CONNECTOR_A,"r2",inferred=True),
       seg("first-well Tn5 index (P5 side)","N"*8,"cbc",placeholder=True,inferred=True,feature=ATAC1),
       seg("extension A",EXT_A,"r1",inferred=True),seg("ME",nx.ME,"me",inferred=True),*dna]
 sc.strand("dna",dna,label="independent ATAC population; native strand ends/gaps unassigned")
 sc.strand("rna",[seg("native RNA; fate through lysis/cleanup unassigned","[RNA]",placeholder=True)],label="RNA population")
 if copied:
  parts=_rt_parts()
  if rna_tagged: parts += [seg("cDNA i7-only TDE1 end; position and gap unassigned","[TDE1 end]",placeholder=True)]
  sc.strand("cdna",parts,label="cDNA RT-primer strand")
  if ds:
   sc.anneal("second",complement_segments(parts),"cdna",pair=(parts[0].name+"'",parts[0].name),label="second strand; native terminal extent unassigned",unpaired=tuple(x.name+"'" for x in parts if x.is_role_token()))
 return sc


def _local_end(adapter, body, *, filled, primer=None):
    """Selected transferred 5′ end and its recessed acceptor 3′ end."""
    gap = seg("target stagger", "N" * nx.TAGMENTATION_GAP, placeholder=True, inferred=True)
    core = seg("target body", body, placeholder=True, inferred=True)
    donor = [*adapter, gap, core]
    copied = complement_segments(donor if filled else [core])
    scene = Scene()
    scene.strand("transferred", donor, label="INFERRED — selected Tn5-tagged strand")
    scene.anneal("recessed", copied, to="transferred", pair=(core.name+"'", core.name),
                 unpaired=tuple(part.name for part in copied if part.placeholder),
                 label="local copied strand" if filled else "recessed 3′ end")
    scene.junction("transferred", adapter[-1].name, gap.name, "transferred Tn5→target bond")
    if not filled:
        scene.mark("transferred", gap.name, "9-nt stagger on the conditional reference")
        scene.arrow("recessed", "Copy toward the transferred 5′ handle")
    elif primer is None:
        scene.mark("recessed", adapter[0].name+"'", "copied primer-binding handle")
    else:
        _show_primer_binding(scene, "recessed", adapter[0].name+"'", primer)
    return scene


def _show_primer_binding(scene, template, anchor, primer, footprint=None, *, primer_id="PCR primer"):
    """Draw the printed 3′ arm landing on the checked local reference."""
    tail, arm = primer.segments[:-1], primer.segments[-1]
    if footprint is not None and footprint < len(arm.top):
        tail = [*tail, seg("unpaired portion of primer arm", arm.top[:-footprint], "r1")]
        arm = replace(arm, top=arm.top[-footprint:])
    scene.anneal(primer_id, [*tail, arm], to=template, pair=(arm.name, anchor),
                 label=primer.name, unpaired=tuple(part.name for part in tail))
    scene.arrow(primer_id, "Extend during index cycling")


def _local_end_scenes(prefix, *, filled, forward=None, reverse=None):
    """Regional classes in the same aliquot. Separate end crops leave linkage unassigned."""
    ends = []
    if prefix == "rna":
        donor = complement_segments(RNA.segments[6:8])
        ends.append(_local_end(donor, "[cDNA fragment]", filled=filled, primer=reverse))
        if forward is not None:
            rt = _rt_parts()[:2]
            rt_scene = Scene()
            rt_scene.strand("RT", rt, label="native RT-derived handle")
            rt_scene.anneal("RT complement", complement_segments(rt), to="RT",
                            pair=(rt[0].name+"'", rt[0].name), label="cDNA second strand")
            _show_primer_binding(rt_scene, "RT complement", rt[0].name+"'", forward, len(rt[0].top))
            ends.append(rt_scene)
    else:
        ends.append(_local_end(ATAC.segments[2:7], "[chromatin fragment]", filled=filled,
                               primer=forward))
        ends.append(_local_end(complement_segments(ATAC.segments[8:13]), "[chromatin fragment]",
                               filled=filled, primer=reverse))
    return ends


def _filled_reference(prefix):
    """Representative amplifiable class with unassigned insert length."""
    insert = seg("Variable insert", "[variable insert]", placeholder=True)
    if prefix == "rna":
        parts = [*_rt_parts()[:-1], insert, *RNA.segments[6:8]]
    else:
        parts = [*ATAC.segments[2:7], insert, *ATAC.segments[8:13]]
    return Construct(parts, name=f"sci-CAR {prefix.upper()} representative filled template")


def _paired_index_geometry(prefix, forward, reverse):
    template = _filled_reference(prefix)
    forward_arm = _rt_parts()[0].top if prefix == "rna" else nx.S5
    reverse_arm = nx.S7
    if not forward.top().endswith(forward_arm) or not reverse.top().endswith(reverse_arm):
        raise ValueError("The printed sci-CAR index primers must end in their declared binding arms")
    geometry = PCRGeometry.exact(
        template, PCRPrimer("P5 3′ footprint", forward_arm, len(forward_arm)),
        PCRPrimer("P7 3′ footprint", reverse_arm, len(reverse_arm)),
        statement="Both printed 3′ footprints land on the same representative filled target. "
                  "PCR-primer stocks separately carry the unpaired index and flow-cell tails.")
    scene = Scene.duplex(list(template), label=template.name,
                         unpaired=tuple(part.name+"'" for part in template if part.placeholder))
    _show_primer_binding(scene, "bottom", template.segments[0].name+"'", forward,
                         len(forward_arm), primer_id="P5 primer")
    _show_primer_binding(scene, "top", template.segments[-1].name, reverse,
                         len(reverse_arm), primer_id="P7 primer")
    return geometry, scene



def _mixed_end_drawing(ends):
    rows = [Row(chunks=[("Selected end crops in a mixed aliquot; other molecular classes are co-carried.",
                         None, False)])]
    for end in ends:
        rows.extend(end.rows())
    return Drawing(tuple(rows))


SHOW_READ_CONTENT=False
READ_SPECS={
 "RNA library":(sp.read_spec("Read 1",18,"N8 UMI + RT-well N10 barcode","extract"),sp.read_spec("Index 1 (i7)",10,"PCR-well i7 (10 nt, inferred)","extract"),sp.read_spec("Index 2 (i5)",10,"PCR-well i5 (10 nt, inferred)","extract"),sp.read_spec("Read 2",52,"RNA-derived cDNA","include")),
 "ATAC library":(sp.read_spec("Read 1",51,"genomic DNA; primer geometry conditional","include"),sp.read_spec("Index 1 (i7)","unassigned","Tn5 + PCR-well barcodes; index cycle count not printed (custom recipe, ref 29)","undetermined"),sp.read_spec("Index 2 (i5)","unassigned","Tn5 + PCR-well barcodes; index cycle count not printed (custom recipe, ref 29)","undetermined"),sp.read_spec("Read 2",51,"genomic DNA; primer geometry conditional","include"))}
READ_SPECS_NOTE=("The published Supplementary Materials specify the RNA mask and 51 bases from each ATAC mate. "
                 "The cited Cusanovich method uses 50-base mates and prints the four custom sequencing "
                 "primers (Table S12). Neither paper prints the ATAC index-read cycle counts.")


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nucleus=g.input("nucleus","intact nucleus containing accessible chromatin and poly(A) RNA",MaterialKind.BIOLOGICAL,state=population(),primary=True)
 rtprimer=g.input("rt_primer","well-indexed anchored oligo(dT) RT primer (Read 1 partial arm, 8-N UMI, 10-bp index, T30VN)",MaterialKind.OLIGO,source=SM,
  state=Construct([seg("TruSeq Read 1 partial arm","ACGACGCTCTTCCGATCT","r1"),seg("UMI","N"*8,"umi",placeholder=True,feature=UMI),
   seg("RT well index","A"*10,"cbc",placeholder=True,feature=RNA1),seg("oligo(dT)30","T"*30),seg("VN anchor","VN",placeholder=True)],name="sci-CAR RT primer"))
 rt=g.input("rt","SuperScript IV reverse transcriptase with RNaseOUT (primer/dNTP 55 °C 5 min, then 4→55 °C gradient)",MaterialKind.CATALYST,source=SM)
 copied=g.product("copied","nucleus retaining first-well-indexed cDNA and chromatin",MaterialKind.MOLECULAR,state=population(copied=True))
 g.react("reverse_transcribe","Index RNA by in-situ reverse transcription",StepKind.REVERSE_TRANSCRIPTION,((nucleus,InputRole.TEMPLATE),(rtprimer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(copied,))
 transposome=g.input("atac_transposome","well-indexed TDE1 (Illumina) in Nextera TD buffer, 55 °C 30 min; transposon bases not printed (Amini 2014 architecture, inferred)",MaterialKind.ADAPTER,inferred=True,source=AMINI)
 tn5=g.input("atac_tn5","Tn5 transposase",MaterialKind.CATALYST)
 tagged=g.product("tagged","nucleus carrying indexed cDNA and tagmented chromatin",MaterialKind.MOLECULAR,state=population(copied=True,tagged=True))
 twaste=g.product("tn5_waste","candidate non-library tagmentation products",MaterialKind.MOLECULAR)
 g.react("tagment_atac","Index accessible DNA by in-situ tagmentation",StepKind.TAGMENTATION,((copied,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,twaste)); g.mark_terminal(Terminal(twaste.id, Disposition.UNRESOLVED, 'Candidate non-library end classes remain with the nuclei and enter ATAC PCR. They lack the intended P5/P7 end combination; amplification and physical recovery are unresolved.'))
 atac_stop = g.input("atac_tagmentation_stop", "20 µL of 2× EDTA/spermidine stop solution",
                     MaterialKind.CONDITION, source=SM)
 stopped_atac = g.product("atac_tagmentation_stopped", "Nuclei after the ATAC tagmentation stop",
                           MaterialKind.MOLECULAR, state=tagged.state)
 g.react("stop_atac_tagmentation", "Stop ATAC tagmentation before pooling and sorting",
         StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE),(atac_stop, InputRole.CONDITION)),
         (stopped_atac,), changes_molecule=False, source=SM)
 facs=g.input("facs_wells","pool, DAPI stain (3 µM), singlet-gated FACS of 25 nuclei per well into 5 µL EB",MaterialKind.CONDITION,source=SM)
 redistributed=g.product("redistributed","uniquely redistributed indexed nuclei",MaterialKind.MOLECULAR,state=tagged.state)
 excluded=g.product("excluded","DAPI-gated doublets and unsorted nuclei",MaterialKind.WASTE)
 g.react("redistribute","Pool nuclei and redistribute them by FACS",StepKind.PARTITION,((stopped_atac,InputRole.TEMPLATE),(facs,InputRole.CONDITION)),(redistributed,excluded),changes_molecule=False); g.discard(excluded,"physically excluded by the sorter gate; barcode collisions between separately sorted nuclei remain in the wells and can only be recognised computationally")
 second_pol=g.input("second_polymerase","mRNA Second Strand Synthesis buffer and enzyme (NEB), 16 °C 180 min; no added primer is printed",MaterialKind.CATALYST,source=SM)
 ds=g.product("double_stranded","nuclei containing double-stranded cDNA and ATAC fragments",MaterialKind.MOLECULAR,state=population(copied=True,tagged=True,ds=True))
 g.react("second_strand","Make second-strand cDNA before lysis",StepKind.EXTENSION,((redistributed,InputRole.TEMPLATE),(second_pol,InputRole.CATALYST)),(ds,))
 binding_buffer=g.input("second_strand_stop_buffer","6 µL Zymo DNA binding buffer for 5 min at room temperature",MaterialKind.CONDITION,source=SM)
 stopped=g.product("second_strand_stopped","Mixed cDNA/ATAC preparation after stopping second-strand synthesis",
                   MaterialKind.MOLECULAR,state=ds.state)
 g.react("stop_second_strand","Stop second-strand synthesis with DNA binding buffer",
         StepKind.QUENCHING,((ds,InputRole.TEMPLATE),(binding_buffer,InputRole.CONDITION)),(stopped,),
         changes_molecule=False,source=SM)
 g.declare_reviewed_scope(("atac_tagmentation_stop","stop_atac_tagmentation",
                           "second_strand_stop_buffer","stop_second_strand"),SM)
 cleanup=g.input("cleanup","AMPure XP, elute in EB",MaterialKind.SELECTION,source=SM)
 purified=g.product("purified","12.5 µL bead-recovered mixed cDNA/ATAC material",MaterialKind.MOLECULAR,state=ds.state)
 cwaste=g.product("cleanup_waste","AMPure supernatant and washes",MaterialKind.WASTE)
 g.react("purify","AMPure-purify the stopped reaction",StepKind.CLEANUP,((stopped,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),(purified,cwaste),changes_molecule=False)
 g.discard(cwaste,"physical bead supernatant and washes; molecular-class depletion unassigned")
 rna=g.product("rna_branch","Mixed aliquot for RNA-directed reactions",MaterialKind.MOLECULAR,state=ds.state)
 atac=g.product("atac_branch","Mixed aliquot for ATAC-directed reactions",MaterialKind.MOLECULAR,state=ds.state)
 remainder=g.product("aliquot_remainder","0.5 µL nominal eluate remainder",MaterialKind.MOLECULAR,state=ds.state)
 aliquot=g.input("modality_allocation","6 µL per library preparation",MaterialKind.CONDITION,source=SM)
 g.react("split","Allocate separate aliquots for RNA and ATAC libraries",StepKind.SPLIT,((purified,InputRole.TEMPLATE),(aliquot,InputRole.CONDITION)),(rna,atac,remainder),changes_molecule=False)
 g.declare_reviewed_scope((aliquot.id,),SM)
 g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"Nominal 12.5 µL eluate minus two 6 µL aliquots; fate is not assigned."))
 rna_transposome=g.input("rna_transposome","unindexed cDNA transposome ('i7 only TDE1', 25 nM, Illumina) in Nextera TD buffer, 55 °C 5 min; adaptor bases not in inspected sources",MaterialKind.ADAPTER,source=SM)
 rna_tn5=g.input("rna_tn5","cDNA Tn5 transposase",MaterialKind.CATALYST)
 tagged_rna=g.product("tagged_rna","tagmented cell-indexed cDNA",MaterialKind.MOLECULAR,state=population(copied=True,tagged=True,ds=True,rna_tagged=True))
 rwaste=g.product("rna_tn5_waste","candidate non-library cDNA tagmentation products",MaterialKind.MOLECULAR)
 g.react("tagment_rna","Tagment second-strand cDNA",StepKind.TAGMENTATION,((rna,InputRole.TEMPLATE),(rna_transposome,InputRole.STRUCTURAL),(rna_tn5,InputRole.CATALYST)),(tagged_rna,rwaste)); g.mark_terminal(Terminal(rwaste.id, Disposition.UNRESOLVED, 'Candidate RNA-side products lacking the RT-primer end remain in the RNA PCR pool. The end-class calculation does not establish absence of amplification or physical removal.'))
 # Only the RNA-directed aliquot receives the source SDS/BSA/P7 incubation.
 p7=g.input("p7","P7-[i7]-S7, printed PCR reverse primer",MaterialKind.OLIGO,state=Construct([seg("P7",il.P7),seg("PCR i7","N"*PCR_INDEX_NT,"cbc",placeholder=True,inferred=True,feature=feature("pcr_i7","cell_barcode","combinatorial",group="cell_id",part="FACS well i7")),seg("S7",nx.S7)],name="sci-CAR P7 primer"),source=SM)
 release=g.input("rna_release","0.4 µL 1% SDS, 0.4 µL BSA; 55 °C 15 min with P7 primer",MaterialKind.CONDITION,source=SM)
 released=g.product("rna_released","RNA-directed mixture after transposase release",MaterialKind.MOLECULAR,state=tagged_rna.state)
 g.react("release_rna_tn5","Release Tn5 with SDS/BSA and P7",StepKind.THERMAL_TREATMENT,((tagged_rna,InputRole.TEMPLATE),(p7,InputRole.STRUCTURAL),(release,InputRole.CONDITION)),(released,),changes_molecule=False)
 tween=g.input("rna_tween","2 µL 10% Tween-20",MaterialKind.CONDITION,source=SM)
 quenched=g.product("rna_quenched","Quenched RNA-directed PCR mixture",MaterialKind.MOLECULAR,state=released.state)
 g.react("quench_rna_sds","Quench SDS before RNA-library PCR",StepKind.QUENCHING,
         ((released,InputRole.TEMPLATE),(tween,InputRole.CONDITION)),(quenched,),changes_molecule=False)
 g.declare_reviewed_scope(("rna_tween","quench_rna_sds"),SM)
 atac_p7 = g.input("atac_p7", "Separate P7 primer addition to the ATAC-directed wells",
                   MaterialKind.OLIGO, state=p7.state, source=SM)
 g.declare_reviewed_scope(("atac_p7",), SM)
 for prefix,template,library,primers,arm,ratio,anneal,gap in (("rna",quenched,RNA,RNA_P,il.TRUSEQ_READ1,"0.8×",66,5),("atac",atac,ATAC,ATAC_P,nx.S5,"1×",63,3)):
  f=g.input(prefix+"_p5","printed indexed P5 primer",MaterialKind.OLIGO,state=Construct([seg("P5",il.P5),seg("PCR i5","N"*PCR_INDEX_NT,"cbc",placeholder=True,inferred=True,feature=feature(prefix+"_pcr_i5","cell_barcode","combinatorial",group="cell_id",part="FACS/PCR well (i5)")),seg("source forward primer arm",arm)],name=prefix+" indexed P5 primer"),source=SM)
  pol=g.input(prefix+"_polymerase",f"NEBNext High-Fidelity 2× PCR Master Mix; 72 °C {gap} min, 18–22 cycles, {anneal} °C anneal",MaterialKind.CATALYST,source=SM)
  reverse_primer = p7 if prefix == "rna" else atac_p7
  ports=((f,InputRole.STRUCTURAL),(reverse_primer,InputRole.STRUCTURAL),(pol,InputRole.CATALYST))
  filled_ends=_local_end_scenes(prefix, filled=True)
  filled_state = deepcopy(template.state) if prefix == "rna" else _mixed_end_drawing(filled_ends)
  if prefix == "rna":
   filled_state.note("second", "The incoming mixture preserves the RT-derived complementary tract. "
                      "The filled distal TDE1 sequence remains unassigned.")
  filled=g.product(prefix+"_gap_filled","mixed aliquot after the initial hold; selected end classes shown",
                   MaterialKind.MOLECULAR,state=filled_state,inferred=True,source=SM)
  g.react(prefix+"_initial_extension",f"INFERRED — fill selected {prefix.upper()}-branch Tn5 gaps",
          StepKind.EXTENSION,((template,InputRole.TEMPLATE),*ports),(filled,),source=SM)
  g.annotate(DetailView(filled.id, f"{prefix.upper()} local transition before the initial hold",
      "INFERRED — standard Tn5 transfer geometry applied to the selected end classes. The local view leaves the nontransferred adapter strand and transposase occupancy open.",
      state=_mixed_end_drawing(_local_end_scenes(prefix, filled=False))))
  reference_geometry, primer_scene = _paired_index_geometry(prefix, f.state, reverse_primer.state)
  g.annotate(DetailView(filled.id, f"{prefix.upper()} paired PCR primer footprints",
      "INFERRED — the printed primers face inward on the same representative filled target. "
      "The 5′ primer tails carry the selected well indexes. The sample-specific insert and native mixture composition remain unassigned.",
      state=primer_scene))
  amp=g.product(prefix+"_amplified","indexed target products within mixed aliquot",MaterialKind.MOLECULAR,state=library)
  first_copy = PrimerExtension(reference_geometry.template, reverse_primer.state, len(nx.S7),
      "Copy the representative filled top strand from the printed indexed P7 primer.")
  second_copy = PrimerExtension(first_copy.product("Representative P7-initiated strand"),
      f.state, reference_geometry.forward.anneal_nt, "Copy the P7-initiated strand from the printed indexed P5 primer.")
  indexed_strand = second_copy.product("Representative strand carrying both PCR index regions")
  copied_scene = Scene()
  copied_scene.strand("indexed copy", list(indexed_strand), label=indexed_strand.name)
  residual=g.product(prefix+"_pcr_residual","co-carried other modality/RNA and off-target amplification products",MaterialKind.MOLECULAR,state=template.state)
  if prefix == "rna":
   geometry = StrandPCRGeometry(
       filled.state,
       (PCRStrandContact("second", f.id, f.state, len(_rt_parts()[0].top)),),
       "The source-printed forward primer lands on the retained complement of the RT-primer handle. "
       "This checks one local contact in the selected RNA-derived class. "
       "The TDE1-derived opposite contact and other molecular classes remain open.",
   )
  else:
   geometry = PCRGeometry.unavailable(
       filled.state, reason="The ATAC representative uses a cited adapter reference. "
                             "The physical TDE1 stock and native occupied contacts remain unresolved.")
  g.react(prefix+"_pcr",f"Copy the indexed tails and amplify the {prefix.upper()}-directed library",
          StepKind.PCR,((filled,InputRole.TEMPLATE),*ports),(amp,residual), geometry=geometry)
  g.annotate(DetailView(amp.id, f"{prefix.upper()} P7-initiated copy and reciprocal P5 copying",
      "INFERRED — on the representative target, P7 extension copies the interval carrying the P5 "
      "site. P5 extension on that daughter adds the i5 tail and copies the i7 tail. "
      "This shows one possible copying order on the selected reference.",
      state=Drawing(tuple(first_copy.rows() + second_copy.rows() + copied_scene.rows()))))
  peer_wells=g.input(prefix+"_peer_wells",f"Other indexed {prefix.upper()} wells in the same pool",
                     MaterialKind.MOLECULAR,source=SM)
  pool=g.product(prefix+"_pcr_pool",f"Pooled {prefix.upper()} PCR mixtures",
                 MaterialKind.MOLECULAR,state=library)
  pool_step=prefix+"_pool_pcr"
  g.react(pool_step,f"Pool the indexed {prefix.upper()} wells",StepKind.POOL,
          ((amp,InputRole.TEMPLATE),(residual,InputRole.TEMPLATE),(peer_wells,InputRole.TEMPLATE)),
          (pool,),source=SM,changes_molecule=False)
  g.declare_reviewed_scope((peer_wells.id,pool_step),SM)
  beads=g.input(prefix+"_beads",ratio+" AMPure XP after pooling",MaterialKind.SELECTION,source=SM)
  recovered=g.product(prefix+"_recovered","pooled bead-recovered indexed material",MaterialKind.LIBRARY if prefix=="rna" else MaterialKind.MOLECULAR,state=library)
  waste=g.product(prefix+"_cleanup_waste","bead supernatant/washes",MaterialKind.WASTE)
  g.react(prefix+"_cleanup","Purify the pool with "+ratio+" AMPure",StepKind.CLEANUP,((pool,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(recovered,waste),changes_molecule=False)
  g.discard(waste,"physical bead supernatant/washes; off-target polymer class recovery unassigned")
  if prefix=="atac":
   gel=g.input("atac_gel","gel extraction excluding fragments below 200 bp",MaterialKind.SELECTION,source=SM)
   final=g.product("atac_library","gel-recovered ATAC library",MaterialKind.LIBRARY,state=library)
   rejected=g.product("atac_gel_waste","gel size fraction not recovered",MaterialKind.WASTE)
   g.react("atac_size_select","Gel-extract ATAC fragments above 200 bp",StepKind.SELECTION,((recovered,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(final,rejected),changes_molecule=False)
   g.discard(rejected,"physically excluded gel size fraction")
  else:
   final=recovered
  qc_source = SM + ' (cDNA and chromatin accessibility library preparation)'
  concentration = g.product(prefix + '_qubit_aliquot', 'Separate library concentration aliquot',
                            MaterialKind.QC, state=final.state)
  sizing = g.product(prefix + '_page_aliquot', 'Separate library visualization aliquot',
                     MaterialKind.QC, state=final.state)
  retained = g.product(prefix + '_sequencing_stock', 'Library retained for sequencing',
                       MaterialKind.LIBRARY, state=final.state)
  allocation = prefix + '_qc_split'
  g.react(allocation, 'Reserve analytical aliquots and retain the remaining library', StepKind.SPLIT,
          ((final, InputRole.TEMPLATE),), (concentration, sizing, retained),
          source=qc_source, changes_molecule=False)
  for suffix, sample, instrument in (
      ('qubit', concentration, 'Qubit concentration measurement'),
      ('page', sizing, '6% TBE-PAGE visualization'),
  ):
   key = prefix + '_' + suffix
   machine = g.input(key + '_instrument', instrument, MaterialKind.CONDITION, source=qc_source)
   result = g.product(key + '_result', instrument + ' result', MaterialKind.QC)
   g.react(key, instrument, StepKind.GENERIC,
           ((sample, InputRole.TEMPLATE), (machine, InputRole.CONDITION)), (result,),
           source=qc_source, changes_molecule=False)
   g.mark_terminal(Terminal(result.id, Disposition.QC, 'Separate analytical aliquot.'))
   g.declare_reviewed_scope((key, machine.id), qc_source)
  g.declare_reviewed_scope((allocation, retained.id), qc_source)
  lengths=READ_LENGTHS["RNA library" if prefix=="rna" else "ATAC library"]
  acquired=tuple(lengths) if prefix=="rna" else ("Read 1","Read 2","Index 1 (i7)","Index 2 (i5)")
  read_uses={"Read 1":"extract" if prefix=="rna" else "include", "Read 2":"include",
             "Index 1 (i7)":"extract", "Index 2 (i5)":"extract"}
  g.sequence(retained,SequencingPlan(library=library,primers=tuple(primers),acquired_roles=acquired,
                                     read_lengths=lengths,read_uses=read_uses))
 g.declare_reviewed_scope(REVIEWED_TARGETS,SOURCE)
 return g.require_publishable()

REVIEWED_TARGETS=("nucleus","rt_primer","rt","reverse_transcribe","atac_transposome","atac_tn5","tagment_atac","facs_wells","redistribute","second_polymerase","second_strand","cleanup","purify","split","rna_transposome","rna_tn5","tagment_rna","p7","rna_release","release_rna_tn5","rna_p5","rna_polymerase","rna_initial_extension","rna_pcr","rna_beads","rna_cleanup","rna_recovered","atac_p5","atac_polymerase","atac_initial_extension","atac_pcr","atac_beads","atac_cleanup","atac_gel","atac_size_select","atac_library")
