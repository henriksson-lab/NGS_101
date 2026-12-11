"""M3-seq molecular model from the paper's Supplementary Table 3."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Row, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)

TITLE="M3-seq — multiplexed microbial single-cell RNA-seq"
NOTES="01_m3-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41564-023-01462-3">McNulty et al., <i>Nature Microbiology</i> (2023)</a>.'
SUMMARY="Random in-situ RT supplies a plate barcode and UMI; 10x ATAC droplets ligate a second barcode, followed by Tn5/T7 amplification and post hoc RNase-H rRNA depletion."
CAVEAT="The published RT, bridge, amplification, Tn5 and indexing oligos are shown exactly. The 10x ATAC vendor distributes the 16-base barcode whitelist; BC2 remains a role token because the barcode acquired by a particular cell varies by experiment."

UMI_FEATURE=feature("m3seq_umi","umi","random")
BC1_FEATURE=feature("m3seq_bc1","cell_barcode","combinatorial",group="m3seq_cell",part="RT plate")
BC2_FEATURE=feature("m3seq_bc2","cell_barcode","combinatorial",group="m3seq_cell",part="10x droplet")
I7_FEATURE=feature("m3seq_i7","sample_index","fixed")
BC1_EXAMPLE="AAGTGATTAGCAA"
I7_PRIMER_INDEX="TGCCTCTT"
I7_EXAMPLE=revcomp(I7_PRIMER_INDEX)
BRIDGE="CGTCGTGTAGGGAAAGAGTGTGACGCTGCCGACGA"
P5_PRIMER="AATGATACGGCGACCACCGAGA"
SHORT_P5="ACGGCGACCACCGAGA"
SMART_PRIMER=rt.SMART_HANDLE
S3_RANDOMER=rt.SMART_HANDLE+"GAATNNNGGNNN"
# oBW168 (Table S3-Standard oligos): T7 promoter TAATACGACTCACTATAG, one G, s7, then AG
# (the first two mosaic-end bases). An earlier model wrote GGG+s7 and so had one extra G.
T7_S7="TAATACGACTCACTATAGG"+nx.S7+"AG"
SMART_PCR=rt.SMART_HANDLE  # oDS028 AAGCAGTGGTATCAACGCAGAGT
TN5_OLIGOS=(nx.ME_RC,nx.S7+nx.ME)  # oDS029 (/5Phos/) and oDS030

def seg(name,top,tag=None,**kw):
 kw.setdefault("feature",{"UMI":UMI_FEATURE,"BC1":BC1_FEATURE,
                           "BC2":BC2_FEATURE,"i7":I7_FEATURE}.get(name))
 return Segment(name,top,tag,**kw)

def rt_primer():
 return [seg("TruSeq Read 1",il.TRUSEQ_READ1,"r1"),
         seg("UMI","N"*8,"umi",placeholder=True),
         seg("BC1",BC1_EXAMPLE,"cbc"),
         seg("random hexamer","N"*6,placeholder=True)]

def bead_oligo():
 return [seg("P5",il.P5,"p5"),seg("BC2","B"*16,"cbc",placeholder=True,inferred=True),
         seg("s5",nx.S5,"s5")]

def bridge_oligo():
 return [seg("RT-primer bridge",BRIDGE[:21]),seg("bead bridge",BRIDGE[21:])]

def rt_scene():
 sc=Scene()
 sc.strand("RT product", [*rt_primer(),seg("cDNA","X"*32,placeholder=True)],
           label="First strand with the Table S3 Barcode 1 example",mod5="p")
 sc.anneal("template RNA",
           [seg("copied RNA interval","X"*32,placeholder=True),
            seg("RNA opposite hexamer","N"*6,placeholder=True)],
           to="RT product",pair=("copied RNA interval","cDNA"),label="RNA template")
 return sc

def ligation_ready_scene(rt_product):
 sc=Scene()
 sc.strand("bead oligo",bead_oligo(),label="10x scATAC gel-bead oligo")
 sc.anneal("bridge",bridge_oligo(),to="bead oligo",pair=("bead bridge","s5"),
           label="oDS025 DNA bridge",mod3="ddC")
 rt_segments=rt_product.strands["RT product"].segs
 checked_read1=seg("Read 1 splint contact",il.TRUSEQ_READ1[:21],"r1")
 rest_read1=seg("Remaining Read 1 handle",il.TRUSEQ_READ1[21:],"r1")
 sc.anneal("RT product",[checked_read1,rest_read1,*rt_segments[1:]],to="bridge",
           pair=(checked_read1.name,"RT-primer bridge"),
           label="Round-one cDNA at the nick",mod5="p",above=True)
 if sc.strands["bead oligo"].end()!=sc.strands["RT product"].col:
  raise ValueError("the M3-seq bridge must place both termini at the nick")
 sc.ligation_end("bead oligo","s5",kind="splinted",polarity="3-prime",owner="adapter",
                 text="bead s5 3′-OH at the nick")
 sc.ligation_end("RT product",checked_read1.name,kind="splinted",polarity="5-prime",owner="substrate",
                 text="RT-primer 5′ phosphate at the nick")
 sc.note("RT product","Local contact view. The RNA template lies outside the ligation drawing.")
 return sc

def ligation_scene(ready):
 joined=[*ready.strands["bead oligo"].segs,*ready.strands["RT product"].segs]
 sc=Scene();sc.strand("product",joined,label="BC2–BC1 ligation product")
 sc.anneal("bridge",ready.strands["bridge"].segs,to="product",pair=("bead bridge","s5"),
           label="oDS025 DNA bridge",mod3="ddC")
 sc.junction("product","s5","Read 1 splint contact")
 return sc

def amplified_cdna(insert_nt=32):
 return Construct([*bead_oligo(),*rt_primer(),seg("cDNA","X"*insert_nt,placeholder=True),
                   seg("S3 randomer handle reverse complement",revcomp(SMART_PRIMER),"tso")],
                  "M3-seq full-length amplified cDNA")

def tagmented_template(insert_nt=32):
 return Construct([*bead_oligo(),*rt_primer(),seg("cDNA","X"*insert_nt,placeholder=True),
                   seg("mosaic end reverse complement",nx.ME_RC,"me"),
                   seg("s7 reverse complement",nx.S7_RC,"s7")],
                  "M3-seq selected Read-2-only Tn5 fragment")

def final_library(insert_nt=32):
 lib=Construct([*bead_oligo(),*rt_primer(),seg("cDNA","X"*insert_nt,placeholder=True),
                seg("mosaic end reverse complement",nx.ME_RC,"me"),
                seg("s7 reverse complement",nx.S7_RC,"s7"),
                seg("i7",I7_EXAMPLE,"cbc"),seg("P7 reverse complement",il.P7_RC,"p7")],
               "M3-seq RNA library")
 problems=sp.verify(lib,SEQ_PRIMERS)
 if problems: raise ValueError("invalid M3-seq final construct: "+"; ".join(problems))
 return lib

INDEX2_FROM_P5=sp.custom("Index 2 (i5)","flow-cell P5 oligo (forward-strand workflow)",
                         il.P5,"Illumina forward-strand indexed sequencing",
                         "The 30-cycle i5 read traverses s5 and the 16-base droplet barcode.")
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.NEXTERA["I1"],INDEX2_FROM_P5,sp.NEXTERA["R2"])
FINAL_LIBRARY=final_library()
FINAL_CAPTION="The final cDNA library retains the round-one barcode, round-two barcode and UMI through T7 amplification and depletion."
SEQUENCING_INTRO="Read cycles recover the combinatorial cell identity, UMI and bacterial transcript insert."
READ_LENGTHS={"Read 1":26,"Index 1 (i7)":8,"Index 2 (i5)":30,"Read 2":74}
READ_USES={"Read 1":"extract","Index 1 (i7)":"demultiplex",
           "Index 2 (i5)":"extract","Read 2":"include"}
SHOW_READ_CONTENT=True
INITIAL_ROWS=(Row(chunks=[("fixed bacterial cells containing total RNA",None,False)]),)
INITIAL_NAME="Fixed bacterial cells"

def oligos():
 return (
  f"Barcode 1 RT primer — 5′-/5Phos/{il.TRUSEQ_READ1}{'N'*8}{BC1_EXAMPLE}{'N'*6}-3′",
  f"oDS025 bridge — 5′-{BRIDGE}/3ddC/-3′",
  f"oDS028 S³-handle PCR primer — 5′-{SMART_PCR}-3′",
  f"oBW140 S³ randomer — 5′-{S3_RANDOMER}-3′",
  f"oBW170 P5 primer — 5′-{P5_PRIMER}-3′",
  f"oBW171 short P5 primer — 5′-{SHORT_P5}-3′",
  f"oDS029 Tn5 mosaic end — 5′-/5Phos/{nx.ME_RC}-3′",
  f"oDS030 Read-2-only transposon strand — 5′-{nx.S7}{nx.ME}-3′",
  f"oBW168 T7–s7 primer — 5′-{T7_S7}-3′",
  f"oBW176 representative indexed P7–s7 primer — 5′-{il.P7}{I7_PRIMER_INDEX}{nx.S7}-3′",
 )

def _spri(g,ident,template,ratio,label,state=None,kind=MaterialKind.MOLECULAR):
 beads=g.input(ident+"_beads",ratio+" SPRI",MaterialKind.SELECTION)
 kept=g.product(ident+"_kept",label,kind,state=state)
 waste=g.product(ident+"_waste",ratio+" SPRI supernatant",MaterialKind.WASTE)
 g.react(ident,"Recover "+label,StepKind.CLEANUP,
         ((template,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(kept,waste))
 g.discard(waste,"unbound material removed by the bead cleanup")
 return kept


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cells=g.input("fixed_cells","fixed laboratory E. coli MG1655 cells",MaterialKind.BIOLOGICAL,
               state=INITIAL_ROWS,primary=True)
 rt_oligo=g.input("indexed_rt_primer","/5Phos/ BC1/UMI random RT primer (Barcode 1 shown, Table S3-RT oligos)",MaterialKind.OLIGO,
                   state="".join(x.top for x in rt_primer()))
 rt=g.input("reverse_transcriptase","Maxima H Minus reverse transcriptase (7.5% PEG 8000)",MaterialKind.CATALYST)
 cdna=g.product("bc1_cdna","BC1- and UMI-tagged bacterial cDNA:RNA hybrids in cells",MaterialKind.MOLECULAR,
                state=rt_scene())
 g.react("in_situ_rt","First-strand cDNA gains the plate barcode and UMI",
         StepKind.REVERSE_TRANSCRIPTION,
         ((cells,InputRole.TEMPLATE),(rt_oligo,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),
         (cdna,))
 droplet=g.input("droplet_condition","Chromium scATAC v1.1 Chip H with Ampligase buffer, reducing agent B and oDS025",
                 MaterialKind.CONDITION)
 occupied=g.product("occupied_droplets","droplets containing BC1-tagged cells and beads",
                    MaterialKind.MOLECULAR,state=cdna.state)
 empty=g.product("excluded_droplets","empty or unusable droplets",MaterialKind.WASTE)
 g.react("partition","Pool, then partition indexed cells into 10x ATAC droplets",StepKind.PARTITION,
         ((cdna,InputRole.TEMPLATE),(droplet,InputRole.CONDITION)),(occupied,empty),
         changes_molecule=False)
 g.discard(empty,"empty and unusable droplets do not yield retained molecules")
 bc2=g.input("bc2_adapter","commercial 10x ATAC BC2 gel-bead oligo",MaterialKind.ADAPTER,
             inferred=True,source="10x CG000209 v1.1 guide and Cell Ranger ATAC barcode whitelist; experiment-specific barcode assignment")
 bridge=g.input("bridge_oligo","oDS025 bridge (3′-ddC)",MaterialKind.OLIGO,state=BRIDGE)
 ligase=g.input("dna_ligase","Ampligase thermostable DNA ligase (2.3 U/µl)",MaterialKind.CATALYST)
 ready=ligation_ready_scene(occupied.state)
 dual=g.product("dual_barcoded_cdna","BC1/BC2-tagged bacterial cDNA",MaterialKind.MOLECULAR,
                state=ligation_scene(ready))
 g.react("ligate_bc2","The droplet barcode joins the first strand",StepKind.LIGATION,
         ((occupied,InputRole.TEMPLATE),(bc2,InputRole.STRUCTURAL),(bridge,InputRole.STRUCTURAL),
          (ligase,InputRole.CATALYST)),(dual,),
         geometry=AdapterLigationGeometry.known(
             "splinted",ready,
             statement="Supplementary Table 3 prints oDS025; its two arms are the reverse complement of s5 plus the first 21 bases of the phosphorylated RT primer."))
 lysis=g.input("lysis","recovery agent; Lysis-T + proteinase K, 55 °C 1 h",MaterialKind.CONDITION)
 lysed=g.product("lysed_hybrids","released DNA:RNA hybrid library",MaterialKind.MOLECULAR,state=dual.state)
 g.react("break_and_lyse","Break emulsions, reverse-crosslink and lyse cells",StepKind.DEPROTEINIZATION,
         ((dual,InputRole.TEMPLATE),(lysis,InputRole.CONDITION)),(lysed,))
 silane=g.input("silane","Dynabeads MyOne Silane in 10x cleanup buffer; 2 × 80% ethanol",MaterialKind.SELECTION)
 hybrids=g.product("isolated_hybrids","silane-purified DNA:RNA hybrid library",MaterialKind.MOLECULAR,state=dual.state)
 silane_waste=g.product("silane_waste","silane bead supernatant and washes",MaterialKind.WASTE)
 g.react("silane_cleanup","Isolate hybrid libraries on silane beads",StepKind.CLEANUP,
         ((lysed,InputRole.TEMPLATE),(silane,InputRole.SELECTION)),(hybrids,silane_waste))
 g.discard(silane_waste,"unbound material removed by the silane cleanup")
 rnaseh_strip=g.input("rnase_h_strip","RNase H (NEB M0297), 37 °C 30 min",MaterialKind.CATALYST)
 single_view=Scene()
 single_view.strand("dual-barcoded cDNA",dual.state.strands["product"].segs)
 single_view.note("dual-barcoded cDNA",
                  "Retained cDNA is shown. Recovery of the DNA bridge remains unassigned.")
 single=g.product("single_stranded_cdna","single-stranded dual-barcoded cDNA",MaterialKind.MOLECULAR,state=single_view)
 rna_frag=g.product("hybrid_rna_fragments","RNase-H-degraded template RNA",MaterialKind.WASTE)
 g.react("strip_rna","Strip template RNA with RNase H",StepKind.DIGESTION,
         ((hybrids,InputRole.TEMPLATE),(rnaseh_strip,InputRole.CATALYST)),(single,rna_frag))
 g.discard(rna_frag,"degraded RNA is removed by the following 1.8× SPRI")
 single=_spri(g,"spri_after_rnaseh",single,"1.8×","purified single-stranded cDNA",single_view)
 random_primer=g.input("random_second_strand_primer","S³ randomer oBW140",MaterialKind.OLIGO,state=S3_RANDOMER)
 klenow=g.input("klenow","Klenow fragment (3′→5′ exo−), PEG 8000",MaterialKind.CATALYST)
 second_strand_conditions=g.input("second_strand_conditions","37 °C for 60 min",MaterialKind.CONDITION)
 ds=g.product("double_stranded_cdna","double-stranded dual-indexed cDNA",MaterialKind.MOLECULAR,
              state=amplified_cdna())
 g.react("second_strand","Use the S³ randomer to synthesize the second cDNA strand",StepKind.EXTENSION,
         ((single,InputRole.TEMPLATE),(random_primer,InputRole.STRUCTURAL),
          (klenow,InputRole.CATALYST),(second_strand_conditions,InputRole.CONDITION)),(ds,))
 ds=_spri(g,"spri_after_second_strand",ds,"1.8×","purified double-stranded cDNA",ds.state)
 gex_p5=g.input("gex_forward","oBW170 P5 primer",MaterialKind.OLIGO,state=P5_PRIMER)
 gex_smart=g.input("gex_reverse","oDS028 S³-handle primer",MaterialKind.OLIGO,state=SMART_PCR)
 q5=g.input("q5","Q5 High-Fidelity 2× master mix",MaterialKind.CATALYST)
 gex=g.product("gex_library","full-length GEX library",MaterialKind.MOLECULAR,state=amplified_cdna())
 g.react("gex_pcr","Amplify the full-length library with oBW170 + oDS028 (14 cycles)",StepKind.PCR,
         ((ds,InputRole.TEMPLATE),(gex_p5,InputRole.STRUCTURAL),(gex_smart,InputRole.STRUCTURAL),
          (q5,InputRole.CATALYST)),(gex,),
         geometry=PCRGeometry.exact(amplified_cdna(),PCRPrimer("oBW170 P5",P5_PRIMER),
             PCRPrimer("oDS028",SMART_PCR),
             statement="Methods, second-strand cDNA synthesis: Q5 PCR with oDS028 and oBW170, 14 cycles."))
 gex=_spri(g,"spri_gex_1",gex,"1.2×","once-purified GEX library",gex.state)
 gex=_spri(g,"spri_gex_2",gex,"1.2×","GEX library after primer-dimer removal",gex.state)
 tn5_adapter=g.input("tn5_adapter","Read 2-only transposome adapter oDS029 (/5Phos/) : oDS030",MaterialKind.ADAPTER,
                     state=TN5_OLIGOS)
 tn5=g.input("tn5","EZ-Tn5 transposase (Lucigen) in TAPS/MgCl2 buffer, 55 °C 10 min",MaterialKind.CATALYST)
 tag_conditions=g.input("tag_conditions","10 ng GEX library input, followed by SDS inactivation",
                        MaterialKind.CONDITION)
 selected=tagmented_template()
 tagged=g.product("tagmented_cdna","Tn5-tagged GEX fragments with P5/BC end and Read 2 end",MaterialKind.MOLECULAR,
                  state=selected)
 tag_other=g.product("tagment_other","internal fragments with Read 2 adapters at both ends",MaterialKind.MOLECULAR)
 g.react("tagment","Tag GEX fragments with the Read 2 arm",StepKind.TAGMENTATION,
         ((gex,InputRole.TEMPLATE),(tn5_adapter,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST),
          (tag_conditions,InputRole.CONDITION)),
         (tagged,tag_other))
 g.mark_terminal(Terminal(tag_other.id,Disposition.UNRESOLVED,
   "lack the P5 end so oBW170 cannot extend them; carried into the PCR rather than physically removed"))
 tagged=_spri(g,"spri_after_tn5",tagged,"1.2×","fragmented GEX library",selected)
 t7_fwd=g.input("t7_forward","oBW170 P5 primer",MaterialKind.OLIGO,state=P5_PRIMER)
 t7_rev=g.input("t7_reverse","oBW168 T7–Nextera primer",MaterialKind.OLIGO,state=T7_S7)
 t7_pcr_conditions=g.input("t7_pcr_conditions","Gap fill at 72 °C for 3 min, then nine PCR cycles",
                           MaterialKind.CONDITION)
 t7_template=g.product("t7_template","T7-promoter-bearing indexed DNA",MaterialKind.MOLECULAR,
                       state=selected)
 g.react("t7_pcr","Fill the gaps and add the T7 promoter by PCR",StepKind.PCR,
         ((tagged,InputRole.TEMPLATE),(t7_fwd,InputRole.STRUCTURAL),
          (t7_rev,InputRole.STRUCTURAL),(q5,InputRole.CATALYST),
          (t7_pcr_conditions,InputRole.CONDITION)),(t7_template,),
         geometry=PCRGeometry.exact(
             selected,PCRPrimer("oBW170 P5",P5_PRIMER),
             PCRPrimer("oBW168 T7-s7",T7_S7,anneal_nt=len(nx.S7)+2),
             statement="The Methods and Supplementary Table 3 specify oBW170 and oBW168 for this PCR."))
 t7_template=_spri(g,"spri_after_t7_pcr",t7_template,"1.2×","purified T7 template",selected)
 t7=g.input("t7_polymerase","T7 RNA polymerase (Thermo EP0112), 37 °C 2 h",MaterialKind.CATALYST)
 ivt_conditions=g.input("ivt_conditions","100 ng DNA input",MaterialKind.CONDITION)
 transcribed=g.product("transcribed_mix","IVT reaction",MaterialKind.MOLECULAR)
 g.react("transcribe","Linearly amplify the library by T7 transcription",
         StepKind.TRANSCRIPTION,
         ((t7_template,InputRole.TEMPLATE),(t7,InputRole.CATALYST),
          (ivt_conditions,InputRole.CONDITION)),(transcribed,))
 dnase=g.input("dnase","DNase I (NEB M0303)",MaterialKind.CATALYST)
 amplified_rna=g.product("amplified_rna","linearly amplified indexed RNA",MaterialKind.MOLECULAR)
 dna_waste=g.product("ivt_template_digest","DNase-I-digested DNA template",MaterialKind.WASTE)
 g.react("dnase_ivt","Digest the DNA template with DNase I",StepKind.DIGESTION,
         ((transcribed,InputRole.TEMPLATE),(dnase,InputRole.CATALYST)),(amplified_rna,dna_waste))
 g.discard(dna_waste,"digested DNA removed by the following 2× SPRI")
 amplified_rna=_spri(g,"spri_after_ivt",amplified_rna,"2×","in vitro transcribed GEX library")
 rrna_probe=g.input("rrna_probe","rRNA depletion DNA probes (3 µg; Table S3-rRNA depletion oligos)",MaterialKind.OLIGO)
 rrna_hybrid_conditions=g.input("rrna_hybrid_conditions","500 ng RNA input, ramp from 95 °C to 25 °C",
                                MaterialKind.CONDITION)
 hybrid=g.product("rrna_hybrid","probe-hybridized amplified RNA",MaterialKind.MOLECULAR)
 g.react("hybridize_rrna","Hybridize depletion probes to rRNA",
         StepKind.HYBRIDIZATION,
         ((amplified_rna,InputRole.TEMPLATE),(rrna_probe,InputRole.STRUCTURAL),
          (rrna_hybrid_conditions,InputRole.CONDITION)),(hybrid,))
 rnaseh=g.input("rnase_h","thermostable RNase H + RNase H, 50 °C 45 min",MaterialKind.CATALYST)
 depleted=g.product("depleted_rna","rRNA-depleted amplified RNA with probes",MaterialKind.MOLECULAR)
 rrna_frag=g.product("rrna_fragments","RNase-H-cleaved rRNA-derived library RNA",MaterialKind.MOLECULAR)
 g.react("deplete_rrna","Cleave rRNA–probe hybrids with RNase H",StepKind.DIGESTION,
         ((hybrid,InputRole.TEMPLATE),(rnaseh,InputRole.CATALYST)),(depleted,rrna_frag))
 g.mark_terminal(Terminal(rrna_frag.id,Disposition.UNRESOLVED,
   "cleaved pieces are not shown as separated; only those keeping both library ends can be RT-primed and PCR-amplified"))
 probe_digest=g.product("probe_digest","DNase-I-digested probes",MaterialKind.WASTE)
 clean_rna=g.product("probe_free_rna","rRNA-depleted RNA library",MaterialKind.MOLECULAR)
 probe_digest_conditions=g.input("probe_digest_conditions","37 °C for 45 min",MaterialKind.CONDITION)
 g.react("dnase_probes","Degrade the DNA probes with DNase I",StepKind.DIGESTION,
         ((depleted,InputRole.TEMPLATE),(dnase,InputRole.CATALYST),
          (probe_digest_conditions,InputRole.CONDITION)),(clean_rna,probe_digest))
 g.discard(probe_digest,"digested probes removed by the following 2× SPRI")
 clean_rna=_spri(g,"spri_after_depletion",clean_rna,"2×","purified rRNA-depleted RNA library")
 final_rt_primer=g.input("final_rt_primer","oBW170 P5 primer (end-specific RT primer)",MaterialKind.OLIGO,state=P5_PRIMER)
 final_rt_short=g.input("final_rt_short_primer","oBW171 short P5 primer",MaterialKind.OLIGO,state=SHORT_P5)
 final_single=Scene()
 final_single.strand("retained cDNA",selected.segments,
                     label="INFERRED — full-length cDNA class before indexing")
 final_cdna=g.product("final_cdna","depleted second-generation cDNA",MaterialKind.MOLECULAR,
                      state=final_single,inferred=True)
 g.react("final_rt","Reverse-transcribe full-length depleted RNA from its P5 end",
         StepKind.REVERSE_TRANSCRIPTION,
         ((clean_rna,InputRole.TEMPLATE),(final_rt_primer,InputRole.STRUCTURAL),
          (final_rt_short,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(final_cdna,))
 final_cdna=_spri(g,"spri_after_final_rt",final_cdna,"1.2×","purified final cDNA",final_single)
 fwd=g.input("library_forward","oBW170 P5 primer",MaterialKind.OLIGO,state=P5_PRIMER)
 indexed_primer=Construct([seg("indexed P7–s7 primer",il.P7+I7_PRIMER_INDEX+nx.S7)],
                          name="oBW176 indexed P7")
 rev=g.input("library_reverse","unique P7 index primer (oBW176 shown)",MaterialKind.OLIGO,
             state=indexed_primer)
 library=g.product("library_pcr_product",FINAL_LIBRARY.name+" (PCR product)",MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
 g.react("library_pcr","PCR adds the sample index and P7 arm",StepKind.PCR,
         ((final_cdna,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
          (rev,InputRole.STRUCTURAL),(q5,InputRole.CATALYST)),(library,),
         geometry=StrandPCRGeometry(
             final_cdna.state,(PCRStrandContact("retained cDNA",rev.id,indexed_primer,len(nx.S7)),),
             "The printed oBW176 primer contacts the s7 site on the inferred full-length cDNA class. "
             "The P5 primer can contact a complementary copy."))
 library=_spri(g,"spri_final_1",library,"0.8×","once-purified final library",FINAL_LIBRARY)
 library=_spri(g,"spri_final_2",library,"0.8×",FINAL_LIBRARY.name,FINAL_LIBRARY,kind=MaterialKind.LIBRARY)
 g.sequence(library,SequencingPlan(library=FINAL_LIBRARY,primers=tuple(SEQ_PRIMERS),
                                   acquired_roles=tuple(READ_LENGTHS),read_lengths=READ_LENGTHS,
                                   read_uses=READ_USES))
 g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
 return g.require_publishable()
