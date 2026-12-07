"""Protocol-owned native spatial chemistry; molecular populations and source limits explicit."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from copy import deepcopy
from dataclasses import replace
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp,complement_segments
from protocol_model import role
from protocol_graph import DetailView,ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
import illumina as il
import seqprimers as sp

def add_duplex(sc,key,parts,label):
 sc.strand(key,parts,label=label);bottom=complement_segments(parts)
 sc.anneal(key+" complement",bottom,to=key,pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label=label)
def rc_parts(parts):
 return [role("copied VNanchor complement;5′N then B(C/G/T)",length_bp=2) if p.name=="VNanchor" else role(p.name+" copied complement",molecular_feature=p.feature,inferred=p.inferred) if p.is_role_token() else replace(p,name=p.name+" copied complement",top=revcomp(p.top)) for p in reversed(parts)]
def tools(g):
 def inp(i,label,kind=MaterialKind.CATALYST,state=None):return g.input(i,label,kind,state=state)
 def out(i,label,state=None,kind=MaterialKind.MOLECULAR):return g.product(i,label,kind,state=state)
 def op(i,label,kind,inputs,state,geometry=None,reason=""):
  product=out(i+"_out",label,state);g.react(i,label,kind,inputs,(product,),geometry=geometry,**({"reason":reason} if reason else {}));return product
 def clean(i,label,x,state=None):
  selection=inp(i+"_selection",label,MaterialKind.SELECTION);kept=out(i+"_out",label,x.state if state is None else state,x.kind);waste=out(i+"_waste","physically removed wash/flowthrough fraction",None,MaterialKind.WASTE)
  g.react(i,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(kept,waste));g.discard(waste,"Source physical recovery fraction; exact molecular partition/purity unassigned.");return kept
 return inp,out,op,clean

SOURCE_OLIGO_EXCEPTIONS={"native_rt_primer":"Assembled bead-bound capture primer, not a single ordered oligo: published Methods121 prints the precursor skeleton, donor roles, completed bridges and pool/UMI/tail widths separately. Local source tests guard those components; exact selected barcode members are unassigned."}
TITLE="HDST — native bead assembly and T7 spatial transcriptomics"
NOTES="01_hdst.html"
SOURCE='<a href="https://doi.org/10.1038/s41592-019-0548-y">Vickovic et al., Nature Methods2019</a>; directly cited Jemt et al.2016workflow.'
SUMMARY="Split-pool bead oligos capture RNA at decoded spatial coordinates. Actual bead-extended cDNA is USER-released, second-strand synthesized and processed through source-known T7/RNA-adapter/secondRT operations before native indexing PCR."
CAVEAT="Published synthesis15/14/15-base barcode pools and UMI5 differ from published preprocessing coordinates1–15,31–45,61–76 and77–82 (15/15/16 and UMI6). Physical molecules follow synthesis; the computational mask stays separate and unresolved. Superseded preprint UMI7 is not current authority. The paper describes vendor barcode/decoder pools as proprietary; exact native members remain unassigned in this capped pass, without a confirmedabsence claim. Jemt2016main supplies operation order/reaction cleanups; the Ståhl 2016 supplement supplies the delegated InPE1.0 and InPE2.0 primer orders. The shared InPE1.0 contact matches the copied HDST capture-primer handle; the other reaction geometry remains open. No canonical index width, complete endpoint shell or USER end geometry is substituted."
B12="GACTTGTCTAGAGC";B34="TGATGCCACACTACTC"
T7="TAATACGACTCACTATAGGG";HANDLE="ACACGACGCTCTTCCGATCT"
PRECURSOR_WRITTEN="/AmC6/UUUUUGACTCGTAATACGACTCACTATAGGGACACGACGCTCTTCCGATCT-Spatial_barcode_Pool1-Bridge1"
BC=[feature("hdst.bc"+str(i),"spatial_barcode","whitelist",group="hdst.spatial",part="pool"+str(i),whitelist="HDST source pool"+str(i)) for i in (1,2,3)]
UMI=feature("hdst.umi","umi","random");INDEX=feature("hdst.index","sample_index","unknown")
def identity_parts():return [Segment("barcode1","N"*15,"cbc",placeholder=True,feature=BC[0]),Segment("bridge1+2",B12),Segment("barcode2","N"*14,"cbc",placeholder=True,feature=BC[1]),Segment("bridge3+4",B34),Segment("barcode3","N"*15,"cbc",placeholder=True,feature=BC[2]),Segment("UMI","N"*5,"umi",placeholder=True,feature=UMI),Segment("dT20","T"*20),Segment("VNanchor","VN",placeholder=True)]
def capture_parts(stage=3,released=False):
 prefix=([role("native USER-released5′boundary; end chemistry unassigned")] if released else [Segment("USER-sensitive dU5","U"*5)])+[Segment("source leader","GACTCG"),Segment("T7 promoter",T7,"t7"),Segment("source Illumina handle",HANDLE,"r1")]
 ids=identity_parts()
 if stage==1:return [*prefix,ids[0],Segment("bridge1",B12[:7])]
 if stage==2:return [*prefix,*ids[:3],role("bridge3; partition within source bridge3+4 unassigned")]
 return [*prefix,*ids]
def bead_scene(stage=3):
 sc=Scene();sc.strand("bead DNA",capture_parts(stage),mod5="AmC6 covalent bead linkage",label="one capture DNA; independently randomized UMI per molecule")
 return sc
def round2_donor_scene():
 sc=Scene()
 donor=[Segment("bridge2",B12[7:]),identity_parts()[2],
        role("bridge3; partition within source bridge3+4 unassigned")]
 sc.strand("pool2 donor",donor,mod5="p",label="5′-phosphorylated pool2 donor")
 return sc

def round2_ligation_geometry(substrate, stock, helper):
 sc=deepcopy(substrate)
 helper_part=helper.segments[0]
 bridge2=stock.strands["pool2 donor"].segs[0]
 helper_parts=[replace(helper_part,name="Bridge2′",top=helper_part.top[:len(bridge2.top)]),
               replace(helper_part,name="Bridge1′",top=helper_part.top[len(bridge2.top):])]
 sc.anneal("Bridge1′Bridge2′ splint",helper_parts,to="bead DNA",
           pair=("Bridge1′","bridge1"),label="complementary 14-base helper")
 donor=stock.strands["pool2 donor"]
 sc.anneal("pool2 donor",donor.segs,to="Bridge1′Bridge2′ splint",pair=("bridge2","Bridge2′"),
           above=True,mod5=donor.mod5,label=donor.label)
 sc.ligation_end("pool2 donor","bridge2",kind="splinted",polarity="5-prime",owner="adapter",
                 text="5′ phosphate adjacent to the bead-linked Bridge1 3′ end")
 return AdapterLigationGeometry.known("splinted",sc,statement="HDST Bead production states Bridge1 is 7 bases, the complementary splint is 14 bases and the donor is 5′ phosphorylated. The printed joined bridge fixes the nick after base 7.")

def captured_scene(bead_state=None):
 sc=bead_scene() if bead_state is None else deepcopy(bead_state)
 sc.strand("RNA",[role("independent tissue poly(A)RNA; physical U")],label="hybridized RNA population; no covalent RNA–barcode fusion")
 return sc
def cdna_parts():return [*capture_parts(released=True),role("extended antisense transcript cDNA")]
def cdna_scene(duplex=False):
 sc=Scene()
 if duplex:add_duplex(sc,"promoter DNA",cdna_parts(),"actual paired T7-promoter dsDNA before IVT")
 else:sc.strand("cDNA",cdna_parts(),label="actual released primer-extended ssDNA; no completed library arms")
 sc.strand("original RNA",[role("independent original RNA/hydrolysates; association/recovery unassigned")],label="RNA lineage retained")
 return sc
def arna_parts(coding=None):
 coding=cdna_parts() if coding is None else coding
 promoter=next(i for i, part in enumerate(coding) if part.name=="T7 promoter")
 start=Segment("transcribed GGG",coding[promoter].top[-3:])
 copied=[replace(p,top=p.top.replace("T","U")) for p in coding[promoter+1:-1]]
 return [start,*copied,role("antisense transcript RNA; physical U")]
def arna_scene(ligated=False,template_state=None):
 sc=Scene()
 coding=cdna_parts() if template_state is None else template_state.strands["promoter DNA"].segs
 parts=arna_parts(coding)+([role("native ligated RNA3′adapter; strand/end chemistry unassigned")] if ligated else [])
 start=Construct(coding).span("T7 promoter")[1]-len(parts[0].top)
 sc.strand("new aRNA",parts,at=start if not ligated else 0,label="Released antisense RNA; RNA U distinct from DNA T")
 add_duplex(sc,"DNA template",coding,"Independent promoter DNA duplex; may persist after cleanup")
 sc.strand("prior populations",[role("possible original RNA, USER fragments, primers and other reaction products; recovery unresolved")],label="independent possible carried species")
 return sc
def second_cdna_scene(template_state=None):
 source = arna_scene(True) if template_state is None else template_state
 sc = deepcopy(source)
 arna_insert = source.strands["new aRNA"].segs[:-1]
 sc.strand("second cDNA", [role("native secondRT primer/adapter-derived end; geometry unassigned"),
                           *rc_parts(arna_insert)], label="Selected second-RT-derived single DNA strand")
 return sc
FINAL_LIBRARY=Construct([role("native PCR/Read1 end"),*identity_parts(),role("native transcript insert"),role("native opposite PCR/index end; width unassigned",molecular_feature=INDEX)],name="HDST source-limited library")
SEQ_PRIMERS=();FINAL_CAPTION="Physical15/14/15barcodes+UMI5; native outer ends/index scheme unassigned."
SEQUENCING_ENDING="Represented MOB run R1=125/R2=175; independent breast cancer cohort R1=150/R2=150. Index acquisition unassigned. The published computational R1 mask conflicts with physical synthesis lengths."
READ_SPECS = (
    sp.read_spec("Read 1", "125 (mouse olfactory bulb), 150 (breast tumor)",
                 "Published preprocessing mask: barcode cycles 1–15, 31–45 and 61–76; "
                 "UMI cycles 77–82. This mask conflicts with the synthesis lengths.", "extract"),
    sp.read_spec("Read 2", "175 (mouse olfactory bulb), 150 (breast tumor)",
                 "Transcript sequence", "include"),
    sp.read_spec("Index 1 (i7)", None, "Index member, extent and acquisition unassigned",
                 "undetermined"),
    sp.read_spec("Index 2 (i5)", None, "Index scheme and acquisition unassigned", "undetermined"),
)
def oligos():return ("Precursor as source-written: "+PRECURSOR_WRITTEN,"Ligated bridge1+2: "+B12,"Ligated bridge3+4: "+B34)
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE);inp,out,op,clean=tools(g)
 bead=g.input("bead","AmC6-linked precursor-bearing silica beads",MaterialKind.BIOLOGICAL,state=bead_scene(1),primary=True)
 donor2=inp("donor2","5′phosphorylated Bridge2-pool2-Bridge3",MaterialKind.ADAPTER,round2_donor_scene())
 helper2_part = Segment("Derived Bridge1′Bridge2′ helper", revcomp(B12), inferred=True)
 helper2=inp("helper2","Complementary 14-base Bridge1′Bridge2′ splint",
             MaterialKind.OLIGO,Construct([helper2_part]))
 lig=inp("ligase","T4DNA ligase")
 joined2 = Scene()
 precursor = bead.state.strands["bead DNA"]
 donor_parts = donor2.state.strands["pool2 donor"].segs
 joined2.strand("bead DNA",[*precursor.segs,*donor_parts],mod5=precursor.mod5,label=precursor.label)
 joined2.junction("bead DNA","bridge1","bridge2","sealed Bridge1–Bridge2 bond")
 joined2.strand("round 2 helper", [helper2_part],
                label="Independent positioning oligo; post-ligation association unassigned")
 bead=op("ligate_round2","Split/pool and splint-ligate barcode2",StepKind.LIGATION,((bead,InputRole.TEMPLATE),(donor2,InputRole.STRUCTURAL),(helper2,InputRole.STRUCTURAL),(lig,InputRole.CATALYST)),joined2,geometry=round2_ligation_geometry(bead.state,donor2.state,helper2.state))
 donor3_state=Scene()
 donor3_state.strand("pool3 donor",
                     [role("Bridge4; partition within source bridge3+4 unassigned"),*identity_parts()[4:]],
                     mod5="p",label="5′-phosphorylated pool3 donor")
 donor3=inp("donor3","5′phosphorylated Bridge4-pool3-UMI5-dT20VN",MaterialKind.ADAPTER,donor3_state)
 helper3_part = Segment("Derived Bridge3′Bridge4′ helper", revcomp(B34), inferred=True)
 helper3_scene = Scene()
 helper3_scene.strand("round 3 helper", [helper3_part],
                      label="Independent positioning oligo; occupied nick unassigned")
 helper3=inp("helper3","Complementary Bridge3′Bridge4′ helper; split unassigned",
             MaterialKind.OLIGO,helper3_scene)
 geo3=AdapterLigationGeometry.unavailable(
     "The source specifies the complementary splint, donor 5′ phosphate and the joined Bridge3+4 "
     "sequence. The individual bridge lengths and exact nick position remain open.",
     bead.state,donor3.state,helper3.state)
 joined3 = Scene()
 round2_bead = bead.state.strands["bead DNA"]
 round3_donor = donor3.state.strands["pool3 donor"]
 # The product supplies the combined Bridge3+4 interval but not its internal nick.
 joined3.strand("bead DNA", [*round2_bead.segs[:-1], Segment("bridge3+4", B34),
                            *round3_donor.segs[1:]], mod5=round2_bead.mod5, label=round2_bead.label)
 joined3.junction("bead DNA", "bridge1", "bridge2", "Prior sealed Bridge1–Bridge2 bond")
 joined3.note("bead DNA", "The printed combined Bridge3+4 lies between barcode2 and barcode3. "
                          "The exact nick inside that interval remains unresolved.")

 joined3.strand("round 3 helper", [helper3_part],
                label="Independent positioning oligo; post-ligation association unassigned")
 bead=op("ligate_round3","Split/pool and splint-ligate barcode3/capture tail",StepKind.LIGATION,((bead,InputRole.TEMPLATE),(donor3,InputRole.STRUCTURAL),(helper3,InputRole.STRUCTURAL),(lig,InputRole.CATALYST)),joined3,geometry=geo3)
 decode=inp("decoders","14cycles complementaryFAM/Cy3/dark decoder pools and stripping",MaterialKind.OLIGO)
 bead=op("decode","Load array and decode native bead identities; strip decoder pools",StepKind.HYBRIDIZATION,((bead,InputRole.TEMPLATE),(decode,InputRole.STRUCTURAL)),bead.state)
 rna=inp("rna","independent tissue poly(A)RNA after fixation/H&E/permeabilization",MaterialKind.MOLECULAR)
 captured=op("capture","Capture tissue RNA by poly(dT) hybridization",StepKind.HYBRIDIZATION,((bead,InputRole.TEMPLATE),(rna,InputRole.STRUCTURAL)),captured_scene(bead.state))
 primer=inp("native_rt_primer","actual assembled bead capture primer; same molecular species",MaterialKind.OLIGO,Construct(capture_parts()))
 rt=inp("ssiii","SuperscriptIII+actinomycinD/RNaseOUT;42°Covernight")
 bound=bead_scene();bound.strands["bead DNA"].segs.append(role("extended antisense transcript cDNA"))
 bound.strand("RNA",[role("independent original RNA; physical U")],label="retained RNA template")
 cdna=op("rt","Extend native bead primer with first-strand DNA",StepKind.REVERSE_TRANSCRIPTION,((captured,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),bound)
 pk=inp("proteinase","ProteinaseK56°C1h")
 cdna=op("digest_tissue","Digest tissue; bead/cDNA not physically released by proteolysis",StepKind.DEPROTEINIZATION,((cdna,InputRole.TEMPLATE),(pk,InputRole.CATALYST)),cdna.state)
 user=inp("user","USER37°C2h")
 released=out("released","actual USER-released cDNA; exact5′boundary unassigned",cdna_scene());remnant=out("bead_remnants","bead-linked dU cleavage fragments; recovery unassigned",None)
 g.react("release","Cleave dU5release tract",StepKind.DIGESTION,((cdna,InputRole.TEMPLATE),(user,InputRole.CATALYST)),(released,remnant));g.mark_terminal(Terminal(remnant.id,Disposition.UNRESOLVED,"Chemical cleavage is not an asserted physical discard; downstream bead-remnant recovery unassigned."))
 transfer_source = "Vickovic et al. HDST Methods; Jemt et al. 2016, Automation of spatial transcriptomics"
 transferred = out("transferred_cdna", "Released material transferred to the library workstation",
                   released.state)
 g.react("transfer_released_cdna", "Transfer the USER-released cDNA to the library workup",
         StepKind.GENERIC, ((released,InputRole.TEMPLATE),), (transferred,),
         changes_molecule=False,source=transfer_source)
 g.declare_reviewed_scope(("transfer_released_cdna",),transfer_source)
 second=inp("second_mix","Jemt second-strand synthesis reagents; exact enzymes deferred")
 ds=op("second_strand","Synthesize actual paired-promoter dsDNA",StepKind.EXTENSION,((transferred,InputRole.TEMPLATE),(second,InputRole.CATALYST)),cdna_scene(True));ds=clean("second_cleanup","Jemt reaction cleanup after second strand",ds)
 repair=inp("end_repair_mix","Jemt end-repair reagents; exact end chemistry deferred")
 ds=op("end_repair","End-repair promoter-bearing DNA",StepKind.END_REPAIR,((ds,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),ds.state);ds=clean("repair_cleanup","Jemt reaction cleanup after end repair",ds)
 t7=inp("t7","T7IVT reagents with RNA nucleotides; detailed conditions deferred")
 arna=op("ivt","Transcribe new antisense RNA from paired T7promoter",StepKind.TRANSCRIPTION,((ds,InputRole.TEMPLATE),(t7,InputRole.CATALYST)),arna_scene(template_state=ds.state));arna=clean("ivt_cleanup","Jemt reaction cleanup after IVT",arna)
 adapter_state=Scene()
 adapter_state.strand("RNA adapter", [role("Native 3′ adapter; ordered strand and ends unassigned")])
 adapter=inp("rna_adapter","native RNA3′adapter; ordered strand/end chemistry deferred",MaterialKind.ADAPTER,adapter_state);rl=inp("rna_ligase","Jemt RNA-adapter ligation mix; exact enzyme deferred")
 ligated_rna=deepcopy(arna.state)
 a_rna = arna.state.strands["new aRNA"]
 arna.state.ligation_end("new aRNA", a_rna.segs[-1].name, kind="single-strand",
                         polarity="3-prime", owner="substrate", text="3′-OH RNA acceptor")
 ageo=AdapterLigationGeometry.unavailable(
     "The inherited Jemt workflow ligates an adapter to the retained IVT RNA before second RT. "
     "Ståhl's published adapter gives a 5′ preadenylated comparison. The robotic method "
     "and HDST study do not identify their ordered oligo and donor chemistry here.",
     arna.state,adapter.state)
 precedent = Scene()
 precedent.strand("Ståhl reference adapter", [
     Segment("Published DNA adapter body", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
 ], mod5="rApp", mod3="ddC")
 precedent.ligation_end("Ståhl reference adapter", "Published DNA adapter body",
                        kind="single-strand", polarity="5-prime", owner="adapter",
                        text="5′-preadenylated reference donor")
 reference = AdapterLigationGeometry.known(
     "single-strand", arna.state, precedent,
     statement="Ståhl et al. Science 2016, supplement pp. 7–9 identifies the preadenylated "
               "adapter with a 3′ ddC block and a truncated T4 RNA ligase 2 reaction. "
               "This is a comparator for the RNA 3′ acceptor on the selected HDST product. "
               "Applicability of the exact donor order and reagents remains open.",
 )
 ligated_rna.strands["new aRNA"].segs.append(role("native ligated RNA3′adapter; strand/end chemistry unassigned"))
 arna=op("rna_ligate","Ligate native RNA3′adapter",StepKind.LIGATION,
         ((arna,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(rl,InputRole.CATALYST)),
         ligated_rna,geometry=ageo)
 g.annotate(DetailView("rna_ligate", "INFERRED — Ståhl adapter end comparison",
                       reference.statement, reference))
 arna=clean("rna_ligation_cleanup","Jemt reaction cleanup after RNAadapter ligation",arna)
 rtp=inp("second_rt_primer","native adapter-complementary secondRT primer; unassigned",MaterialKind.OLIGO);rt2=inp("second_rt","Jemt second cDNA-synthesis enzyme; detailed identity deferred")
 copied=op("second_rt_copy","Copy adapter-ligated RNA into actual ssDNA",StepKind.REVERSE_TRANSCRIPTION,((arna,InputRole.TEMPLATE),(rtp,InputRole.STRUCTURAL),(rt2,InputRole.CATALYST)),second_cdna_scene(arna.state));copied=clean("second_rt_cleanup","Jemt reaction cleanup after second cDNA synthesis",copied)
 cycle_source = "Vickovic et al. HDST Methods; Jemt et al. 2016, Figures 2 and 3, indexing cycle selection"
 retained_cdna=out("retained_second_cdna","Retained second cDNA for production indexing",copied.state)
 qc_aliquot=out("cycle_selection_sample","Sample of second cDNA for qPCR",copied.state,MaterialKind.QC)
 g.react("allocate_cycle_test","Reserve an analytical sample after second cDNA synthesis",
         StepKind.SPLIT,((copied,InputRole.TEMPLATE),),(retained_cdna,qc_aliquot),
         changes_molecule=False,source=cycle_source)
 cycles=out("index_cycles","qPCR-guided indexing cycle count",kind=MaterialKind.CONDITION)
 qf=inp("index_cycle_qpcr_forward","Analytical qPCR forward primer; order open",MaterialKind.OLIGO)
 qr=inp("index_cycle_qpcr_reverse","Analytical qPCR reverse primer; order open",MaterialKind.OLIGO)
 qp=inp("index_cycle_qpcr_polymerase","Analytical qPCR enzyme; identity open")
 assayed=out("index_cycle_qpcr_product","Assayed second-cDNA sample",kind=MaterialKind.QC)
 g.react("measure_index_cycles","Use the second-cDNA qPCR result to select indexing cycles",
         StepKind.PCR,((qc_aliquot,InputRole.TEMPLATE),(qf,InputRole.STRUCTURAL),
                       (qr,InputRole.STRUCTURAL),(qp,InputRole.CATALYST)),
         (assayed,cycles),source=cycle_source,
         geometry=PCRGeometry.unavailable(qc_aliquot.state,
            reason="Jemt reports cycle selection by qPCR. Native analytical primers and occupied sites remain open."))
 g.mark_terminal(Terminal(assayed.id,Disposition.QC,"Assayed separately from retained library material."))
 g.declare_reviewed_scope(("allocate_cycle_test",qf.id,qr.id,qp.id,"measure_index_cycles"),cycle_source)
 index_source = "Ståhl et al. 2016, Supplementary Methods, cDNA library preparation and oligo table, PDF pp. 8–9; delegated by Jemt et al. 2016, Methods."
 inpe1 = Construct([Segment("InPE1.0", il.P5 + il.TRUSEQ_READ1[4:])], name="InPE1.0")
 f=g.input("forward", "InPE1.0 from the delegated indexing design", MaterialKind.OLIGO,
           state=inpe1, source=index_source)
 r=inp("reverse", "Indexed opposite-primer contribution; study member unassigned", MaterialKind.OLIGO)
 inpe2=g.input("opposite_common_primer", "InPE2.0 common primer from the delegated indexing design",
               MaterialKind.OLIGO, state=Construct([Segment("InPE2.0", il.TRUSEQ_READ2)]),
               source=index_source)
 pol=inp("pcr_mix","native indexing PCR mix; detailed chemistry deferred")
 g.declare_reviewed_scope(("opposite_common_primer",), index_source)
 final=Scene()
 add_duplex(final,"expected library",list(FINAL_LIBRARY),"Expected amplified duplex class; native PCR ends unassigned")
 final.strand("retained second RT class",copied.state.strands["second cDNA"].segs,
              label="Independent original second-RT molecules could remain in the PCR reaction")
 amplified=out("pcr_preparation","Amplified HDST library and PCR companion material",final)
 g.react("pcr", "Index the recovered second-RT cDNA",
         StepKind.PCR, ((retained_cdna, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                        (r, InputRole.STRUCTURAL), (inpe2, InputRole.STRUCTURAL),
                        (pol, InputRole.CATALYST), (cycles, InputRole.CONDITION)), (amplified,),
         source=index_source, geometry=StrandPCRGeometry(
             retained_cdna.state,
             (PCRStrandContact("second cDNA", f.id, f.state, len(HANDLE)),),
             "InPE1.0 has a known 3′ match to the copy of the HDST capture-primer handle. "
             "The delegated protocol supplies InPE2.0 and an index primer in the same reaction. "
             "The opposite native junction, occupied opposite contacts and selected index remain unassigned."))
 recovery_source = "Vickovic et al., HDST library preparation; cited Jemt et al. 2016, PCR indexing and PEG purification, PMC5111054 line 53."
 beads=g.input("final_recovery_beads","Jemt post-indexing PEG/carboxylic bead purification",
               MaterialKind.SELECTION,source=recovery_source)
 selected=Scene()
 add_duplex(selected,"recovered library",final.strands["expected library"].segs,
            "Expected amplified duplex class retained for sequencing")
 recovered=g.product("recovered_library","Recovered HDST library for sequencing",
                     MaterialKind.MOLECULAR,state=selected)
 excluded=g.product("final_recovery_excluded","Other fractions of the indexed reaction",
                    MaterialKind.WASTE)
 g.react("final_recovery","Recover the indexed library from PCR companions",StepKind.CLEANUP,
         ((amplified,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(recovered,excluded),
         changes_molecule=False,source=recovery_source)
 g.discard(excluded,"Source PEG/bead purification separates fractions; precise recovery remains open.")
 g.declare_reviewed_scope(("final_recovery",beads.id),recovery_source)
 run_source = "Vickovic et al., HDST RNA-Seq library preparation and sequencing, PMC6765407 line 141."
 instrument=g.input("nextseq", "Illumina NextSeq 500 v2 acquisition",MaterialKind.CONDITION,
                    source=run_source)
 library=g.product("library","Recovered HDST library at sequencing",MaterialKind.LIBRARY,
                   state=recovered.state)
 g.react("load_library","Load the recovered library for the selected MOB run",StepKind.GENERIC,
         ((recovered,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)),(library,),
         changes_molecule=False,source=run_source)
 g.declare_reviewed_scope(("load_library",instrument.id),run_source)
 g.sequence(library,SequencingPlan(acquired_roles=("Read 1","Read 2"),read_lengths={"Read 1":125,"Read 2":175},limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(("bead","donor2","helper2","ligase","ligate_round2","donor3","helper3","ligate_round3","decoders","decode","rna","capture","native_rt_primer","ssiii","rt","proteinase","digest_tissue","user","release","second_mix","second_strand","second_cleanup_selection","second_cleanup","end_repair_mix","end_repair","repair_cleanup_selection","repair_cleanup","t7","ivt","ivt_cleanup_selection","ivt_cleanup","rna_adapter","rna_ligase","rna_ligate","rna_ligation_cleanup_selection","rna_ligation_cleanup","second_rt_primer","second_rt","second_rt_copy","second_rt_cleanup_selection","second_rt_cleanup","forward","reverse","pcr_mix","pcr","library"),SOURCE)
 return g.require_publishable()
