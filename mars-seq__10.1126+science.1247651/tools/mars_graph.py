"""Source-owned MARS-seq native reactions; polymer populations/fates explicit."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from chemdraw import Construct,Scene,Segment,complement_segments,revcomp,feature,oligo
from dataclasses import replace
from protocol_model import role
from protocol_graph import DetailView, ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp

def rc_parts(parts):
 return [role(p.name+" complementary copy",molecular_feature=p.feature) if p.is_role_token() else replace(p,name=p.name+" complementary copy",top=revcomp(p.top)) for p in reversed(parts)]
def add_duplex(sc,key,parts,label,*,complement_label=None):
 sc.strand(key,parts,label=label)
 bottom=complement_segments(parts)
 sc.anneal(key+" complement",bottom,to=key,pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label=complement_label or label)
def rna_start(population="endogenous cellular RNA"):
 sc=Scene();sc.strand("original RNA",[role(population+"; polyadenylated physical RNA U")],label=population+" population")
 return sc
def first_parts(): return [*rt_parts(),role("first-strand antisense transcript cDNA")]
def rna_parts(coding_parts=None):
 parts = first_parts() if coding_parts is None else coding_parts
 t7=next(i for i,p in enumerate(parts) if p.name=="T7 promoter")
 return [Segment("transcribed initial GGG","GGG","t7"),*[replace(p,top=p.top.replace("T","U")) for p in parts[t7+1:] if not p.is_role_token()],
         role("antisense RNA insert; physical U")]
def first_state(exo=False):
 sc=Scene();sc.strand("first cDNA",first_parts(),label="actual primer-extended single-stranded cDNA")
 sc.strand("ERCC cDNA", [role("independent ERCC-derived first-strand DNA bearing the well RT primer")],
           label="Spike-in cDNA is a separate copied population")
 sc.strand("original RNA",
           [role("Independent cellular and ERCC RNA templates; hybrid occupancy unassigned")],
           label="Original RNA templates retained")
 sc.strand("primer products",[role("ExoI hydrolysed free-primer DNA; possible unreacted primers" if exo else "possible unincorporated RT primers")],label="independent primer population; hydrolysis is not physical removal")
 return sc
def duplex_state():
 sc=Scene();add_duplex(sc,"T7 DNA template",first_parts(),"actual double-stranded cDNA including paired T7 promoter")
 sc.strand("ERCC duplexes", [role("Independent spike-in-derived promoter-bearing duplexes")],
           label="ERCC-derived DNA remains a separate population")
 sc.strand("RNA remnants",[role("original RNA/ERCC or RNA fragments; second-strand kit processing/recovery not fully assigned")],label="independent possible RNA lineage")
 sc.strand("primer remnants",[role("possible unincorporated primers/DNA hydrolysate; recovery unassigned")],label="independent possible remnants")
 return sc
def ivt_state(stage="intact",dnase=False,*,template_state=None):
 sc = Scene()
 template_state = duplex_state() if template_state is None else template_state
 template = template_state.strands["T7 DNA template"].segs
 transcript = rna_parts(template)
 rna_label = ("Released T7 antisense RNA" if stage == "intact"
              else "Representative tag-retaining aRNA fragment")
 if dnase:
  sc.strand("aRNA", transcript, label=rna_label)
  sc.strand("DNA products",[role("DNaseI-hydrolysed promoter-bearing DNA; possible undigested template")],label="independent DNA products; digestion is not physical discard")
 else:
  promoter = Construct(template).span("T7 promoter")
  initial = transcript[0].top
  start = promoter[1] - len(initial)
  if not next(segment for segment in template if segment.name == "T7 promoter").top.endswith(initial):
   raise ValueError("Initial RNA bases must match the coding end of the T7 promoter")
  sc.strand("aRNA", transcript, at=start, label=rna_label+" aligned to the copied DNA interval")
  add_duplex(sc, "original promoter DNA", template, "Retained DNA duplex, coding strand",
             complement_label="Retained DNA duplex, T7 template strand")
  ercc = template_state.strands["ERCC duplexes"]
  sc.strand("ERCC template population", ercc.segs, label=ercc.label)
 sc.strand("ERCC aRNA", [role("Separate ERCC-derived antisense RNA population")],
           label="ERCC-derived T7 transcripts" if stage == "intact" else "ERCC-derived aRNA fragments")
 sc.strand("prior RNA", [role("Possible original cellular and ERCC RNA or processing remnants")],
           label="Prior populations; carryover unassigned")
 if stage!="intact":
  sc.strand("other RNA fragments",[role("other aRNA fragments without the RT1 tag; not expected to enrich with both PCR handles")],label="nonamplification does not physically remove these fragments")
 return sc
def pool_ligation_geometry(substrate):
    """Represent the ligation-competent class shown in 2014 Supplementary Fig. S2."""
    scene = adapter_state()
    transcript = substrate.strands["aRNA"].segs
    scene.strand("ligatable aRNA", transcript, mod3="OH",
                 label="INFERRED — tag-retaining aRNA with a ligatable 3′ end")
    scene.ligation_end("adapter", adapter_parts()[0].name, kind="single-strand",
                       polarity="5-prime", text="adapter 5′ phosphate")
    scene.ligation_end("ligatable aRNA", transcript[-1].name, kind="single-strand",
                       polarity="3-prime", owner="substrate", text="RNA 3′ hydroxyl")
    return AdapterLigationGeometry.known(
        "single-strand", scene,
        statement="For the joined class in Fig. S2, T4 RNA ligase seals the RNA 3′ hydroxyl "
                  "to the Table S8 adapter's 5′ phosphate. Other fragment termini remain unassigned.")


def ligated_state(substrate, donor):
 sc=Scene()
 a_rna = substrate.strands["aRNA"]
 adapter = donor.strands["adapter"]
 sc.strand("tagged RNA", [*a_rna.segs, *adapter.segs], mod3=adapter.mod3,
           label="tag-retaining aRNA fragment joined to native adapter")
 sc.junction("tagged RNA","antisense RNA insert; physical U",adapter_parts()[0].name,"RNA 3′–adapter 5′ phosphodiester")
 sc.strand("other populations",[role("possible untagged/internal aRNA fragments, unligated adapters, original RNA/ERCC, promoter DNA/DNA fragments and free primers")],label="independent possible co-carried populations")
 return sc
def rt2_state(ligated):
 sc=Scene()
 parent = ligated.strands["tagged RNA"]
 rna_end = "antisense RNA insert; physical U"
 rna_interval = Construct(parent.segs).slice(last=rna_end)
 sc.strand("second RT cDNA", [*rt2_head(), *rc_parts(rna_interval.segments)], label=RT2_LABEL)
 sc.strand("RNA template", parent.segs, mod3=parent.mod3,
           label="Retained original RNA–adapter template")
 sc.junction("RNA template", rna_end, "ordered pool barcode",
             "Retained RNA 3′–adapter 5′ phosphodiester")
 sc.strand("other populations",[role("possible earlier original RNA/ERCC, promoter DNA/DNA hydrolysate, primers and non-tagged RNA fragments; recovery unresolved")],label="independent molecular populations")
 return sc
def amplified_state():
 sc=Scene();add_duplex(sc,"expected PCR daughter",list(FINAL_LIBRARY),"expected two-primer amplified library; bounded native precursor geometry")
 sc.strand("prior templates",[role("possible original RNA/ERCC, promoter templates/hydrolysate, RNA–adapter templates, RT2cDNA, free primers and nonamplifying fragments; partition unresolved")],label="independent possible carried original/copy populations")
 return sc

def graph_tools(g):
 def inp(i,label,kind=MaterialKind.CATALYST,state=None): return g.input(i,label,kind,state=state)
 def out(i,label,state,kind=MaterialKind.MOLECULAR): return g.product(i,label,kind,state=state)
 def op(i,label,kind,inputs,state,reason="",geometry=None):
  product=out(i+"_out",label,state)
  g.react(i,label,kind,inputs,(product,),**({"reason":reason} if reason else {}),geometry=geometry)
  return product
 def clean(i,label,x,state=None):
  selection=inp(i+"_selection",label,MaterialKind.SELECTION);product=out(i+"_out",label,state if state is not None else x.state,x.kind);waste=out(i+"_waste","physically removed cleanup flow-through/washes",None,MaterialKind.WASTE)
  g.react(i,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(product,waste));g.discard(waste,"physically removed wash/flow-through fraction; exact molecular partition remains unassigned")
  return product
 return inp,out,op,clean
IS_MARS2=False
PROTOCOL="MARS-seq"
WELL_NT,UMI_NT,RANDOM_NT=6,4,3
NOTES="01_mars-seq.html"
SOURCE="https://doi.org/10.1126/science.1247651"
RT2="TCTAGCCTTCTCGCAGCACATC"
READ_LIMIT="Original2014SupplementMethods:HiSeq2500 paired-end; cycle numbers/index acquisition unassigned. Canonical TruSeq sites provide only computed endpoint compatibility; loaded sequencing oligos remain unverified."
CAVEAT="The ligation panel shows the representative acceptor class in Supplementary Fig. S2. INFERRED—Original SupplementTableS7 prints RT2 TCTAGCCTTCTCGCAGCACATC, whereas Methods calls it complementary to adapterAGATCGGAAGAGCGTCGTGTAG. Its reversal CTACACGACGCTCTTCCGATCT equals the computed adapter reverse complement; possible3′→5′listing is unresolved. The printed oligo is retained without choosing its landing; the expected Read1-side PCR daughter remains inferred. Later2019RT2 does not settle the2014order. Original2014fullMethods coauthor upload is independently distinguished from the two-page table extract. ExoI follows24wellintermediatepooling, then1.2×SPRI/192cellbatches; no2019reagent/order inheritance."
# Original2014TableS7 splits each printed PCR primer across sequence/role-label lines.
SOURCE_OLIGO_EXCEPTIONS={"pcr_forward":"Jaitin2014TableS7: role label interrupts two printed sequence lines; assembled directly from the original table.","pcr_reverse":"Jaitin2014TableS7: role label interrupts two printed sequence lines; assembled directly from original table."}

TITLE=PROTOCOL+" — native three-level indexed T7 amplification"
SUMMARY="Actual RT1-extended cDNA becomes a paired T7-promoter template. T7 makes new RNA copies, DNA-template digestion precedes physical recovery, and fragmented RNA acquires a phosphorylated/C3-blocked pool adapter before RT2 and PCR."
ADAPTER_MOD3="C3 spacer; no3′OH"
INDEX=feature("pool_barcode","sample_index","fixed",note="Representative ix1 source adapter; inline4-base identity, not an instrument index read")
CELL=feature("cell_barcode_well","cell_barcode","whitelist",whitelist=PROTOCOL+" RT1 set")
UMI=feature("umi","umi","random")
T7="TAATACGACTCACTATAGGG"
SPACER="CGATTGAGGCCGG"
HANDLE="GACGTGTGCTCTTCCGATCT"
LIG="AGATCGGAAGAGCGTCGTGTAG"
POOL="GACT"
def rt_parts():
 return [Segment("5′spacer",SPACER),Segment("T7 promoter",T7,"t7"),Segment("transcribed leader","GC"),Segment("RT1/PCR handle",HANDLE,"r2"),Segment("well barcode","N"*WELL_NT,"cbc",placeholder=True,feature=CELL),Segment("UMI","N"*UMI_NT,"umi",placeholder=True,feature=UMI),Segment("oligo(dT)","T"*20),Segment("N anchor","N",placeholder=True)]
def adapter_parts(): return [Segment("ordered pool barcode",POOL,"cbc",feature=INDEX),Segment("adapter random bases","N"*RANDOM_NT,placeholder=True),Segment("ligation/RT2 handle",LIG,"r1")]
def adapter_state():
 sc=Scene();sc.strand("adapter",adapter_parts(),mod5="p",mod3=ADAPTER_MOD3,label="DNA donor; source5′phosphate and3′C3block")
 return sc
def rt2_head():
 if IS_MARS2: return [Segment("native RT2",RT2,"r1"),*rc_parts(adapter_parts()[:2])]
 return [role("native printed-RT2-derived end; orientation/landing unresolved",inferred=True),*rc_parts(adapter_parts()[:2])]
RT2_LABEL="actual RT2-extended single-stranded DNA; no completed P5/P7 arms" if IS_MARS2 else "INFERRED—actual RT2copy class; printed2014 RT2 orientation/landing unresolved"
from illumina import P5,P7_RC,TRUSEQ_READ1,TRUSEQ_READ2,TRUSEQ_P5_FULL,P7
P5_PCR=TRUSEQ_P5_FULL
P7_PCR=P7+TRUSEQ_READ2
FINAL_LIBRARY=Construct([Segment("P5",P5,"p5"),Segment("TruSeqRead1 nonoverlap",TRUSEQ_READ1[4:],"r1",inferred=not IS_MARS2),*rc_parts(adapter_parts()[:2]),role("sense transcript3′tag"),Segment("copied N anchor","N",placeholder=True),Segment("copied oligo(dT)","A"*20),Segment("complementary UMI","N"*UMI_NT,"umi",placeholder=True,feature=UMI),Segment("complementary well barcode","N"*WELL_NT,"cbc",placeholder=True,feature=CELL),Segment("TruSeqRead2 complement",revcomp(TRUSEQ_READ2),"r2"),Segment("P7 complement",P7_RC,"p7")],name=PROTOCOL+" expected native PCR daughter")
# Reverse adapter order in rc_parts is random bases then pool identity, derived from its physical donor.
SEQ_PRIMERS=sp.TRUSEQ["R1"],sp.TRUSEQ["R2"]
FINAL_CAPTION="Expected native PCR daughter from source primer flanks; actual PCR input remains RT2-derived single-stranded DNA."
SEQUENCING_ENDING=READ_LIMIT
SEQUENCING_INTRO=READ_LIMIT
READ_SPECS=(sp.read_spec("Read 1",75 if IS_MARS2 else "unassigned",str(RANDOM_NT)+"adapter random bases+4-base pool barcode then transcript","extract_then_include"),sp.read_spec("Read 2",15 if IS_MARS2 else "unassigned",str(WELL_NT)+"well barcode+"+str(UMI_NT)+"UMI","extract"))
if IS_MARS2:
 READ_SPECS+= (sp.read_spec("Index 1 (i7)","not acquired","source procedure explicitly no indices","not_applicable"),sp.read_spec("Index 2 (i5)","not acquired","source procedure explicitly no indices","not_applicable"))
else:
 READ_SPECS+= (sp.read_spec("Index 1 (i7)","unassigned","acquisition not assigned; inlinepool does not establish instrument cycles","undetermined"),sp.read_spec("Index 2 (i5)","unassigned","acquisition not assigned","undetermined"))
def oligos():
 yield oligo("native RT1",rt_parts())
 yield oligo("representative ix1 pool adapter",adapter_parts(),mods="/5Phos/ … /3SpC3/")
 yield oligo("source-written RT2",[Segment("RT2",RT2)])
 yield oligo("source P5/Read1 PCR",[Segment("P5/Read1",P5_PCR)])
 yield oligo("source P7/Read2 PCR",[Segment("P7/Read2",P7_PCR)])

def protocol_graph():
 g=ProtocolGraph(PROTOCOL,authority=SOURCE);inp,out,op,clean=graph_tools(g)
 primary=g.input("mrna","single-cell poly(A) RNA in capture well",MaterialKind.BIOLOGICAL,state=rna_start(),primary=True)
 ercc=inp("ercc","independent ERCC poly(A) RNA spike-in",MaterialKind.MOLECULAR,rna_start("independent ERCC spike-in RNA"))
 primer=inp("rt_primer","source-native RT1",MaterialKind.OLIGO,Construct(rt_parts()))
 rt=inp("superscript_iii","SuperScriptIII;42°C2min/50°C50min/85°C5min")
 first=op("reverse_transcription","RT1 extension in each cell well",StepKind.REVERSE_TRANSCRIPTION,((primary,InputRole.TEMPLATE),(ercc,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),first_state())
 if not IS_MARS2:
  peers=inp("peer_wells","other independently barcoded RT wells",MaterialKind.MOLECULAR,first_state())
  first=op("pool_initial","Pool first-strand reactions into24intermediate wells",StepKind.POOL,((first,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),first_state())
 exo=inp("exonuclease_i","Exonuclease I, 37 °C for 30 min")
 first=op("remove_free_primers","Hydrolyse unincorporated RT1; fragments remain in mixture",StepKind.DIGESTION,((first,InputRole.TEMPLATE),(exo,InputRole.CATALYST)),first_state(True))
 heat=inp("exonuclease_heat","80 °C for 10 min",MaterialKind.CONDITION)
 stopped=out("exonuclease_stopped","cDNA mixture after exonuclease inactivation",first.state)
 g.react("stop_exonuclease","Heat-inactivate exonuclease I before SPRI recovery",
         StepKind.THERMAL_TREATMENT,((first,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
         (stopped,),changes_molecule=False)
 g.declare_reviewed_scope(("exonuclease_heat","stop_exonuclease"),SOURCE)
 first=stopped
 if IS_MARS2:
  peers=inp("peer_pools","other ExoI-treated wells/pools",MaterialKind.MOLECULAR,first_state(True))
  first=op("pool_final","Pool384well plate via12then6wells",StepKind.POOL,((first,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),first_state(True))
  first=clean("first_cleanup","0.9×AMPure recovery19µl",first)
 else:
  beads=inp("first_cleanup_selection","1.2× SPRI beads added to each ExoI-treated well",MaterialKind.SELECTION)
  bound=out("spribound_well","cDNA preparation bound to SPRI beads in an intermediate well",first.state)
  g.react("bind_intermediate_wells","Bind cDNA to SPRI beads before row pooling",StepKind.BINDING,
          ((first,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(bound,),changes_molecule=False)
  peers=inp("peer_pools","other SPRI preparations from the same 192-cell row",MaterialKind.MOLECULAR,bound.state)
  pooled=op("pool_final","Pool the SPRI preparations from one 192-cell row",StepKind.POOL,
            ((bound,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),bound.state)
  elution=inp("first_elution_buffer","10 mM Tris-HCl pH 7.5 for the 17 µL cDNA eluate",
              MaterialKind.CONDITION)
  first=out("first_cleanup_out","Recovered pooled cDNA eluate for second-strand synthesis",pooled.state)
  excluded=out("first_cleanup_waste","Removed wash and residual bead fractions",None,MaterialKind.WASTE)
  g.react("first_cleanup","Wash the row pool and recover its cDNA eluate",StepKind.CLEANUP,
          ((pooled,InputRole.TEMPLATE),(elution,InputRole.CONDITION)),(first,excluded))
  g.discard(excluded,"Excluded during physical cleanup; exact recovery remains open.")
 second=inp("second_strand_mix","NEB second-strand kit;16°C2h" if IS_MARS2 else "NEB second-strand kit;16°C2.5h")
 ds=op("second_strand","Convert actual first cDNA to dsDNA including paired T7 promoter",StepKind.EXTENSION,((first,InputRole.TEMPLATE),(second,InputRole.CATALYST)),duplex_state())
 ds=clean("ds_cleanup","1.4×SPRI recovery8µl; IVT on retained beads",ds)
 t7=inp("t7_mix","T7HighYield polymerase+A/C/G/U rNTPs;37°Covernight")
 arna=op("ivt","T7 transcription makes new initialGGG/GC-bearing RNA; DNA retained",StepKind.TRANSCRIPTION,((ds,InputRole.TEMPLATE),(t7,InputRole.CATALYST)),ivt_state(template_state=ds.state))
 dnase=inp("turbo_dnase_i","TurboDNaseI37°C15min")
 arna=op("digest_dna","Hydrolyse promoter DNA template; no physical discard at digestion",StepKind.DIGESTION,((arna,InputRole.TEMPLATE),(dnase,InputRole.CATALYST)),ivt_state(dnase=True))
 arna=clean("rna_cleanup","1.2×SPRI aRNA recovery",arna)
 fragment=inp("fragment_conditions","Zn2+fragmentation70°C3min;stop solution",MaterialKind.CONDITION)
 arna=op("fragment_arna","Fragment RNA; tag-retaining and internal populations remain",StepKind.FRAGMENTATION,((arna,InputRole.TEMPLATE),(fragment,InputRole.CONDITION)),ivt_state("fragmented",dnase=True))
 arna=clean("fragment_cleanup","2×SPRI fragmented RNA recovery",arna)
 adapter=inp("pool_adapter","source5′phosphorylated/3′C3blocked DNA adapter",MaterialKind.ADAPTER,adapter_state())
 ligase=inp("rna_ligase","T4RNA ligase1+DMSO/ATP/PEG;22°C2h after70°C3min annealing")
 geom=pool_ligation_geometry(arna.state)
 arna=op("ligate_pool_adapter","Ligate native pool-adapter DNA to fragmented RNA",StepKind.LIGATION,((arna,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),ligated_state(arna.state, adapter.state),geometry=geom)
 if IS_MARS2: arna=clean("ligation_cleanup","1.5×SPRI ligation-product recovery",arna)
 rt2=inp("rt2","source-written second RT primer",MaterialKind.OLIGO,RT2)
 rt2mix=inp("affinityscript","AffinityScript42°C2min/45°C50min/85°C5min" if IS_MARS2 else "AffinityScript42°C2min/50°C45min/85°C5min")
 copied=op("second_reverse_transcription",RT2_LABEL,StepKind.REVERSE_TRANSCRIPTION,((arna,InputRole.TEMPLATE),(rt2,InputRole.STRUCTURAL),(rt2mix,InputRole.CATALYST)),rt2_state(arna.state))
 copied=clean("rt2_cleanup","1.5×SPRI RT2cDNA recovery",copied)
 f=inp("pcr_forward","source P5/Read1 enrichment oligo",MaterialKind.OLIGO,P5_PCR)
 reverse_primer = Construct([Segment("P7/Read2 enrichment oligo", P7_PCR)])
 r = inp("pcr_reverse", "source P7/Read2 enrichment oligo", MaterialKind.OLIGO, reverse_primer)
 pol=inp("pcr_mix","KAPAHiFi;example14cycles2at57°C+12at65°C;calibrate11–17" if IS_MARS2 else "KAPA PCR ready mix; source calls nested PCR, exact cycle count unassigned")
 library=out("library","native amplified "+PROTOCOL+" library",amplified_state(),MaterialKind.LIBRARY)
 # The RT2-order ambiguity limits the other end, but does not erase the
 # copied RT1 handle in this representative incoming strand.
 p7_reference = PrimerExtension(
     Construct(copied.state.strands["second RT cDNA"].segs),
     reverse_primer, len(HANDLE),
     "The P7 primer can copy from the retained RT1-derived interval. Its daughter still carries the unresolved RT2 boundary.")
 geometry = StrandPCRGeometry(
     copied.state,
     (PCRStrandContact("second RT cDNA", r.id, p7_reference.primer, len(HANDLE)),),
     "The Table S7 P7 primer pairs with the retained copied RT1 handle. The opposite "
     "contact and full founder geometry remain open because the printed RT2 orientation is unresolved.",
 )
 g.react("library_pcr","Amplify actual recovered RT2ssDNA; full first-cycle geometry bounded",StepKind.PCR,((copied,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(library,),geometry=geometry)

 if not IS_MARS2:
  first_daughter = Scene()
  first_daughter.strand("P7 daughter", list(p7_reference.product()),
                        label="INFERRED — new P7 daughter")
  g.annotate(DetailView("library_pcr", "INFERRED — product of the RT1-side contact",
                        "This strand is copied from the second-RT cDNA. It precedes the "
                        "opposite PCR contact, which remains open because the 2014 RT2 "
                        "order is unresolved.", state=first_daughter))

 library=clean("final_cleanup","0.7×SPRI library recovery",library)
 qc_source = SOURCE + " Supplementary Methods §5.4"
 qubit = out("library_qubit", "Qubit concentration sample", None, MaterialKind.QC)
 sizing = out("library_tapestation", "TapeStation size sample", None, MaterialKind.QC)
 retained = out("retained_library", "Library stock retained after QC sampling",
                library.state, MaterialKind.LIBRARY)
 g.react("final_qc", "Withdraw separate aliquots for concentration and size QC",
         StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qubit, sizing, retained),
         source=qc_source, changes_molecule=False)
 for key, aliquot, instrument, measurement in (
     ("qubit", qubit, "Qubit fluorometer", "library concentration"),
     ("tapestation", sizing, "Agilent 2200 TapeStation", "mean molecule size"),
 ):
  device = inp(key + "_instrument", instrument, MaterialKind.CONDITION)
  result = out(key + "_measurement", measurement + " measured", None, MaterialKind.QC)
  g.react(key + "_measure", "Measure " + measurement + " with " + instrument,
          StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (device, InputRole.CONDITION)),
          (result,), source=qc_source, changes_molecule=False)
  g.mark_terminal(Terminal(result.id, Disposition.QC, "Separate analytical sample."))
  g.declare_reviewed_scope((device.id, key + "_measure"), qc_source)
 g.declare_reviewed_scope(("final_qc", retained.id), qc_source)
 g.sequence(retained,SequencingPlan(library=FINAL_LIBRARY,primers=SEQ_PRIMERS,acquired_roles=("Read 1","Read 2"),read_lengths={}, read_uses={"Read 1":"extract_then_include","Read 2":"extract"},
                                     limitation=READ_LIMIT))
 scope=["mrna","ercc","rt_primer","superscript_iii","reverse_transcription","exonuclease_i","remove_free_primers","peer_pools","pool_final","first_cleanup_selection","first_cleanup","second_strand_mix","second_strand","ds_cleanup_selection","ds_cleanup","t7_mix","ivt","turbo_dnase_i","digest_dna","rna_cleanup_selection","rna_cleanup","fragment_conditions","fragment_arna","fragment_cleanup_selection","fragment_cleanup","pool_adapter","rna_ligase","ligate_pool_adapter","rt2","affinityscript","second_reverse_transcription","rt2_cleanup_selection","rt2_cleanup","pcr_forward","pcr_reverse","pcr_mix","library_pcr","final_cleanup_selection","final_cleanup","final_cleanup_out"]
 if IS_MARS2: scope.extend(("ligation_cleanup_selection","ligation_cleanup"))
 else: scope.extend(("peer_wells","pool_initial","bind_intermediate_wells","first_elution_buffer"))
 g.declare_reviewed_scope(scope,SOURCE)
 return g.require_publishable()
