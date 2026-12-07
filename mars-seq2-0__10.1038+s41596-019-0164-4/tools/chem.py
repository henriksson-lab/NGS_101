"""Source-owned MARS-seq native reactions; polymer populations/fates explicit."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from chemdraw import Construct,Scene,Segment,complement_segments,revcomp,feature,oligo
from dataclasses import replace
from protocol_model import role
from protocol_graph import DetailView, MolecularRelation, ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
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
 sc.strand("ERCC cDNA", [role("Independent ERCC-derived first-strand DNA bearing the well RT primer")],
           label="Spike-in cDNA is a separate copied population")
 sc.strand("original RNA",[role("independent original cellular/ERCC RNA; possible RNA:cDNA hybrid association")],label="original RNA retained; native fold not reconstructed")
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
def ligated_state():
 sc=Scene();sc.strand("tagged RNA",[*rna_parts(),*adapter_parts()],mod3=ADAPTER_MOD3,label="tag-retaining aRNA fragment joined to native adapter; RNA/DNA boundary explicit")
 sc.junction("tagged RNA","antisense RNA insert; physical U",adapter_parts()[0].name,"RNA3′–adapter5′ phosphodiester; detailed facing-end state bounded")
 sc.strand("other populations",[role("possible untagged/internal aRNA fragments, unligated adapters, original RNA/ERCC, promoter DNA/DNA fragments and free primers")],label="independent possible co-carried populations")
 return sc
def rt2_parts():
 # The variable insert is cDNA after RT2 even though its template was RNA.
 return [*rt2_head(), role("Transcript insert; variable length"), *rc_parts(rna_parts()[:-1])]
def rt2_state(*copies, template_parts=None):
 sc=Scene();sc.strand("second RT cDNA",rt2_parts(),label=RT2_LABEL)
 for copy in copies:
  sc.strand(copy.name, list(copy), label=copy.name)
 if template_parts is None:
  template_parts = (*rna_parts(), *adapter_parts())
 sc.strand("RNA template",template_parts,mod3=ADAPTER_MOD3,label="independent original RNA–adapter template; not consumed by RT")
 sc.strand("other populations",[role("possible earlier original RNA/ERCC, promoter DNA/DNA hydrolysate, primers and non-tagged RNA fragments; recovery unresolved")],label="independent molecular populations")
 return sc
def amplified_state():
 sc=Scene();add_duplex(sc,"indexed cDNA",list(FINAL_LIBRARY),"Representative two-primer amplified library")
 sc.strand("prior templates",[role("possible original RNA/ERCC, promoter templates/hydrolysate, RNA–adapter templates, RT2cDNA, free primers and nonamplifying fragments; partition unresolved")],label="independent possible carried original/copy populations")
 return sc

def graph_tools(g):
 def inp(i,label,kind=MaterialKind.CATALYST,state=None): return g.input(i,label,kind,state=state)
 def out(i,label,state,kind=MaterialKind.MOLECULAR,chemical_state=None):
  return g.product(i,label,kind,state=state,chemical_state=chemical_state)
 def op(i,label,kind,inputs,state,reason="",geometry=None,chemical_state=None):
  product=out(i+"_out",label,state,chemical_state=chemical_state)
  g.react(i,label,kind,inputs,(product,),**({"reason":reason} if reason else {}),geometry=geometry)
  return product
 def clean(i,label,x,state=None):
  selection=inp(i+"_selection",label,MaterialKind.SELECTION);product=out(i+"_out",label,state if state is not None else x.state,x.kind,x.chemical_state);waste=out(i+"_waste","physically removed cleanup flow-through/washes",None,MaterialKind.WASTE)
  g.react(i,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(product,waste));g.discard(waste,"physically removed wash/flow-through fraction; exact molecular partition remains unassigned")
  return product
 return inp,out,op,clean
IS_MARS2=True
PROTOCOL="MARS-seq2.0"
WELL_NT,UMI_NT,RANDOM_NT=7,8,5
NOTES="01_mars-seq2.html"
SOURCE="https://doi.org/10.1038/s41596-019-0164-4"
RT2="CTACACGACGCTCTTCCGATCT"
READ_LIMIT="Published2019protocol Step62:NextSeq500HighOutputv2,75R1/15R2/noindices. R2ends afterwell7+UMI8. Loaded instrument primer oligos are unassigned; canonical TruSeq sites are a computed compatibility view."
CAVEAT="Source-native2019mainprotocol,RT1Table1andadapterTable2 define this chemistry independently of2014. SupplementMOESM1 historical read-design example3I.4P.50M/7W.8R.5I differs from nativeN5adapter/4pool and selected75/15run; that previously reviewed discrepancy remains unresolved and is not silently changed. Actual RNA usesU; RT1primerDNA carriesT; T7initialGGG is transcribed. Source exonuclease_i precedes pooling. RNA originals, primer hydrolysate and promoterDNA digestion products remain explicit independent populations through physical recoveries; complete partition/purity is unassigned."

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
 sc.ligation_end("adapter", adapter_parts()[0].name, kind="single-strand",
                 polarity="5-prime", text="Published ligating 5′ phosphate")
 return sc
def rt2_head():
 if IS_MARS2: return [Segment("native RT2",RT2,"r1"),*rc_parts(adapter_parts()[:2])]
 return [role("native printed-RT2-derived end; orientation/landing unresolved",inferred=True),*rc_parts(adapter_parts()[:2])]
RT2_LABEL="actual RT2-extended single-stranded DNA; no completed P5/P7 arms" if IS_MARS2 else "INFERRED—actual RT2copy class; printed2014 RT2 orientation/landing unresolved"
from illumina import P5,P7_RC,TRUSEQ_READ1,TRUSEQ_READ2,TRUSEQ_P5_FULL,P7
P5_PCR=TRUSEQ_P5_FULL
P7_PCR=P7+TRUSEQ_READ2
P5_PRIMER = Construct([
    Segment("P5", P5, "p5"),
    Segment("TruSeq Read 1 arm", TRUSEQ_READ1[4:], "r1"),
], "P5/Read 1 enrichment primer")
P7_PRIMER = Construct([
    Segment("P7", P7, "p7"),
    Segment("TruSeq Read 2 arm", TRUSEQ_READ2, "r2"),
], "P7/Read 2 enrichment primer")
RT2_COPY = Construct(rt2_parts(), "Representative RT2 cDNA")
FIRST_COPY = PrimerExtension(
    RT2_COPY, P7_PRIMER, len(HANDLE),
    "The 3′ end of P7/Read 2 lands on the copied RT1 handle.",
)
P7_COPY = FIRST_COPY.product("Representative P7-initiated strand")
SECOND_COPY = PrimerExtension(
    P7_COPY, P5_PRIMER, len(RT2),
    "The 3′ end of P5/Read 1 lands on the RT2 complement made by the first copy.",
)
FINAL_LIBRARY = SECOND_COPY.product(PROTOCOL + " representative indexed cDNA")
PCR_GEOMETRY = PCRGeometry.exact(
    FINAL_LIBRARY, PCRPrimer(P5_PRIMER.name, P5_PCR), PCRPrimer(P7_PRIMER.name, P7_PCR),
    statement="Both enrichment primers face inward on the duplex derived from successive copies.",
)
# Reverse adapter order in rc_parts is random bases then pool identity, derived from its physical donor.
SEQ_PRIMERS=sp.TRUSEQ["R1"],sp.TRUSEQ["R2"]
FINAL_CAPTION="Representative PCR daughter derived from the first P7- and P5-initiated copies of RT2 cDNA."
SEQUENCING_ENDING=READ_LIMIT
SEQUENCING_INTRO=READ_LIMIT
SHOW_READ_CONTENT = False
READ_SPECS_NOTE = ("Published Table 2 and Procedure step 62 define the inline pool barcode and "
                   "selected run. The separate primer-placement view tests compatibility; "
                   "the study does not identify the loaded sequencing primer oligos.")
READ_SPECS = (
    sp.read_spec("Read 1", 75, f"{RANDOM_NT} random adapter bases, then the 4-base inline "
                 "pool barcode and transcript", "extract_then_include"),
    sp.read_spec("Read 2", 15, f"{WELL_NT}-base well barcode and {UMI_NT}-base UMI", "extract"),
    sp.read_spec("Index 1 (i7)", "not acquired", "No index reads in step 62", "not_applicable"),
    sp.read_spec("Index 2 (i5)", "not acquired", "No index reads in step 62", "not_applicable"),
)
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
 exo=inp("exonuclease_i","ExonucleaseI37°C30min;80°C10min inactivation")
 first=op("remove_free_primers","Hydrolyse unincorporated RT1; fragments remain in mixture",StepKind.DIGESTION,((first,InputRole.TEMPLATE),(exo,InputRole.CATALYST)),first_state(True))
 peers=inp("peer_pools","Independently barcoded ExoI-treated wells from the selected plate",
           MaterialKind.MOLECULAR,first_state(True))
 first=op("pool_initial_row","Pool selected first strands into one of twelve intermediate wells",
          StepKind.POOL,((first,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),first_state(True))
 paired_well=inp("paired_intermediate_well","Independently pooled partner among the last six intermediate wells",
                 MaterialKind.MOLECULAR,first_state(True))
 first=op("pool_final","Combine paired intermediate wells to leave six wells in the row",
          StepKind.POOL,((first,InputRole.TEMPLATE),(paired_well,InputRole.TEMPLATE)),first_state(True))
 g.declare_reviewed_scope(("pool_initial_row", paired_well.id), "MARS-seq2.0 Procedure steps 31–32")
 first=clean("first_cleanup","0.9×AMPure recovery19µl" if IS_MARS2 else "1.2×SPRI recovery17µl",first)
 second=inp("second_strand_mix","NEB second-strand kit;16°C2h" if IS_MARS2 else "NEB second-strand kit;16°C2.5h")
 ds=op("second_strand","Convert actual first cDNA to dsDNA including paired T7 promoter",StepKind.EXTENSION,((first,InputRole.TEMPLATE),(second,InputRole.CATALYST)),duplex_state())
 ds=clean("ds_cleanup","1.4×SPRI recovery8µl; IVT on retained beads",ds)
 t7=inp("t7_mix","T7HighYield polymerase+A/C/G/U rNTPs;37°Covernight")
 arna=op("ivt","T7 transcription makes new initialGGG/GC-bearing RNA; DNA retained",StepKind.TRANSCRIPTION,((ds,InputRole.TEMPLATE),(t7,InputRole.CATALYST)),ivt_state(template_state=ds.state))
 dnase=inp("turbo_dnase_i","TurboDNaseI37°C15min")
 arna=op("digest_dna","Hydrolyse promoter DNA template; no physical discard at digestion",StepKind.DIGESTION,((arna,InputRole.TEMPLATE),(dnase,InputRole.CATALYST)),ivt_state(dnase=True))
 arna=clean("rna_cleanup","1.2×SPRI aRNA recovery",arna)
 fragment=inp("fragment_conditions","Zn²⁺ RNA fragmentation reagent",MaterialKind.CONDITION)
 arna=op("fragment_arna","Fragment RNA; tag-retaining and internal populations remain",StepKind.FRAGMENTATION,((arna,InputRole.TEMPLATE),(fragment,InputRole.CONDITION)),ivt_state("fragmented",dnase=True))
 stop=inp("fragment_stop_solution","RNA fragmentation stop solution",MaterialKind.CONDITION)
 stopped=out("stopped_arna","Fragmented RNA after addition of stop solution",arna.state)
 g.react("stop_fragmentation","Cool and stop the RNA fragmentation reaction",StepKind.GENERIC,
         ((arna,InputRole.TEMPLATE),(stop,InputRole.CONDITION)),(stopped,),changes_molecule=False)
 arna=stopped
 g.declare_reviewed_scope(("fragment_stop_solution","stop_fragmentation"),SOURCE)
 arna=clean("fragment_cleanup","2×SPRI fragmented RNA recovery",arna)
 adapter=inp("pool_adapter","source5′phosphorylated/3′C3blocked DNA adapter",MaterialKind.ADAPTER,adapter_state())
 adapter_heat=inp("adapter_heat_condition","Plate-adapter heat and immediate cooling",MaterialKind.CONDITION)
 anneal_mix=out("rna_adapter_mix","Fragmented RNA contribution to the heated and cooled mixture",arna.state)
 prepared_adapter=out("prepared_plate_adapter","Plate-adapter contribution to the same mixture",adapter.state,MaterialKind.ADAPTER)
 g.react("prepare_plate_adapter_contact","Heat and immediately cool fragmented RNA with the plate adapter",
         StepKind.THERMAL_TREATMENT,
         ((arna,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(adapter_heat,InputRole.CONDITION)),
         (anneal_mix,prepared_adapter),changes_molecule=False)
 g.declare_reviewed_scope(("adapter_heat_condition","prepare_plate_adapter_contact"),
                          "MARS-seq2.0 protocol, steps 44–46")
 ligation_source = "Published MARS-seq2.0 protocol, steps 46–48"
 ligase=inp("rna_ligase","T4 RNA ligase 1 stock")
 atp=inp("ligation_atp","Fresh ATP for the ligation master mix",MaterialKind.MOLECULAR)
 ligation_conditions=inp("ligation_buffer","T4 ligation buffer, DMSO and PEG",MaterialKind.MOLECULAR)
 mixed_ligase=out("ligation_mix_enzyme","Ligase contribution from the prepared master mix",None,MaterialKind.CATALYST)
 mixed_atp=out("ligation_mix_atp","ATP contribution from the same master mix",None)
 mixed_conditions=out("ligation_mix_conditions","Buffer, DMSO and PEG from the same master mix",None,MaterialKind.CONDITION)
 g.react("assemble_ligation_mix","Prepare one plate-adapter ligation master mix",
         StepKind.GENERIC,((ligation_conditions,InputRole.TEMPLATE),(ligase,InputRole.CATALYST),
                           (atp,InputRole.STRUCTURAL)),
         (mixed_ligase,mixed_atp,mixed_conditions),changes_molecule=False,source=ligation_source)
 g.declare_reviewed_scope(("ligation_atp","ligation_buffer","assemble_ligation_mix"),ligation_source)
 geom=AdapterLigationGeometry.known(
     "single-strand", prepared_adapter.state, anneal_mix.state,
     statement="The published plate adapter joins through its 5′ phosphate. The facing "
               "RNA end distribution after fragmentation and recovery remains unresolved.")
 arna=op("ligate_pool_adapter","Ligate native pool-adapter DNA to fragmented RNA",StepKind.LIGATION,
         ((anneal_mix,InputRole.TEMPLATE),(prepared_adapter,InputRole.STRUCTURAL),
          (mixed_ligase,InputRole.CATALYST),(mixed_atp,InputRole.STRUCTURAL),
          (mixed_conditions,InputRole.CONDITION)),ligated_state(),geometry=geom)
 if IS_MARS2: arna=clean("ligation_cleanup","1.5×SPRI ligation-product recovery",arna)
 rt2_source = "Published MARS-seq2.0 protocol, steps 50–53 and Table 2"
 rt2_primer = Segment("Source RT2 primer", RT2, "r1")
 rt2 = inp("rt2", "Source-written second RT primer", MaterialKind.OLIGO,
           Construct([rt2_primer], name="RT2"))
 rt2_heat = inp("rt2_heat", "72 °C for 3 minutes, then immediate cooling before adding RT mix",
                MaterialKind.CONDITION)
 primed_view = deepcopy(arna.state)
 primed_view.anneal("RT2", [rt2_primer], to="tagged RNA",
                    pair=(rt2_primer.name, "ligation/RT2 handle"),
                    label="RT2 paired to the representative plate-adapter handle")
 primed = out("rt2_primed", "Prepared plate-adapter-ligated RNA and RT2 mixture", primed_view)
 retained_rt2 = out("rt2_carried", "RT2 already added before heat and cooling",
                    rt2.state, MaterialKind.OLIGO)
 g.react("rt2_prepare", "Add RT2 and heat and cool the recovered ligation product",
         StepKind.THERMAL_TREATMENT,
         ((arna,InputRole.TEMPLATE),(rt2,InputRole.STRUCTURAL),(rt2_heat,InputRole.CONDITION)),
         (primed, retained_rt2), changes_molecule=False, source=rt2_source)
 rt2mix = inp("affinityscript", "AffinityScript reverse transcriptase")
 rt2_nt = inp("rt2_dntps", "Deoxynucleotide contribution from the RT master mix",
              MaterialKind.MOLECULAR)
 rt2_buf = inp("rt2_buffer", "AffinityScript buffer and DTT from the same RT master mix",
               MaterialKind.CONDITION)
 copied=op("second_reverse_transcription", RT2_LABEL, StepKind.REVERSE_TRANSCRIPTION,
           ((primed,InputRole.TEMPLATE),(retained_rt2,InputRole.STRUCTURAL),
            (rt2mix,InputRole.CATALYST),(rt2_nt,InputRole.STRUCTURAL),(rt2_buf,InputRole.CONDITION)),
           tuple(rt2_state(template_parts=primed.state.strands["tagged RNA"].segs).rows()),
           chemical_state=RT2_COPY)
 g.declare_reviewed_scope(("rt2_heat", "rt2_prepare", "rt2_dntps", "rt2_buffer"), rt2_source)
 copied=clean("rt2_cleanup","1.5×SPRI RT2cDNA recovery",copied)
 enrichment_source = "MARS-seq2.0 reagent setup, Enrichment primers, and Steps 53–54"
 qc2 = out("rt2_qc", "RT2 cDNA aliquot diluted for QC2", copied.state,
           MaterialKind.QC, copied.chemical_state)
 enrichment_input = out("enrichment_input", "RT2 cDNA aliquot for enrichment", copied.state,
                        chemical_state=copied.chemical_state)
 backup = out("rt2_backup", "Remaining RT2 cDNA, optionally stored at −20 °C",
              copied.state, chemical_state=copied.chemical_state)
 g.react("allocate_rt2", "Take 1.2 µL for QC2 and 11.5 µL for enrichment PCR",
         StepKind.SPLIT, ((copied, InputRole.TEMPLATE),), (qc2, enrichment_input, backup),
         changes_molecule=False, source=enrichment_source)
 g.mark_terminal(Terminal(qc2.id, Disposition.QC, "Independent Box 1 QC2 aliquot."))
 g.mark_terminal(Terminal(backup.id, Disposition.UNRESOLVED, "Optional backup; actual storage unassigned."))
 primer_mix = inp("enrichment_primers", "One 25 µM enrichment primer working mix",
                  MaterialKind.MOLECULAR)
 f=out("pcr_forward","source P5/Read 1 enrichment oligo",P5_PRIMER,MaterialKind.OLIGO)
 r=out("pcr_reverse","source P7/Read 2 enrichment oligo",P7_PRIMER,MaterialKind.OLIGO)
 g.react("enrichment_components", "Identify the two primer species in the same enrichment mix",
         StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (f, r),
         changes_molecule=False, source=enrichment_source)
 g.declare_reviewed_scope(("allocate_rt2", "enrichment_input", "enrichment_primers",
                           "enrichment_components"), enrichment_source)
 pol=inp("pcr_mix","KAPA HiFi; example 14 cycles, 2 at 57 °C and 12 at 65 °C")
 def carry_enrichment_supplies(key, template, output, ports, geometry, label):
  carried = tuple(
      (out(key+"_"+material.id, material.label, material.state, material.kind), role_)
      for material, role_ in ports
  )
  g.react(key,label,StepKind.EXTENSION,((template,InputRole.TEMPLATE),*ports),
          (output,*(material for material,_ in carried)),
          geometry=geometry,source=enrichment_source)
  return carried
 ports = ((f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST))
 first=out("pcr_copy_rt1_out","First copy from the RT1-derived site",
           tuple(rt2_state(P7_COPY).rows()),chemical_state=P7_COPY)
 ports=carry_enrichment_supplies("pcr_copy_rt1",enrichment_input,first,ports,FIRST_COPY,
                                "Copy from the RT1-derived end within the enrichment PCR")
 paired=out("pcr_copy_rt2_out","Paired amplicon after copying the RT2-derived site",
            amplified_state(),chemical_state=FINAL_LIBRARY)
 ports=carry_enrichment_supplies("pcr_copy_rt2",first,paired,ports,SECOND_COPY,
                                "Copy from the newly available RT2-derived site in the same PCR")
 g.annotate(DetailView(paired.id,"Both enrichment primer sites",PCR_GEOMETRY.statement,
                       state=PCR_GEOMETRY.rows()))
 library=out("library","native amplified "+PROTOCOL+" library",amplified_state(),MaterialKind.LIBRARY,
             chemical_state=FINAL_LIBRARY)
 g.react("library_pcr","Amplify the representative duplex in the same enrichment PCR",StepKind.PCR,
         ((paired,InputRole.TEMPLATE),*ports),
         (library,),geometry=PCR_GEOMETRY,relations=(MolecularRelation.PCR_PRODUCT,))
 library=clean("final_cleanup","0.7×SPRI library recovery",library)
 if IS_MARS2:
  qc3 = out("qc3_sample", "Final library aliquot for QC3 dilution", None, MaterialKind.QC)
  finalized = out("post_qc3_stock", "Remaining library stock for concentration and size QC",
                  library.state, MaterialKind.LIBRARY, library.chemical_state)
  g.react("allocate_qc3", "Take the final library aliquot for QC3",
          StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qc3, finalized),
          changes_molecule=False, source="MARS-seq2.0 Nature Protocols Step 56 and Box 1")
  g.mark_terminal(Terminal(qc3.id, Disposition.QC, "Separate QC3 assay following dilution in EB8."))
  g.declare_reviewed_scope(("allocate_qc3",), "MARS-seq2.0 Nature Protocols Step 56 and Box 1")
  library = finalized
 qubit=out("qubit_sample","Qubit library concentration sample",None,MaterialKind.QC)
 tape=out("tapestation_sample","TapeStation library size-profile sample",None,MaterialKind.QC)
 retained=out("sequencing_stock","Library stock retained after QC sampling",library.state,
              MaterialKind.LIBRARY,library.chemical_state)
 g.react("final_qc","Allocate separate samples for concentration and library size QC",
         StepKind.SPLIT,((library,InputRole.TEMPLATE),),(qubit,tape,retained),
         changes_molecule=False)
 library=retained
 g.declare_reviewed_scope(("final_qc","sequencing_stock"),SOURCE)
 if IS_MARS2:
  qc_source = "MARS-seq2.0 Nature Protocols Steps 57–58"
  results = []
  for sample, instrument, measurement in (
      (qubit, "Qubit fluorometer and dsDNA HS assay", "Measured DNA mass concentration"),
      (tape, "2200 TapeStation or equivalent", "Measured library profile peak size"),
  ):
   device = g.input(sample.id + "_device", instrument, MaterialKind.CONDITION, source=qc_source)
   assayed = out(sample.id + "_assayed", "Assayed material outside the retained library", None,
                 MaterialKind.QC)
   result = out(sample.id + "_result", measurement, None, MaterialKind.CONDITION)
   step = sample.id + "_measure"
   g.react(step, measurement, StepKind.GENERIC,
           ((sample, InputRole.TEMPLATE), (device, InputRole.CONDITION)), (assayed, result),
           changes_molecule=False, source=qc_source)
   g.mark_terminal(Terminal(assayed.id, Disposition.QC, "Separate analytical sample."))
   g.declare_reviewed_scope((device.id, step), qc_source)
   results.append(result)
  loading_source = "MARS-seq2.0 Nature Protocols Steps 59–62"
  dilution = g.input("loading_dilution", "EB8 to 4 nM or another common pool molarity",
                     MaterialKind.CONDITION, source=loading_source)
  normalized = out("normalized_plate_library", "Plate library at common pooling molarity",
                   library.state, MaterialKind.LIBRARY, library.chemical_state)
  g.react("normalize_library", "Normalize using Qubit concentration and TapeStation size",
          StepKind.GENERIC, ((library, InputRole.TEMPLATE), (dilution, InputRole.CONDITION),
                             *((result, InputRole.CONDITION) for result in results)),
          (normalized,), changes_molecule=False, source=loading_source)
  peers = g.input("peer_plate_libraries", "Other QC-passing, normalized plate libraries",
                  MaterialKind.LIBRARY, source=loading_source)
  library = out("sequencing_pool", "Equimolar plate-library sequencing pool",
                normalized.state, MaterialKind.LIBRARY, normalized.chemical_state)
  g.react("pool_plate_libraries", "Combine normalized plate libraries for NextSeq 500",
          StepKind.POOL, ((normalized, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
          (library,), changes_molecule=False, source=loading_source)
  instrument = g.input("nextseq", "NextSeq 500 High Output v2 flow cell",
                       MaterialKind.CONDITION, source=loading_source)
  loaded = out("nextseq_library", "Normalized library pool at NextSeq acquisition",
               library.state, MaterialKind.LIBRARY, library.chemical_state)
  g.react("load_nextseq", "Present the pooled libraries for the NextSeq paired-end run",
          StepKind.GENERIC, ((library, InputRole.TEMPLATE),(instrument, InputRole.CONDITION)),
          (loaded,), changes_molecule=False, source=loading_source)
  g.declare_reviewed_scope(("loading_dilution", "normalize_library", "peer_plate_libraries",
                            "pool_plate_libraries", library.id, instrument.id, "load_nextseq", loaded.id), loading_source)
  library = loaded
 else:
  g.mark_terminal(Terminal(qubit.id,Disposition.QC,"Analytical sample; 2 µL is recommended."))
  g.mark_terminal(Terminal(tape.id,Disposition.QC,"Analytical sample; volume unassigned."))
 g.sequence(library,SequencingPlan(library=FINAL_LIBRARY,primers=SEQ_PRIMERS,acquired_roles=("Read 1","Read 2"),read_lengths={"Read 1":75,"Read 2":15},
                                    read_uses={"Read 1":"extract_then_include","Read 2":"extract"},
                                    limitation=READ_LIMIT))
 scope=["mrna","ercc","rt_primer","superscript_iii","reverse_transcription","exonuclease_i","remove_free_primers","peer_pools","pool_final","first_cleanup_selection","first_cleanup","second_strand_mix","second_strand","ds_cleanup_selection","ds_cleanup","t7_mix","ivt","turbo_dnase_i","digest_dna","rna_cleanup_selection","rna_cleanup","fragment_conditions","fragment_arna","fragment_cleanup_selection","fragment_cleanup","pool_adapter","rna_ligase","ligate_pool_adapter","rt2","affinityscript","second_reverse_transcription","rt2_cleanup_selection","rt2_cleanup","pcr_forward","pcr_reverse","pcr_mix","pcr_copy_rt1","pcr_copy_rt2","library_pcr","final_cleanup_selection","final_cleanup","final_cleanup_out"]
 if IS_MARS2: scope.extend(("ligation_cleanup_selection","ligation_cleanup"))
 else: scope.extend(("peer_wells","pool_initial"))
 g.declare_reviewed_scope(scope,SOURCE)
 return g.require_publishable()
