"""Native original CEL-seq chemistry, source-bounded to the2012 originals."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import celseq as C
from chemdraw import Construct,Scene,Segment,complement_segments,iupac_complement,revcomp,feature,oligo
from dataclasses import replace
from copy import deepcopy
from protocol_model import Drawing, role
from protocol_graph import DetailView,ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from illumina import P5, P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA3
from pcr import PCRGeometry, PrimerExtension
import seqprimers as sp

def rc_parts(parts):
 copied = []
 for part in reversed(parts):
  name = part.name + " complementary copy"
  if part.is_role_token():
   copied.append(role(name, molecular_feature=part.feature))
  elif part.name == "V anchor":
   copied.append(replace(part, name="Copied V anchor", top=iupac_complement(part.top),
                         bottom=part.top, note="B (C, G or T) complements the source V anchor."))
  else:
   copied.append(replace(part, name=name, top=revcomp(part.top), bottom=None))
 return copied
def add_duplex(sc,key,parts,label,*,complement_label=None):
 sc.strand(key,parts,label=label)
 bottom=complement_segments(parts)
 sc.anneal(key+" complement",bottom,to=key,pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label=complement_label or label)
def rna_start(population="endogenous cellular RNA"):
 sc=Scene();sc.strand("original RNA",[role(population+"; polyadenylated physical RNA U")],label=population+" population")
 return sc
def first_parts(): return [*rt_parts(),role("transcript-derived DNA insert")]
def rna_parts(coding_parts=None):
 parts = first_parts() if coding_parts is None else coding_parts
 t7 = next(i for i, part in enumerate(parts) if part.name == "T7 promoter")
 initial = C.T7_TRANSCRIBED_G
 if not parts[t7].top.endswith(initial):
  raise ValueError("The initial T7 RNA bases must match the end of the coding promoter strand")
 copied = [
  role("antisense RNA insert; physical U") if part.is_role_token() else
  replace(part, name="copied poly(U)" if part.name == "oligo-dT" else part.name,
          top=part.top.replace("T", "U"), bottom=None)
  for part in parts[t7 + 1:]
 ]
 return [Segment("T7-transcribed GGG; the next G is from RA5", initial, "t7"), *copied]
def first_state(exo=False):
 sc=Scene();sc.strand("first cDNA",first_parts(),label="actual primer-extended single-stranded cDNA")
 sc.strand("ERCC cDNA", [role("independent ERCC-derived first-strand DNA bearing the well RT primer")],
           label="Spike-in cDNA is a separate copied population")
 sc.strand("original RNA",
           [role("Independent cellular and ERCC RNA templates; hybrid occupancy unassigned")],
           label="Original RNA templates retained")
 sc.strand("primer products",[role("ExoI hydrolysed free-primer DNA; possible unreacted primers" if exo else "possible unincorporated RT primers")],label="independent primer population; hydrolysis is not physical removal")
 return sc
def duplex_state(first=None):
 parts = first_parts() if first is None else first.strands["first cDNA"].segs
 sc=Scene();add_duplex(sc,"T7 DNA template",parts,
                       "First-strand cDNA, T7 coding strand",
                       complement_label="Second-strand cDNA, T7 template strand")
 sc.strand("ERCC duplexes", [role("Independent spike-in-derived promoter-bearing duplexes")],
           label="ERCC-derived DNA remains a separate population")
 sc.strand("RNA remnants",[role("original RNA/ERCC or RNA fragments; second-strand kit processing/recovery not fully assigned")],label="independent possible RNA lineage")
 sc.strand("primer remnants",[role("possible unincorporated primers/DNA hydrolysate; recovery unassigned")],label="independent possible remnants")
 return sc
def peer_well_state():
 sc = Scene()
 sc.strand("peer DNA", [role("Promoter-bearing ds-cDNA with other well barcodes")],
           label="Other wells; independent cellular and ERCC cDNA")
 return sc
def pooled_duplex_state(representative, peers):
 sc = deepcopy(representative)
 peer = peers.strands["peer DNA"]
 sc.strand("peer DNA", peer.segs, label=peer.label)
 return sc
def ivt_state(template_state):
 sc = Scene()
 template = template_state.strands["T7 DNA template"].segs
 transcript = rna_parts(template)
 start = Construct(template).span("T7 promoter")[1] - len(transcript[0].top)
 sc.strand("aRNA", transcript, at=start,
           label="Released antisense RNA (U); same 5′→3′ register as coding DNA")
 sc.note("aRNA", "The released RNA is drawn over the copied interval for comparison. "
                 "The upper DNA strand runs in the same direction. Only the two DNA strands are paired.")
 add_duplex(sc,"original promoter DNA",template,
            "Retained DNA duplex: first-strand cDNA, T7 coding strand",
            complement_label="Retained DNA duplex: second-strand cDNA, T7 template strand")
 sc.blank("original promoter DNA")
 for name in ("ERCC duplexes", "peer DNA", "RNA remnants", "primer remnants"):
  carried = template_state.strands[name]
  new_name, label = {
   "ERCC duplexes": ("ERCC template population", carried.label),
   "peer DNA": ("peer DNA", "Other wells’ T7 DNA templates retained"),
   "RNA remnants": ("prior RNA", "Prior RNA; carryover unassigned"),
   "primer remnants": ("prior primer products", "Prior primer-derived material; carryover unassigned"),
  }[name]
  sc.strand(new_name, carried.segs, label=label)
 sc.blank("ERCC template population")
 sc.blank("prior RNA")
 sc.strand("ERCC aRNA", [role("Separate ERCC-derived antisense RNA population")],
           label="ERCC-derived T7 transcripts")
 sc.strand("peer aRNA", [role("T7 aRNA bearing the other well barcodes")],
           label="Other wells’ released T7 transcripts")
 sc.blank("ERCC aRNA")
 return sc

def fragmented_arna_state(incoming):
 sc = deepcopy(incoming)
 sc.strands["aRNA"].label = "Representative tag-retaining aRNA fragment; insert endpoint unassigned"
 sc.strands["ERCC aRNA"].label = "ERCC-derived aRNA fragments"
 sc.strands["peer aRNA"].label = "Other wells’ aRNA fragments"
 sc.strand("other RNA fragments",
           [role("Other aRNA fragments without the RT1 tag")],
           label="May remain physically present before selection")
 return sc

def recovered_arna_state(incoming):
 sc = deepcopy(incoming)
 sc.strands["aRNA"].label = "Recovered tag-retaining aRNA fragment; insert endpoint unassigned"
 for name in ("original promoter DNA", "original promoter DNA complement",
              "ERCC template population", "peer DNA"):
  strand = sc.strands[name]
  strand.label = "Recovery unassigned: " + strand.label
 return sc
def prepared_arna_state(recovered):
 sc=deepcopy(recovered)
 transcript=sc.strands["aRNA"]
 transcript.label="Representative tag-retaining aRNA fragment after phosphatase and PNK"
 sc.ligation_end("aRNA",transcript.segs[-1].name,kind="single-strand",polarity="3-prime",
                 owner="substrate",text="RNA 3′ hydroxyl acceptor")
 return sc

def ra3_state():
 sc=Scene()
 parts=adapter_parts()
 sc.strand("RA3",parts,mod3=ADAPTER_MOD3,label="native RA3 adapter")
 sc.ligation_end("RA3",parts[0].name,kind="single-strand",polarity="5-prime",
                 text="RA3 5′ joining end; activation unassigned")
 return sc

def vendor_rt_contact():
 ra3=Segment("Vendor RA3",TRUSEQ_SMALL_RNA_RA3,inferred=True)
 rtp=Segment("Vendor RTP contact","CCTTGGCACCCGAGAATTCCA",inferred=True)
 overhang=Segment("Vendor RTP 5′ G","G",inferred=True)
 scene=Scene()
 scene.strand("vendor RA3",(ra3,),label="RA3 adapter sequence in the Illumina reference")
 scene.anneal("vendor RTP",(overhang,rtp),to="vendor RA3",
              pair=(rtp.name,ra3.name),label="RTP primer with an unpaired 5′ G",
              unpaired=(overhang.name,))
 return scene

def ligated_state(prepared):
 transcript=prepared.strands["aRNA"].segs
 adapter=adapter_parts()
 sc=Scene();sc.strand("tagged RNA",[*transcript,*adapter],mod3=ADAPTER_MOD3,label="tag-retaining aRNA fragment joined to native adapter; RNA/DNA boundary explicit")
 sc.junction("tagged RNA",transcript[-1].name,adapter[0].name,"RNA3′–adapter5′ phosphodiester; detailed facing-end state bounded")
 for name in ("ERCC aRNA", "peer aRNA"):
  fragment = prepared.strands[name]
  sc.strand(name, fragment.segs, label=fragment.label + "; ligation occupancy unassigned")
 sc.strand("other populations",[role("possible untagged/internal aRNA fragments, unligated adapters, original RNA/ERCC, promoter DNA/DNA fragments and free primers")],label="independent possible co-carried populations")
 return sc
def rt2_state(primed):
 template = primed.strands["tagged RNA"]
 fragment = template.segs[:-len(adapter_parts())]
 sc = Scene()
 sc.strand("second RT cDNA", [*rt2_head(), *rc_parts(fragment)], label=RT2_LABEL)
 sc.strand("RNA template", template.segs, mod3=template.mod3,
           label="Original RNA–adapter template carried through reverse transcription")
 companions = primed.strands["other populations"]
 sc.strand("other populations", companions.segs, label=companions.label)
 for name in ("ERCC aRNA", "peer aRNA"):
  fragment = primed.strands[name]
  sc.strand(name, fragment.segs, label=fragment.label)
 return sc

def amplified_state(rt_reaction):
 sc = Scene()
 copy = rt_reaction.strands["second RT cDNA"]
 interior = rc_parts(copy.segs[1:-2])
 anchor = next(index for index, part in enumerate(interior)
               if part.name.startswith("Copied V anchor"))
 source_anchor = next(part for part in copy.segs if part.name == "Copied V anchor")
 interior[anchor] = replace(source_anchor, name="source V anchor",
                            top=source_anchor.bottom, bottom=source_anchor.top,
                            note="The inferred PCR daughter retains the source V anchor.")
 add_duplex(sc, "expected PCR daughter",
            [*FINAL_LIBRARY.segments[:2], *interior, FINAL_LIBRARY.segments[-1]],
            "Expected two-primer amplified library retaining the RTP-derived barcode, "
            "oligo(dT), anchor and insert; native primer footprints unassigned")
 for key in ("second RT cDNA", "RNA template", "other populations"):
  strand = rt_reaction.strands[key]
  sc.strand(key, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
            label="Possible PCR carryover: " + strand.label)
 return sc

def vendor_pcr_copies(rt_reaction):
 native_copy = rt_reaction.strands["second RT cDNA"]
 rtp_contact = revcomp(TRUSEQ_SMALL_RNA_RA3)
 rp1_arm = C.CEL1_RA5.removesuffix("GATC")
 rp1 = Construct([Segment("Reference RP1 flow-cell tail", P5, inferred=True),
                  Segment("Reference RP1 annealing arm", rp1_arm, inferred=True)], name="Reference RP1")
 actual_template = Construct(native_copy.segs, name=native_copy.label)
 native_contact = PrimerExtension(actual_template, rp1, len(rp1_arm),
                                  "The reference RP1 binds the complementary study RA5 interval.")
 reference = Construct([Segment("Reference RTP", "G" + rtp_contact, inferred=True),
                        *native_copy.segs[len(rt2_head()):]],
                       name="RTP-based comparison using the retained cDNA interior")
 first = PrimerExtension(reference, rp1, len(rp1_arm), native_contact.statement)
 rpi = Construct([Segment("Reference RPI flow-cell tail", P7, inferred=True),
                  Segment("Reference index", "N" * 6, placeholder=True, inferred=True, feature=INDEX),
                  Segment("Reference RPI arm", TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True)], name="Reference RPI")
 second = PrimerExtension(first.product("Reference RP1-initiated strand"), rpi, len(rtp_contact),
                          "The reference RPI binds the copied RTP interval of the RP1 daughter.")
 return Drawing(tuple(native_contact.rows() + second.rows()))

def graph_tools(g):
 def inp(i,label,kind=MaterialKind.CATALYST,state=None): return g.input(i,label,kind,state=state)
 def out(i,label,state,kind=MaterialKind.MOLECULAR): return g.product(i,label,kind,state=state)
 def op(i,label,kind,inputs,state,reason="",geometry=None,changes_molecule=True):
  product=out(i+"_out",label,state)
  g.react(i,label,kind,inputs,(product,),**({"reason":reason} if reason else {}),geometry=geometry,changes_molecule=changes_molecule)
  return product
 def clean(i,label,x,state=None):
  selection=inp(i+"_selection",label,MaterialKind.SELECTION);product=out(i+"_out",label,state if state is not None else x.state,x.kind);waste=out(i+"_waste","physically removed cleanup flow-through/washes",None,MaterialKind.WASTE)
  g.react(i,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(product,waste));g.discard(waste,"physically removed wash/flow-through fraction; exact molecular partition remains unassigned")
  return product
 return inp,out,op,clean
TITLE="CEL-seq — native barcoded T7 linear amplification"
NOTES="01_cel-seq.html"
SOURCE='<a href="https://doi.org/10.1016/j.celrep.2012.08.003">Hashimshony et al., Cell Reports2012</a>; original mmc4 CEL-Seq Protocol2012-07-16 and mmc5 article/S1.'
SUMMARY="Per-cell RT and second-strand synthesis precede pooling. A paired T7 promoter produces antisense RNA, whose tag-retaining fragments acquire the native RA3 adapter, a second RT copy and indexed PCR."
CAVEAT="This represents the original2012 protocol, including independent ERCC RNA. TruSeq SmallRNA RA3/RTP/RP1/RPIX are named in the detailed protocol; their ordered sequences, modifications, revision and full native end geometry remain unassigned within this capped pass. These open assignments do not establish source absence. IVT preserves its DNA template; RNaseH processing and physical column recoveries are separate. Internal RNA fragments are not physically discarded merely because they lack both PCR handles."
RT2_LABEL="actual single-stranded RTP-derived cDNA; native primer footprint unassigned"
ADAPTER_MOD3="native RA3 terminal modification unassigned"
INDEX=feature("cel_library_index","sample_index","unknown")
def rt_parts():
 return [
  replace(part, bottom=iupac_complement(part.top), note="V represents one A, C or G; B is the complementary DNA ambiguity code.")
  if part.name == "V anchor" else part
  for part in C.rt_primer_segments("CEL-Seq")
 ]
def adapter_parts(): return [role("native RA3 RNA3′ adapter; sequence/modifications unassigned")]
def rt2_head(): return [role("native RTP primer-derived end; full strand unassigned")]
FINAL_LIBRARY=Construct([role("native RP1-derived end"),Segment("RA5 source handle",C.CEL1_RA5,"r1"),Segment("cell barcode","N"*8,"cbc",placeholder=True,feature=C.CELL_BARCODE),Segment("copied oligo(dT)","T"*24),Segment("source V anchor",C.ANCHOR,bottom=iupac_complement(C.ANCHOR),placeholder=True),role("native tag insert"),role("RA3/RPIX-derived indexed end",molecular_feature=INDEX)],name="CEL-seq native library boundary")
SEQ_PRIMERS=()
FINAL_CAPTION="Source-positive barcode8 and tag insert; native outer arms/index extent unassigned."
SEQUENCING_ENDING="HiSeq2000 paired-end: Read1 at least15 bases, Read2 50; Illumina library barcode acquired when needed. Exact primer sites and selected index extent unassigned."
READ_SPECS = (
    sp.read_spec("Read 1", "at least 15", "8-base cell barcode then poly(T)", "extract"),
    sp.read_spec("Read 2", 50, "transcript 3′ tag", "include"),
    sp.read_spec("Index 1 (i7)", None, "RPIX library identity; acquired when needed", "demultiplex"),
)
READ_SPECS_NOTE = ("The supplement describes an optional Illumina index read. "
                   "Acquisition and cycle count for a specific run remain unassigned.")
def oligos(): yield oligo("original CEL-seq RT primer",rt_parts())

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE);inp,out,op,clean=graph_tools(g)
 primary=g.input("mrna","single-cell poly(A) RNA",MaterialKind.BIOLOGICAL,state=rna_start(),primary=True)
 ercc_source = "Hashimshony et al., original mmc4 CEL-Seq Protocol, ERCC Spike-in; Ambion 4455352 Rev D pp. 6–7"
 ercc = g.input("ercc", "Ambion 4456740 ERCC Spike-In Mix 1; independent poly(A) RNAs",
                MaterialKind.MOLECULAR, state=rna_start("independent ERCC spike-in RNA"),
                source=ercc_source)
 g.declare_reviewed_scope(("ercc",), ercc_source)
 primer=inp("rt_primer","2012 barcode8/T24V RT primer",MaterialKind.OLIGO,Construct(rt_parts()))
 rt=inp("array_script","MessageAmpII ArrayScript;42°C2h")
 first=op("reverse_transcription","Prime and copy endogenous/ERCC RNA in each well",StepKind.REVERSE_TRANSCRIPTION,((primary,InputRole.TEMPLATE),(ercc,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),first_state())
 mix=inp("second_mix","MessageAmpII DNA polymerase+RNaseH;16°C2h")
 ds=op("second_strand","Second-strand synthesis with RNaseH processing; actual paired T7 promoter",StepKind.EXTENSION,((first,InputRole.TEMPLATE),(mix,InputRole.CATALYST)),duplex_state(first.state))
 peers=inp("peer_wells","independently indexed ds-cDNA from other cells",MaterialKind.MOLECULAR,peer_well_state())
 pooled=op("pool","Pool only after each well's second-strand synthesis",StepKind.POOL,
           ((ds,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),pooled_duplex_state(ds.state,peers.state))
 pooled=clean("cdna_column","Ambion cDNA column/washes/two warm elutions;speedvac6.4µl",pooled)
 t7=inp("t7_mix","MessageAmpII T7 polymerase+A/C/G/U rNTPs;37°C13h")
 ivt_template=pooled.state
 arna=op("ivt","Transcribe released antisense RNA from the retained T7 DNA duplexes",
         StepKind.TRANSCRIPTION, ((pooled,InputRole.TEMPLATE),(t7,InputRole.CATALYST)),
         ivt_state(ivt_template))
 frag=inp("fragment_conditions","MgOAc/KOAc/Tris-acetate, 94 °C for 3 min",MaterialKind.CONDITION)
 arna=op("fragment_arna","Fragment RNA; retain tag-bearing and other fragment populations",StepKind.FRAGMENTATION,((arna,InputRole.TEMPLATE),(frag,InputRole.CONDITION)),fragmented_arna_state(arna.state))
 stop=inp("fragment_edta","Cool on ice and add EDTA",MaterialKind.CONDITION)
 arna=op("stop_fragmentation","Stop fragmentation on ice with EDTA",StepKind.QUENCHING,
         ((arna,InputRole.TEMPLATE),(stop,InputRole.CONDITION)),arna.state,
         changes_molecule=False)
 g.declare_reviewed_scope(("fragment_edta","stop_fragmentation"),SOURCE)
 dilution = inp("fragment_dilution_water", "8 µL water to 30 µL", MaterialKind.CONDITION)
 arna = op("dilute_fragmented_arna", "Dilute the stopped fragmented aRNA before column preparation",
           StepKind.GENERIC, ((arna, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
           arna.state, changes_molecule=False)
 g.declare_reviewed_scope((dilution.id, "dilute_fragmented_arna"),
                          "Published Supplementary Protocol mmc4, aRNA fragmentation pp. 6–7")
 arna=clean("arna_column","Ambion aRNA column/washes/two warm elutions",arna,
            recovered_arna_state(arna.state))
 qc_source = "Published Supplementary Protocol mmc4, Check aRNA amount and quality"
 qc = out("arna_qc_sample", "Analytical aliquot of recovered aRNA", arna.state)
 recovered = out("arna_after_qc", "Purified aRNA stock remaining after QC sampling", arna.state)
 g.react("arna_qc", "Allocate a recovered RNA aliquot for Bioanalyzer QC", StepKind.SPLIT,
         ((arna, InputRole.TEMPLATE),), (qc, recovered), changes_molecule=False, source=qc_source)
 qc_heat = inp("arna_qc_heat", "70 °C for 2 minutes", MaterialKind.CONDITION)
 heated = op("heat_arna_qc", "Heat the analytical aliquot before loading", StepKind.THERMAL_TREATMENT,
             ((qc, InputRole.TEMPLATE), (qc_heat, InputRole.CONDITION)), qc.state)
 qc_chip = inp("arna_qc_chip", "Bioanalyzer RNA Pico chip", MaterialKind.CONDITION)
 assayed = out("arna_qc_assayed", "Bioanalyzer aRNA size and quantity assay", None, MaterialKind.QC)
 g.react("load_arna_qc", "Load 1 µL of heated aliquot onto the Bioanalyzer chip", StepKind.GENERIC,
         ((heated, InputRole.ANALYTE), (qc_chip, InputRole.CONDITION)), (assayed,),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(assayed.id, Disposition.QC, "Analytical output outside the library path."))
 g.annotate(DetailView("arna_qc", "Separate aRNA quality check",
                       qc_source + " heats the analytical aliquot at " + qc_heat.label
                       + " and loads 1 µL onto the RNA Pico chip. The retained library stock "
                         "continues separately into end preparation.", state=heated.state))
 g.declare_reviewed_scope(("arna_qc", qc_heat.id, "heat_arna_qc", qc_chip.id, "load_arna_qc"), qc_source)
 arna=recovered
 phosphatase=inp("phosphatase","Antarctic phosphatase37°C30min;65°C5min")
 arna=op("dephosphorylate","Phosphatase treatment of fragmented RNA",StepKind.DEPHOSPHORYLATION,((arna,InputRole.TEMPLATE),(phosphatase,InputRole.CATALYST)),arna.state)
 pnk=inp("pnk","T4PNK+ATP37°C60min")
 arna=op("phosphorylate","PNK treatment of fragmented RNA",StepKind.PHOSPHORYLATION,((arna,InputRole.TEMPLATE),(pnk,InputRole.CATALYST)),prepared_arna_state(arna.state))
 arna=clean("rna_rneasy","RNeasyMinElute washes/elution;speedvac5µl",arna)
 adapter=inp("ra3","TruSeq Small RNA RA3 stock",MaterialKind.ADAPTER,ra3_state())
 lig=inp("rna_ligase","T4 RNA ligase 2, truncated")
 hml=inp("hml","HML buffer and RNase inhibitor",MaterialKind.CONDITION)
 geom=AdapterLigationGeometry.known(
  "single-strand",arna.state,adapter.state,
  statement="The 2012 protocol joins the fragmented RNA 3′ end to RA3. "
            "The adapter bases, activation and distal modification remain unassigned.")
 ligated=op("ligate_adapter","Ligate native RA3 to treated RNA 3′ ends at 28 °C",
            StepKind.LIGATION,((arna,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
            (lig,InputRole.CATALYST),(hml,InputRole.CONDITION)),ligated_state(arna.state),geometry=geom)
 stop=inp("stp","Illumina Stop Solution (STP)",MaterialKind.CONDITION)
 stopped=op("stop_ligation","Add STP, incubate at 28 °C and chill",StepKind.QUENCHING,
            ((ligated,InputRole.TEMPLATE),(stop,InputRole.CONDITION)),ligated.state)
 water=inp("dilution_water","Nuclease-free water",MaterialKind.CONDITION)
 diluted=op("dilute_ligation","Dilute stopped ligation before RT",StepKind.GENERIC,
            ((stopped,InputRole.TEMPLATE),(water,InputRole.CONDITION)),stopped.state,
            changes_molecule=False)
 rt_aliquot=out("ligation_rt_aliquot","6 µL of diluted adapter-ligated RNA for reverse transcription",
                diluted.state)
 reserve=out("ligation_reserve","Remaining adapter-ligated RNA",diluted.state)
 g.react("allocate_ligated_rna","Allocate a 6 µL portion of adapter-ligated RNA to RT",
         StepKind.SPLIT,((diluted,InputRole.TEMPLATE),),(rt_aliquot,reserve))
 g.mark_terminal(Terminal(
  reserve.id,Disposition.UNRESOLVED,
  "The original protocol permits storage at −80 °C. Actual later use is unassigned.",
 ))
 rtp=inp("rtp","TruSeq RNA RT primer RTP; full native sequence unassigned",MaterialKind.OLIGO)
 rt_heat = inp("rtp_anneal_conditions", "70 °C incubation followed by immediate chilling",
               MaterialKind.CONDITION)
 primed_view = deepcopy(rt_aliquot.state)
 primed_view.strand("RTP", [role("RTP with unassigned sequence")],
                    label="Primer added to the RA3-bearing preparation")
 primed_view.note("RTP", "The source directs annealing before SuperScript II addition. "
                         "The exact occupied RA3 interval remains unassigned.")
 primed = out("anneal_rtp_out", "Adapter-ligated RNA after RTP annealing", primed_view)
 carried_rtp = out("carried_rtp", "RTP already added to the adapter-ligated RNA",
                   rtp.state, MaterialKind.OLIGO)
 g.react("anneal_rtp", "Anneal the supplied RTP primer to adapter-ligated RNA",
         StepKind.HYBRIDIZATION,
         ((rt_aliquot, InputRole.TEMPLATE), (rtp, InputRole.STRUCTURAL),
          (rt_heat, InputRole.CONDITION)), (primed, carried_rtp))
 g.annotate(DetailView(
  "anneal_rtp","INFERRED — contact between the Illumina reference RA3 and RTP",
  "The contemporaneous Rev C guide identifies the RA3 and RTP stock roles. "
  "Illumina's sequence reference supports a full RA3 contact and one unpaired 5′ G "
  "on RTP. The original CEL-Seq kit revision and native adapter modifications remain open.",
  state=vendor_rt_contact(),
 ))
 rt2 = inp("ssii", "SuperScript II for second reverse transcription")
 rt_dntp = inp("rt2_dntp", "Diluted TruSeq dNTP stock", MaterialKind.MOLECULAR)
 rt_buffer = inp("rt2_buffer", "First-strand buffer, DTT and RNase inhibitor",
                 MaterialKind.CONDITION)
 copied = op("library_reverse_transcription", "Copy the RTP-primed RNA into single-stranded cDNA",
             StepKind.REVERSE_TRANSCRIPTION,
             ((primed, InputRole.TEMPLATE), (carried_rtp, InputRole.STRUCTURAL),
              (rt2, InputRole.CATALYST), (rt_dntp, InputRole.STRUCTURAL),
              (rt_buffer, InputRole.CONDITION)), rt2_state(primed.state))
 pcr_source = SOURCE + " Supplementary Protocol, PCR amplification"
 pcr_mix = inp("rtp_cdna_pcr_premix", "35.5 µL premix containing PML, RP1 and water",
               MaterialKind.MOLECULAR)
 f = out("rp1", "TruSeq RP1 in the premix; order unresolved", None, MaterialKind.OLIGO)
 pol = out("pml", "Amplification catalyst from the Illumina PML contribution",
           None, MaterialKind.CATALYST)
 diluent = out("pcr_premix_diluent", "8.5 µL Ultra Pure Water from the premix",
               None, MaterialKind.CONDITION)
 g.react("pcr_premix_components", "Identify the components supplied in one PCR premix",
         StepKind.GENERIC, ((pcr_mix, InputRole.TEMPLATE),), (f, pol, diluent),
         changes_molecule=False, source=pcr_source)
 r = inp("rpix", "Separate 2 µL of uniquely indexed TruSeq RPIX; exact member unassigned",
         MaterialKind.OLIGO,
         Construct([role("RPIX primer region", molecular_feature=INDEX)],
                   name="Uniquely indexed TruSeq RPIX; native extent unresolved"))
 g.declare_reviewed_scope((pcr_mix.id, "pcr_premix_components"), pcr_source)
 library = out("library", "Native CEL-seq amplified library", amplified_state(copied.state), MaterialKind.LIBRARY)
 g.react("library_pcr", "Amplify RTP-derived single-stranded cDNA with RP1 and RPIX",
         StepKind.PCR, ((copied, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                        (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
                        (diluent, InputRole.CONDITION)), (library,),
         geometry=PCRGeometry.unavailable(
             copied.state, reason="The native single-stranded RTP-derived cDNA retains the copied "
                                  "RNA fragment. The historical RPIX member and exact order and "
                                  "placement of RP1 and RPIX on starting templates or daughters "
                                  "remain unresolved."),
         source=SOURCE + " Supplementary Protocol, PCR Amplification")
 g.annotate(DetailView("library_pcr", "INFERRED — two successive copies with the Illumina reference primers",
  "Reference RP1 pairs to the copied study RA5 region on the retained cDNA with its native "
  "RTP portion unassigned. The RPI view uses an RP1 daughter generated from a comparison "
  "template with reference RTP substituted into that portion. The oligos are from Illumina's current sequence reference. "
  "The study's historical kit revision and selected RPIX member remain open.",
  state=vendor_pcr_copies(copied.state)))
 cleanup_source = SOURCE + " Supplementary Protocol, Bead Cleanup of PCR Products"
 ethanol_wash = inp("final_ethanol_wash", "Freshly prepared 80% ethanol", MaterialKind.CONDITION)
 elution = inp("final_resuspension_buffer", "Illumina Resuspension Buffer", MaterialKind.CONDITION)
 cleanup_scope = [ethanol_wash.id, elution.id]
 for number, bead_volume, resuspend_volume, recover_volume in ((1, 50, 32.5, 30), (2, 39, 12.5, 10)):
  key = f"final_cleanup{number}"
  beads = inp(key + "_selection", f"{bead_volume} µL AMPure XP beads", MaterialKind.SELECTION)
  bound = out(key + "_bound", "Magnet-retained library bound to beads", library.state, MaterialKind.LIBRARY)
  washout = out(key + "_waste", "Removed binding supernatant", None, MaterialKind.WASTE)
  g.react(key, f"Bind library to AMPure beads and remove the supernatant, cleanup {number}",
          StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
          (bound, washout), source=cleanup_source)
  g.discard(washout, "Removed after magnetic bead capture.")
  for wash in (1, 2):
   wash_step = f"{key}_wash{wash}"
   washed = out(wash_step + "_kept", "Washed bead-bound library", library.state, MaterialKind.LIBRARY)
   discarded = out(wash_step + "_waste", "Removed ethanol wash", None, MaterialKind.WASTE)
   g.react(wash_step, f"Wash the bead-bound library with ethanol, wash {wash}",
           StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (ethanol_wash, InputRole.CONDITION)),
           (washed, discarded), source=cleanup_source)
   g.discard(discarded, "Removed after ethanol washing.")
   bound = washed
   cleanup_scope.append(wash_step)
  library = out(key + "_out", f"Recovered {recover_volume} µL library eluate",
                library.state, MaterialKind.LIBRARY)
  spent = out(key + "_spent_beads", "Excluded AMPure beads", None, MaterialKind.WASTE)
  g.react(key + "_elute", f"Air-dry beads, resuspend in {resuspend_volume:g} µL and collect the eluate",
          StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (elution, InputRole.CONDITION)),
          (library, spent), source=cleanup_source)
  g.discard(spent, "Magnet-retained beads excluded from the eluate transfer.")
  cleanup_scope.append(key + "_elute")
 g.declare_reviewed_scope(cleanup_scope, cleanup_source)
 qc_source = SOURCE + " Supplementary Protocol, Check library amount and quality"
 concentration = out("library_qubit", "1 µL reference aliquot for Qubit concentration", library.state, MaterialKind.QC)
 sizing = out("library_bioanalyzer", "1 µL aliquot for Bioanalyzer fragment sizing", library.state, MaterialKind.QC)
 retained = out("retained_library", "Purified library retained for sequencing",
                library.state, MaterialKind.LIBRARY)
 g.react("allocate_final_qc", "Withdraw separate aliquots for concentration and fragment-size QC",
         StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (concentration, sizing, retained),
         changes_molecule=False, source=qc_source)
 for key, aliquot, assay_label, result_label in (
  ("qubit", concentration, "Qubit dsDNA HS assay", "Library concentration"),
  ("bioanalyzer", sizing, "Bioanalyzer High Sensitivity DNA chip", "Library fragment distribution"),
 ):
  assay = g.input(key + "_assay", assay_label, MaterialKind.CONDITION, source=qc_source)
  result = out(key + "_measurement", result_label, None, MaterialKind.QC)
  g.react("measure_" + key, "Measure " + result_label.lower(), StepKind.GENERIC,
          ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (result,),
          changes_molecule=False, source=qc_source)
  g.mark_terminal(Terminal(result.id, Disposition.QC, "Independent analytical material."))
  g.declare_reviewed_scope((assay.id, "measure_" + key), qc_source)
 g.declare_reviewed_scope(("allocate_final_qc", retained.id), qc_source)
 loading_condition = g.input("facility_loading_condition", "Sequencing facility calibrates loading concentration",
                             MaterialKind.CONDITION, source=qc_source)
 instrument = g.input("hiseq_2000", "Illumina HiSeq 2000", MaterialKind.CONDITION,
                      source="Hashimshony et al. 2012, Supplemental Experimental Procedures, Sequencing.")
 loading = out("sequencing_submission", "Selected HiSeq 2000 submission", retained.state, MaterialKind.LIBRARY)
 g.react("select_submission", "Submit the QC-retained library under the facility calibration",
         StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (loading_condition, InputRole.CONDITION),
                            (instrument, InputRole.CONDITION)),
         (loading,), changes_molecule=False, source=qc_source)
 g.declare_reviewed_scope(("select_submission", loading_condition.id, loading.id), qc_source)
 g.declare_reviewed_scope((instrument.id,), "Hashimshony et al. 2012, Supplemental Experimental Procedures, Sequencing.")
 g.sequence(loading, SequencingPlan(limitation=SEQUENCING_ENDING, acquired_roles=("Read 1", "Read 2"),
                                   read_lengths={"Read 2": 50},
                                   read_uses={"Read 1": "extract", "Read 2": "include"}))
 g.declare_reviewed_scope(("mrna","rt_primer","array_script","reverse_transcription","second_mix","second_strand","peer_wells","pool","cdna_column_selection","cdna_column","t7_mix","ivt","fragment_conditions","fragment_arna","arna_column_selection","arna_column","phosphatase","dephosphorylate","pnk","phosphorylate","rna_rneasy_selection","rna_rneasy","ra3","rna_ligase","hml","ligate_adapter","stp","stop_ligation","dilution_water","dilute_ligation","allocate_ligated_rna","rtp","rtp_anneal_conditions","anneal_rtp","ssii","rt2_dntp","rt2_buffer","library_reverse_transcription","rp1","rpix","pml","library_pcr","final_cleanup1_selection","final_cleanup1","final_cleanup2_selection","final_cleanup2","final_cleanup2_out"),SOURCE)
 return g.require_publishable()
