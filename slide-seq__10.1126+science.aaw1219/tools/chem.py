"""Protocol-owned native spatial chemistry; molecular populations and source limits explicit."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from dataclasses import replace
from copy import deepcopy
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp,complement_segments
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy,DetailView
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
import seqprimers as sp

def add_duplex(sc,key,parts,label):
 sc.strand(key,parts,label=label);bottom=complement_segments(parts)
 sc.anneal(key+" complement",bottom,to=key,pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label=label)
def rc_parts(parts):
 return [role(p.name+" copied complement",molecular_feature=p.feature,inferred=p.inferred) if p.is_role_token() else replace(p,name=p.name+" copied complement",top=revcomp(p.top)) for p in reversed(parts)]
def tools(g):
 def inp(i,label,kind=MaterialKind.CATALYST,state=None):return g.input(i,label,kind,state=state)
 def out(i,label,state=None,kind=MaterialKind.MOLECULAR):return g.product(i,label,kind,state=state)
 def op(i,label,kind,inputs,state,geometry=None,reason=""):
  product=out(i+"_out",label,state);g.react(i,label,kind,inputs,(product,),geometry=geometry,**({"reason":reason} if reason else {}));return product
 def clean(i,label,x,state=None):
  selection=inp(i+"_selection",label,MaterialKind.SELECTION);kept=out(i+"_out",label,x.state if state is None else state,x.kind);waste=out(i+"_waste","physically removed wash/flowthrough fraction",None,MaterialKind.WASTE)
  g.react(i,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(kept,waste));g.discard(waste,"Source physical recovery fraction; exact molecular partition/purity unassigned.");return kept
 return inp,out,op,clean
TRUSEQ_PCR_HANDLE = "CTACACGACGCTCTTCCGATCT"
BEAD_LINKER = "TCTTCAGCGTTCCCGAGA"
DECODING_PRIMERS = (
    ("Truseq", "AGATCGGAAGAGCGTCGTGTAG"), ("Truseq -1", "GATCGGAAGAGCGTCGTCTAG"),
    ("Truseq -2", "ATCGGAAGAGCGTCGTGTAG"), ("TruSeq-3", "TCGGAAGAGCGTCGTGTAG"),
    ("TruSeq-4", "CGGAAGAGCGTCGTGTAG"), ("UP", "TCTCGGGAACGCTGAAGA"),
    ("UP-1", "CTCGGGAACGCTGAAGA"), ("UP-2", "TCGGGAACGCTGAAGA"),
    ("UP-3", "CGGGAACGCTGAAGA"), ("UP-4", "GGGAACGCTGAAGA"))


def _recessed_series_mismatches():
    """Printed decoding primers that are not the 5'-recessed form of their parent."""
    parents = {"Truseq": revcomp(TRUSEQ_PCR_HANDLE), "UP": revcomp(BEAD_LINKER)}
    out = []
    for name, seq in DECODING_PRIMERS:
        family = "UP" if name.startswith("UP") else "Truseq"
        n = int(name.rsplit("-", 1)[1]) if "-" in name else 0
        expected = parents[family][n:]
        if seq != expected:
            out.append((name, seq, expected))
    return tuple(out)


DECODING_MISMATCHES = _recessed_series_mismatches()

TITLE="Slide-seq v1 — native Sequence2 bead chemistry"
NOTES="01_slide_seq.html"
SOURCE='<a href="https://doi.org/10.1126/science.aaw1219">Rodriques et al., Science2019</a>; PMC6927209 original author-manuscript supplement.'
SUMMARY="Sequence2beads retain their source5′linker/T8 prefix through RT and bead recovery. Source-known SOLiD decoding, template switching, bead-bound preamplification and NexteraXT tagmentation precede native mixed-handle library PCR."
CAVEAT="Selected native branch is source BeadSequence2 (J8+J7,UMI8,T30). Sequence1 is an independently manufactured PC/T7/J6+J7 bead variant, not an aliquot physically split from Sequence2 and not a reason to invent photorelease here. Optical decoding reports14bases whereas Sequence2physicalbarcode has15; exact optical coverage is unassigned. The published author-manuscript supplement is readable; identity with the gated Science-hostedPDF remains unchecked. Printed TSO/SMART and decoderTruseq-1 discrepancies stay public. Native NexteraXT adapter/primer-member geometry and molecular N700index extent remain unassigned;8acquiredindexcycles do not supply those strands."
BARCODE=feature("slide.bead","spatial_barcode","whitelist",group="slide.bead",whitelist="decoded Slide-seq beadpool")
UMI=feature("slide.umi","umi","random")
INDEX=feature("slide.index","sample_index","unknown",note="N700series member/physical index extent unassigned in capped pass")
SMART="AAGCAGTGGTATCAACGCAGAGT"
TSO_DNA="AAGCTGGTATCAACGCAGAGTGAAT"
TSO_WRITTEN=TSO_DNA+"rG+GrG"
from illumina import TRUSEQ_P5_FULL
TRUSEQ5=TRUSEQ_P5_FULL
def tag_parts():return [Segment("native TruSeq handle",TRUSEQ_PCR_HANDLE,"r1"),Segment("barcode block1","J"*8,"cbc",placeholder=True,feature=BARCODE),Segment("source bead linker",BEAD_LINKER),Segment("barcode block2","J"*7,"cbc",placeholder=True,feature=BARCODE),Segment("UMI","N"*8,"umi",placeholder=True,feature=UMI),Segment("poly(dT)30","T"*30)]
def bead_parts():return [Segment("source T8prefix","T"*8),*tag_parts()]
def bead_scene(extended=False):
 sc=Scene();parts=bead_parts()+([role("first-strand transcript cDNA"),role("native template-switch C/G junction; boundary unassigned"),Segment("copied source TSO DNAprefix",revcomp(TSO_DNA),inferred=True)] if extended else [])
 sc.strand("native bead DNA",parts,mod5="native bead linker; chemistry unassigned",label="actual bead-bound ssDNA; full5′T8 retained until PCR")
 if extended:sc.strand("original RNA",[role("independent captured RNA template; physical U")],label="RNA not consumed by RT")
 return sc
def tso_scene():
 sc=Scene();sc.strand("TSO",[Segment("source TSO DNAprefix",TSO_DNA),Segment("terminal RNA G1","G"),Segment("terminal LNA G2","G"),Segment("terminal RNA G3","G")],label="source-written rG+GrG:2RNA G and middle LNA G; no prefix repair")
 return sc
def captured_scene():
 sc=bead_scene();sc.strand("RNA",[role("independent tissue poly(A)RNA; physical U")],label="hybridized native RNA; not covalently joined to DNA")
 return sc
def decoding_scene(bead, primer_stock):
 sc=Scene()
 source_bead=bead.strands["native bead DNA"]
 for name, anchor, stock_key in (("TruSeq", "native TruSeq handle", "decoder0"),
                                  ("UP", "source bead linker", "decoder5")):
  bead_key=name+" bead"
  primer_key=name+" decoder"
  primer=primer_stock.strands[stock_key]
  sc.strand(bead_key,source_bead.segs,mod5=source_bead.mod5,
            label=f"Sequence2 bead during the {name} full-member cycle")
  sc.anneal(primer_key,primer.segs,to=bead_key,pair=(primer.segs[0].name,anchor),
            mod5=primer.mod5,label=f"Printed {name} decoder; exact handle pairing")
  sc.ligation_end(primer_key,primer.segs[0].name,kind="splinted",polarity="5-prime",
                  owner="substrate",text="Printed decoder 5′ phosphate")
 return sc


def ligated_decoder_scene(annealed):
 sc=Scene()
 for name, anchor in (("TruSeq","native TruSeq handle"),("UP","source bead linker")):
  bead_key=name+" bead"
  primer_key=name+" decoder"
  bead=annealed.strands[bead_key]
  primer=annealed.strands[primer_key].segs[0]
  joined_probe=role("Reported probe attachment; occupied sequence unresolved")
  sc.strand(bead_key,bead.segs,mod5=bead.mod5,label=bead.label)
  sc.anneal(primer_key,(joined_probe,primer),to=bead_key,pair=(primer.name,anchor),
            unpaired=(joined_probe.name,),label=f"Probe-bearing {name} decoder")
  sc.junction(primer_key,joined_probe.name,primer.name,
              "Reported probe 3′ to decoder 5′ attachment; local bases unresolved")
 return sc


def preamp_parts():return [*tag_parts(),role("transcript cDNA"),role("native SMART-primer-derived opposite end; printedTSOfootprint unresolved",inferred=True)]
def preamp_scene():
 sc=Scene();add_duplex(sc,"expected preamp",preamp_parts(),"expected two-primer bounded preamplified DNA")
 sc.strand("prior populations",[role("possible bead-linked originals, RNA, TSO/decoder/primer products and other copies; recovery unresolved")],label="independent original/copy populations")
 return sc
def tagged_scene():
 sc=Scene();sc.strand("barcoded tagged fragment",[*tag_parts(),role("native transcript fragment"),role("native NexteraXTn7-tagged opposite end; gap/strand geometry unassigned")],label="actual tagged precursor; no completed P5/P7shell")
 sc.strand("other populations",[role("possible prior amplicons, bead-linked originals/RNA/oligos, nonamplifying tagged/offtarget fragments; physical partition unresolved")],label="independent possible co-carried species; nonamplification is not discard")
 return sc
def library_forward_region():
 sc=Scene()
 sc.strand("bead-handle copy",[Segment("copied bead handle",revcomp(TRUSEQ_PCR_HANDLE),inferred=True)],
           label="INFERRED — representative complementary bead handle")
 footprint=len(TRUSEQ_PCR_HANDLE)
 sc.anneal("Truseq5",[Segment("free Truseq5 5′ tail",TRUSEQ5[:-footprint]),
                     Segment("Truseq5 3′ arm",TRUSEQ5[-footprint:])],
           to="bead-handle copy",pair=("Truseq5 3′ arm","copied bead handle"),
           unpaired=("free Truseq5 5′ tail",),label="published Truseq5")
 return sc

FINAL_LIBRARY=Construct([role("Truseq5-derived native Read1 end"),*tag_parts()[1:],role("native transcript fragment"),role("N700indexed opposite end; native extent unassigned",molecular_feature=INDEX)],name="Slide-seq source-limited native endpoint")
SEQ_PRIMERS=();FINAL_CAPTION="Sequence2physicalJ8/linker18/J7/UMI8/T30; native outer/index ends unassigned."
SEQUENCING_ENDING="Published supplement NovaSeqS2:R1=42,I1=8,R2=50. The sequencing bead barcode has 15 positions; optical decoding supplies a separate 14-position bead record for matching. Raw Read 1 supplies the bead barcode and UMI, and Read 2 supplies transcript sequence; index member/strand extent/primer entry unassigned."
READ_SPECS=(sp.read_spec("Read 1",42,"Sequence2beadbarcode blocks/linker and UMI; physical41bases before firstT","extract"),sp.read_spec("Index 1 (i7)",8,"N700sample index; native member/extent unassigned","demultiplex"),sp.read_spec("Read 2",50,"transcript","include"),sp.read_spec("Index 2 (i5)",None,"not assigned in inspected run recipe","undetermined"))
def oligos():
 yield oligo("Sequence2native bead DNA",bead_parts(),mods="native5′linker")
 yield "Printed TSO:5′-"+TSO_WRITTEN+"-3′ (2RNA G,middleLNA G; no repair)"
 yield oligo("SMARTPCR",[Segment("SMART",SMART)])
 yield oligo("TruSeqhandlePCR",[Segment("source handle",TRUSEQ_PCR_HANDLE)])
 yield oligo("Truseq5",[Segment("Truseq5",TRUSEQ5)])
 for n,s in DECODING_PRIMERS:yield oligo("source SOLiDdecoder "+n,[Segment("source bases",s)],mods="/5Phos/")
def decoder_scene():
 sc=Scene()
 for i,(name,bases) in enumerate(DECODING_PRIMERS):sc.strand("decoder"+str(i),[Segment("source "+name,bases)],mod5="p",label="independent source5′phosphorylated "+name)
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE);graph=g;inp,out,op,clean=tools(g)
 bead=g.input("bead","Sequence2native bead puck; independently synthesized variant",MaterialKind.BIOLOGICAL,state=bead_scene(),primary=True)
 decoder=inp("decoder","10source5′phosphorylated SOLiDdecoding primers",MaterialKind.OLIGO,decoder_scene())
 dec=op("decoder_hybridize","Hybridize decodingprimer4×SSC;20min",StepKind.HYBRIDIZATION,((bead,InputRole.TEMPLATE),(decoder,InputRole.STRUCTURAL)),decoding_scene(bead.state,decoder.state))
 dec=clean("decode_primer_wash","Wash the flow cell with SOLiD buffer F after primer hybridization",dec,dec.state)
 g.declare_reviewed_scope(("decode_primer_wash_selection","decode_primer_wash"),
                          "Published Supplementary Materials, Puck sequencing")
 probe_view=Scene()
 probe_view.strand("SOLiD probe stock",[role("Fluorescent probe orders and terminal chemistry unassigned")])
 probe_view.note("SOLiD probe stock", "The productive probe 3′ end faces the annealed decoder’s "
                 "printed 5′ phosphate. The occupied probe register remains unassigned.")
 probe=inp("solid_probes","SOLiDSR75 sequencing probes; exact probe species unassigned",MaterialKind.OLIGO,probe_view);lig=inp("decoding_ligase","T4DNAligase;2ligations/primer for10primers")
 geo=AdapterLigationGeometry.unavailable(
     "Two distinct full-length decoder cycles retain the template-paired decoder’s printed 5′ phosphate. "
     "The SOLiD probe orders, their docking register and the exact chemical bond remain open.",dec.state,probe.state)
 retained_puck = ligated_decoder_scene(dec.state)
 ligation_mixture = deepcopy(retained_puck)
 ligation_mixture.strand("Flow-cell solution", [role("Possible unbound probes and ligation reagents")])
 dec=op("decode_ligate","Ligate SOLiD probe onto annealed decoder strand; image",StepKind.LIGATION,
        ((dec,InputRole.TEMPLATE),(probe,InputRole.STRUCTURAL),(lig,InputRole.CATALYST)),
        ligation_mixture,geometry=geo)
 puck_source = "Associated NIHMS1036108 Slide-seq Supplementary Materials, Puck sequencing"
 retained_decoder = out("decode_on_puck", "Probe-bearing decoding strands retained on the puck",
                        retained_puck)
 returned_mix = out("decode_returned_mix", "Ligation mixture returned to its original reservoir")
 g.react("return_ligation_mix", "Return the ligation solution to the reservoir",
         StepKind.SPLIT, ((dec,InputRole.TEMPLATE),), (retained_decoder,returned_mix),
         changes_molecule=False,source=puck_source)
 g.mark_terminal(Terminal(returned_mix.id,Disposition.UNRESOLVED,
                          "The source reuses the mix in later ligations; its fate beyond the represented cycle is open."))
 dec=clean("decode_post_ligation_wash","Wash the retained decoding strand with SOLiD buffer F",
           retained_decoder)
 g.declare_reviewed_scope(("return_ligation_mix","decode_post_ligation_wash_selection",
                           "decode_post_ligation_wash"),puck_source)
 buffer=inp("cleave_buffers","SOLiD buffers C and B for fluorophore cleavage",MaterialKind.CONDITION)
 cleaved_view=deepcopy(dec.state)
 for name in ("TruSeq","UP"):
  cleaved_view.note(name+" decoder","Fluorophore cleaved; the exact remaining probe residue is unresolved.")
 dec=op("decode_cleave","Cleave fluorophore; repeat probe ligation for optical decoding",StepKind.CHEMICAL_CONVERSION,((dec,InputRole.TEMPLATE),(buffer,InputRole.CONDITION)),cleaved_view)
 dec=clean("decode_strip","80%formamide strip10min and instrument-buffer flow; repeat primers",dec,bead_scene())
 rna=inp("tissue_rna","independent tissue RNA;6×SSC15min capture",MaterialKind.MOLECULAR)
 captured=op("capture_rna","Hybridize RNA to decoded native bead poly(dT)",StepKind.HYBRIDIZATION,((dec,InputRole.TEMPLATE),(rna,InputRole.STRUCTURAL)),captured_scene())
 primer=inp("bead_primer","actual native bead capture primer; same molecular population",MaterialKind.OLIGO,Construct(bead_parts()));rt=inp("rt","MaximaH−42°C1h");tso=inp("tso","printed TSO DNA/rG+GrG reagent",MaterialKind.OLIGO,tso_scene())
 cdna=op("rt_switch","INFERRED junction—RT and source TSO copying; no repaired TSO prefix",StepKind.REVERSE_TRANSCRIPTION,((captured,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),bead_scene(True))
 proteinase=inp("proteinase","ProteinaseK/SDS tissue digestion37°C40min")
 cdna=op("digest_tissue","Digest tissue before physical bead recovery",StepKind.DEPROTEINIZATION,((cdna,InputRole.TEMPLATE),(proteinase,InputRole.CATALYST)),cdna.state)
 cdna=clean("recover_beads","Vigorouspipetting;removeglass;pellet/washbeads repeatedly thenwater",cdna)
 f=inp("pre_forward","TruseqhandlePCRprimer",MaterialKind.OLIGO,TRUSEQ_PCR_HANDLE);r=inp("pre_reverse","sourceSMARTPCRprimer",MaterialKind.OLIGO,SMART);p=inp("pre_pol","KAPAHiFiHotStart;4cycles65°C+9cycles67°C")
 water=g.input("pre_pcr_water","Water added to the bead-library PCR mix",MaterialKind.CONDITION)
 g.declare_reviewed_scope((water.id,),SOURCE)
 amp=out("preamp","native preamplified DNA plus possible originals",preamp_scene())
 g.react("pre_pcr","INFERRED SMART junction—amplify actual bead-bound ssDNA",StepKind.PCR,((cdna,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(p,InputRole.CATALYST),(water,InputRole.CONDITION)),(amp,),geometry=PCRGeometry.unavailable(cdna.state,reason="Actual full-prefix beadssDNA provided; source printedTSO/SMART discrepancy leaves opposite-end/firstcycle geometry unresolved."))
 amp=clean("pre_cleanup","Recover preamplified cDNA by 0.6× AMPure cleanup",amp)
 pre_qc=out("preamp_bioanalyzer_sample","Bioanalyzer aliquot of purified preamplified cDNA",kind=MaterialKind.QC)
 retained=out("measured_preamp","Preamplified cDNA retained after measurement",amp.state)
 g.react("allocate_preamp_qc","Reserve a Bioanalyzer quantification sample",StepKind.SPLIT,
         ((amp,InputRole.TEMPLATE),),(pre_qc,retained),changes_molecule=False)
 g.mark_terminal(Terminal(pre_qc.id,Disposition.QC,"Used for the High Sensitivity DNA chip."))
 tag_aliquot=out("tag_aliquot","600 pg purified cDNA for Nextera XT",amp.state)
 reserve=out("preamp_reserve","Preamplified cDNA outside the tagmentation aliquot",amp.state)
 g.react("allocate_tagmentation","Select the cDNA aliquot for tagmentation",StepKind.SPLIT,
         ((retained,InputRole.TEMPLATE),),(tag_aliquot,reserve),changes_molecule=False)
 g.mark_terminal(Terminal(reserve.id,Disposition.UNRESOLVED,"Outside the traced tagmentation aliquot."))
 stock=inp("tagment_stock","Nextera XT Amplicon Tagment Mix",MaterialKind.MOLECULAR)
 transposome=out("transposome","Native adapter contribution of the loaded stock",kind=MaterialKind.ADAPTER)
 tn5=out("tn5","Catalytic contribution of the same stock",kind=MaterialKind.CATALYST)
 g.react("tagment_stock_roles","Identify adapter and catalyst roles of the Nextera XT stock",
         StepKind.GENERIC,((stock,InputRole.TEMPLATE),),(transposome,tn5),changes_molecule=False)
 td=inp("tagment_buffer","Tagment DNA Buffer in the Rev. C Nextera XT reference",MaterialKind.CONDITION)
 tagged=op("tagment","Tagment actual preamplified DNA with Nextera XT",StepKind.TAGMENTATION,
           ((tag_aliquot,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
            (tn5,InputRole.CATALYST),(td,InputRole.CONDITION)),tagged_scene())
 g.declare_reviewed_scope((stock.id,"tagment_stock_roles",td.id),
                          "Rodriques Supplementary Methods, PCR cleanup and Nextera Tagmentation; Nextera XT 15031942 Rev. C")
 nt_buffer=inp("kit_conditions","Neutralize Tagment Buffer, Nextera XT reference guide 15031942 Rev. C",MaterialKind.CONDITION)
 stopped=out("native_handoff_out","stopped tagmentation mixture",tagged.state)
 g.react("native_handoff","Neutralize the Nextera XT tagmentation mix (Rev. C reference)",
         StepKind.QUENCHING,((tagged,InputRole.TEMPLATE),(nt_buffer,InputRole.CONDITION)),
         (stopped,),changes_molecule=False,source="Illumina Nextera XT 15031942 Rev. C p. 24; exact study revision unassigned")
 tagged=stopped
 f=inp("library_forward","sourceTruseq5",MaterialKind.OLIGO,TRUSEQ5);r=inp("library_reverse","nativeN700indexprimer; exactmember/fullstrand unassigned",MaterialKind.OLIGO);p=inp("library_pol","Native indexing PCR polymerase")
 indexing_program=inp("index_cycle_program", "95 °C for 30 s, then 12 cycles of 95 °C "
                      "for 10 s, 55 °C for 30 s and 72 °C for 30 s, then 72 °C "
                      "for 5 min and hold at 10 °C", MaterialKind.CONDITION)
 pre_cycle_program=inp("index_fill_program", "72 °C for 3 min", MaterialKind.CONDITION)
 g.declare_reviewed_scope((indexing_program.id, pre_cycle_program.id),
                          "Rodriques Supplementary Methods, PCR cleanup and Nextera Tagmentation, lines 118–128")
 extended_view=tagged_scene()
 candidate=extended_view.strands["barcoded tagged fragment"].segs[0]
 copied_handle=Segment("Copied native bead handle",revcomp(candidate.top),inferred=True)
 extended_view.anneal("reference bead-handle copy",[copied_handle],
                       to="barcoded tagged fragment",pair=(copied_handle.name,candidate.name),
                       label="INFERRED — local complement in a successfully extended candidate")
 extended_view.note("reference bead-handle copy","The retained local interval can support the "
                    "Truseq5 reference contact. The exact founding strand extent and opposite "
                    "N700 site are unassigned.")
 extended=out("initial_extension_out","Tagged preparation after the pre-cycle extension",extended_view)
 carried_f=out("cycling_forward","Truseq5 primer carried in the same well",f.state,MaterialKind.OLIGO)
 carried_r=out("cycling_reverse","N700 primer carried in the same well",r.state,MaterialKind.OLIGO)
 carried_p=out("cycling_enzyme","Indexing polymerase carried in the same well",kind=MaterialKind.CATALYST)
 g.react("initial_extension","Native 72 °C pre-cycle extension; fill geometry unassigned",
         StepKind.EXTENSION,((tagged,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),
                              (r,InputRole.STRUCTURAL),(p,InputRole.CATALYST),(pre_cycle_program,InputRole.CONDITION)),
         (extended,carried_f,carried_r,carried_p))
 final=tagged_scene();add_duplex(final,"expected library",list(FINAL_LIBRARY),"expected native daughter; prior populations retained")
 library=out("library","Slide-seq native indexed library",final,MaterialKind.LIBRARY)
 g.react("library_pcr","Amplify the extended preparation in the same well",StepKind.PCR,
         ((extended,InputRole.TEMPLATE),(carried_f,InputRole.STRUCTURAL),
          (carried_r,InputRole.STRUCTURAL),(carried_p,InputRole.CATALYST),
          (indexing_program,InputRole.CONDITION)),(library,),
         geometry=PCRGeometry.unavailable(extended.state,reason="The same well carries the "
             "extended tagged preparation and its reagents into cycling. The N700 member and "
             "early-cycle adapter geometry remain unassigned."))
 g.annotate(DetailView("library_pcr","INFERRED — native bead-side Truseq5 binding",
     "The printed Truseq5 3′ arm pairs with the complement of the printed bead handle. The opposite N700 footprint and native complete paired substrate remain open.",
     state=library_forward_region()))
 library=clean("final_cleanup","Recover indexed library by 0.6× AMPure cleanup",library)
 qc=out("library_bioanalyzer_sample","Bioanalyzer aliquot of purified library",kind=MaterialKind.QC)
 measured=out("measured_library","Purified library retained after measurement",library.state,MaterialKind.LIBRARY)
 g.react("allocate_library_qc","Reserve purified library for Bioanalyzer quantification",StepKind.SPLIT,
         ((library,InputRole.TEMPLATE),),(qc,measured),changes_molecule=False)
 analyzer = inp("final_bioanalyzer", "Bioanalyzer used for library quantification", MaterialKind.CONDITION)
 assayed = out("assayed_library_sample", "Assayed library aliquot", kind=MaterialKind.QC)
 concentration = out("library_concentration", "Measured final-library concentration",
                     kind=MaterialKind.CONDITION)
 g.react("quantify_library", "Measure the concentration on the separate aliquot", StepKind.GENERIC,
         ((qc,InputRole.TEMPLATE),(analyzer,InputRole.CONDITION)),
         (assayed,concentration),changes_molecule=False,source=SOURCE)
 g.mark_terminal(Terminal(assayed.id,Disposition.QC,"Separate aliquot used for library quantification."))
 diluent=inp("normalization_diluent","Diluent for 4 nM normalization",MaterialKind.CONDITION)
 loaded=out("normalized_library","Library normalized to 4 nM for sequencing",library.state,MaterialKind.LIBRARY)
 g.react("normalize_library","Dilute the measured library to 4 nM",StepKind.GENERIC,
         ((measured,InputRole.TEMPLATE),(diluent,InputRole.CONDITION),
          (concentration,InputRole.CONDITION)),(loaded,),changes_molecule=False)
 run_source = "Published Slide-seq supplementary methods, final library sequencing, line 129"
 lane_peers = inp("lane_library_companions", "Five other libraries sharing the selected lane",
                  MaterialKind.LIBRARY)
 lane_pool = out("sequencing_lane_pool", "Six-library lane pool; this library represented",
                 loaded.state, MaterialKind.LIBRARY)
 g.react("pool_sequencing_lane", "Combine the normalized library with the other lane contributions",
         StepKind.POOL, ((loaded,InputRole.TEMPLATE),(lane_peers,InputRole.TEMPLATE)),
         (lane_pool,), changes_molecule=False, source=run_source)
 instrument = inp("novaseq_s2", "Illumina NovaSeq S2 flow cell", MaterialKind.CONDITION)
 flowcell = out("loaded_lane_pool", "Library pool loaded on the NovaSeq S2 lane",
                lane_pool.state, MaterialKind.LIBRARY)
 g.react("load_sequencing_lane", "Load the library pool for acquisition", StepKind.GENERIC,
         ((lane_pool,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)), (flowcell,),
         changes_molecule=False, source=run_source)
 g.declare_reviewed_scope(("lane_library_companions", "pool_sequencing_lane", lane_pool.id,
                           instrument.id, "load_sequencing_lane", flowcell.id), run_source)
 g.sequence(flowcell,SequencingPlan(acquired_roles=("Read 1","Index 1 (i7)","Read 2"),read_lengths={"Read 1":42,"Index 1 (i7)":8,"Read 2":50},
                                  read_uses={"Read 1":"extract","Index 1 (i7)":"demultiplex","Read 2":"include"},
                                  limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(("bead","decoder","decoder_hybridize","solid_probes","decoding_ligase","decode_ligate","cleave_buffers","decode_cleave","decode_strip_selection","decode_strip","tissue_rna","capture_rna","bead_primer","rt","tso","rt_switch","proteinase","digest_tissue","recover_beads_selection","recover_beads","pre_forward","pre_reverse","pre_pol","pre_pcr","pre_cleanup_selection","pre_cleanup","allocate_preamp_qc","allocate_tagmentation","transposome","tn5","tagment","kit_conditions","native_handoff","library_forward","library_reverse","library_pol","initial_extension","library_pcr","final_cleanup_selection","final_cleanup","final_cleanup_out","allocate_library_qc","final_bioanalyzer","quantify_library","normalization_diluent","normalize_library","normalized_library"),SOURCE)
 graph.annotate(SourceDiscrepancy("tso", "Template-switch oligo versus SMART PCR primer",
     (SourceClaim("Published supplement Table S1 (PMC NIHMS1036108 supplement-1.docx, text line 316)",
                  "TSO AAGCTGGTATCAACGCAGAGTGAATrG+GrG"),
      SourceClaim("same published Table S1 (text line 314)",
                  "SMART PCR primer AAGCAGTGGTATCAACGCAGAGT; the printed TSO lacks the primer's "
                  "AG at positions 5–6 and contains only its 3′ 17 nt"),
      SourceClaim("Stickels et al. 2021 (Slide-seqV2) Supplementary Table 6 and Online Methods "
                  "(same Qiagen order #339414YCO0076714)",
                  "TSO AAGCAGTGGTATCAACGCAGAGTGAATrG+GrG")),
     "Display the TSO exactly as printed; the cDNA PCR is modelled at role level and no SMART-end "
     "bases are inferred. The SMART end is lost from the final library by tagmentation.",
     "The published author-manuscript supplement is a Word document whose text layer gives the value directly.",
     "Whether the TSO omission is a transcription error is unresolved; the Science-hosted "
     "supplement PDF was not obtained."))
 for name, printed, expected in DECODING_MISMATCHES:
     graph.annotate(SourceDiscrepancy("decoder", f"Decoding primer {name} versus its recessed series",
         (SourceClaim("Published supplement Table S1 (supplement-1.docx text lines 317-321)",
                      f"{name} /5Phos/{printed}"),
          SourceClaim("Computed from the same table: the primer series is the reverse complement "
                      "of the bead TruSeq handle CTACACGACGCTCTTCCGATCT, recessed by n 5′ bases "
                      "(Truseq, -2, -3, -4 all follow it)",
                      f"expected /5Phos/{expected}")),
         "Show the primer exactly as printed; the decoding step is modelled at role level and does "
         "not use the printed bases, so no corrected sequence enters the graph.",
         "The other nine primers match their computed recessed forms exactly.",
         "Whether the order used the printed or the series sequence is not stated; the mismatch "
         "is at the fourth base from the primer 3′ end (C printed, G expected)."))
 return g.require_publishable()
