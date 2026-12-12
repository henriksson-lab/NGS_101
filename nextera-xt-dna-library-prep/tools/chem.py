"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot, DetailView
from illumina import P7
from nextera import S7
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,dA_tailed_scene
SEQ_PRIMERS=()
ACQUIRED_ROLES=()
SEQUENCING_INTRO=''
SEQUENCING_UNAVAILABLE='Native complete primer/adapter strands and selected run are unassigned in this bounded source pass.'
SEQUENCING_ENDING='Illumina-compatible source kit endpoint; complete native primer geometry is unassigned.'
CAVEAT='Unassigned native adapter/primer regions are role tokens. Trim motifs constrain read-through sequence; they do not determine complete kit strands, ends or index placement. Recommendations are distinguished from an acquired run.'
SHOW_READ_CONTENT=False
I5=feature('sample_i5','sample_index','unknown')
I7=feature('sample_i7','sample_index','unknown')
def ss(label,parts):return molecule(label,tuple(parts))
def endpoint(label,payload,left,right):return Construct((left,*payload,right),name=label)
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,symmetric=False):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=PCRGeometry.unavailable(template.state,reason='PCR continues on the material after the 72 °C hold with the same mix. Its universal overhangs do not establish both complete 3′ primer sites or a paired founder.',symmetric_species=symmetric))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product

def sequence(g,current,endpoint):
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=endpoint)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(library=endpoint,limitation=SEQUENCING_UNAVAILABLE))
 return lib

TITLE='Nextera XT DNA library preparation'
NOTES='01_nextera_xt.html'
SOURCE='Illumina Nextera XT Product Documentation15031942v07 April2023; selected standard genomicDNA/XT-v2 indexes/bead normalization. AdapterSequences1000000002694v22 September2025 is later reference only; troubleshooting770-2015-015 qualifies partial adapters and physical ss endpoint.'
SUMMARY = ("The guide permits paired-end sequencing and uses eight-base physical XT-v2 "
           "sample indexes. It does not assign a loaded run mask or native read starts. "
           "The opening DNA already carries partial ends transferred during ATM tagmentation, "
           "shown in the full preparation. Index PCR completes the library, and alkaline "
           "normalization recovers a single-stranded class with unassigned polarity.")
CAVEAT+=' Native2023 ATM oligos, gap size, initial-extension geometry and primer strands remain unassigned. Later2025 sequence reference is not proof of native2023 loaded strands. The PCR product illustrates the N701 physical index from the vendor reference. The selected member and normalized polarity remain open. Source XT/v2physical8base indexes are distinguished from acquired cycles and the separate IDT10base option.'
FINAL_LIBRARY=None
SEQUENCING_UNAVAILABLE=''
SOURCE_LIMITATION = (
    "Nextera XT and XT v2 use eight-base index codes. The guide distinguishes them from "
    "ten-base IDT for Illumina index codes and describes optional paired-end read lengths. "
    "No run mask or acquired index length is specified for the kit schematic. "
    "The exact primer geometry remains unresolved. Bead-normalized molecules are single-stranded."
)
INDEX_WIDTH=8
N701_BASES = "TCGCCTTA"
N701 = feature("nextera_xt.n701_example", "sample_index", "fixed",
               note="Representative XT-v2 N701 member, not an assigned sample")
PCR_PROGRAM=((72,180),(95,30),('12 cycles',((95,10),(55,30),(72,30))),(72,300))
def partial_state(input_scene=None):
 sc=Scene()
 core=Segment('paired genomic insert','X'*30,placeholder=True)
 for k in ('A','B'):
  strand_name='native'+k
  if input_scene is None:
   end=role('ATM end '+k)
   genomic=core if k=='A' else complement_segments([core])[0]
   boundary=role('junction open')
  else:
   end,genomic,_=input_scene.strands[strand_name].segs
   boundary=role('extension extent open')
  parts=(end,genomic,boundary)
  if k=='A':
   sc.strand(strand_name,parts,label='Representative genomic duplex')
  else:
   sc.anneal(strand_name,parts,to='nativeA',pair=(genomic.name,core.name),
             unpaired=(end.name,boundary.name),label='')
 companions=(role('Co-carried tagmentation classes; end and later recovery unassigned'),)
 if input_scene is not None:
  companions=input_scene.strands['other_native'].segs
 sc.strand('other_native',companions,label='Other co-present DNA from the same tagmentation reaction')
 return sc

def daughter_state(single=False, *, reference_index=None):
 sc=Scene()
 strands=('A',) if single else ('A','B')
 for k in strands:
  index7 = (reference_index if k == 'A' and reference_index is not None else
            Segment('XT-v2 physical index7 '+k, 'N'*INDEX_WIDTH, placeholder=True, feature=I7))
  sc.strand('daughter'+k, (
      role('native platform end A; strand arrangement unassigned'),
      Segment('XT-v2 physical index5 '+k, 'N'*INDEX_WIDTH, placeholder=True, feature=I5),
      role('genomic daughter DNA '+k), index7,
      role('native platform end B; strand arrangement unassigned'),
  ), label='normalized single-strand class, polarity unassigned' if single else 'PCR daughter strand '+k)
 sc.note('daughterA','Index feature inventory and physical widths are source-known; drawn order/placement is schematic and unvalidated. Alkaline normalization does not establish which source polarity survives.' if single else 'Two native PCR daughter classes; exact duplex pairing and end ordering are unassigned.')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('dna','1ng standard genomicDNA; no amplicon-route bead substitution',M.BIOLOGICAL,state=Scene.duplex((Segment('genomicDNA','X'*36,placeholder=True),)),primary=True)
 atm_stock=g.input('atm_stock','ATM (Amplicon Tagment Mix)',M.MOLECULAR)
 atm=g.product('atm','Tagmentation activity of ATM',M.CATALYST)
 loaded=g.product('loaded_adapters','Native partial adapter contribution of the same ATM stock',M.ADAPTER)
 g.react('atm_roles','Identify adapter and catalyst roles of ATM',K.GENERIC,
         ((atm_stock,I.TEMPLATE),),(loaded,atm),changes_molecule=False)
 td=g.input('td','TD (Tagment DNA Buffer)',M.CONDITION)
 # The XT troubleshooting note's first figure identifies the product's universal
 # overhang. It does not specify the preloaded adapter inventory or gap geometry.
 tagged=g.product('tagged','Tagmented DNA with universal overhangs and companion species',
                  M.MOLECULAR,state=partial_state())
 g.react('tagment','Solution tagmentation at 55 °C for 5 min, then hold at 10 °C',K.TAGMENTATION,
         ((dna,I.TEMPLATE),(loaded,I.STRUCTURAL),(atm,I.CATALYST),(td,I.CONDITION)),(tagged,))
 nt=g.input('nt','5µl NT immediately; room temperature5min',M.CONDITION)
 neutral=g.product('neutralized','NT-treated actual partial native strands',M.MOLECULAR,state=tagged.state)
 g.react('neutralize','Neutralize the complete tagged reaction with NT',K.QUENCHING,
         ((tagged,I.TEMPLATE),(nt,I.CONDITION)),(neutral,),changes_molecule=False)
 p5=g.input('p5','selected XT/v2 index primer; native strand/placement unassigned;8base code',M.OLIGO)
 reference_n701 = (
  Segment('reference P7', P7, inferred=True),
  Segment('representative physical N701', N701_BASES, inferred=True, feature=N701),
  Segment('reference S7 end', S7, inferred=True),
 )
 reference_primer=Scene()
 reference_primer.strand('N701',reference_n701,label='INFERRED — later vendor N701 primer example')
 p7=g.input('p7','selected XT/v2 index primer; native member unassigned',M.OLIGO,
            state=reference_primer, inferred=True, source='Illumina Adapter Sequences 1000000002694 v22 pp. 2–3 and XT v2 N7xx table')

 npm=g.input('npm','NPM PCR master mix',M.CATALYST)
 extended=g.product('extended','native initial72C-extension material; extent unassigned',M.MOLECULAR,state=partial_state(neutral.state))
 carried = tuple(
  g.product(stock.id+'_carried',stock.label+' carried after the initial hold',stock.kind,state=stock.state)
  for stock in (p5,p7,npm)
 )
 g.react('initial_extension','Initial72C3min source PCR-program hold; gap size/completion mechanism unassigned',K.EXTENSION,((neutral,I.TEMPLATE),(p5,I.STRUCTURAL),(p7,I.STRUCTURAL),(npm,I.CATALYST)),(extended,*carried),source=SOURCE)
 carried_reference = carried[1].state.strands['N701'].segs
 daughter=pcr(g,'index_pcr',extended,daughter_state(reference_index=carried_reference[1]),'INFERRED — representative N701 index after PCR (95 °C 30 s; 12 cycles at 95/55/72 °C for 10/30/30 s; 72 °C 5 min)',*carried)
 contact_view=Scene()
 regional_site, = complement_segments(carried_reference[-1:])
 contact_view.strand('reference_template', (extended.state.strands['nativeA'].segs[1],regional_site),
                     label='INFERRED — hypothetical completed S7 copy next to the retained genomic region')
 contact_view.anneal('reference_primer',carried_reference,to='reference_template',
                     pair=('reference S7 end',regional_site.name),
                     label='Later vendor N701 order with paired 3′ S7 interval')
 g.annotate(DetailView('index_pcr','INFERRED — conditional N701 contact after the initial hold',
                      'Illumina 1000000002694 v22 identifies this 3′ S7 interval. The site drawn opposite it '
                      'represents a completed S7 copy. Occupancy and the extent of the 72 °C copy in the '
                      'actual 2023 preparation remain unassigned.', state=contact_view))
 cleanup_source = "Illumina 15031942 v07 pp. 14–16, Clean Up Libraries"
 bead_input = g.product("pcr_cleanup_input", "Transferred 50 µl PCR supernatant",
                        M.MOLECULAR, state=daughter.state)
 pcr_rest = g.product("pcr_plate_remainder", "Material left in the original PCR plate",
                      M.MOLECULAR, state=daughter.state)
 g.react("transfer_pcr_cleanup_input", "Transfer 50 µl PCR supernatant to a MIDI plate", K.SPLIT,
         ((daughter,I.TEMPLATE),), (bead_input,pcr_rest), changes_molecule=False, source=cleanup_source)
 g.mark_terminal(Terminal(pcr_rest.id,Disposition.UNRESOLVED,
                          "The guide does not assign subsequent use or molecular partition of the original-plate remainder."))
 eluate = recover(g,"pcr_cleanup",bead_input,
                   "Add 30 µl IPB to standard DNA; wash with 80% EtOH and elute in 52.5 µl RSB")
 clean = g.product("transferred_cleanup_eluate", "50 µl recovered eluate in a fresh PCR plate",
                   M.MOLECULAR, state=eluate.state)
 eluate_rest = g.product("cleanup_eluate_remainder", "Bead-associated and untransferred material",
                         M.MOLECULAR, state=eluate.state)
 g.react("transfer_pcr_cleanup_eluate", "Transfer 50 µl clear eluate to a new PCR plate", K.SPLIT,
         ((eluate,I.TEMPLATE),), (clean,eluate_rest), changes_molecule=False, source=cleanup_source)
 g.mark_terminal(Terminal(eluate_rest.id,Disposition.UNRESOLVED,
                          "Exact composition and later disposition of material left in the MIDI plate are open."))
 g.declare_reviewed_scope(("transfer_pcr_cleanup_input", "transfer_pcr_cleanup_eluate"),cleanup_source)
 qc=g.product('qc_aliquot','1 µl undiluted cleaned double-stranded library',M.QC,state=clean.state)
 normalization_stock=g.product('normalization_stock','Cleaned library remaining after QC sampling',M.MOLECULAR,state=clean.state)
 g.react('allocate_qc','Take a separate 1 µl analytical aliquot before normalization',K.SPLIT,
         ((clean,I.TEMPLATE),),(qc,normalization_stock),changes_molecule=False)
 chip=g.input('bioanalyzer_chip','Agilent 2100 Bioanalyzer High Sensitivity DNA kit',M.CONDITION)
 assayed=g.product('assayed_qc','Measured double-stranded library aliquot',M.QC)
 g.react('assay_qc','Measure cleaned library size distribution',K.GENERIC,
         ((qc,I.TEMPLATE),(chip,I.CONDITION)),(assayed,),changes_molecule=False)
 g.mark_terminal(Terminal(assayed.id,Disposition.QC,'Source measures double-stranded cleanup material; the assay consumes a separate aliquot.'))
 aliquot=g.product('normalization_aliquot','20 µl cleaned library aliquot',M.MOLECULAR,state=clean.state)
 remainder=g.product('remaining_clean_library','unallocated cleaned library remainder',M.MOLECULAR,state=clean.state)
 normalization_volume=g.input('normalization_volume','20 µl per cleaned library',M.CONDITION)
 g.react('aliquot','Transfer 20 µl for bead normalization',K.SAMPLING,
         ((normalization_stock,I.TEMPLATE),(normalization_volume,I.CONDITION)),
         (aliquot,remainder),changes_molecule=False)
 g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Source does not require physical destruction of unused cleaned library.'))
 bound=recover(g,'normalization_bind',aliquot,'Add45µlLNA1/LNB1 mixture,30min; magnet and physically discard unbound supernatant')
 wash1=recover(g,'wash1',bound,'First45µlLNW1 wash; physically discard wash supernatant')
 wash2=recover(g,'wash2',wash1,'Second45µlLNW1 wash; physically discard wash supernatant')
 naoh=g.input('naoh','30µl0.1NNaOH;5min source alkaline elution',M.CONDITION)
 single=g.product('single','alkaline single-stranded normalized library supernatant',M.MOLECULAR,state=daughter_state(True))
 beads=g.product('normalization_beads','remaining normalization beads and retained species; identities unassigned',M.WASTE)
 g.react('alkaline_elution','Alkaline denaturation/elution of source normalized strands',K.STRAND_SEPARATION,((wash2,I.TEMPLATE),(naoh,I.CONDITION)),(single,beads))
 g.discard(beads,'Beads remain behind during source supernatant transfer; species-specific strand partition is unassigned.')
 lns=g.input('lns','fresh plate containing30µlLNS1 per well',M.CONDITION)
 lib=g.product('library','physical single-stranded normalized library',M.LIBRARY,state=single.state)
 g.react('transfer_lns','Transfer30µl alkaline supernatant into LNS1',K.GENERIC,((single,I.TEMPLATE),(lns,I.CONDITION)),(lib,),changes_molecule=False)
 g.sequence(lib, SequencingPlan(acquisition="unspecified", limitation=SOURCE_LIMITATION))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 g.declare_reviewed_scope(('allocate_qc','bioanalyzer_chip','assay_qc','normalization_volume'),
                          'Illumina 15031942 v07 pp. 16 and 20, Check Library Quality and Normalize Libraries')
 return g.require_publishable()
REVIEWED=('dna','atm_stock','atm_roles','td','atm','loaded_adapters','tagment','nt','neutralize','p5','p7','npm','initial_extension','index_pcr','pcr_cleanup_selection','pcr_cleanup','aliquot','normalization_bind_selection','normalization_bind','wash1_selection','wash1','wash2_selection','wash2','naoh','alkaline_elution','lns','transfer_lns','library')
