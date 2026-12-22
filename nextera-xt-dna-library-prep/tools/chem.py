"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot, DetailView
from illumina import P5, P7
from nextera import ADAPTOR_S5, ADAPTOR_S7, S5, S7
from seqprimers import NEXTERA
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,dA_tailed_scene
I5=feature('sample_i5','sample_index','unknown')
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

TITLE='Nextera XT DNA library preparation'
NOTES='01_nextera_xt.html'
SOURCE='Illumina Nextera XT Product Documentation15031942v07 April2023; selected standard genomicDNA/XT-v2 indexes/bead normalization. AdapterSequences1000000002694v22 September2025 is later reference only; troubleshooting770-2015-015 qualifies partial adapters and physical ss endpoint.'
CAVEAT = ('The reference uses the published Nextera adapter and PCR families linked by the XT guide. '
          'Exact ATM stock composition, strand geometry during initial extension and the selected index pair remain open.')
FAMILY_SOURCE = 'Illumina 15031942 v07, indexed amplification and index-sequence pointer; Illumina 1000000002694 v22, Nextera Transposase Adapters, PCR Primers and XT-v2 index families.'
SOURCE_LIMITATION = (
    "Bead normalization elutes single strands. The paired-strand reference below aligns the two "
    "complementary sequence orientations to show the candidate read and index contacts. "
    "The recovered polarity, index pair, read lengths and instrument-specific i5 workflow are open."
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
   adapter = ADAPTOR_S5 if k == 'A' else ADAPTOR_S7
   end=Segment('Nextera transferred '+k+' arm', adapter, inferred=True)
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
 sc.note('nativeA', 'Representative heterotypic Nextera ends. The exact native gap and extension remain open.')
 return sc


def indexed_library(i5_order, i7_order):
 p5, i5, _ = i5_order
 p7, i7, _ = i7_order
 return Construct((
     p5, i5,
     Segment('Nextera Read 1 arm', ADAPTOR_S5, inferred=True),
     Segment('genomic insert', 'X'*30, placeholder=True),
     Segment('Nextera Read 2 arm complement', revcomp(ADAPTOR_S7), inferred=True),
     Segment('representative N701 complement', revcomp(i7.top), feature=N701, inferred=True),
     Segment('P7 complement', revcomp(p7.top), 'p7', inferred=True),
 ), name='XT-v2 indexed reference library')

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
 reference_i5 = (
  Segment('reference P5', P5, 'p5', inferred=True),
  Segment('XT-v2 i5 member open', 'N'*INDEX_WIDTH, placeholder=True, feature=I5),
  Segment('reference S5 end', S5, inferred=True),
 )
 p5=g.input('p5','XT-v2 i5 reference primer family; actual member open',M.OLIGO,
            state=molecule('XT-v2 i5 family', reference_i5), inferred=True, source=FAMILY_SOURCE)
 reference_n701 = (
  Segment('reference P7', P7, 'p7', inferred=True),
  Segment('representative physical N701', N701_BASES, inferred=True, feature=N701),
  Segment('reference S7 end', S7, inferred=True),
 )
 reference_primer=Scene()
 reference_primer.strand('N701',reference_n701,label='INFERRED — later vendor N701 primer example')
 p7=g.input('p7','XT-v2 i7 reference primer illustrated with N701; actual member open',M.OLIGO,
            state=reference_primer, inferred=True, source=FAMILY_SOURCE)

 npm=g.input('npm','NPM PCR master mix',M.CATALYST)
 extended=g.product('extended','native initial72C-extension material; extent unassigned',M.MOLECULAR,state=partial_state(neutral.state))
 carried = tuple(
  g.product(stock.id+'_carried',stock.label+' carried after the initial hold',stock.kind,state=stock.state)
  for stock in (p5,p7,npm)
 )
 g.react('initial_extension','Initial72C3min source PCR-program hold; gap size/completion mechanism unassigned',K.EXTENSION,((neutral,I.TEMPLATE),(p5,I.STRUCTURAL),(p7,I.STRUCTURAL),(npm,I.CATALYST)),(extended,*carried),source=SOURCE)
 carried_reference = carried[1].state.strands['N701'].segs
 library = indexed_library(carried[0].state.strands['molecule'].segs, carried_reference)
 duplex = Scene.duplex(tuple(library), label='INFERRED — indexed PCR duplex')
 daughter=pcr(g,'index_pcr',extended,duplex,'INFERRED — complete indexed duplex with representative N701 (95 °C 30 s; 12 cycles at 95/55/72 °C for 10/30/30 s; 72 °C 5 min)',*carried)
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
 single_state = molecule('Representative recovered single strand; recovered polarity open', tuple(library))
 single=g.product('single','alkaline single-stranded normalized library supernatant',M.MOLECULAR,state=single_state)
 beads=g.product('normalization_beads','remaining normalization beads and retained species; identities unassigned',M.WASTE)
 g.react('alkaline_elution','Alkaline denaturation/elution of source normalized strands',K.STRAND_SEPARATION,((wash2,I.TEMPLATE),(naoh,I.CONDITION)),(single,beads))
 g.discard(beads,'Beads remain behind during source supernatant transfer; species-specific strand partition is unassigned.')
 lns=g.input('lns','fresh plate containing30µlLNS1 per well',M.CONDITION)
 lib=g.product('library','physical single-stranded normalized library',M.LIBRARY,state=single.state)
 g.react('transfer_lns','Transfer30µl alkaline supernatant into LNS1',K.GENERIC,((single,I.TEMPLATE),(lns,I.CONDITION)),(lib,),changes_molecule=False)
 g.sequence(lib, SequencingPlan(library=library, primers=tuple(NEXTERA.values()),
                                acquisition="unspecified", limitation=SOURCE_LIMITATION))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 g.declare_reviewed_scope(('allocate_qc','bioanalyzer_chip','assay_qc','normalization_volume'),
                          'Illumina 15031942 v07 pp. 16 and 20, Check Library Quality and Normalize Libraries')
 return g.require_publishable()
REVIEWED=('dna','atm_stock','atm_roles','td','atm','loaded_adapters','tagment','nt','neutralize','p5','p7','npm','initial_extension','index_pcr','pcr_cleanup_selection','pcr_cleanup','aliquot','normalization_bind_selection','normalization_bind','wash1_selection','wash1','wash2_selection','wash2','naoh','alkaline_elution','lns','transfer_lns','library')
