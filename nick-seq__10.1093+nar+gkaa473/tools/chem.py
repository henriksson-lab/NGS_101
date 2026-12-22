"""Published Nick-seq positive NT/TdT branches; source-local end/backbone states."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct,Scene,Segment,feature,complement_segments,MolecularState,Workflow,workflow_panel,revcomp
from protocol_graph import InputRole as R,MaterialKind as K,StepKind as S,ProtocolGraph,SequencingPlan,DepositedReadLayout
from protocol_model import molecule,role
from pcr import PCRGeometry
from protocol_graph import AnnotationSlot, Terminal,Disposition
from protocol_views import WorkflowSection, SequencingReadout, assemble_page
from page import head,info
import seqprimers as sp
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
PAGE_FILE='nick-seq.html'
TITLE='Nick-seq — complementary nick-translation and polyT libraries'
NOTES='01_nick-seq.html'
SOURCE='<a href="https://doi.org/10.1093/nar/gkaa473">Cao et al. (2020)</a>, published Materials and Methods, mechanism and supplementary source inventory.'
SMART_SOURCE = 'Clontech DNA SMART ChIP-Seq Kit 030316, Figure 1 and §§V.D–E; Cao et al. (2020), TdT Methods.'
SMART_END_SOURCE = (
 'Clontech DNA SMART ChIP-Seq Kit 030316, Fig. 1, index table and sequencing guidelines; '
 'Clontech 2015 ChIP-Seq FAQ, pp. 2–3; Illumina TruSeq HT reference ends; '
 'Nick-seq deposits SRR10203780 and SRR10203782, Read 2 read-through.'
)
# Read-supported poly(dA)-side adapter.  In the first 200,000 Read 1 records of SRR10203782 (TdT)
# and SRR10203780 (NT), 105 and 184 reads run from the poly(T) tail into AGATCGG...; 96 and 155 of
# them match the TruSeq Read 2 adapter exactly to the read end (longest exact run below, 22 bases,
# SRR10203780).  The TruSeq HT Reverse PCR Primer family named by the kit FAQ supplies the rest.
R2_OBSERVED = 'AGATCGGAAGAGCACACGTCTG'
if not revcomp(TRUSEQ_READ2).startswith(R2_OBSERVED):
 raise ValueError('Read-through interval must lie in the TruSeq Read 2 site')
# Read 1 footprint seen in the opposite mate (2026-12 sample): up to 24 bases.
R1_OBSERVED_LEN = 24
READ_SAMPLE = ('ENA SRR10203782 (TdT) and SRR10203780 (NT), first 200,000 records per mate: '
               'Read 1 runs from the poly(T) tail into AGATCGGAAGAGCACACGTCTG (TruSeq Read 2 adapter) '
               'in 96 and 155 reads; NT Read 2 starts with an A run in most sampled reads.')


def polyda_handle():
 return (Segment('Poly(dA) primer 5′ handle, TruSeq Read 2 start (inferred)', TRUSEQ_READ2[:len(TRUSEQ_READ2) - len(R2_OBSERVED)], inferred=True),
         Segment('Poly(dA) primer Read 2 handle (inferred, read-supported)', revcomp(R2_OBSERVED), inferred=True))


def ht_primer(name, flow_cell, read_site, branch_feature):
 return Construct((Segment(name+' flow-cell end', flow_cell, inferred=True),
                   Segment(name+' index (family member open)', 'N'*8, 'cbc', placeholder=True,
                           feature=branch_feature),
                   Segment(name+' read site', read_site, inferred=True)), name=name)
SUMMARY='Block old extendable ends, generate target nicks, then split DNA into phosphorothioate-protected nick-translation and TdT polyT-tailing branches. Separate libraries provide complementary mapping evidence.'
CAVEAT='This graph represents non-pathogenic laboratory E. coli DH10B nickase-validation material and the two positive libraries. Corresponding negative-control PCR libraries enter at an explicitly unresolved preparation boundary and are pooled with their positive counterparts; their upstream full chemistry and alternative iodine/EndoIV front ends are not reconstructed. Known end/backbone classes are distinguished from unassigned genomic coordinates and reaction yields. INFERRED — the SMART ChIP-seq poly(dA) primer handle, switch-oligo Read 1 region and HT PCR primers are drawn as TruSeq sequences; read-through in the deposited runs supports the Read 1 footprint and the first 22 Read 2 bases after the poly(T) tail. The kit does not print its oligos, and the selected index pair is not reported. The published AP-site application differs in H2O2 concentration: Methods lists0.1/0.5/1/2mM; Results describes0.2mM. This nickase branch depends on neither value. Original supplemental graphics have now been inspected: S1/S2 show nickase/AP sequence-context analyses and TableS1 shows read-mapping statistics. The sequencing panels mark both library arms as inferred.'
def bsm_nick_scene():
 sc=Scene()
 left=Segment('recognition-site bases before nick','GAATG')
 right=Segment('recognition-site base after nick','C')
 sc.strand('intact',[left,right],label='Intact Nb.BsmI recognition strand')
 sc.anneal('recessed',complement_segments([left]),to='intact',
           pair=(left.name+"'",left.name),mod5='P',label='Nicked strand, 5′-phosphorylated fragment')
 sc.anneal('extendable',complement_segments([right]),to='intact',
           pair=(right.name+"'",right.name),mod3='OH',label='Nicked strand, 3′-OH fragment')
 sc.note('intact','NEB Nb.BsmI recognizes GAATGC and nicks the opposite strand at −1. '
         'Only the motif is shown. Nb.BsrDI is another target class in the same experiment.')
 return sc


T_TAIL = Segment('window of added poly(dT)','TTTTTT')
A_PRIMER = Segment('window of DNA SMART Poly(dA) primer','AAAAAA')


def tdt_tail_scene(*, primed=False):
 sc=Scene()
 sc.strand('target',[role('nick-derived genomic strand'),T_TAIL],
           mod3='OH',label='Single-stranded DNA with a poly(dT) tail')
 if primed:
  sc.anneal('primer',[*polyda_handle(),A_PRIMER],
            to='target',pair=(A_PRIMER.name,T_TAIL.name),label='DNA SMART Poly(dA) primer')
 sc.note('target','T/A tracts are shown as pairing windows. Total tail and primer-tract lengths remain open.')
 sc.strand('other',[role('other denatured / old-end-blocked DNA strands')],
           label='Other DNA still copresent')
 return sc


def tdt_switched_scene():
 """Selected duplex after extension from the poly(dA) primer and template switching."""
 sc=Scene()
 insert=Segment('nick-derived genomic interval','X'*16,placeholder=True)
 sc.strand('template',[insert,T_TAIL],label='Original tailed DNA')
 copied, = complement_segments([insert])
 sc.anneal('daughter',[*polyda_handle(),A_PRIMER,copied,
                       role('copy of the three switch-oligo bases; mixed identities in reads', length_bp=3),
                       Segment('Copied switch-oligo Read 1 region (inferred, read-supported)',
                               revcomp(TRUSEQ_READ1[-R1_OBSERVED_LEN:]), inferred=True)],
           to='template',pair=(A_PRIMER.name,T_TAIL.name),
           label='INFERRED — extended daughter with a template-switch handle')
 sc.note('template','Poly(dA):poly(dT) marks the pairing window. Handles inferred from read-through '
                    'in the deposited runs; the kit does not print its oligos.')
 return sc


@dataclass(frozen=True)
class NickState:
 end_class:str
 backbone:str='native DNA; positions unassigned'
 carryover:str=''
 def rows(self):
  sc=Scene();sc.strand('dna',[role('genomic sequence; coordinate unassigned')],label=self.end_class)
  sc.note('dna','Backbone: '+self.backbone)
  if self.carryover:sc.strand('carryover',[role(self.carryover)],label='material still in reaction until physical cleanup')
  return sc.rows()

def indexed_library(branch):
 def index(name):
  return role(name, length_bp=8, molecular_feature=feature(
      'nick.'+branch.lower()+'.'+name[:2], 'sample_index', 'unknown'))

 tail = T_TAIL if branch == 'TdT' else Segment(T_TAIL.name, T_TAIL.top, inferred=True)
 return Construct((
     Segment('P5', P5, 'p5', inferred=True),
     index('i5'),
     Segment('TruSeq-compatible Read 1 site', TRUSEQ_READ1, inferred=True),
     role('three template-switch-derived bases', length_bp=3),
     role(branch+' genome-derived interval'),
     tail,
     Segment('TruSeq Read 2 site (inferred; first 22 bases read-supported)', revcomp(TRUSEQ_READ2), inferred=True),
     index('i7 complement'),
     Segment('P7 complement', revcomp(P7), 'p7', inferred=True),
 ), name=branch+' positive library with inferred flow-cell ends')


NT_LIBRARY = indexed_library('NT')
TDT_LIBRARY = indexed_library('TdT')
READ_ONE = sp.custom('Read 1', 'Inferred TruSeq-compatible Read 1', TRUSEQ_READ1,
                     SMART_END_SOURCE, 'Read-through supports a shared matching interval.')
SEQUENCING_LIMIT = ('The paper describes NextSeq 500 paired 75-base sequencing. '
                    'The matching archived DH10B runs are labelled HiSeq 2000 and the sampled pairs have 40 bases per mate. '
                    'The kit recommends a custom Read 2 primer. Its order, use in these runs, and the index acquisition remain open.')

def protocol_graph():
 g=ProtocolGraph(TITLE,representation='published_instance',authority='Cao2020 published Materials and Methods; positive nickase-validation NT/TdT branches')
 dna=g.input('dna','E.coliDH10B genomic DNA supplies for three separate1µg restriction reactions; total stock unassigned',K.MOLECULAR,state=NickState('starting DNA end mixture',carryover='possible RNA carryover'),primary=True)
 def recover(prefix,template,label,*,state=None,kind=K.MOLECULAR,source=None):
  cond=g.input(prefix+'_condition',label,K.CONDITION)
  retained=g.product(prefix+'_dna','retained DNA',kind,state=template.state if state is None else state)
  waste=g.product(prefix+'_waste','removed recovery fractions',K.WASTE)
  g.react(prefix,label,S.CLEANUP,((template,R.TEMPLATE),(cond,R.CONDITION)),(retained,waste),source=source)
  g.discard(waste,'Physical source cleanup removes separated fractions; exact composition and recovery efficiency unassigned.')
  return retained

 digests=(('ncii','NciI'),('hindiii_xhoi','HindIII and XhoI'),('sali_xbai_ndei','SalI, XbaI and NdeI'))
 aliquots=[g.product(key+'_input',name+' DNA aliquot',K.MOLECULAR,state=dna.state)
           for key,name in digests]
 g.react('allocate_digests','Allocate genomic DNA to three separate digestions',
         S.SPLIT,((dna,R.TEMPLATE),),aliquots,changes_molecule=False)
 rnase=g.input('fragment_rnase','RNase A reagent for each digest',K.CATALYST)
 recovered=[]
 digest_scope=['allocate_digests','fragment_rnase','pool_digests']
 qiaquick = 'Published Nick-seq Methods and QIAquick Spin Handbook 04/2015 pp. 18–21; study revision and settings unassigned'
 for (key,name),aliquot in zip(digests,aliquots,strict=True):
  enzyme=g.input(key+'_enzymes',name,K.CATALYST)
  fragments=g.product(key+'_fragments',name+' restriction fragments',K.MOLECULAR,
                      state=NickState('pre-existing 3′ end mixture',carryover='RNA digestion products'))
  g.react(key+'_digest','Digest with '+name+' and RNase A',S.DIGESTION,
          ((aliquot,R.TEMPLATE),(enzyme,R.CATALYST),(rnase,R.CATALYST)),(fragments,))
  retained=fragments
  for stage,label in (('bind', 'Bind DNA to the QIAquick membrane with PB and remove flow-through'),
                      ('wash', 'Wash the membrane with PE and remove the wash fraction'),
                      ('cleanup', 'Elute DNA for pooling')):
   operation=key+'_'+stage
   retained=recover(operation,retained,'INFERRED — '+label,
                    state=NickState('pre-existing DNA end mixture'),source=qiaquick)
   digest_scope.extend((operation,operation+'_condition',operation+'_dna',operation+'_waste'))
  recovered.append(retained)
  digest_scope.extend((aliquot.id,enzyme.id,key+'_digest'))
 current=g.product('pooled_digests','Pooled purified restriction fragments',K.MOLECULAR,
                   state=NickState('pre-existing DNA end mixture'))
 g.react('pool_digests','Pool the three purified DNA preparations',S.POOL,
         tuple((item,R.TEMPLATE) for item in recovered),(current,),changes_molecule=False)
 def select(i,stock,label):
  chosen=g.product(i+'_selected',label,stock.kind,state=stock.state)
  rest=g.product(i+'_remaining','Untransferred source stock; amount/future use unassigned',stock.kind,state=stock.state)
  g.react(i,label,S.SPLIT,((stock,R.TEMPLATE),),(chosen,rest))
  g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actual stock outside selected transfer; remaining amount/fate unassembled.'))
  return chosen
 current=select('blocking_selection',current,'Source selected1µg pooled DNA for40µl blocking reaction; untransferred pooled stock remains')
 sap=g.input('sap','Source first1µl shrimp alkaline phosphatase',K.CATALYST)
 oldoh=g.product('old_oh','DNA preparation with3-primeP class dephosphorylated',K.MOLECULAR,state=NickState('pre-existing3-primeOH substrate class; no complete conversion guarantee',carryover='phosphatase reaction products'))
 g.react('dephosphorylate_old','SAP37C30min;heat70C10min',S.DEPHOSPHORYLATION,((current,R.TEMPLATE),(sap,R.CATALYST)),(oldoh,))
 pol=g.input('pol_i','Source blocking DNA polymeraseI1µl10U',K.CATALYST)
 dd=g.input('ddntp','ddNTP blocking mixture',K.MOLECULAR)
 blocked=g.product('blocked','dd-terminated pre-existing extendable end class',K.MOLECULAR,state=NickState('old extendable ends dd-blocked; no free3-primeOH at blocked class',carryover='excess ddNTP and phosphatase products'))
 g.react('block_old','PolI/ddNTP block37C40min',S.EXTENSION,((oldoh,R.TEMPLATE),(dd,R.STRUCTURAL),(pol,R.CATALYST)),(blocked,))
 sap2=g.input('sap_processing','Fresh1µl SAP added after ddNTP blocking; earlier SAP heat-inactivated',K.CATALYST)
 processed=g.product('processed_block_mix','blocked DNA plus processed excess nucleotides',K.MOLECULAR,state=NickState('old extendable ends dd-blocked',carryover='processed excess ddNTP/small-molecule products,still in tube'))
 g.react('process_excess_ddntp','SAP37C30min;heat75C10min; excess-nucleotide processing',S.CHEMICAL_CONVERSION,((blocked,R.TEMPLATE),(sap2,R.CATALYST)),(processed,))
 current=recover('blocking_cleanup',processed,'DyeEx desalting',state=NickState('old extendable ends dd-blocked'))
 nickases=g.input('nickases','Nb.BsmI andNb.BsrDI;65C1h,80C20min,slow cooling',K.CATALYST)
 nicked=g.product('nicked','new target nick3-primeOH sites with old ends blocked',K.MOLECULAR,state=bsm_nick_scene())
 g.react('create_nicks','Create target nicks after old-end blocking; no additional cleanup',S.DIGESTION,((current,R.TEMPLATE),(nickases,R.CATALYST)),(nicked,))
 split=g.input('split_condition','divide sample between NT andTdT reactions',K.CONDITION)
 nt=g.product('nt_input','NT aliquot',K.MOLECULAR,state=nicked.state)
 tdt=g.product('tdt_input','TdT aliquot',K.MOLECULAR,state=nicked.state)
 g.react('split','Split between complementary library chemistries',S.SPLIT,((nicked,R.TEMPLATE),(split,R.CONDITION)),(nt,tdt))
 ntpol=g.input('nt_pol_i','Fresh2µl DNA polymeraseI for NT after blocking cleanup',K.CATALYST)
 alpha=g.input('alpha_thio','alpha-thio-dNTP mixture;15C90min',K.MOLECULAR)
 ntproduct=g.product('nt_product','PT-containing copied DNA within original template preparation',K.MOLECULAR,state=NickState('nick-translated DNA preparation','new copied phosphorothioate backbone plus original DNA; copied span unassigned',carryover='unincorporated nucleotide/reaction products'))
 g.react('nick_translate','PolI alpha-thio-dNTP nick translation;heat75C20min',S.EXTENSION,((nt,R.TEMPLATE),(alpha,R.STRUCTURAL),(ntpol,R.CATALYST)),(ntproduct,))
 ntclean=recover('nt_cleanup',ntproduct,'DyeEx cleanup before nuclease treatment',state=NickState('nick-translated DNA','PT-containing copied tract plus original DNA'))
 exo=g.input('exoiii','ExonucleaseIII200U;37C60min',K.CATALYST)
 exoproduct=g.product('exo_product','ExoIII-treated DNA preparation',K.MOLECULAR,state=NickState('ExoIII-treated preparation','PT-containing copied tract retained as source target class',carryover='DNA digestion fragments and remaining background DNA'))
 g.react('digest_exoiii','ExoIII digest; debris remains in tube',S.DIGESTION,((ntclean,R.TEMPLATE),(exo,R.CATALYST)),(exoproduct,))
 heat=g.input('nt_heat','95C3min;ice quench',K.CONDITION)
 denatured=g.product('nt_denatured','heat-denatured ExoIII preparation',K.MOLECULAR,state=exoproduct.state)
 g.react('denature_nt','Denature before RecJf digestion',S.THERMAL_TREATMENT,((exoproduct,R.TEMPLATE),(heat,R.CONDITION)),(denatured,))
 recj=g.input('recjf','RecJf60U;37C60min; optional additional60U for complex samples;80C10min stop',K.CATALYST)
 digested=g.product('nt_digested','PT-resistant oligonucleotide class plus digestion products',K.MOLECULAR,state=NickState('nuclease-treated NT preparation','PT-containing copied oligonucleotide target class',carryover='ExoIII/RecJf digestion products and possible remaining background'))
 g.react('digest_recjf','RecJf digest; retain products until physical purification',S.DIGESTION,((denatured,R.TEMPLATE),(recj,R.CATALYST)),(digested,))
 purified=recover('nt_oligo_cleanup',digested,'Zymo Oligo Clean & Concentrator',state=NickState('recovered NT target oligonucleotide class','source PT-containing copied DNA; purity/yield unassigned'))
 tdt_heat=g.input('tdt_heat','95C3min in20µL water',K.CONDITION)
 tdt_denatured=g.product('tdt_denatured','denatured nick-converted DNA',K.MOLECULAR,state=NickState('denatured nick-converted DNA'))
 g.react('denature_tdt','Denature nick-converted DNA before tailing',S.THERMAL_TREATMENT,((tdt,R.TEMPLATE),(tdt_heat,R.CONDITION)),(tdt_denatured,))
 enzyme=g.input('tdt','Clontech TdT1µl;37C20min,70C10min stop',K.CATALYST)
 tailmix=g.input('tail_nucleotides','Source1µl DNA SMART T-Tailing Mix; nucleotide-containing molecular supply, formulation unassembled',K.MOLECULAR)
 tailed=g.product('tdt_tailed','TdT polyT-tailed DNA',K.MOLECULAR,state=tdt_tail_scene())
 g.react('tail_t','Add source polyT tail to eligible3-prime ends',S.TAILING,((tdt_denatured,R.TEMPLATE),(enzyme,R.CATALYST),(tailmix,R.STRUCTURAL)),(tailed,))
 primer=g.input('tdt_polyda_primer','Clontech DNA SMART Poly(dA) primer; Read 2 handle inferred from reads',K.OLIGO,
                state=Construct([*polyda_handle(),A_PRIMER]),inferred=True)
 primed=g.product('tdt_primed','DNA SMART Poly(dA) primer paired to the TdT tail',
                  K.MOLECULAR,state=tdt_tail_scene(primed=True))
 g.react('tdt_anneal','Anneal the DNA SMART Poly(dA) primer',S.HYBRIDIZATION,
         ((tailed,R.TEMPLATE),(primer,R.STRUCTURAL)),(primed,))
 switch_oligo=g.input('tdt_switch_oligo','DNA SMART template-switch oligonucleotide mixture',K.OLIGO,source=SMART_SOURCE)
 switcher=g.input('tdt_smartscribe','SMARTScribe reverse transcriptase',K.CATALYST,source=SMART_SOURCE)
 switch_buffer=g.input('tdt_switch_buffer','DNA SMART Buffer for copying and template switching',K.CONDITION,source=SMART_SOURCE)
 switched=g.product('tdt_switched','Selected switched duplex with partial library handles',
                    K.MOLECULAR,state=tdt_switched_scene(),inferred=True)
 g.react('tdt_switch','INFERRED — copy tailed DNA and add a handle by template switching',
         S.TEMPLATE_SWITCHING,((primed,R.TEMPLATE),(switch_oligo,R.STRUCTURAL),
                              (switcher,R.CATALYST),(switch_buffer,R.CONDITION)),
         (switched,),source=SMART_SOURCE)
 for prefix,substrate,library_state in [('nt',purified,NT_LIBRARY),('tdt',switched,TDT_LIBRARY)]:
  kit=g.input(prefix+'_kit','Clontech SMART ChIP-seq kit; historical revision unassigned',K.CONDITION)
  fwd_state=ht_primer('Forward PCR Primer HT', P5, TRUSEQ_READ1, feature('nick.'+prefix+'.primer_i5','sample_index','unknown'))
  rev_state=ht_primer('Reverse PCR Primer HT', P7, TRUSEQ_READ2, feature('nick.'+prefix+'.primer_i7','sample_index','unknown'))
  oligo_scene=Scene()
  oligo_scene.strand('forward',list(fwd_state),label='INFERRED TruSeq HT i5 primer family (kit FAQ)')
  oligo_scene.strand('reverse',list(rev_state),label='INFERRED TruSeq HT i7 primer family (kit FAQ)')
  kit_oligos=g.input(prefix+'_kit_oligos','SMART ChIP-seq Forward and Reverse PCR Primer HT families; selected index pair not reported',K.OLIGO,state=oligo_scene,inferred=True)
  kit_nt=g.input(prefix+'_kit_nucleotides','Aggregate source kit nucleotide-containing molecular supplies; formulation/packaging/stock count unassigned',K.MOLECULAR)
  kit_enzyme=g.input(prefix+'_kit_catalysts','SeqAmp PCR polymerase from the named kit; actual dose unassigned',K.CATALYST)
  lib=g.product(prefix+'_kit_product',prefix+' indexed kit PCR library',K.MOLECULAR,
                state=library_state,inferred=True,source=SMART_END_SOURCE)
  forward = g.product(prefix+'_pcr_forward', 'Forward PCR Primer HT (TruSeq HT i5 family, inferred)', K.OLIGO,
                      state=fwd_state, inferred=True)
  reverse = g.product(prefix+'_pcr_reverse', 'Reverse PCR Primer HT (TruSeq HT i7 family, inferred)', K.OLIGO,
                      state=rev_state, inferred=True)
  inventory = [forward, reverse]
  if prefix == 'nt':
   earlier_oligos = g.product('nt_upstream_oligos', 'DNA SMART reference poly(dA) priming oligo', K.OLIGO,
                              state=Construct([*polyda_handle(),A_PRIMER]), inferred=True)
   inventory.append(earlier_oligos)
  g.react(prefix+'_pcr_oligo_inventory', 'Identify the amplification primer roles in the kit supply',
          S.GENERIC, ((kit_oligos, R.TEMPLATE),), tuple(inventory), changes_molecule=False)
  if prefix == 'nt':
   nt_guide = "Clontech DNA SMART ChIP-Seq Kit 030316 §§V.C–D, conditional NT library reference"
   tailing_enzyme = g.input('nt_reference_tdt', 'Terminal transferase for reference poly(dT) addition',
                            K.CATALYST, source=nt_guide, inferred=True)
   tailing_mix = g.input('nt_reference_tailing_mix', 'DNA SMART T-Tailing nucleotide mix',
                         K.MOLECULAR, source=nt_guide, inferred=True)
   tailed_nt = g.product('nt_reference_tailed', 'Guide-reference NT-derived T-tailed DNA',
                         K.MOLECULAR, inferred=True, state=molecule('NT reference recipient', (
                             role('Recovered NT DNA interval; terminal structure open'),
                             role('Guide-reference 3′ poly(dT); length and native presence unassigned'),
                         )))
   g.react('nt_reference_tail', 'INFERRED — tail the compatible recovered DNA in the SMART guide reference',
           S.TAILING, ((substrate, R.TEMPLATE), (kit, R.CONDITION),
                       (tailing_enzyme, R.CATALYST), (tailing_mix, R.STRUCTURAL)),
           (tailed_nt,), source=nt_guide)
   primed = g.product('nt_primed_template', 'INFERRED NT material primed for kit copying',
                      K.MOLECULAR, inferred=True, state=tailed_nt.state)
   g.react('nt_reference_anneal', 'INFERRED — anneal the guide-reference poly(dA) primer',
           S.HYBRIDIZATION, ((tailed_nt, R.TEMPLATE), (earlier_oligos, R.STRUCTURAL)),
           (primed,), source=nt_guide,
           reason='The guide places poly(dA) annealing after tailing. Native NT recipient end chemistry, '
                  'the primer occupancy and the length of any selected tail remain unassigned.')
   g.declare_reviewed_scope((tailing_enzyme.id, tailing_mix.id, 'nt_reference_tail',
                             'nt_reference_anneal'), nt_guide)
   prepared = g.product('nt_pcr_template', 'INFERRED NT kit copy with partial library handles',
                        K.MOLECULAR, inferred=True, state=molecule('NT switched precursor', (
                            role('Guide-reference switched DNA with two partial handles; sequence and assembly open'),)))
   nt_switch_oligo = g.input('nt_switch_oligo', 'DNA SMART template-switch oligonucleotide mixture for NT',
                             K.OLIGO, source=SMART_SOURCE)
   nt_switcher = g.input('nt_smartscribe', 'SMARTScribe for the NT preparation', K.CATALYST, source=SMART_SOURCE)
   nt_switch_buffer = g.input('nt_switch_buffer', 'DNA SMART Buffer for the NT preparation',
                              K.CONDITION, source=SMART_SOURCE)
   g.react('nt_switch', 'INFERRED — copy and template switch the primed NT material',
           S.TEMPLATE_SWITCHING, ((primed, R.TEMPLATE), (nt_switch_oligo, R.STRUCTURAL),
                                  (nt_switcher, R.CATALYST), (nt_switch_buffer, R.CONDITION)),
           (prepared,), source=SMART_SOURCE)
   g.declare_reviewed_scope(('nt_switch', nt_switch_oligo.id, nt_switcher.id, nt_switch_buffer.id), SMART_SOURCE)
   substrate = prepared
  g.react(prefix+'_kit_library', 'Amplify the '+prefix.upper()+'-derived library for 12 PCR cycles',
          S.PCR, ((substrate,R.TEMPLATE),(kit,R.CONDITION),(forward,R.STRUCTURAL),
                  (reverse,R.STRUCTURAL),(kit_nt,R.STRUCTURAL),(kit_enzyme,R.CATALYST)),(lib,),
          source=SMART_END_SOURCE,geometry=PCRGeometry.unavailable(
              substrate.state, reason='The defining Methods specify the final 12-cycle PCR. INFERRED — '
                                      'TruSeq HT Forward and Reverse primers extend the Read 1 and Read 2 '
                                      'handles; the Read 2-side contact forms only on the copied strand, '
                                      'and the selected index pair is not reported.'))
  control_label = ('NT control PCR library; water replaced DNA polymerase I in nick translation'
                   if prefix == 'nt' else 'Matched TdT control PCR library; upstream preparation open')
  control=g.input(prefix+'_matched_control',control_label,K.LIBRARY)
  pooled=g.product(prefix+'_positive_control_pool','Representative positive library in its matched-control pool',K.MOLECULAR,state=library_state)
  g.react(prefix+'_control_pool','Combine positive PCR product with its corresponding negative control',S.POOL,((lib,R.TEMPLATE),(control,R.TEMPLATE)),(pooled,))
  selected=recover(prefix+'_final_cleanup',pooled,'AMPure source size selection after matched-control pooling',kind=K.LIBRARY)
  selected=select(prefix+'_loading',selected,'Selected source sequencing contribution; loading volume/concentration unassembled')
  deposited = 'SRR10203780' if prefix == 'nt' else 'SRR10203782'
  read_two = ('Opposite mate; NT coverage uses Read 1' if prefix == 'nt' else
              'Read from the tail side toward the insert; use its mapped 5′ end for TdT coverage')
  acquisition_source='Cao et al. 2020, cellular library Methods, PMC7337925 JATS lines 145 and 149'
  platform=g.input(prefix+'_nextseq','Illumina NextSeq 500',K.CONDITION,source=acquisition_source)
  loaded=g.product(prefix+'_loaded','Selected branch library presented for paired-end acquisition',
                   K.LIBRARY,state=selected.state)
  g.react(prefix+'_present_library','Present the selected branch library for paired-end sequencing',
          S.GENERIC,((selected,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
          changes_molecule=False,source=acquisition_source)
  g.declare_reviewed_scope((platform.id,prefix+'_present_library',loaded.id),acquisition_source)
  g.sequence(loaded, SequencingPlan(
      library=library_state, primers=(READ_ONE,), limitation=SEQUENCING_LIMIT,
      read_lengths={'Read 1': 75}, acquired_roles=('Read 1',),
      read_uses={'Read 1': 'include' if prefix == 'nt' else 'not_used'},
      unplaced_reads=(sp.read_spec('Read 2', 75, read_two,
                                  'include' if prefix == 'tdt' else 'not_used'),),
      unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
      deposited_reads=(DepositedReadLayout(deposited, (('Read 1', 40), ('Read 2', 40)),
                                           'https://www.ebi.ac.uk/ena/browser/view/'+deposited),)))
 g.declare_reviewed_scope(ADDITIONAL_REVIEWED_SCOPE+tuple(digest_scope)+('dna','sap','old_oh','dephosphorylate_old','pol_i','ddntp','blocked','block_old','processed_block_mix','process_excess_ddntp','blocking_cleanup_condition','blocking_cleanup_dna','blocking_cleanup_waste','blocking_cleanup','nickases','nicked','create_nicks','split_condition','nt_input','tdt_input','split','alpha_thio','nt_product','nick_translate','nt_cleanup_condition','nt_cleanup_dna','nt_cleanup_waste','nt_cleanup','exoiii','exo_product','digest_exoiii','nt_heat','nt_denatured','denature_nt','recjf','nt_digested','digest_recjf','nt_oligo_cleanup_condition','nt_oligo_cleanup_dna','nt_oligo_cleanup_waste','nt_oligo_cleanup','tdt_heat','tdt_denatured','denature_tdt','tdt','tdt_tailed','tail_t','tdt_polyda_primer','tdt_anneal','nt_kit','nt_kit_oligos','nt_kit_product','nt_kit_library','nt_final_cleanup_condition','nt_final_cleanup_dna','nt_final_cleanup_waste','nt_final_cleanup','tdt_kit','tdt_kit_oligos','tdt_kit_product','tdt_kit_library','tdt_final_cleanup_condition','tdt_final_cleanup_dna','tdt_final_cleanup_waste','tdt_final_cleanup'),g.authority)
 return g.require_publishable()

ADDITIONAL_REVIEWED_SCOPE=('blocking_selection_selected','blocking_selection_remaining','blocking_selection','sap_processing','nt_pol_i','tail_nucleotides','nt_kit_nucleotides','nt_kit_catalysts','tdt_kit_nucleotides','tdt_kit_catalysts','nt_matched_control','nt_positive_control_pool','nt_control_pool','tdt_matched_control','tdt_positive_control_pool','tdt_control_pool','nt_loading_selected','nt_loading_remaining','nt_loading','tdt_loading_selected','tdt_loading_remaining','tdt_loading','tdt_switch_oligo','tdt_smartscribe','tdt_switch_buffer','tdt_switch','tdt_pcr_oligo_inventory','nt_pcr_oligo_inventory')

def nick_class(kind):
 sc=Scene()
 if kind=='nicked':return bsm_nick_scene().rows()
 if kind=='translated':
  # Separate fragments on one nicked strand, placed against one intact opposite
  # strand. No covalent strand is invented across the target nick.
  left=role('upstream genomic DNA',inferred=True)
  copied=role('new PT-containing DNA',inferred=True)
  right=role('downstream genomic DNA',inferred=True)
  reference=[left,copied,right]
  opposite=complement_segments(reference)
  sc.strand('opposite',opposite,rev=True,mod3='old dd-block',label='Intact opposite strand class')
  extending=[left,copied]
  sc.anneal('upstream',extending,to='opposite',pair=(left.name,left.name+"'"),
            unpaired=tuple(x.name for x in extending),mod3='OH',above=True,label='INFERRED nick 3′OH side')
  sc.anneal('downstream',[right],to='opposite',pair=(right.name,right.name+"'"),
            unpaired=(right.name,),mod5='P',mod3='old dd-block',above=True,label='INFERRED nick 5′P side')
  sc.note('opposite','Two rows above are the two fragments of the same nicked strand. Old-end blocks and newly created nick ends are distinct. Unknown genomic coordinates and conversion/background remain unassembled.')
  if kind=='translated':sc.note('upstream','PolI extends the nick-derived 3′ end using α-thio-dNTPs while nick translation processes downstream DNA. New copied DNA carries the PT-protected backbone class; copied extent is unassigned.')
  return sc.rows()
 if kind in {'nt_digest','nt_purified'}:
  sc.strand('pt',[role('PT-protected copied oligonucleotide',inferred=True)],label='INFERRED NT target class')
  if kind=='nt_digest':sc.strand('debris',[role('genomic digestion fragments / remaining background',inferred=True)],label='Copresent DNA classes')
  return sc.rows()
 if kind=='tailed':return tdt_tail_scene().rows()
 if kind=='primed':return tdt_tail_scene(primed=True).rows()
 if kind=='switched':return tdt_switched_scene().rows()
 if kind=='denatured':
  parts=[role('nick-derived genomic strand',inferred=True)]
  sc.strand('target',parts,mod3='OH',label='INFERRED TdT substrate')
  sc.strand('other',[role('other denatured / old-end-blocked DNA strands',inferred=True)],label='Other DNA still copresent')
  return sc.rows()
 if kind in {'nt_library','tdt_library'}:
  branch='NT'if kind=='nt_library'else'TdT'
  sc.strand('library',[role('historical SMART ChIP library end',inferred=True),
      role(branch+' genome-derived interval',inferred=True),
      role('source sample index; coordinates and body unassembled',inferred=True,
           molecular_feature=feature('nick_'+branch.lower()+'_sample_index','sample_index','unknown')),
      role('other historical library end',inferred=True)],label='INFERRED '+branch+' library class')
  return sc.rows()
 mod='dd-blocked class'if kind=='blocked'else'old end class unassigned'
 parts=[role('genomic DNA fragment',inferred=True)];other=complement_segments(parts)
 sc.strand('top',parts,mod3=mod,label='INFERRED source DNA class')
 sc.anneal('other',other,to='top',pair=(other[0].name,parts[0].name),unpaired=(other[0].name,),mod3=mod,label='DNA complement class')
 return sc.rows()


def molecular_walkthroughs():
 def start(title,kind):return Workflow(MolecularState(title,tuple(nick_class(kind))),track_graph=False)
 def step(w,title,kind,note):w.react(title,nick_class(kind),name=title,note=note)
 shared=start('Genomic DNA before old-end blocking','input')
 step(shared,'1 · Fragment in three separate restriction reactions, then purify and pool','input',
      'E.coli DH10B DNA, 1 µg per reaction: NciI; HindIII+XhoI; or SalI+XbaI+NdeI, each with RNaseA. Purify each separately before mixing. Select 1 µg pooled DNA for blocking. These are three actual preparations, not one mixed-enzyme tube; native/background ends remain possible.')
 step(shared,'2 · Remove old 3′ phosphates and block old extendable ends with ddNTPs','blocked',
      'SAP 1 µl, 37°C 30 min then 70°C 10 min. Add 2 µl ddNTPs (2.5 mM each) and PolI 1 µl / 10 U, 37°C 40 min. dd incorporation removes the normal extendable 3′OH in the blocked class. Add fresh SAP for excess-nucleotide processing, 37°C 30 min / 75°C 10 min, then DyeEx-desalt. Background and incomplete conversion are not asserted absent.')
 step(shared,'3 · INFERRED — create new target nicks, then split into complementary branches','nicked',
      'Nickase-validation route: Nb.BsmI and Nb.BsrDI, 10 U each, 50 µl, 65°C 1 h; 80°C 20 min and cool at 0.1°C/s. Newly created nick-derived ends differ from the old dd-blocked ends. No additional purification precedes the split. The published vendor motif and the Nb.BsmI bottom-strand nick are shown as a regional substrate class, without assigning a genomic coordinate. Iodine/PT and EndoIV/AP front ends are separate applications.')
 nt=start('One nicked-DNA aliquot: positive nick-translation branch','nicked')
 step(nt,'4NT · PolI nick translation creates a PT-protected copied tract','translated',
      '50 µl: fresh PolI 2 µl and α-thio-dNTPs 2 µl (2.5 mM each), 15°C 90 min then 75°C 20 min. DyeEx-clean before nuclease treatment. The paper describes a 100–200-nt PT-oligo target class; no individual copied extent is imposed. Original template DNA remains copresent until digestion. The source NT negative reaction substitutes water for PolI, but its full separate production is not reconstructed by this positive-branch drawing.')
 step(nt,'5NT · ExoIII, then denaturation and RecJf digest background DNA','nt_digest',
      'ExoIII 200 U, 37°C 60 min; denature 95°C 3 min and ice-quench; RecJf 60 U, 37°C 60 min (an extra 60 U is source-qualified for some complex samples), then 80°C 10 min. ExoIII acts 3′→5′ and RecJf 5′→3′. The PT-protected copied class resists the intended digestion; DNA fragments and possible background are not physically removed by enzyme action alone.')
 step(nt,'6NT · Recover protected oligos','nt_purified',
      'Zymo Oligo Clean & Concentrator recovers the PT-containing oligo preparation from the nuclease-treated mixture.')
 step(nt,'7NT · Prepare the indexed NT library with the SMART ChIP-seq kit','nt_library',
      'The paper delegates template preparation to the historical kit and reports 12 final PCR cycles. The intervening substrate preparation, exact kit primers and complete products remain unassembled.')
 step(nt,'8NT · Pool with the matched control, then size-select and sequence','nt_library',
      'Combine each positive PCR product with its corresponding negative-control product, then size-select with AMPure. Load the selected contribution on NextSeq 500 for paired-end 75-base sequencing. NT and TdT read evidence is combined computationally. The first three Read 1 bases are trimmed.')
 tdt=start('Other nicked-DNA aliquot: positive TdT branch','nicked')
 step(tdt,'4T · Denature before terminal transferase tailing','denatured',
      'Source nick-converted DNA 100 ng, 95°C 3 min in 20 µl water. Nick-derived genomic strand fragments become accessible as single strands; the old-end-blocked and other denatured DNA classes remain copresent. Denaturation does not create a new genomic sequence or remove the old end blocks.')
 step(tdt,'5T · Add poly(dT) to the eligible nick-derived 3′ end','tailed',
      '30 µl: 3 µl DNA SMART buffer, 1 µl TdT and 1 µl DNA SMART T-Tailing Mix; 37°C 20 min, then 70°C 10 min. The source names polyT tailing, but exact tail length and full nucleotide-mix formulation remain unassigned. The tail is a priming handle, not a deduplication UMI or sample index.')
 step(tdt,'6T · Anneal DNA SMART Poly(dA) primer','primed',
      'Clontech DNA SMART ChIP-Seq kit manual 030316, Section V.D, specifies the primer class. The A/T display is restricted to their known pairing pattern.')
 step(tdt,'7T · INFERRED — copy the genomic DNA and switch to the kit oligo','switched',
      'SMARTScribe uses the poly(dA) primer to copy the tailed DNA. The kit template-switch oligo provides a second handle. The shown duplex keeps the known A:T window; switch-site bases and handle orders remain unassigned.')
 step(tdt,'8T · Indexed PCR and sequencing','tdt_library',
      'Amplify the switched duplex for 12 cycles. Combine each positive PCR product with its corresponding negative-control PCR product, AMPure-size-select and sequence on NextSeq 500, paired-end 75 bases. Exact primer landing remains open.')
 return shared,nt,tdt


def library_rows(plan):
 parts = tuple(plan.library)
 return Scene.duplex(parts, label=plan.library.name,
                     unpaired=tuple(part.name+"'" for part in parts if part.is_role_token())).rows()


def retained_routes(graph, nt_rows, tdt_rows):
 nt_input = graph.materials['nt_input']
 nt = Workflow(MolecularState('Nicked DNA with old ends blocked',
                              tuple(nt_input.state.rows())), track_graph=False)
 nt.react('Copy nick-adjacent DNA into a protected tract',
          graph.materials['nt_product'].state.rows(),
          name='Phosphorothioate-bearing copy in the nick-translation mixture',
          note='The mapped 5′ boundary derives from the start of this copy.')
 nt.react('Select the resistant copy of the nick-adjacent DNA',
          graph.materials['nt_oligo_cleanup_dna'].state.rows(),
          name='Recovered phosphorothioate-bearing oligonucleotide class',
          note='Digestion removes susceptible DNA to enrich the protected copied tract.')
 nt.react('INFERRED — attach partial handles through tail priming and template switching',
          graph.materials['nt_pcr_template'].state.rows(),
          name='SMART-prepared NT copy before PCR',
          note='The Clontech guide describes poly(T) addition, priming, copying and switching. The native NT tail and handle junctions remain open.')
 nt.react('Add the indexed sequencing ends by PCR', nt_rows,
          name='Representative NT amplicon',
          note='The forward HT primer supplies the i5 side and the reverse HT primer supplies the i7 side. The P5 and P7 ends are inferred.')
 nt.react('Pool with the matched control and recover the NT library for sequencing', nt_rows,
          name='Representative positive NT library in the size-selected pool',
          note='The NT control replaces polymerase I with water. AMPure selects the pooled PCR material before loading.')
 tdt_input = graph.materials['tdt_denatured']
 tdt = Workflow(MolecularState('Denatured DNA from the separate nicked aliquot',
                               tuple(tdt_input.state.rows())), track_graph=False)
 tdt.react('Mark the nick-side 3′ end with poly(T)',
           graph.materials['tdt_tailed'].state.rows(),
           name='DNA with a nick-side poly(T) tail',
           note='The boundary next to the tail marks the site used in the tailing analysis.')
 tdt.react('INFERRED — copy the strand primed on its poly(T) tail and add a second handle',
           graph.materials['tdt_switched'].state.rows(),
           name='Inferred switched DNA with partial library handles',
           note='The tail is on the other nick-side class, complementary to the NT evidence.')
 tdt.react('Add the indexed sequencing ends by PCR', tdt_rows,
           name='Representative TdT amplicon',
           note='The i5 end lies on the switch side. The i7 end lies on the poly(T) side used for Read 2.')
 tdt.react('Pool with the matched control and recover the TdT library for sequencing', tdt_rows,
           name='Representative positive TdT library in the size-selected pool',
           note='AMPure selects the pooled PCR material. The PCR-installed ends stay with the retained molecules.')
 return [
     '<h3>Nick translation</h3>', workflow_panel(nt, cls='long'),
     '<h3>Poly(T) tailing</h3>', workflow_panel(tdt, cls='long'),
 ]


def render_page():
 graph = protocol_graph().require_publishable()
 nt_rows = library_rows(graph.sequencing['nt_loaded'])
 tdt_rows = library_rows(graph.sequencing['tdt_loaded'])
 return assemble_page(graph, (
     head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>Nick-seq</h1>',
     '<p>Map DNA nicks in a laboratory DH10B validation sample with two complementary '
     'library readouts. <a href="https://doi.org/10.1093/nar/gkaa473">Cao et al. (2020)</a>.</p>',
     '<h2>Retained molecular routes</h2>',
     '<p>The branches start with separate aliquots of the nicked DNA. Each prepared '
     'library is pooled with its own matched negative control before sequencing.</p>',
     *retained_routes(graph, nt_rows, tdt_rows),
     '<details><summary>Full nick-validation preparation and library workup</summary>',
     WorkflowSection('Complete molecular preparation'),
     '</details>',
     '<details><summary>Supporting nick-end and library diagrams</summary>',
     *(workflow_panel(w, caption=caption, reference=True) for w, caption in zip(
         molecular_walkthroughs(), ('Shared DNA preparation and new-nick creation',
                                    'NT: protect newly copied DNA, then digest background',
                                    'TdT: make a tail on the complementary nick-side class'))),
     info(SOURCE), info(CAVEAT),
     AnnotationSlot.INTRO,
     AnnotationSlot.BEFORE_WORKFLOW,
     AnnotationSlot.AFTER_WORKFLOW,
     '</details>',
     '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
     '<p><strong>Read 1</strong> maps the start of the protected copy in the NT library '
     'after trimming three switch-derived bases. <strong>Read 2</strong> enters the TdT '
     'library from the poly(T) side and maps the complementary nick-side boundary. '
     'Adjacent genomic T bases can complicate the tail-based calls.</p>',
     info(SEQUENCING_LIMIT),
     SequencingReadout('nt_loaded', caption='Nick translation · inferred ends and Read 1 contact').render_library(graph),
     SequencingReadout('tdt_loaded', caption='Poly(T) tailing · inferred ends and Read 1 contact').render_library(graph),
     AnnotationSlot.SEQUENCING,
     '</section>',
     '<p class="research-notes"><a href="'+NOTES+'">Research notes</a></p></main>',
 ), collapse_detail_views=True)


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();render_page()
 ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
 c('fresh SAP processing contribution','sap_processing' in ports('process_excess_ddntp'),True)
 c('old SAP not re-added','sap' in ports('process_excess_ddntp'),False)
 c('fresh NT polymerase after cleanup','nt_pol_i' in ports('nick_translate'),True)
 c('blocking enzyme not reused after cleanup','pol_i' in ports('nick_translate'),False)
 c('tailing molecular nucleotide supply','tail_nucleotides' in ports('tail_t'),True)
 c('TdT PCR consumes the switched duplex',ports('tdt_kit_library')[0],'tdt_switched')
 for prefix in ('nt','tdt'):
  c(prefix+' actual matched-control pooling',prefix+'_matched_control' in ports(prefix+'_control_pool'),True)
  c(prefix+' kit nucleotide contribution',prefix+'_kit_nucleotides' in ports(prefix+'_kit_library'),True)
  c(prefix+' loading remainder terminal',g.terminals[prefix+'_loading_remaining'].disposition is Disposition.UNRESOLVED,True)
  plan = g.sequencing[prefix+'_loaded']
  c(prefix+' PCR and loading retain the same library',g.materials[prefix+'_kit_product'].state is plan.library and
    g.materials[prefix+'_loaded'].state is plan.library,True)
  c(prefix+' Read 1 contact enters the switch-derived bases',
    sp.locate(plan.library, READ_ONE).reads_from, 'three template-switch-derived bases')
 c('pooling consumes the three separately cleaned digests',ports('pool_digests'),
   ('ncii_cleanup_dna','hindiii_xhoi_cleanup_dna','sali_xbai_ndei_cleanup_dna'))
 c('no publication gate problems',g.publication_problems(),[])
 source=Source(sources_root()/HERE.parent.name/'nar_gkaa473_PMC7337925.xml.txt','Published source Methods136–150')
 if have(c,source,label='Nick-seq published source'):
  text=' '.join(source.path.read_text().split())
  c('source separate restriction array','each of three separate digestions' in text,True)
  c('source fresh NT polymerase dose','2 μl of DNA polymerase I' in text,True)
  c('source actual control pool','combined with its corresponding negative control' in text,True)
 c.report()
