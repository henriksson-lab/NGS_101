"""Published SIMPLE-seq physical preparation with locally scoped molecular interfaces.

Occupied genomic strands and study-wide barcode inventories are unassembled. No
unread predecessor recipe or authors' later bench variant supplies hidden defaults.
"""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp, feature
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina,nextera
AUTHORITY='Bai et al., published Nature Biotechnology DOI10.1038/s41587-024-02148-9, Methods2582–2663/2671–2820; original SupplementaryTable1_1 rows3–12. Main governs; authors bench/GEO alternatives not merged.'
LINKER1='CTCGAATGCCTCAAGCACGTGGAT'
LINKER2='GGTCTGAGTTCGCACCGAAACATCGGCCAC'
BLOCK1='ATCCACGTGCTTGAGAGGCCAGAGCATTCG'
BLOCK2='GTGGCCGATGTTTCGGTGCGAACTCAGACC'
ME=nextera.ME
BARCODED='GCATTCGAGACGCA'+ME
BRIDGE_TOP=revcomp(nextera.ADAPTOR_S5+'CTGACG')
BRIDGE_FIXED=ME+'CTGACG'
INDICATOR=nextera.ADAPTOR_S5+'CTGACG'
UNIVERSAL=illumina.P5+nextera.S5
INDEX_LEFT=illumina.P7
INDEX_RIGHT=illumina.TRUSEQ_READ2[:-1]
RAW_ORDERINGS={
 'Linker-R01':LINKER1,'Linker-R02':LINKER2,'Blocker-R01':BLOCK1,'Blocker-R02':BLOCK2,
 'pMENTs':'5Phos/CTGTCTCTTATACACATCT/ddC/',
 'Bridge Adaptor-bottom':'AGATGTGTATAAGAGACAGCTGACGNNNNNN/-NH2',
 'Bridge Adaptor-top':'5Phos/CGTCAGCTGTCTCTTATACACATCTGACGCTGCCGACGA',
 'P7-indicator primer':'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG/caC/TGA/caC/G',
 'P7 index primer':'CAAGCAGAAGACGGCATACGAGAT[6nt i7 index]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC',
 'N5 Universal primer':UNIVERSAL,
}
def single(seq,label,mod5='',mod3=''):
 sc=Scene();sc.strand(label,[Segment(label,seq)],mod5=mod5,mod3=mod3);return sc

def transposon():
 sc=Scene();sc.strand('barcoded DNA',[Segment('ligation overhang','GCATTCGAG'),Segment('sample barcode','ACGCA',feature=feature('simple.tn5','cell_barcode','fixed',group='simple.cell',part='tn5_component',note='Representative source DNA01; one component of joint cell identity, not unique per-cell or sample i7')),Segment('ME',ME)],mod5='P')
 sc.anneal('pMENTs',[Segment('ME reverse',revcomp(ME)),Segment('additional terminal ddC','C')],to='barcoded DNA',pair=('ME reverse','ME'),unpaired=('additional terminal ddC',),mod5='P',mod3='ddC')
 return sc


def tagged_dna01():
 sc=Scene()
 parts=[replace(part,inferred=True) for part in transposon().strands['barcoded DNA'].segs]
 sc.strand('tagged DNA01', [*parts, Segment('genomic DNA', '[genomic DNA]', placeholder=True)],
           mod5='P', label='INFERRED selected strand with transferred DNA01')
 sc.junction('tagged DNA01', 'ME', 'genomic DNA')
 return sc


def barcode01_parts(round1):
 if round1:
  return [
   Segment('R01 upstream linker site','GTGCGAACTCAGACC'),
   Segment('R01 barcode','AAACCGG',feature=feature('simple.r01','cell_barcode','fixed',
                                                 group='simple.cell',part='r01_component')),
   Segment('R01 downstream linker site','ATCCACGTGCTTGAG'),
  ]
 return [
  Segment('R02 fixed arm','CAGACGTGTGCTCTTCCGATCT'),
  Segment('R02 UMI','NNNNNNNNNN',placeholder=True,feature=feature('simple.umi','umi','random')),
  Segment('R02 barcode','AAACCGG',feature=feature('simple.r02','cell_barcode','fixed',
                                                group='simple.cell',part='r02_component')),
  Segment('R02 downstream linker site','GTGGCCGATGTTTCG'),
 ]


def barcode_ligation(round1, acceptor_state):
 linker_seq = LINKER1 if round1 else LINKER2
 donor = barcode01_parts(round1)
 acceptor = list(next(iter(acceptor_state.strands.values())).segs)
 suffix, prefix = donor[-1], acceptor[0]
 if revcomp(linker_seq) != suffix.top + prefix.top:
  raise ValueError('The SIMPLE-seq linker must pair with both adjoining barcode ends')
 ready = Scene()
 ready.strand('linker', [Segment('acceptor complement',revcomp(prefix.top)),
                        Segment('donor complement',revcomp(suffix.top))])
 ready.anneal('incoming barcode', donor, to='linker', pair=(suffix.name,'donor complement'),
              above=True, mod3='OH',mod5='P' if round1 else '')
 ready.anneal('acceptor DNA',acceptor,to='linker',pair=(prefix.name,'acceptor complement'),
              above=True,mod5='P')
 ready.ligation_end('incoming barcode',suffix.name,kind='splinted',polarity='3-prime')
 ready.ligation_end('acceptor DNA',prefix.name,kind='splinted',polarity='5-prime',owner='substrate')
 joined = Scene()
 joined.strand('tagged DNA',[replace(part,inferred=True) for part in (*donor,*acceptor)],
               mod5='P' if round1 else '',
               label='INFERRED selected covalent barcode product')
 joined.junction('tagged DNA',suffix.name,prefix.name)
 return AdapterLigationGeometry.known(
  'splinted',ready,
  statement='The selected Table 1 orders place the incoming barcode 3′ OH beside the '
            'acceptor 5′ phosphate. The complementary linker is a separate strand.'), joined


def bridge(genomic_parts=()):
 sc=Scene();sc.strand('bridge top',[Segment('paired core',BRIDGE_TOP[:25]),Segment('PCR tail',BRIDGE_TOP[25:])],mod5='P')
 sc.anneal('bridge bottom',[Segment('paired core reverse',BRIDGE_FIXED),Segment('random capture overhang','NNNNNN',placeholder=True)],to='bridge top',pair=('paired core reverse','paired core'),mod3='NH2')
 sc.ligation_end('bridge top','paired core',kind='splinted',polarity='5-prime',owner='adapter')
 if genomic_parts:
  suffix = genomic_parts[-1].name
  sc.anneal('genomic strand',genomic_parts,to='bridge bottom',
            pair=(suffix,'random capture overhang'),above=True,mod3='OH',
            label='INFERRED selected genomic 3′ end')
  sc.ligation_end('genomic strand',suffix,kind='splinted',polarity='3-prime',owner='substrate')
 return sc

def bridge_ligation(barcoded):
 genomic_parts = barcoded.strands['tagged DNA'].segs
 terminal = Segment('six terminal genomic bases','XXXXXX',placeholder=True,inferred=True)
 genomic_parts = (*genomic_parts, terminal)
 ready = bridge(genomic_parts)
 geometry = AdapterLigationGeometry.known(
  'splinted',ready,
  statement='The selected compatible genomic 3′ OH meets the bridge-top 5′ phosphate. '
            'Each molecule\'s six terminal genomic bases pair with the random N6 splint window.')
 joined = Scene()
 bridge_top = ready.strands['bridge top'].segs
 joined.strand('joined DNA', [replace(part,inferred=True) for part in (*genomic_parts,*bridge_top)],
               label='INFERRED selected strand with covalent bridge top')
 joined.junction('joined DNA',terminal.name,bridge_top[0].name)
 return geometry, joined

def indicator():
 sc=Scene();sc.strand('indicator',[Segment('common handle',INDICATOR[:-6]),Segment('indicator1','C'),Segment('intervening','TGA'),Segment('indicator2','C'),Segment('terminal','G')]);return sc

def indicator_copy(bridged):
 # Use the bridge on the selected genomic strand rather than a free oligo.
 parent = list(bridged.strands['joined DNA'].segs)
 bridge_start = len(parent) - 2
 bridge_top = ''.join(part.top for part in parent[bridge_start:])
 probe = list(indicator().strands['indicator'].segs)
 handle = probe[0]
 bridge_parts = [
  Segment('bridge paired to indicator tip', bridge_top[:-len(handle.top)], inferred=True),
  Segment('bridge paired to indicator handle', bridge_top[-len(handle.top):], inferred=True),
 ]
 parent = [*parent[:bridge_start], *bridge_parts]
 geometry = PrimerExtension(
  Construct(parent, name='Selected bridge-ligated genomic parent'),
  Construct(probe, name='Published P7-indicator primer'),
  len(INDICATOR),
  'The complete indicator primer matches the covalent bridge top in Supplementary Table 1.',
 )
 copy = geometry.product('Indicator-initiated complement')
 sc = Scene()
 sc.strand('parent', parent, label='INFERRED — original bridge-ligated DNA')
 sc.anneal('copy', [replace(part, inferred=True) for part in copy],
           to='parent', pair=(handle.name, bridge_parts[1].name),
           unpaired=tuple(part.name for part in copy if part.is_role_token()),
           label='INFERRED — indicator-initiated copy')
 sc.mark('copy', 'indicator1', 'Original primer 5caC')
 sc.mark('copy', 'indicator2', 'Original primer 5caC')
 sc.note('copy', 'Unknown genomic bases stay symbolic. The two 5caC bases came from the primer.')
 return sc


def index_primer():
 sc=Scene();sc.strand('P7 index primer',[Segment('P7',INDEX_LEFT),Segment('source6nt index','[i7]',placeholder=True,length_bp=6,feature=feature('simple.i7','sample_index','unknown',note='Six-base i7 window; Supplementary Table 1 prints the primer as [6nt i7 index] without per-library values')),Segment('primer right',INDEX_RIGHT)]);return sc

class B:
 def __init__(self):
  self.g=ProtocolGraph('SIMPLE-seq — published nuclei preparation',authority=AUTHORITY,representation='published_instance');self.x=self.g.input('cells','Source cells, with native genomic5mC/5hmC; no chosen genomic sequence',K.BIOLOGICAL,primary=True)
 def stock(self,k,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(k,label,kind,**kw),role)
 def cond(self,k,label):return self.stock(k,label,K.CONDITION,R.CONDITION)
 def op(self,k,label,kind=S.MAGIC,ins=(),product=None,chemical=None,state=None,**kw):
  y=self.g.product(k+'_product',product or 'Actual source preparation; whole occupied strands, recovery, specificity and conversion fractions unassembled',K.MOLECULAR,chemical_state=chemical,state=state)
  if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; full occupied molecules/intermediates and quantitative products unassembled, not absence evidence.')
  if kind==S.GENERIC:kw['changes_molecule']=False
  if kind in {S.CROSS_LINKING,S.CHEMICAL_CONVERSION} and not any(r==R.CONDITION for _,r in ins):
   ins=tuple(ins)+(self.cond(k+'_conditions',label),)
  self.g.react(k,label,kind,((self.x,R.TEMPLATE),)+tuple(ins),(y,),**kw);self.x=y;return y
 def clean(self,k,label,*,action=None):
  y=self.g.product(k+'_kept','Retained source fraction; molecular purity/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(k+'_removed','Actual excluded workup fraction',K.WASTE)
  self.g.react(k,action or label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(k+'_conditions',label)),(y,w));self.g.discard(w,'Physical removed source workup, no ideal separation.');self.x=y
 def select(self,k,label,*,action=None):
  y=self.g.product(k+'_selected',label,K.MOLECULAR,state=self.x.state);rest=self.g.product(k+'_remainder','Actual untransferred source stock; later fate unassigned',K.MOLECULAR)
  self.g.react(k,action or label,S.SPLIT,((self.x,R.TEMPLATE),),(y,rest));self.g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred source stock retained.'));self.x=y

def barcode_supplies(g,key,label):
 stock=g.input(key+'_supplies',label+'; aggregate actual supplies, stockcount/packaging unassigned',K.MOLECULAR)
 selected = Scene()
 selected.strand('selected barcode',barcode01_parts(key=='ligation1'),
                 mod5='P' if key=='ligation1' else '',
                 label='Representative Table 1 plate member')
 ol=g.product(key+'_oligos','Source barcode classes; representative first plate member shown',
              K.OLIGO,state=selected)
 linker=g.product(key+'_linker','Copresent actual source linker fromsame supplies',K.OLIGO,state=single(LINKER1 if key=='ligation1' else LINKER2,'SourceLinkerR01' if key=='ligation1' else 'SourceLinkerR02'))
 lig=g.product(key+'_ligase','Actual source T4DNA ligase component',K.CATALYST)
 bsa=g.product(key+'_bsa','Actual source BSA molecular component',K.MOLECULAR)
 buf=g.product(key+'_buffer','Actual source ligation buffer component',K.CONDITION)
 g.react(key+'_components','Actual supply components, notextra fresh reagent additions',S.GENERIC,((stock,R.TEMPLATE),),(ol,linker,lig,bsa,buf),changes_molecule=False)
 return((ol,R.STRUCTURAL),(linker,R.STRUCTURAL),(lig,R.CATALYST),(bsa,R.STRUCTURAL),(buf,R.CONDITION))

# Fixed reviewed declarations follow the selected published Methods and actual workbook,
# independently of graph traversal. This is preparation scope, not an absence audit.
BIO_SCOPE=('cells','fixative','fix_conditions','fix','glycine','quench','cell_wash_conditions','cell_wash','nib','nib_conditions','isolate','nuclei_wash_conditions','nuclei_wash','sds','sds_conditions','deplete','triton','triton_conditions','quench_sds','nuclei_pellet_conditions','nuclei_pellet')
BARCODE_SCOPE=('tn5_oligos','tn5_oligo_components','tn5_top','tn5_bottom','tn5_anneal_conditions','tn5_anneal','tn5_enzyme','tn5_load_conditions','tn5_load','tn5_allocate','other_tn5','tag_components','tag_enzyme','tag_representative_adapter','tag_other_adapters','tag_other_material','tag_conditions','tag_array','edta','stop_tag','pool_tag','post_tag_filter_conditions','post_tag_filter','post_tag_pellet_conditions','post_tag_pellet','post_tag_resuspend','post_tag_buffer','ligation1_supplies','ligation1_components','ligation1_oligos','ligation1_linker','ligation1_ligase','ligation1_bsa','ligation1_buffer','ligation1_conditions','barcode1','block1','block1_components','block1_oligo','block1_buffer','block1_conditions','block_round1','pool1_conditions','pool1','ligation2_supplies','ligation2_components','ligation2_oligos','ligation2_linker','ligation2_ligase','ligation2_bsa','ligation2_buffer','ligation2_conditions','barcode2','termination','termination_components','termination_oligo','termination_edta','stop_barcode','nuclei_count_conditions','nuclei_count','sublibrary','lysis_supplies','lysis_protease','lysis_conditions','lyse','dna_clean_conditions','dna_clean')
FINISH_SCOPE=('denature1_conditions','denature1','exoi','exoi_conditions','exoi1','exo_clean_conditions','exo_clean','denature2_conditions','denature2','bridge_adapter','bridge_ligase','bridge_peg','bridge_conditions','bridge_ligate','bridge_clean_conditions','bridge_clean','spike','add_spike','preoxidation_beads_conditions','preoxidation_beads','p6_conditions','p6','naoh','denature_chemical_conditions','denature_chemical','ruthenate','oxidation_conditions','oxidize_hmc','oxide_p6_conditions','oxide_p6','malononitrile','malono_conditions','label_hmc','indicator_primer','extension_nt','robust','extension_conditions','record_hmc','exoi2_enzyme','exoi2_conditions','exoi2','extension_clean_conditions','extension_clean','tet_enzyme','tet_cosubstrates','tet_conditions','oxidize_mc','protease','protease_conditions','proteolyse','tet_clean_conditions','tet_clean','borane','borane_conditions','reduce_mc','borane_clean_conditions','borane_clean','pcr_supplies','pcr_mix_volumes','assemble_pcr_mix','pcr_components','pcr_forward','pcr_reverse','pcr_enzyme','pcr_nt','pcr_other','pcr_conditions','index_pcr','final_clean_conditions','final_clean','loading','readiness','library')

def protocol_graph():
 b=B();g=b.g
 b.op('fix','Published1percent formaldehyde10minRT',S.CROSS_LINKING,(b.stock('fixative','Actual406ul37percentformaldehyde to10mlcell suspension'),))
 b.op('quench','Published800ul2.5Mglycine then5minice',S.GENERIC,(b.stock('glycine','Actual glycine quench reagent'),))
 b.clean('cell_wash','550g8min4C pellet/PBS wash/pellet')
 b.op('isolate','Source NIB20minice nuclei isolation',S.EXTRACTION,(b.stock('nib','Actual NIB inventory20mMHEPES/10mMNaCl/3mMMgCl2/.1percentIgepal/protease inhibitors'),b.cond('nib_conditions','Source NIB20minice')))
 b.clean('nuclei_wash','500g5min4C nuclei recovery')
 b.op('deplete','Source.3percentSDS60C10min',S.PERMEABILIZATION,(b.stock('sds','Actual SDS inNEBuffer2.1'),b.cond('sds_conditions','Source60C850rpm10min')))
 b.op('quench_sds','Source TritonX10037C60min',S.GENERIC,(b.stock('triton','Actual200ul10percentTritonX100'),b.cond('triton_conditions','Source37C850rpm60min')))
 b.clean('nuclei_pellet','Source100g4C10min nucleus pellet')
 # A representative source ordering; other eleven barcode stocks remain copresent,
 # not silently replaced by this one example.
 ol=g.input('tn5_oligos','Aggregateactual source DNA01 andpMENTs oligo contributions; separate stockpackaging/volumesunassigned',K.MOLECULAR)
 top=g.product('tn5_top','Actual source5PbarcodedDNA01 strand',K.OLIGO,state=single(BARCODED,'DNA01',mod5='P'))
 bottom=g.product('tn5_bottom','Actual source5P MEcomplement plusadditionalddC',K.OLIGO,state=single(revcomp(ME)+'C','pMENTs',mod5='P',mod3='ddC'),chemical_state={'additional_terminal_modified_base':(len(ME),'ddC'),'source_ordering':RAW_ORDERINGS['pMENTs']})
 g.react('tn5_oligo_components','Actualoligo inventory bookkeeping, notanotherfreshaddition',S.GENERIC,((ol,R.TEMPLATE),),(top,bottom),changes_molecule=False)
 duplex=g.product('tn5_duplex','Same annealed source duplex; complete stock stoichiometry unassigned',K.ADAPTER,state=transposon())
 g.react('tn5_anneal','Anneal representative DNA01 and pMENTs before Tn5 loading',S.HYBRIDIZATION,((top,R.TEMPLATE),(bottom,R.STRUCTURAL),b.cond('tn5_anneal_conditions','95 °C for 5 min, then cool at 1 °C/min to 4 °C')),(duplex,))
 loaded=g.product('loaded_tn5','Actual representative loaded-transposome stock, source9ul10uMduplex+10ul.5mgmlTn5+17ulcouplingbuffer',K.MOLECULAR)
 g.react('tn5_load', 'Bind annealed adapter DNA to Tn5', S.BINDING,
         ((duplex, R.TEMPLATE),
          b.stock('tn5_enzyme', 'Source unloaded Vazyme S601 Tn5', K.MOLECULAR, R.STRUCTURAL),
          b.cond('tn5_load_conditions', 'Source coupling buffer at 30 °C for 30 minutes')),
         (loaded,), reason='Actual occupied complexes and free components remain unresolved.')
 selected=g.product('tn5_selected','Actual representative loaded-stock allocation; volume unassigned',K.MOLECULAR);rest=g.product('tn5_remainder','Untransferred loaded stock; exact amount unassigned',K.MOLECULAR)
 g.react('tn5_allocate','Select actual loaded-stock contribution',S.SPLIT,((loaded,R.TEMPLATE),),(selected,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred source factory stock.'))
 other=g.input('other_tn5','Actual source other11barcoded loaded-transposome stockclasses; original whole member orderings/volumes unexpanded',K.MOLECULAR)
 enzyme=g.product('tag_enzyme','Copresent Tn5 catalyst components ofsame source loaded-stock contributions',K.CATALYST)
 representative=g.product('tag_representative_adapter','Copresent representative DNA01/pMENTs component ofselected loadedstock, notfresh freeadapter',K.ADAPTER,state=transposon())
 adapters=g.product('tag_other_adapters','Copresent other11barcode adapterclasses ofsame actual loadedstock contributions; whole bodies unexpanded',K.OLIGO)
 other_material=g.product('tag_other_material','Other copresent source stockcomponents; loadingoccupancy/freecompanions unassembled',K.MOLECULAR)
 g.react('tag_components','Same selectedloaded-stock inventory, nofresh enzyme/adapter additions',S.GENERIC,((selected,R.TEMPLATE),(other,R.STRUCTURAL)),(enzyme,representative,adapters,other_material),changes_molecule=False)
 tagged = tagged_dna01()
 b.op('tag_array','INFERRED — transfer the selected DNA01 strand during 48-well tagmentation',S.TAGMENTATION,ins=((enzyme,R.CATALYST),(representative,R.STRUCTURAL),(adapters,R.STRUCTURAL),(other_material,R.STRUCTURAL),b.cond('tag_conditions','Actual source Tn5 buffer;48well preparation, individual dose allocations unassembled')),state=tagged,product='Actual 48-well reaction array after tagmentation; selected DNA01 strand shown')
 b.op('stop_tag','Source15mMEDTA terminates tagmentation',S.GENERIC,(b.stock('edta','Actual source EDTA'),),state=tagged)
 b.op('pool_tag','Pool the actual quenched tagmentation array',S.GENERIC,
      product='Combined post-tagmentation nuclei suspension',state=tagged)
 b.clean('post_tag_filter','Pass the pooled nuclei through a 20 µm cell strainer')
 b.clean('post_tag_pellet','Recover the filtered nuclei by centrifugation at 1,000g for 10 min at 4 °C')
 b.op('post_tag_resuspend','Resuspend the recovered nuclei in 1 mL of 1× NEBuffer 3.1',
      S.GENERIC,(b.cond('post_tag_buffer','Published post-tagmentation NEBuffer 3.1 resuspension'),),
      product='Resuspended nuclei for the first ligation array',state=tagged)
 geometry1, round1 = barcode_ligation(True, b.x.state)
 b.op('barcode1','INFERRED — ligate selected R01 to the transferred DNA01 strand',S.LIGATION,
      ins=barcode_supplies(g,'ligation1','Source BC Plate 01 barcodes, Linker-R01 and ligation mix')
      +(b.cond('ligation1_conditions','Published well allocation and 37 °C incubation'),),
      geometry=geometry1,state=round1)
 block_stock=g.input('block1','Actualsource10ulR01blocking solution stock',K.MOLECULAR)
 blocker=g.product('block1_oligo','Copresent BlockerR01 component ofsameblocking solution',K.OLIGO,state=single(BLOCK1,'BlockerR01'))
 buffer=g.product('block1_buffer','CopresentsourceT4ligasebuffer/water component ofsameblocking solution',K.CONDITION)
 g.react('block1_components','ActualR01blocking-stock components, notfreshindependent additions',S.GENERIC,((block_stock,R.TEMPLATE),),(blocker,buffer),changes_molecule=False)
 b.op('block_round1','Source10ulR01blocking solution30min',S.HYBRIDIZATION,((blocker,R.STRUCTURAL),(buffer,R.CONDITION),b.cond('block1_conditions','Source30min')),state=round1)
 b.clean('pool1','Actual completedBCPlate01reaction array→physical nuclei pool and1000g10min4C recovery before BCPlate02')
 geometry2, round2 = barcode_ligation(False, b.x.state)
 b.op('barcode2','INFERRED — ligate selected R02 to the R01-bearing strand',S.LIGATION,
      ins=barcode_supplies(g,'ligation2','Source BC Plate 02 barcodes, Linker-R02 and ligation mix')
      +(b.cond('ligation2_conditions','Published second plate allocation and incubation'),),
      geometry=geometry2,state=round2)
 stopstock=g.input('termination','Actual source BlockerR02/EDTA termination solution',K.MOLECULAR)
 stopol=g.product('termination_oligo','Copresent BlockerR02 component ofsameactual solution',K.OLIGO,state=single(BLOCK2,'BlockerR02'))
 stopchem=g.product('termination_edta','Copresentactual EDTA/water component ofsame termination solution',K.MOLECULAR)
 g.react('termination_components','Actual termination-stock components, notextra freeblocker/EDTA additions',S.GENERIC,((stopstock,R.TEMPLATE),),(stopol,stopchem),changes_molecule=False)
 b.op('stop_barcode','Source BlockerR02/EDTA termination',S.GENERIC,((stopol,R.STRUCTURAL),(stopchem,R.STRUCTURAL)),state=round2)
 b.clean('nuclei_count','Actual source PBS resuspension/count before sublibrary selection')
 b.select('sublibrary','Actual~2,000nuclei sublibrary in35ulPBS; other sublibraries outside this trace',
          action='Retain one group of barcoded nuclei for library preparation')
 b.op('lyse','Release barcoded DNA from the selected nuclei',S.DEPROTEINIZATION,(b.stock('lysis_supplies','Actual source5ul4MNaCl+5ul10percentSDS supplies'),b.stock('lysis_protease','Actual separate5ul10mgmlProteinaseK',K.CATALYST,R.CATALYST),b.cond('lysis_conditions','Published55C2h850rpm')),state=round2)
 b.clean('dna_clean','Source1xAMPure,30ulwater elution')
 b.op('denature1','Denature recovered DNA before linker removal',S.THERMAL_TREATMENT,
      (b.cond('denature1_conditions','72 °C for 5 min, then ice for 3 min'),),state=round2)
 b.op('exoi1','Remove excess Linker-R02 with exonuclease I',S.DIGESTION,(b.stock('exoi','Actual1ulExonucleaseI',K.CATALYST,R.CATALYST),b.cond('exoi_conditions','Actual1xExonucleaseIbuffer37C60min')),state=round2)
 b.clean('exo_clean','Source1.8xAMPure')
 b.op('denature2','Denature the barcoded DNA before bridge ligation',S.THERMAL_TREATMENT,
      (b.cond('denature2_conditions','95 °C for 1 min, then ice'),),state=round2)
 bridge_geometry, bridge_product = bridge_ligation(b.x.state)
 b.op('bridge_ligate','INFERRED — join the selected genomic 3′ end to the bridge top',S.LIGATION,(b.stock('bridge_adapter','Actual source BridgeAdapter10uM;5Ptop/N6bottom3NH2',K.ADAPTER,state=bridge()),b.stock('bridge_ligase','Actual30UT4DNA ligase',K.CATALYST,R.CATALYST),b.stock('bridge_peg','Actual7.5percentPEG8000'),b.cond('bridge_conditions','Source30ultotal in1xT4ligasebuffer20C16h')),geometry=bridge_geometry,state=bridge_product,
      product='Bridge ligation mixture; the selected covalent product strand is shown.')
 b.clean('bridge_clean','Source1xAMPure,26ulwater')
 b.op('add_spike','Mix the bridged DNA with separate controls',S.GENERIC,
      (b.stock('spike','Adapter-ligated T1M/T2H/T3MH 5mC/5hmC spike-in controls (sequences in Supplementary Table 1_5)',K.MOLECULAR,R.SPIKE_IN),),
      state=bridge_product)
 b.clean('preoxidation_beads','Source1xAMPure preoxidation purification')
 b.clean('p6','SourceMicroBioSpinP6 cleanup')
 b.op('denature_chemical','Denature the bridged DNA before oxidation',S.CHEMICAL_CONVERSION,
      (b.stock('naoh','0.05 M NaOH'),b.cond('denature_chemical_conditions','Source37C30minthenice5min')))
 b.op('oxidize_hmc','Oxidize 5hmC to 5fC before labeling',S.CHEMICAL_CONVERSION,(b.stock('ruthenate','Actual K2RuO4 oxidant preparedfromperruthenate/NaOH25C2d; selected fresh1.5ul1x stock'),b.cond('oxidation_conditions','Source28.5ulDNA+1.5uloxidant,onice1h')),chemical={'source_relation':'5hmC oxidation to5fC class; no universal conversion/yield or whole sequence assigned'})
 b.clean('oxide_p6','SourceMicroBioSpinP6 after oxidation',
         action='Recover the oxidized DNA for labeling')
 b.op('label_hmc','Label the 5hmC-derived 5fC with malononitrile',S.CHEMICAL_CONVERSION,(b.stock('malononitrile','Actual150mMmalononitrile'),b.cond('malono_conditions','Source35ultotal10mMTrispH7/37C20h850rpm')),chemical={'source_relation':'Malononitrile labels5fC derivedfrom5hmC; later polymerase copying reports signal, not direct C-to-T DNA substitution atthis step'})
 b.op('record_hmc','INFERRED — extend the indicator primer from the covalent bridge',S.EXTENSION,(b.stock('indicator_primer','Actual two5caC indicator primer',K.OLIGO,state=indicator(),chemical_state={'modified_bases':({'zero_based_index':len(INDICATOR)-6,'modification':'5caC'},{'zero_based_index':len(INDICATOR)-2,'modification':'5caC'}),'source_ordering':RAW_ORDERINGS['P7-indicator primer']}),b.stock('extension_nt','Actual1ul10mMdNTPs'),b.stock('robust','Actual.8ulKAPA2GRobustHS',K.CATALYST,R.CATALYST),b.cond('extension_conditions','Source10ul5xKAPAbufferGC,95C5min/16×65C60s68C8min/72C10min')),state=indicator_copy(bridge_product),chemical={'source_relation':'Selected complementary DNA copy records the 5hmC-derived signal. Genomic sequence and conversion yield remain open.'})
 b.op('exoi2','Treat the indicator extension products with exonuclease I',S.DIGESTION,(b.stock('exoi2_enzyme','Actual fresh1ulExonucleaseI',K.CATALYST,R.CATALYST),b.cond('exoi2_conditions','Source3ul10xbuffer37C60min')),state=b.x.state)
 b.clean('extension_clean','Source1.8xAMPure,10ulwater')
 b.op('oxidize_mc','Oxidize 5mC before the pic-borane step',S.CHEMICAL_CONVERSION,(b.stock('tet_enzyme','Actual8uMmTET1CD, purified enzyme stock; upstream expression not modelled',K.CATALYST,R.CATALYST),b.stock('tet_cosubstrates','ActualalphaKG/ascorbate/ATP/DTT/Fe2+ molecularsupplies'),b.cond('tet_conditions','Source50mMHEPES8/100mMNaCl/37C80min')),chemical={'source_relation':'Source5mC oxidation class before pic-borane; occupied intermediates and conversion yield unassembled'})
 b.op('proteolyse','Digest protein after the 5mC oxidation step',S.DEPROTEINIZATION,(b.stock('protease','0.8 U Qiagen Protease',K.CATALYST,R.CATALYST),b.cond('protease_conditions','Source50C1h')))
 b.clean('tet_clean','Source1.8xAMPure',action='Recover the DNA for pic-borane treatment')
 converted_view = Scene()
 prior_strands = g.materials['record_hmc_product'].state.strands
 # The local contacts use only unmodified synthetic bases outside the converted genomic core.
 parent_end = prior_strands['parent'].segs[-1]
 copy_end = prior_strands['copy'].segs[-1]
 converted_view.strand('bridged parent', [
  Segment('converted parent core', '[converted genomic DNA and linked regions]', placeholder=True),
  parent_end,
 ], label='INFERRED — retained original with the unmodified bridge interval')
 converted_view.strand('indicator daughter', [
  Segment('converted daughter core', '[indicator-initiated complement and linked regions]', placeholder=True),
  copy_end,
 ], label='INFERRED — retained daughter with the copied barcode-side end')
 converted_view.strand('other species', [
  Segment('unassigned other molecules', '[species and recovery unresolved]', placeholder=True),
 ])
 b.op('reduce_mc','INFERRED — retain local handles through pic-borane conversion',S.CHEMICAL_CONVERSION,(b.stock('borane','Actual12.5ul3.26Mpic-borane/DMSO+2.5ul3MsodiumacetatepH5.2'),b.cond('borane_conditions','Source10ulDNA/70C4h')),state=converted_view,chemical={'source_relation':'Source original-strand5mC-derived products and primed5caC indicator treatment; no direct literal DNA C-to-T substitution or predicted quantitative completeness'})
 b.clean('borane_clean','SourceZymoOligoCleanConcentrator OR P30; actual choiceunassigned')
 # Known actual commercial master mix: its copresent functions, not fresh separate doses.
 supplies = g.input('pcr_supplies', '2× KAPA U+ HiFi Master Mix', K.MOLECULAR)
 mix_volumes = g.input('pcr_mix_volumes', '25 µL 2× master mix with 2.5 µL of each 10 µM primer', K.CONDITION)
 forward_view = single(UNIVERSAL, 'Universal')
 reverse_view = index_primer()
 forward_order = Construct(forward_view.strands['Universal'].segs)
 reverse_order = Construct(reverse_view.strands['P7 index primer'].segs)
 f = g.input('pcr_forward', 'N5 Universal primer (P5–S5)',
             K.OLIGO, state=forward_view, chemical_state=forward_order)
 r = g.input('pcr_reverse', 'P7 index primer (six-base i7; per-library values not printed)',
             K.OLIGO, state=reverse_view, chemical_state=reverse_order)
 mix = g.product('pcr_reaction_mix', 'Prepared PCR amplification mix with both primers', K.MOLECULAR)
 g.react('assemble_pcr_mix', 'Prepare the indexing PCR amplification mix', S.GENERIC,
         ((supplies, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (mix_volumes, R.CONDITION)), (mix,),
         changes_molecule=False)
 mixed_f = g.product('pcr_mixed_forward', 'Universal primer in the amplification mix',
                     K.OLIGO, state=f.state, chemical_state=f.chemical_state)
 mixed_r = g.product('pcr_mixed_reverse', 'Indexed primer in the amplification mix',
                     K.OLIGO, state=r.state, chemical_state=r.chemical_state)
 enzyme = g.product('pcr_enzyme', 'Master mix polymerase component', K.CATALYST)
 nt = g.product('pcr_nt', 'Master mix nucleotide components', K.MOLECULAR)
 other = g.product('pcr_other', 'Other master mix components', K.MOLECULAR)
 g.react('pcr_components', 'Identify the co-present master mix components', S.GENERIC,
         ((mix, R.TEMPLATE),), (mixed_f, mixed_r, enzyme, nt, other), changes_molecule=False)
 # Primer bodies become product ends in the successful double-sided PCR class.
 indexed_ends = Construct([
  *[replace(part, inferred=True) for part in forward_order.segments],
  Segment('Converted genomic library core', '[converted genomic DNA; internal geometry open]', placeholder=True),
  *[replace(part, inferred=True) for part in complement_segments(reverse_order.segments)],
 ], name='INFERRED — successful PCR class carrying both source primer-derived ends')
 geometry = StrandPCRGeometry(
  b.x.state,
  (PCRStrandContact('bridged parent', mixed_f.id, forward_order, 14),
   PCRStrandContact('indicator daughter', mixed_r.id, reverse_order, 21)),
  statement='The Universal 3′ footprint pairs within the bridge carried by the original. '
            'The indexed primer 3′ footprint pairs within the copied barcode-side end of '
            'the selected indicator daughter. The check is local to these unmodified bases. '
            'Complete native duplex topology, occupation and recovery remain unresolved.',
 )
 b.op('index_pcr','INFERRED product ends — add the sequencing arms and index by PCR',S.PCR,
      ((mixed_f,R.STRUCTURAL),(mixed_r,R.STRUCTURAL),(enzyme,R.CATALYST),(nt,R.STRUCTURAL),
       (other,R.STRUCTURAL),b.cond('pcr_conditions','Source98C10s;4–6×98C10s68C15s72C1min;72C10min')),
      state=indexed_ends,geometry=geometry)
 b.clean('final_clean','Source1.8xAMPure,20ulwater',action='Recover the indexed library')
 b.select('loading','Actual selected library contribution toMGISEQ2000 orNovaSeq; loadingvolume/pooling scheduleunassigned')
 library=g.product('library','Actual source selected PCR-DNA sequencing library; whole occupied constructs unassembled',K.LIBRARY,state=b.x.state,chemical_state={'source_processing_umi':feature('simple.umi','umi','random',note='Published processing defines first10basesRead2 asUMI; physicalinstallation/wholemember/primerlanding unassembled, notasserted specificallytoR02inthisselectedinventory')})
 g.react('readiness','Library readiness interface after actual sourcePCR/cleanup, nota new molecular transformation',S.GENERIC,((b.x,R.TEMPLATE),),(library,),changes_molecule=False)
 g.sequence(library,SequencingPlan(acquisition='unspecified',limitation='Published MGI 200+6+100 or NovaSeq 150+8+8+150. Which run each library used and its i7 values are not reported; the Universal primer has no i5 window. Read 1 and Read 2 landings are inferred from the S5–ME bridge and the TruSeq Read 2 arm; no computed read mask.'))
 g.declare_reviewed_scope(BIO_SCOPE,AUTHORITY);g.declare_reviewed_scope(BARCODE_SCOPE,AUTHORITY);g.declare_reviewed_scope(FINISH_SCOPE,AUTHORITY)
 return g

def selftest():
 from checks import Check
 from presentation_audit import measure
 c=Check();g=protocol_graph()
 c('pMENTs modeled polymer includes additional terminal ddC nucleotide',''.join(x.top for x in g.materials['tn5_bottom'].state.strands['pMENTs'].segs),'CTGTCTCTTATACACATCTC')
 c('bridge whole fixed source top ordering preserved',BRIDGE_TOP,'CGTCAGCTGTCTCTTATACACATCTGACGCTGCCGACGA')
 c('indicator source modified ordering fixed bases preserved',INDICATOR,'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGCTGACG')
 c('tagging components derive from selected loaded stock',g.steps['tag_components'].inputs[0].material,'tn5_selected')
 c('tagging does not add newfree Tn5 enzyme',g.steps['tag_array'].inputs[1].material,'tag_enzyme')
 c('factory stock has separate untransferred remainder',g.terminals['tn5_remainder'].disposition,Disposition.UNRESOLVED)
 c('selected sublibrary leaves other nuclei outside trace',g.terminals['sublibrary_remainder'].disposition,Disposition.UNRESOLVED)
 c('bridge ligation after sourceExoIcleanup',g.steps['bridge_ligate'].inputs[0].material,'denature2_product')
 c('hmC recorder follows malononitrile',g.steps['record_hmc'].inputs[0].material,'label_hmc_product')
 c('5mC treatment follows indicator copy/ExoIcleanup',g.steps['oxidize_mc'].inputs[0].material,'extension_clean_kept')
 c('known linker carried fromactualbarcode supplies',g.steps['barcode1'].inputs[2].material,'ligation1_linker')
 c('Final PCR receives the Universal primer from the prepared amplification mix',g.steps['index_pcr'].inputs[1].material,'pcr_mixed_forward')
 c('loading leaves untransferred finalDNA stock',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
 c('PCR contacts use distinct retained strand classes',
   tuple(contact.strand for contact in g.steps['index_pcr'].geometry.contacts),
   ('bridged parent','indicator daughter'))
 view = measure(render_page())
 c('one open route connects indexing to both modification signals',
   (view['visible_workflows'], view['visible_interleaved_prose'],
    view['visible_diagram_condition_text']), (1, [], []))
 from checks import Source,have
 from storage import sources_root
 source=sources_root()/'simple-seq__10.1038+s41587-024-02148-9'/'s41587-024-02148-9_41587_2024_2148_MOESM2_ESM.xlsx.txt'
 if have(c,Source(source,'Published SupplementaryTable1 original: https://doi.org/10.1038/s41587-024-02148-9; tools/doctext.py produces faithful selected-table twin'),label='Produced oligo whole-source transcription'):
  # Read Table1_1 and the selected first orders in the three barcode sheets.
  rows={}
  with source.open() as handle:
   for line in handle:
    if line.startswith('## sheet ') and not any(
       line.startswith(f'## sheet Supplementary_Table1_{number}') for number in range(1,5)):
     break
    fields=line.rstrip('\n').split('\t')
    if fields[0]=='A1' and len(fields)>2:
     rows[fields[1]]=fields[2].removeprefix('/5Phos/')
    elif len(fields)>1:
     rows[fields[0]]=fields[1]
  for target,name in (('ligation1_linker','Linker-R01'),('ligation2_linker','Linker-R02'),
                      ('pcr_forward','N5 Universal primer'),('tn5_top','DNA_#01'),
                      ('ligation1_oligos','R01_#01'),('ligation2_oligos','R02_#01')):
   state=g.materials[target].state
   modeled=''.join(segment.top for strand in state.strands.values() for segment in strand.segs)
   c('Selected whole oligo matches original '+name,modeled,rows.get(name,''))
 c.report()
PAGE_FILE='simple_seq.html'
def render_page():
 from page import head,info,caveat,table
 from chemdraw import duplex_rows,panel,protocol_graph_panels,workflow_from_protocol_graph,workflow_panel
 from seqprimers import read_spec, read_spec_table
 from chemistry_validation import check_graph,Status
 g=protocol_graph();g.require_publishable()
 route = workflow_from_protocol_graph(
     g, 'library', stop_steps=frozenset({'pool1'}),
     omit_unchanged=frozenset({
         'stop_barcode', 'nuclei_count', 'dna_clean', 'exo_clean', 'bridge_clean',
         'add_spike', 'preoxidation_beads', 'p6', 'extension_clean',
         'borane_clean', 'loading', 'readiness',
     }),
 )
 start=('<main class="wrap" data-protocol-complete="true"><h1>SIMPLE-seq</h1>'
        '<p><a href="01_simple-seq.html">Research notes</a></p>')
 start+=info('<a href="https://doi.org/10.1038/s41587-024-02148-9">Bai et al., Nature Biotechnology</a>, '
             'published Methods and Supplementary Table 1.')
 readout = '<h2>Sequencing readout</h2>'
 for label, r1, i7, i5, r2 in (('Published MGISEQ 2000', 200, 6, None, 100),
                               ('Published NovaSeq', 150, 8, 8, 150)):
  rows = [read_spec('Read 1', r1, 'INFERRED: from the S5–ME bridge arm, six indicator bases (5caC at 1 and 5), then genomic DNA', 'include'),
          read_spec('Index 1 (i7)', i7, 'Six-base i7 window of the P7 index primer; per-library values not printed', 'demultiplex')]
  if i5 is not None:
   rows.append(read_spec('Index 2 (i5)', i5, 'No i5 window in the Universal primer; constant adapter bases', 'undetermined'))
  rows.append(read_spec('Read 2', r2, 'First 10 bases are the UMI', 'extract_then_include'))
  readout += f'<h3>{label}</h3>' + read_spec_table(
      rows, 'Published workflow settings. The paper does not say which samples used which instrument.')
 readout += info('The published processing uses Read 2 bases 1–10 as the UMI. Linkers locate the '
                 'three cell-barcode windows at bases 11–15, 48–52 and 79–83. Their combined '
                 'sequence identifies the cell.')
 readout += info('The original strand carries the 5mC signal. The indicator-primed copy carries '
                 'the 5hmC signal. The analysis uses the indicator bases to distinguish the two classes.')
 readout += caveat('The ordered P7 primer contains a six-base index region. The NovaSeq schedule '
                   'reports eight i7 cycles and eight i5 cycles, although the ordered Universal primer '
                   'has no i5 window. The two extra i7 cycles read into the P7 arm and the i5 '
                   'cycles read constant adapter sequence (inferred). Read 1 starts at the indicator '
                   'interval (the processing splits reads by those bases); Read 2 starts at the UMI.')
 final = g.materials['library'].state
 final_view = panel(duplex_rows(final, label='representative PCR product',
                                unpaired=tuple(seg.name + "'" for seg in final if seg.is_role_token())),
                    cls='long', caption='INFERRED — the successful product class carries the '
                                        'source primer-derived ends. The converted core is unresolved.')
 details='<details><summary>Written preparation and local oligo references</summary><h2>Preparation</h2>'+table(('Stage','Published route'),(
 ('Barcode nuclei','Fix/isolate nuclei; load12barcoded Tn5stocks; tagment48wells (fourwells/barcode), pool, then perform two ligation-barcode rounds with blocking. Select~2,000nuclei per sublibrary.'),
 ('Tag genomic DNA','ProteinaseK lysis and cleanup; ExonucleaseI workup; denature and ligate the source5′-phosphorylated bridge with a randomN6 capture overhang and3′-amine-blocked partner.'),
 ('Record5hmC','Add controlDNA; NaOH denature; K2RuO4 oxidation and malononitrile labelling. KAPA2GRobustHS extends the two-5caC indicator primer, producing complementary copied DNA.'),
 ('Record5mC','Treat with mTET1CD, protease and pic-borane. Original-strand and copied-strand signals remain distinct; chemistry is not implemented as universal literal C-to-T replacement.'),
 ('Finish','KAPAU+HiFi indexPCR4–6cycles,1.8×AMPure cleanup and source20µl elution. A selected library contribution goes to sequencing; untransferred stock remains explicit.'),))
 details+='<h2>Known local oligo interfaces</h2>'+panel(transposon().rows(),caption='Source representative DNA01/pMENTs pair:19bpME stem; the additional terminalddC is retained and explicitly outside asserted pairing.')+panel(bridge().rows(),caption='Source bridge duplex with a paired core, top 5′ phosphate and 3′-amine-blocked bottom N6 overhang. The reaction workflow shows the selected genomic junction.')
 details+=table(('Component','Source ordering'),tuple(RAW_ORDERINGS.items()))
 claims=check_graph(g)
 details+='<h2>Validation scope</h2>'+table(('Molecular claim','Count'),tuple((x.value,str(sum(c.status==x for c in claims)))for x in Status))+'</details>'
 return '\n'.join((
     head('SIMPLE-seq — joint 5mC/5hmC preparation'), start, readout, final_view,
     '<h2>From the barcoded strand to the library carrying both modification signals</h2>',
     info('The selected R01-bearing strand already has the tagmentation barcode. The published '
          'Methods specify a 5′ phosphate on the barcoded Tn5 DNA. The workbook omits that modification. '
          'The bridge drawing uses a compatible genomic end whose exact sequence remains open.'),
     info('After indicator extension, TET oxidation and pic-borane treatment record the original-strand '
          '5mC signal. The indicator-derived copy remains physically distinct at this stage.'),
     workflow_panel(route, caption='Third barcode, bridge ligation, modification readout and index PCR'),
     '<details><summary>Full barcode preparation, conversion and other material outcomes</summary>',
     protocol_graph_panels(g, collapse_precursors=True), '</details>',
     '<details><summary>Protocol revisions and archived sequencing scope</summary>',
     info('The published Methods use KAPA2G Robust HS, 48 wells and about 2,000 nuclei per sublibrary. '
          'The separately dated bench protocol uses KAPA HiFi, 96 wells and 5,000–10,000 nuclei. '
          'GEO protocols describe an MGI 150/8/150 schedule. The published layouts govern '
          'this page, and the per-sample deposited-run assignments remain unresolved.'),
     '</details>', details, '</main>',
 ))


if __name__=='__main__':
 selftest()
