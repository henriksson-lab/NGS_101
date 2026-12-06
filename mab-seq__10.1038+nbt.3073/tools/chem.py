"""Genome-scale MAB-seq: CpG-qualified physical products and reported bases."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, oligo, feature
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S, Disposition, Terminal
from protocol_model import molecule, role
PAGE_FILE='mab-seq.html'
TITLE='MAB-seq — CpG protection before bisulfite conversion'
NOTES='01_mab-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nbt.3073">Wu et al. (2014)</a>; associated accepted manuscript PMC4269366, genome-scale Methods and publisher Supplementary Information.'
SUMMARY='Methylated adapters are ligated before two-round M.SssI/SAM protection. Bisulfite converts 5fC and 5caC into products read as T; KAPA Uracil+ PCR generates the sequencing library.'
CAVEAT='CpG-qualified alternative molecular classes are shown, not assigned genomic positions or perfect conversion. Chemical5caU is kept distinct from reportedT; the5hmC bisulfite derivative remains unassigned. This graph represents the genome-scale route, whose adapter ligation precedes methylase treatment. Locus-specific four-round treatment, caMAB and redBS branches are not substituted. The complete published VOR Methods and exact historical NEB index-primer members remain unreviewed; source-associated accepted-manuscript identity is explicit.'
ADAPTER_F=il.TRUSEQ_READ1
ADAPTER_R=il.NEBNEXT_ARM_READ2
INITIAL=('C','5mC','5hmC','5fC','5caC')
PROTECTED=('5mC','5mC','5hmC','5fC','5caC')
CONVERTED=('5mC','5mC','unassigned bisulfite derivative of5hmC','U','5caU')
REPORTED=('C','C','C','T','T')
@dataclass(frozen=True)
class CpGState:
 stage:str
 adapters:bool=False
 def __post_init__(self):
  if self.stage not in {'input','protected','bisulfite'}:raise ValueError('unrecognized MAB chemical stage')
 def rows(self):
  sc=Scene();states={'input':INITIAL,'protected':PROTECTED,'bisulfite':CONVERTED}[self.stage]
  for i,(original,current) in enumerate(zip(INITIAL,states)):
   base=role(current) if current.startswith('unassigned') else Segment('physical base: '+current,'U' if current in {'U','5caU'} else 'C')
   sc.strand(str(i),[role('genomic flank'),base,Segment('CpG neighboring G','G'),role('genomic flank')],label=original+' starting CpG case')
   sc.note(str(i),'Physical state: '+current+('; sequencing reports '+REPORTED[i] if self.stage=='bisulfite' else '')+('; source methylated adapters retained; exact strand assembly unassigned' if self.adapters else ''))
  return sc.rows()
SET1_MANUAL = "NEB E7335 vendor manual v8.0_6/24, p. 5, Set 1 primer table"
SET1_INDEX = "CGTGAT"  # Index 1 word on the physical primer; sequenced as ATCACG
SET1_FEATURE = feature("mab_i7", "sample_index", "fixed",
                       note="vendor Index 1 example; study member unassigned")


def pcr_references():
 forward = Construct((Segment("E7335 universal primer", il.NEBNEXT_UNIVERSAL_PRIMER,
                              inferred=True),), name="candidate universal primer")
 reverse = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("Index 1 example", SET1_INDEX, "cbc", feature=SET1_FEATURE, inferred=True),
    Segment("E7335 reverse priming arm", il.TRUSEQ_READ2, "r2", inferred=True),
 ), name="candidate Set 1 Index 1 primer")
 template = Construct((
    Segment("printed methylated Y forward arm", ADAPTER_F, "r1"),
    role("bisulfite-treated genomic insert; chemical U positions unspecified"),
    Segment("junction dA inferred from 3′ dT adapter", "A", inferred=True),
    Segment("printed methylated Y reverse arm", ADAPTER_R, "r2"),
 ), name="representative adapter-bearing bisulfite strand")
 first = PrimerExtension(template, reverse, len(ADAPTER_R) + 1,
                         "The vendor reverse primer binds the methylated Y arm and inferred junction dA.")
 second = PrimerExtension(first.product("indexed first daughter"), forward, len(ADAPTER_F),
                          "The vendor universal primer binds the copied Y forward arm.")
 return first, second


FIRST_COPY, SECOND_COPY = pcr_references()
FINAL_LIBRARY = SECOND_COPY.product("representative Set 1 indexed MAB-seq library")
FINAL_CAPTION = "INFERRED — the vendor Set 1 primer example yields this compatible indexed molecule."


def candidate_geometry(template, amplicon_id):
 return PCRGeometry.exact(
    template,
    PCRPrimer("candidate universal primer", SECOND_COPY.primer.top(), len(ADAPTER_F), inferred=True),
    PCRPrimer("candidate Index 1 primer", FIRST_COPY.primer.top(), len(ADAPTER_R) + 1, inferred=True),
    statement="INFERRED — compatible vendor Set 1 example. The exact study-era primer versions "
              "and index member remain unassigned.", amplicon_id=amplicon_id)


def indexed_duplex():
 return Scene.duplex(tuple(FINAL_LIBRARY),
                     unpaired=tuple(part.name + "'" for part in FINAL_LIBRARY if part.is_role_token()))


SEQ_PRIMERS=()
SEQUENCING_ENDING = (
    'The genome-scale libraries used HiSeq 2500 single-end reads of 60 or 76 bases. '
    'Low-quality bases and adapter sequence were trimmed before alignment. '
    'Final library PCR cycles were selected by qPCR after the five-cycle pre-amplification.'
)
SEQUENCING_UNAVAILABLE='HiSeq2500 single-end60or76bp is source reported; exact run-primer molecules, acquired index mask and selected index member remain unassigned.'
READ_SPECS=(sp.read_spec('Read 1','60or76','bisulfite-derived genomic sequence; CpG T signal combines5fC/5caC and incomplete protection background','include'),sp.read_spec('Index 1 (i7)','unassigned','NEBNext Index Primers Set1 sample index; member unassigned','undetermined'))

def adapter_scene():
 sc=Scene();core=ADAPTER_F[-13:-1]
 sc.strand('forward',[Segment('forward Y arm',ADAPTER_F[:-13]),Segment('paired core',core),Segment('terminal T','T')],label='methylated custom forward',mod3='final bond phosphorothioate')
 sc.anneal('reverse',[Segment('reverse paired core',ADAPTER_R[:12]),Segment('reverse Y arm',ADAPTER_R[12:])],to='forward',pair=('reverse paired core','paired core'),label='methylated custom reverse',mod5='5Phos',unpaired=('reverse Y arm',))
 sc.note('forward','Source says5mC-methylated adapters; per-position modification map is not independently assigned. Letters preserve source base identities.')
 sc.ligation_end('forward','terminal T',kind='cohesive',polarity='3-prime',owner='adapter')
 return sc

def oligos():return (oligo('methylated adapter forward',[Segment('forward',ADAPTER_F)],mods='source5mC-methylated; per-position map unassigned; final phosphorothioate bond'),oligo('methylated adapter reverse',[Segment('reverse',ADAPTER_R)],mods='5Phos; source5mC-methylated; per-position map unassigned'))

def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Wu2014 associated manuscript, genome-scale Library generation Methods; publisher SI controls',representation='published_instance')
 dna=g.input('dna','unenriched genomic DNA,1µg',K.MOLECULAR,state=CpGState('input'),primary=True)
 spike=g.input('lambda','unmethylated lambda control DNA,1:400',K.MOLECULAR,state=molecule('control DNA',(role('unmethylated lambda DNA'),)))
 end_source = 'Associated manuscript PMC4269366, genome-scale library generation, JATS line 110'
 host_insert = Construct([Segment('Unassigned genomic duplex', 'N' * 24, placeholder=True)])
 end_view = dA_tailed_scene(
    EndPreparedDuplex(host_insert, five_prime_phosphate=None, overhang_inferred=True),
    label='INFERRED — host duplex with 3′ dA ends compatible with the printed Y adapter')
 repaired=g.product('repaired','spiked-in, end-repaired DNA',K.MOLECULAR,
                    state=end_view,inferred=True)
 kit=g.input('endprep','NEBNext Ultra DNA Library Prep end-prep role',K.CATALYST)
 g.react('repair','INFERRED — show the compatible host end class after end preparation',
         S.END_REPAIR,((dna,R.TEMPLATE),(spike,R.SPIKE_IN),(kit,R.CATALYST)),(repaired,),
         source=end_source)
 adapters=g.input('adapters','5mC custom Y-adapter pair',K.ADAPTER,state=adapter_scene())
 ligase=g.input('ligation_mix','source NEBNext Ultra adapter-ligation mix',K.CATALYST)
 ligated=g.product('ligated','methylated-adapter-ligated DNA',K.MOLECULAR,state=CpGState('input',True))
 g.react('ligate','Ligate methylated custom adapters before M.SssI',S.LIGATION,((repaired,R.TEMPLATE),(adapters,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),geometry=AdapterLigationGeometry.known(
    'cohesive',repaired.state,adapters.state,
    statement='The named NEBNext Ultra workflow and printed custom adapter are compatible with '
              'opposed insert 3′ dA ends. The later NEB E7370 manual, p. 2, is a compatibility '
              'reference only. Exact historical revision, genomic ends and occupied joins remain open.'))
 def cleanup(prefix,substrate,label,*,state=None,kind=K.MOLECULAR):
  cond=g.input(prefix+'_condition',label,K.CONDITION)
  retained=g.product(prefix+'_dna','retained DNA',kind,state=state if state is not None else substrate.state)
  waste=g.product(prefix+'_waste','discarded purification fractions',K.WASTE)
  g.react(prefix,label,S.CLEANUP,((substrate,R.TEMPLATE),(cond,R.CONDITION)),(retained,waste));g.discard(waste,'Source removes purification supernatants/washes; recovery efficiency unassigned.')
  return retained
 current=cleanup('adapter_cleanup',ligated,'1.2xAMPure cleanup')
 enzyme=g.input('msssi','M.SssI CpG methyltransferase M0226M',K.CATALYST)
 methylation_source = "Associated manuscript PMC4269366, genome-scale MAB-seq Methods, JATS line 110"
 for number,buffer in [(1,'Mg-free Tris/NaCl/EDTA'),(2,'NEBbuffer2 with10mMMgCl2')]:
  key = 'round'+str(number)
  cond=g.input(key+'_conditions',buffer+' for the initial 25 µL, 4 h incubation',K.CONDITION)
  sam=g.input(key+'_sam','SAM contribution to the initial M.SssI reaction',K.MOLECULAR)
  treated=g.product(key+'_initial','DNA and reaction material after the initial incubation',
                    K.MOLECULAR,state=CpGState('protected',True))
  g.react('methylate'+str(number),'Start M.SssI protection in the '+buffer+' reaction',
          S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(enzyme,R.CATALYST),
                                 (sam,R.STRUCTURAL),(cond,R.CONDITION)),(treated,),source=methylation_source)
  fresh_enzyme=g.input(key+'_fresh_msssi','M.SssI supplied with the second reaction volume',K.CATALYST)
  fresh_sam=g.input(key+'_fresh_sam','SAM supplied with the second reaction volume',K.MOLECULAR)
  supplement=g.input(key+'_supplement_conditions','Additional 25 µL with matching M.SssI and SAM concentrations, then 8 h',
                     K.CONDITION)
  product=g.product('protected'+str(number),'DNA after supplemental M.SssI incubation',
                    K.MOLECULAR,state=treated.state)
  g.react(key+'_supplement','Add fresh M.SssI and SAM to the same tube and continue incubation',
          S.CHEMICAL_CONVERSION,((treated,R.TEMPLATE),(fresh_enzyme,R.CATALYST),
                                 (fresh_sam,R.STRUCTURAL),(supplement,R.CONDITION)),(product,),
          source=methylation_source)
  aqueous=cleanup(key+'_extract',product,'Transfer the DNA-containing aqueous phase after PCI extraction')
  current=cleanup(key+'_purify',aqueous,'Recover DNA by ethanol precipitation after this round')
  g.declare_reviewed_scope((
      key+'_fresh_msssi',key+'_fresh_sam',key+'_supplement_conditions',key+'_supplement',
      key+'_extract_condition',key+'_extract',
  ),methylation_source)
 bs=g.input('bisulfite_condition','EpiTect59104; kit thermal cycle repeated twice',K.CONDITION)
 native = FIRST_COPY.template
 native_scene = molecule(native.name, tuple(native))
 converted=g.product('converted','bisulfite-treated DNA with representative methylated adapters',
                     K.MOLECULAR,state=native_scene,chemical_state=native)
 g.react('bisulfite','Convert source-qualified CpG substrate classes',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(bs,R.CONDITION)),(converted,))
 forward=g.input('universal_primer','NEBNext Set 1 universal primer (vendor reference)',
                 K.OLIGO,state=SECOND_COPY.primer,inferred=True,source=SET1_MANUAL)
 reverse=g.input('index_primer','NEBNext Set 1 Index 1 primer (representative vendor member)',
                 K.OLIGO,state=FIRST_COPY.primer,inferred=True,source=SET1_MANUAL)
 kapa_stock=g.input('kapa','Actual KAPA HiFi Uracil+ HotStart ReadyMix; aggregate preamp/final-PCR allocations unassigned',K.MOLECULAR)
 kapa=g.product('kapa_enzyme','Polymerase component of the same actual ReadyMix',K.CATALYST)
 kapa_nt=g.product('kapa_nt','Nucleotide component of the same actual ReadyMix',K.MOLECULAR)
 kapa_buffer=g.product('kapa_buffer','Buffer component of the same actual ReadyMix',K.CONDITION)
 g.react('kapa_components', 'View co-present components of the same ReadyMix; exact formulation and allocations unassigned', S.GENERIC,
         ((kapa_stock,R.TEMPLATE),), (kapa,kapa_nt,kapa_buffer), changes_molecule=False)
 first = FIRST_COPY.product("indexed first daughter")
 first_copy=g.product("first_pcr_copy",first.name,K.MOLECULAR,
                      state=molecule(first.name,tuple(first)),chemical_state=first,
                      inferred=True,source=SET1_MANUAL)
 original=g.product("retained_native","original bisulfite template retained in the preamplification tube",
                    K.MOLECULAR,state=native_scene)
 g.react("first_index_extension","INFERRED — first indexed-primer copy within preamplification",
         S.EXTENSION,((converted,R.TEMPLATE),(reverse,R.STRUCTURAL),(kapa,R.CATALYST),
                      (kapa_nt,R.STRUCTURAL)),(first_copy,original),geometry=FIRST_COPY,source=SET1_MANUAL)
 second=g.product("second_pcr_copy","first doubly extended reference strand",
                  K.MOLECULAR,state=molecule(FINAL_LIBRARY.name,tuple(FINAL_LIBRARY)),
                  chemical_state=FINAL_LIBRARY,inferred=True,source=SET1_MANUAL)
 first_retained=g.product("first_copy_retained","first copy retained after universal-primer extension",
                          K.MOLECULAR,state=first_copy.state)
 g.react("first_universal_extension","INFERRED — universal-primer extension within the same preamplification",
         S.EXTENSION,((first_copy,R.TEMPLATE),(forward,R.STRUCTURAL),(kapa,R.CATALYST),
                      (kapa_nt,R.STRUCTURAL)),(second,first_retained),geometry=SECOND_COPY,source=SET1_MANUAL)
 pre=g.product('preamplified','five-cycle preamplified DNA',K.MOLECULAR,state=indexed_duplex(),
               chemical_state=second.chemical_state)
 g.react('preamp','Continue the same KAPA Uracil+ preamplification (five cycles total)',S.PCR,
         ((second,R.TEMPLATE),(original,R.TEMPLATE),(first_retained,R.TEMPLATE),
          (forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(kapa,R.CATALYST),(kapa_nt,R.STRUCTURAL),
          (kapa_buffer,R.CONDITION)),(pre,),geometry=candidate_geometry(second.chemical_state, "preamplified"))
 split=g.input('split_condition','reserve analytical aliquot for qPCR cycle determination',K.CONDITION)
 qc=g.product('qpcr_aliquot','aliquot for qPCR',K.QC,state=pre.state)
 retained=g.product('retained_preamp','retained material for scaled-up final PCR',K.MOLECULAR,state=pre.state,
                    chemical_state=pre.chemical_state)
 g.react('split_qpcr','Reserve qPCR aliquot; retain library material',S.SPLIT,((pre,R.TEMPLATE),(split,R.CONDITION)),(qc,retained))
 cycles=g.product('final_cycle_choice','qPCR-determined cycle choice for the production PCR',K.CONDITION)
 consumed_qc=g.product('qpcr_assayed','Assayed material from the analytical qPCR aliquot',K.QC)
 g.react('measure_final_pcr_cycles','Determine the production cycle count by qPCR',
         S.GENERIC,((qc,R.TEMPLATE),),(cycles,consumed_qc),changes_molecule=False,
         reason='Models the measurement and cycle choice. The source leaves the qPCR primer contacts and detailed reaction setup open.')
 g.mark_terminal(Terminal(consumed_qc.id,Disposition.QC,
                          'The assayed material is separate from the retained production stock.'))
 amp=g.product('amplified','scaled-up PCR products',K.MOLECULAR,state=indexed_duplex())
 g.react('final_pcr','INFERRED geometry — scaled-up PCR at qPCR-determined cycle count',S.PCR,((retained,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(kapa,R.CATALYST),(kapa_nt,R.STRUCTURAL),(kapa_buffer,R.CONDITION),(cycles,R.CONDITION)),(amp,),geometry=candidate_geometry(retained.chemical_state, 'amplified'))
 end_a = role('study library end A, member unassigned')
 end_b = role('study library end B, member unassigned')
 native_library = Scene.duplex([end_a, Segment('paired bisulfite-derived insert', 'XXX...XXX', placeholder=True), end_b],
                              label='Native library class surviving AMPure cleanup',
                              unpaired=(end_a.name + "'", end_b.name + "'"))
 library=cleanup('final_cleanup',amp,'1.2xAMPure final cleanup',state=native_library,kind=K.LIBRARY)
 loading=g.product('loading_aliquot','Selected sequencing loading aliquot; volume unassigned',K.LIBRARY,state=library.state)
 remaining=g.product('library_remainder','Untransferred purified library stock; amount unassigned',K.LIBRARY,state=library.state)
 g.react('select_loading','Select sequencing loading aliquot',S.SPLIT,((library,R.TEMPLATE),),(loading,remaining),changes_molecule=False)
 g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Loading does not imply consumption of the whole physical stock. Amounts remain unassigned; no multi-sample pooling arrangement is inferred.'))
 acquisition_source='Wu et al. 2014, associated manuscript PMC4269366, Library generation Methods line 110'
 platform=g.input('hiseq_2500','Illumina HiSeq 2500',K.CONDITION,source=acquisition_source)
 loaded=g.product('loaded_library','Purified MAB-seq library contribution presented for acquisition',
                  K.LIBRARY,state=loading.state)
 g.react('load_library','Present the selected library for single-end acquisition',S.GENERIC,
         ((loading,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
         changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((platform.id,'load_library',loaded.id),acquisition_source)
 g.sequence(loaded,SequencingPlan(
     acquired_roles=('Read 1',),
     read_uses={'Read 1': 'Trim low-quality bases and adapter sequence, then align'},
     limitation=SEQUENCING_UNAVAILABLE))
 g.declare_reviewed_scope(('first_index_extension','first_universal_extension','round1_sam','round2_sam','kapa_components','select_loading','loading_aliquot','library_remainder','dna','lambda','repaired','endprep','repair','adapters','ligation_mix','ligated','ligate','adapter_cleanup_condition','adapter_cleanup_dna','adapter_cleanup_waste','adapter_cleanup','msssi','round1_conditions','protected1','methylate1','round1_purify_condition','round1_purify_dna','round1_purify_waste','round1_purify','round2_conditions','protected2','methylate2','round2_purify_condition','round2_purify_dna','round2_purify_waste','round2_purify','bisulfite_condition','converted','bisulfite','universal_primer','index_primer','kapa','preamplified','preamp','split_condition','qpcr_aliquot','retained_preamp','split_qpcr','measure_final_pcr_cycles','final_cycle_choice','amplified','final_pcr','final_cleanup_condition','final_cleanup_dna','final_cleanup_waste','final_cleanup'),g.authority)
 return g.require_publishable()

def render_page():
 from page import head,info
 from chemdraw import panel
 from protocol_views import assemble_page,WorkflowSection
 g=protocol_graph()
 return assemble_page(g,(head(TITLE),'<div class="wrap" data-protocol-complete="true">',f'<h1>{TITLE}</h1>',f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',info(SOURCE),
  '<h2>Protect ordinary CpG cytosines before conversion</h2>',
  '<p>Genome-scale MAB-seq ligates methylated adapters, then uses two rounds of M.SssI with SAM to protect unmodified CpG cytosines. Bisulfite treatment leaves a combined5fC/5caC signal reported as T. Five-cycle preamplification precedes qPCR-guided final amplification.</p>',
  info(CAVEAT),
  info("INFERRED — the documented NEB Set 1 example uses a modern E7335 primer table. The "
       "two first-copy panels derive compatible binding from the printed methylated adapters "
       "and inferred junction dA. The vendor reference reports a terminal phosphorothioate bond "
       "in each primer. The historical primer version and sample assignment remain open."),
  '<h2>Physical products and sequencing calls</h2>',
  '<p>The panels show alternative source-defined CpG classes, not particular genomic sequences.5fC gives U and5caC gives5caU; both are reported as T after amplification. A T call alone cannot distinguish those starting modifications. Incomplete protection or conversion contributes background; the diagrams establish neither perfect conversion nor a quantitative assay result. Non-CpG cytosines are outside this protection table.</p>',
  '<h2>Known methylated adapter orders</h2>','<seq>'+''.join(oligos())+'</seq>',
  panel(adapter_scene().rows(),caption='Printed methylated custom Y-adapter pair: twelve-base common core,3-primeT end, forward terminal phosphorothioate and reverse5-prime phosphate. A per-position5mC map and occupied genomic junction are not invented.'),
  '<h2>Source and reaction boundaries</h2>',
  '<p>This view uses the explicitly identified associated2014 author manuscript and published supplementary controls, without asserting full final-version equivalence. It starts with unenriched genomic DNA; optional ChIP enrichment, locus-specific four-round MAB and caMAB are separate routes. Each protection round is a compound schedule:25µL for4h, then25µL fresh same-concentration enzyme/SAM and8h; purification follows each round. ReadyMix catalyst, nucleotide and buffer classes come from the same named physical supply.</p>',
  '<h2>Read setup and aliquots</h2>',
  '<p>The 2014 associated manuscript reports HiSeq 2500 single-end 60 or 76 bases. The candidate Set 1 primer architecture is shown in the workflow. Exact study-era primer version, selected index, sequencing-primer molecules and acquired index mask remain unassigned. The qPCR aliquot stays separate from retained DNA; final library loading has an explicit untransferred stock remainder. No pool membership, read landing or index sequence is inferred from the kit name.</p>',
  WorkflowSection('Full preparation and molecular validation'),'</div>'))

def selftest():
 import re
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();src=Source(sources_root()/HERE.parent.name/'nbt.3073_PMC4269366.xml.txt','associated manuscript genome-scale Methods')
 if have(c,src,label='MAB custom adapter original'):
  t=re.sub(r'\s+','',src.path.read_text())
  c('forward source polymer with final phosphorothioate',ADAPTER_F[:-1]+'*'+ADAPTER_F[-1] in t,True)
  c('reverse source polymer with5Phos','/5Phos/'+ADAPTER_R in t,True)
 g=protocol_graph();render_page()
 c('SAM remains a molecular contribution in each source round',[any(p.material=='round'+str(n)+'_sam' and p.role is R.STRUCTURAL for p in g.steps['methylate'+str(n)].inputs) for n in (1,2)],[True,True])
 c('one actual ReadyMix supply creates its component inventory',[p.material for p in g.steps['kapa_components'].inputs],['kapa'])
 c('final amplification uses produced nucleotide inventory',any(p.material=='kapa_nt' for p in g.steps['final_pcr'].inputs),True)
 c('Assayed material terminates separately',g.terminals['qpcr_assayed'].disposition,Disposition.QC)
 c('Final PCR receives the measured cycle choice', 'final_cycle_choice' in
   {entry.material for entry in g.steps['final_pcr'].inputs}, True)
 c('sequencing consumes the loaded library',tuple(g.sequencing),('loaded_library',))
 c('instrument handoff receives the selected aliquot',g.steps['load_library'].inputs[0].material,'loading_aliquot')
 c('untransferred library survives loading',g.terminals['library_remainder'].disposition,Disposition.UNRESOLVED)
 c.report()
