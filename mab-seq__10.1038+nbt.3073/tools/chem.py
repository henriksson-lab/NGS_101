"""Genome-scale MAB-seq: CpG-qualified physical products and reported bases."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, oligo, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S, Disposition, Terminal
from protocol_model import molecule, role
PAGE_FILE='mab-seq.html'
TITLE='MAB-seq — CpG protection before bisulfite conversion'
NOTES='01_mab-seq.html'
SOURCE=('<a href="https://doi.org/10.1038/nbt.3073">Wu et al. (2014)</a>, '
        'Online Methods and Supplementary Table 1.')
SUMMARY=('This route starts with H3K4me1-enriched ChIP DNA. Custom methylated Y adapters '
         'flank the insert through both protection rounds and bisulfite conversion. '
         'Indexed and universal PCR primers supply the sequencing-library ends.')
CAVEAT=('The published whole-genome route applies the first protection round before shearing '
        'and adapter ligation. The selected ChIP route ligates adapters before both rounds. '
        'The Methods call the adapters 5mC-methylated without a position map; every C is drawn as '
        '5mC (INFERRED) because the unconverted Set 1 primers must still anneal after bisulfite. '
        'The paper does not report which Set 1 i7 index each library used.')
ADAPTER_F=il.TRUSEQ_READ1
ADAPTER_R=il.NEBNEXT_ARM_READ2
INITIAL=('C','5mC','5hmC','5fC','5caC')
PROTECTED=('5mC','5mC','5hmC','5fC','5caC')
CONVERTED=('5mC','5mC','unassigned bisulfite derivative of 5hmC','U','5caU')
REPORTED=('C','C','C','T','T')
@dataclass(frozen=True)
class CpGState:
 stage:str
 adapters:bool=False
 def rows(self):
  sc = Scene()
  current = "5mC" if self.stage == "protected" else "C"
  insert = [role("genomic flank"), Segment(current + " at representative CpG", "C"),
            Segment("CpG neighboring G", "G"), role("genomic flank")]
  if self.adapters:
   left, _, junction, right = FIRST_COPY.template
   insert = [left, *insert, junction, right]
  sc.strand("insert", insert, label="Representative initially unmethylated CpG")
  return sc.rows()


SET1_MANUAL = "NEB E7335 vendor manual v8.0_6/24, p. 5, Set 1 primer table"
SET1_FEATURE = feature("mab_i7", "sample_index", "whitelist",
                       whitelist=SET1_MANUAL, note="Six-base E7335 Set 1 index. The paper does not report which member each library used.")


def pcr_references():
 forward = Construct((
    Segment("P5 extension", il.NEBNEXT_UNIVERSAL_PRIMER[:-len(ADAPTER_F)], "p5", inferred=True),
    Segment("Read 1 priming arm", ADAPTER_F, "r1", inferred=True),
 ), name="Set 1 universal primer")
 reverse = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7", "NNNNNN", "cbc", feature=SET1_FEATURE, inferred=True),
    Segment("E7335 reverse priming arm", il.TRUSEQ_READ2, "r2", inferred=True),
 ), name="Set 1 indexed primer family")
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
FINAL_LIBRARY = SECOND_COPY.product("representative Set 1 ChIP MAB-seq library")
FINAL_CAPTION = "Inferred Set 1 library ends and Read 1 entry for H3K4me1 ChIP MAB-seq"


def set1_geometry(template, amplicon_id):
 return PCRGeometry.exact(
    template,
    PCRPrimer("Set 1 universal primer", SECOND_COPY.primer.top(), len(ADAPTER_F), inferred=True),
    PCRPrimer("Set 1 indexed primer family", FIRST_COPY.primer.top(), len(ADAPTER_R) + 1, inferred=True),
    statement="Inferred from the named NEBNext Set 1 primers (standard vendor sequences) and the published "
              "adapter overlaps. The paper does not report which i7 index member was used.", amplicon_id=amplicon_id)


def indexed_duplex():
 return Scene.duplex(tuple(FINAL_LIBRARY),
                     unpaired=tuple(part.name + "'" for part in FINAL_LIBRARY if part.is_role_token()))


READ_PRIMERS = sp.standard_primers(FINAL_LIBRARY, ("Read 1",))
SEQUENCING_LIMIT = ("The TruSeq-family Read 1 contact is inferred from the adapter and Set 1 primer "
                    "geometry. The paper reports single-end 60 or 76 bp reads but not the i7 index word "
                    "or whether an index read was acquired.")

def adapter_scene():
 sc=Scene();core=ADAPTER_F[-13:-1]
 sc.strand('forward',[Segment('forward Y arm',ADAPTER_F[:-13]),Segment('paired core',core),Segment('terminal T','T')],label='methylated custom forward',mod3='final bond phosphorothioate')
 sc.anneal('reverse',[Segment('reverse paired core',ADAPTER_R[:12]),Segment('reverse Y arm',ADAPTER_R[12:])],to='forward',pair=('reverse paired core','paired core'),label='methylated custom reverse',mod5='5Phos',unpaired=('reverse Y arm',))
 sc.note('forward','Methods: 5mC-methylated adapters, no position map. INFERRED — every C is 5mC, as the unconverted Set 1 primers must anneal after bisulfite. Letters keep the printed base identities.')
 sc.ligation_end('forward','terminal T',kind='cohesive',polarity='3-prime',owner='adapter')
 return sc

def oligos():return (oligo('methylated adapter forward',[Segment('forward',ADAPTER_F)],mods='5mC-methylated (INFERRED: every C is 5mC); final phosphorothioate bond'),oligo('methylated adapter reverse',[Segment('reverse',ADAPTER_R)],mods='5Phos; 5mC-methylated (INFERRED: every C is 5mC)'))

def protocol_graph():
 g=ProtocolGraph(TITLE, authority="Wu et al. (2014) published Online Methods, ChIP MAB-seq, and Supplementary Table 1",
                 representation="published_instance")
 dna=g.input('dna','H3K4me1-enriched ChIP DNA (200–500 ng)',K.MOLECULAR,state=CpGState('input'),primary=True)
 spike=g.input('lambda','unmethylated lambda control DNA,1:400',K.MOLECULAR,state=molecule('control DNA',(role('unmethylated lambda DNA'),)))
 end_source = g.authority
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
 ligated=g.product('ligated','methylated-adapter-ligated DNA',K.MOLECULAR,state=CpGState('input',True), inferred=True)
 g.react('ligate','Ligate methylated custom adapters before M.SssI',S.LIGATION,((repaired,R.TEMPLATE),(adapters,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),geometry=AdapterLigationGeometry.known(
    'cohesive',repaired.state,adapters.state,
    statement='The named NEBNext Ultra workflow and printed custom adapter are compatible with '
              'opposed insert 3′ dA ends. The later NEB E7370 manual, p. 2, is a compatibility '
              'reference only. Exact historical revision, genomic ends and occupied joins remain open.'))
 def cleanup(prefix,substrate,label,*,condition=None,kind=K.MOLECULAR):
  cond=g.input(prefix+'_condition',condition or label,K.CONDITION)
  retained=g.product(prefix+'_dna','retained DNA',kind,state=substrate.state,
                     chemical_state=substrate.chemical_state,inferred=substrate.inferred)
  waste=g.product(prefix+'_waste','discarded purification fractions',K.WASTE)
  g.react(prefix,label,S.CLEANUP,((substrate,R.TEMPLATE),(cond,R.CONDITION)),(retained,waste));g.discard(waste,'Source removes purification supernatants/washes; recovery efficiency unassigned.')
  return retained
 current=cleanup('adapter_cleanup',ligated,'Recover adapter-ligated DNA',condition='1.2× AMPure cleanup')
 enzyme=g.input('msssi','M.SssI CpG methyltransferase M0226M',K.CATALYST)
 methylation_source = g.authority
 for number,buffer in [(1,'Mg-free Tris/NaCl/EDTA'),(2,'NEBbuffer2 with10mMMgCl2')]:
  key = 'round'+str(number)
  cond=g.input(key+'_conditions',buffer+' for the initial 25 µL, 4 h incubation',K.CONDITION)
  sam=g.input(key+'_sam','SAM contribution to the initial M.SssI reaction',K.MOLECULAR)
  treated=g.product(key+'_initial','DNA and reaction material after the initial incubation',
                    K.MOLECULAR,state=CpGState('protected',True), inferred=True)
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
                     K.MOLECULAR,state=native_scene,chemical_state=native,inferred=True)
 g.react('bisulfite','Convert source-qualified CpG substrate classes',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(bs,R.CONDITION)),(converted,))
 forward=g.input('universal_primer','NEBNext Set 1 universal primer (vendor reference)',
                 K.OLIGO,state=SECOND_COPY.primer,inferred=True,source=SET1_MANUAL)
 reverse=g.input('index_primer','NEBNext Set 1 indexed primer family (the paper does not report its i7 index)',
                 K.OLIGO,state=FIRST_COPY.primer,inferred=True,source=SET1_MANUAL)
 kapa_stock=g.input('kapa','KAPA HiFi Uracil+ HotStart ReadyMix for the preamplification and final PCR',K.MOLECULAR)
 kapa=g.product('kapa_enzyme','Polymerase component of the ReadyMix',K.CATALYST)
 kapa_nt=g.product('kapa_nt','Nucleotide component of the ReadyMix',K.MOLECULAR)
 kapa_buffer=g.product('kapa_buffer','Buffer component of the ReadyMix',K.CONDITION)
 g.react('kapa_components', 'View co-present components of the same ReadyMix', S.GENERIC,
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
 second=g.product("second_pcr_copy","first copy with both PCR-derived ends",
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
          (kapa_buffer,R.CONDITION)),(pre,),geometry=set1_geometry(second.chemical_state, "preamplified"))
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
 amp=g.product('amplified','scaled-up PCR products',K.MOLECULAR,state=indexed_duplex(),
               chemical_state=retained.chemical_state,inferred=True)
 g.react('final_pcr','INFERRED geometry — scaled-up PCR at qPCR-determined cycle count',S.PCR,((retained,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(kapa,R.CATALYST),(kapa_nt,R.STRUCTURAL),(kapa_buffer,R.CONDITION),(cycles,R.CONDITION)),(amp,),geometry=set1_geometry(retained.chemical_state, 'amplified'))
 library=cleanup('final_cleanup',amp,'Recover the amplified sequencing library',
                 condition='1.2× AMPure cleanup',kind=K.LIBRARY)
 loading=g.product('loading_aliquot','Selected sequencing loading aliquot; volume unassigned',K.LIBRARY,state=library.state,
                   chemical_state=library.chemical_state,inferred=True)
 remaining=g.product('library_remainder','Untransferred purified library stock; amount unassigned',K.LIBRARY,state=library.state,
                   chemical_state=library.chemical_state,inferred=True)
 g.react('select_loading','Select sequencing loading aliquot',S.SPLIT,((library,R.TEMPLATE),),(loading,remaining),changes_molecule=False)
 g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Loading does not imply consumption of the whole physical stock. Amounts remain unassigned; no multi-sample pooling arrangement is inferred.'))
 acquisition_source='Wu et al. (2014), publisher Supplementary Table 1 and associated accepted manuscript acquisition Methods'
 platform=g.input('hiseq_2500','Illumina HiSeq 2500',K.CONDITION,source=acquisition_source)
 loaded=g.product('loaded_library','Purified MAB-seq library contribution presented for acquisition',
                  K.LIBRARY,state=loading.state,chemical_state=loading.chemical_state,inferred=True)
 g.react('load_library','Present the selected library for single-end acquisition',S.GENERIC,
         ((loading,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
         changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((platform.id,'load_library',loaded.id),acquisition_source)
 g.sequence(loaded,SequencingPlan(
     library=loaded.chemical_state,
     primers=READ_PRIMERS,
     acquired_roles=('Read 1',),
     read_uses={'Read 1': 'include'},
     unassigned_roles=('Index 1 (i7)',),
     limitation=SEQUENCING_LIMIT))
 g.declare_reviewed_scope(('first_index_extension','first_universal_extension','round1_sam','round2_sam','kapa_components','select_loading','loading_aliquot','library_remainder','dna','lambda','repaired','endprep','repair','adapters','ligation_mix','ligated','ligate','adapter_cleanup_condition','adapter_cleanup_dna','adapter_cleanup_waste','adapter_cleanup','msssi','round1_conditions','protected1','methylate1','round1_purify_condition','round1_purify_dna','round1_purify_waste','round1_purify','round2_conditions','protected2','methylate2','round2_purify_condition','round2_purify_dna','round2_purify_waste','round2_purify','bisulfite_condition','converted','bisulfite','universal_primer','index_primer','kapa','preamplified','preamp','split_condition','qpcr_aliquot','retained_preamp','split_qpcr','measure_final_pcr_cycles','final_cycle_choice','amplified','final_pcr','final_cleanup_condition','final_cleanup_dna','final_cleanup_waste','final_cleanup'),g.authority)
 return g.require_publishable()

def render_page():
 from page import head, info, table
 from chemdraw import panel, protocol_graph_panels
 from protocol_views import SequencingReadout, SourceRead, assemble_page

 graph = protocol_graph()
 readout = SequencingReadout(
     "loaded_library", caption=FINAL_CAPTION,
     note="The H3K4me1 libraries use a single genomic read. A T call at CpG sites combines "
          "signal from 5fC and 5caC. Incomplete protection can also produce T calls.",
     reads=(SourceRead("Read 1", "60 or 76", "Bisulfite-derived genomic sequence. Trim low-quality "
                       "bases and adapters before mapping.", "include"),),
 ).render(graph)
 return assemble_page(graph, (
     head(TITLE), '<div class="wrap" data-protocol-complete="true">',
     f'<h1>{TITLE}</h1>', info(SOURCE),
     f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
     '<a href="#sequencing-readout">Sequencing readout</a></p>',
     '<h2>From ChIP DNA to the indexed library</h2>',
     info(SUMMARY),
     protocol_graph_panels(
         graph, collapse_precursors=True,
         first_view=(("final_cleanup_dna", "repaired"),),
     ),
     readout,
     '<details><summary>CpG chemistry and expected sequencing calls</summary>',
     table(("Starting CpG base", "After protection", "Physical product after bisulfite",
            "Expected call"), zip(INITIAL, PROTECTED, CONVERTED, REPORTED)),
     '</details>',
     '<details><summary>Methylated adapter and Set 1 PCR primer orders</summary>',
     '<seq>', *oligos(),
     oligo("Set 1 universal primer", tuple(SECOND_COPY.primer), mods="final phosphorothioate bond"),
     oligo("Set 1 indexed primer family", tuple(FIRST_COPY.primer), mods="final phosphorothioate bond"),
     '</seq>',
     panel(adapter_scene().rows(),
           caption="Printed methylated adapter pair with a twelve-base paired core and 3′ dT."),
     info(CAVEAT), '</details></div>',
 ))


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
 c('ChIP input retained; no whole-genome input mixed into the route', g.materials['dna'].label,
   'H3K4me1-enriched ChIP DNA (200–500 ng)')
 plan = g.sequencing['loaded_library']
 c('PCR-derived ends have the Set 1 P5 and P7 terminal sequences',
   (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7))),
   (True, True))
 c('unknown study index retains the six-base Set 1 window',
   [(part.feature.id, part.top) for part in plan.library if part.feature],
   [('mab_i7', 'NNNNNN')])
 c('the terminal retains the post-PCR molecular state through cleanup and allocation',
   plan.library is g.materials['amplified'].chemical_state and
   g.materials['loaded_library'].state is g.materials['amplified'].state, True)
 c('sequencing consumes the loaded library',tuple(g.sequencing),('loaded_library',))
 c('instrument handoff receives the selected aliquot',g.steps['load_library'].inputs[0].material,'loading_aliquot')
 c('untransferred library survives loading',g.terminals['library_remainder'].disposition,Disposition.UNRESOLVED)
 c.report()
