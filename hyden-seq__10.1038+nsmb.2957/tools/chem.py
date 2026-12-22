"""Original alkaline HydEn-seq; 3-prime-phosphatase-minus PNK is explicit."""
from dataclasses import replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp,complement_segments,panel
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer
from protocol_graph import ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,SequencingPlan,MolecularRelation
from protocol_model import molecule,role
from protocol_graph import Terminal,Disposition
from protocol_views import assemble_page
from page import head,info
PAGE_FILE='hyden-seq.html';TITLE='HydEn-seq — hydrolytic 5-prime end capture';NOTES='01_hyden-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nsmb.2957">Clausen et al.(2015)</a>, associated manuscript PMC4351163 and publisher SupplementaryTable1,renderedpage4.'
SUMMARY='Alkaline hydrolysis creates DNA 5′OH ends. 3′-phosphatase-minus PNK phosphorylates them; T4 RNA ligase attaches a 5′amine-blocked adapter. Random-hexamer adapter priming, T7 DNA synthesis and indexed PCR produce the library.'
CAVEAT='INFERRED — fragment assemblies are derived from source oligos; genomic sequence and random priming positions remain unassigned. Source Table1 labels first indexed row ARC78, whereas associated-manuscript Methods names ARC79; this graph uses unambiguous ARC84 example ACATCG. Index lengths vary across source members. ARC76random6 is priming degeneracy,notUMI. Native ends and background can contribute; an aligned end is not automatically a newly incorporated rNMP. Complete publishedVOR and source-linked original details remain unreviewed.'
A=il.TRUSEQ_READ1;B=il.TRUSEQ_READ2
ARC76=B+'N'*6;ARC77=revcomp(B);P5=il.NEBNEXT_UNIVERSAL_PRIMER;I7='ACATCG';P7=il.P7+I7+B
F=Construct([Segment('ARC49',P5)])
RPR=Construct([Segment('P7',il.P7),Segment('ARC84index',I7,'cbc',feature=feature('hyden_i7','sample_index','fixed')),Segment('ARC84arm',B)])
# The ARC76 random hexamer pairs with six genomic bases; their complement is copied
# into the template top strand as the last genomic bases before the adapter arm.
GENOMIC=role('captured genomic DNA downstream of the hydrolyzed rNMP')
HEXAMER_SITE=Segment('genomic bases under the ARC76 random hexamer','N'*6,inferred=True)
TEMPLATE=Construct([Segment('ARC140',A),GENOMIC,HEXAMER_SITE,Segment('opposite adapter arm',revcomp(B))],name='INFERRED — second-strand template')
GEO=PCRGeometry.exact(TEMPLATE,PCRPrimer('ARC49',P5,len(A)),PCRPrimer('ARC84',P7,len(B)),statement='Source primer polymers and locally derived entry arms; entire genomic role preserved.')
assert GEO.forward_hit.end==len(A) and GEO.reverse_hit.start==len(A)+len(GENOMIC)+len(HEXAMER_SITE)
FINAL_LIBRARY=Construct(tuple(replace(s,inferred=True,top=s.top.upper() if s.feature else s.top) for s in (*F,GENOMIC,HEXAMER_SITE,*complement_segments(tuple(RPR)))),name='INFERRED — ARC84 HydEn reference')
FINAL_CAPTION='INFERRED — source ARC84 example, whole genomic interval retained between exact primer arms. No source study-index assignment or universal fragment length implied.'
SEQ_PRIMERS=();SEQUENCING_UNAVAILABLE='Source HiSeq2500 paired-end50; exact loaded run primers/index mask and selected experiment assignment remain unassigned.'
SEQUENCING_ENDING = (
    'Both acquired mates are trimmed and aligned together. Mate 1 is reused for failed paired alignment. '
    'The 15-base cutoff applies after trimming. Read 5′ ends report captured DNA downstream of hydrolysis, '
    'and the computational count shift places the inferred rNMP one base upstream.'
)
READ_SPECS = (
    sp.read_spec('Read 1', 50, 'Captured DNA 5′ boundary downstream of hydrolysis', 'include'),
    sp.read_spec('Index 1 (i7)', 'unassigned', 'ARC84 carries the six-base index ACATCG', 'undetermined'),
    sp.read_spec('Read 2', 50, 'Opposite fragment end defined by random priming', 'include'),
)
def end_state(label,*,rna=False):
 sc=Scene();sc.strand('dna',[role('genomic DNA fragment; end position unassigned')],label=label)
 if rna:sc.strand('rna',[role('possible RNA carryover/hydrolysis fragments; fate quantified neither here nor by DNA diagram')],label='separate RNA material')
 return sc

def adapter_pool():
 sc=Scene();sc.strand('arc76',[Segment('ARC76arm',B),Segment('random6','N'*6)],label='ARC76;last2bondsphosphorothioate')
 sc.anneal('arc77',[Segment('ARC77',ARC77)],to='arc76',pair=('ARC77','ARC76arm'),label='ARC77;last2bondsphosphorothioate')
 return sc

def geometry():
 sc=Scene();sc.strand('arc140',[Segment('ARC140',A)],label='ARC140',mod5='AmMC6')
 sc.strand('dna',[role('DNA downstream of hydrolysis')],label='phosphorylated DNA',mod5='5Phos',mod3='phosphate-ended class retained')
 sc.ligation_end('arc140','ARC140',kind='single-strand',polarity='3-prime',owner='adapter')
 sc.ligation_end('dna','DNA downstream of hydrolysis',kind='single-strand',polarity='5-prime',owner='substrate')
 return AdapterLigationGeometry.known('single-strand',sc,statement='Source ARC1403-OH accepts DNA5-P after3-phosphatase-minusPNK; ARC1405-amine prevents a free5-OH reagent end.')

def oligos():return (oligo('ARC140',[Segment('ARC140',A)],mods='5AmMC6'),oligo('ARC76',[Segment('ARC76',ARC76)],mods='last2phosphorothioatebonds'),oligo('ARC77',[Segment('ARC77',ARC77)],mods='last2phosphorothioatebonds'),oligo('ARC49',[Segment('ARC49',P5)]),oligo('ARC84',[Segment('ARC84',P7)]))
def validate_pcr_reference(graph):
 # Shared PCR_PRODUCT presently interprets ALL structural inputs as primers,
 # including molecular nucleotide supplies. Keep those supplies truthfully
 # typed; validate this relation against actual OLIGO ports and actual output.
 step=graph.steps['pcr'];geom=step.geometry
 actual_primers=[graph.materials[p.material].state for p in step.inputs if p.role is R.STRUCTURAL and graph.materials[p.material].kind is K.OLIGO]
 templates=[graph.materials[p.material].state for p in step.inputs if p.role is R.TEMPLATE]
 outputs=[graph.materials[o].state for o in step.outputs]
 if len(actual_primers)!=2 or sorted(x.top() for x in actual_primers)!=sorted((geom.forward.sequence,geom.reverse.sequence)):
  raise ValueError('Actual HydEn PCR oligo contributors differ from declared binding geometry')
 if len(templates)!=1 or templates[0].top()!=geom.template.top():
  raise ValueError('Actual HydEn PCR template differs from binding geometry')
 expected=geom.forward.sequence+templates[0].top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(geom.reverse.sequence)
 if len(outputs)!=1 or outputs[0].top()!=expected:
  raise ValueError('Actual HydEn PCR output loses or changes a contributing polymer')

def protocol_graph():
 g=ProtocolGraph(TITLE,representation='published_instance',authority='Original HydEn-seq Methods; publisherTable1,selectedARC84')
 dna=g.input('dna','MasterPure-extracted yeast DNA;noRNaseA treatment',K.MOLECULAR,state=end_state('starting preparation',rna=True),primary=True)
 def op(i,label,kind,substrate,reagent,state,*,rk=K.CONDITION,rr=R.CONDITION):
  reagent=g.input(i+'_reagent',reagent,rk)
  out=g.product(i+'_product',label,K.MOLECULAR,state=state)
  g.react(i,label,kind,((substrate,R.TEMPLATE),(reagent,rr)),(out,));return out
 def clean(i,substrate,label,*,state=None,kind=K.MOLECULAR):
  reagent=g.input(i+'_condition',label,K.CONDITION);out=g.product(i+'_dna','recovered DNA',kind,state=substrate.state if state is None else state);w=g.product(i+'_waste','removed purification fractions',K.WASTE)
  g.react(i,label,S.CLEANUP,((substrate,R.TEMPLATE),(reagent,R.CONDITION)),(out,w));g.discard(w,'Physical source purification; no quantitative purity/recovery guarantee.');return out
 hydro=op('hydrolyze','KOHhydrolysis0.3M55C2h',S.CHEMICAL_CONVERSION,dna,'0.3MKOH,55C2h',end_state('DNA5-OH and blocked3-phosphate classes after hydrolysis',rna=True))
 current=clean('ethanol',hydro,'ethanol precipitation',state=end_state('hydrolyzed DNA target class; RNA-removal completeness unassigned'))
 current=op('heat1','Heat85C3min',S.THERMAL_TREATMENT,current,'85C3min',current.state)
 ready_end = Scene()
 ready_end.strand('dna',[role('DNA downstream of hydrolysis')],label='Phosphorylated DNA target class',
                  mod5='5Phos',mod3='hydrolysis phosphate class')
 ready_end.ligation_end('dna','DNA downstream of hydrolysis',kind='single-strand',
                        polarity='5-prime',owner='substrate')
 current=op('phosphorylate','Phosphorylate the target 5′ hydroxyl while retaining the 3′ phosphate class',
            S.PHOSPHORYLATION,current,'10 U 3′-phosphatase-minus T4 PNK at 37 °C for 30 minutes',
            ready_end,rk=K.CATALYST,rr=R.CATALYST)
 current=op('inactivate_pnk','Heat-inactivate T4 PNK before bead recovery',S.THERMAL_TREATMENT,
            current,'65 °C for 20 minutes',current.state)
 g.declare_reviewed_scope(('inactivate_pnk_reagent','inactivate_pnk'),
                          'Published HydEn-seq Methods, phosphorylation and bead purification')
 current=clean('pnk_cleanup',current,'HighPrepPCRbeads')
 current=op('heat2','Heat85C3min beforeRNA-ligase capture',S.THERMAL_TREATMENT,current,'85C3min',current.state)
 donor_scene=Scene()
 donor_scene.strand('arc140',[Segment('ARC140',A)],label='ARC140 adapter',mod5='AmMC6')
 donor_scene.ligation_end('arc140','ARC140',kind='single-strand',polarity='3-prime',owner='adapter')
 a=g.input('arc140','ARC1405-amine/C6 adapter',K.ADAPTER,state=donor_scene,chemical_state={'5_prime':'amino group via C6 linker; source /5AmMC6/','3_prime':'source unmodified DNA3OH interpretation'})
 ligase=g.input('rna_ligase','10 U T4 RNA ligase',K.CATALYST)
 ligation_conditions = g.input('rna_ligation_conditions',
                               '25% PEG 8000 and 1 mM cobalt hexammine, overnight at room temperature',
                               K.CONDITION)
 donor = a.state.strands['arc140']
 acceptor = current.state.strands['dna']
 joined_state = Scene()
 joined_state.strand('joined', (*donor.segs, *acceptor.segs),
                     label='Selected ARC140-ligated DNA',
                     mod5=donor.mod5, mod3=acceptor.mod3)
 joined_state.junction('joined', donor.segs[-1].name, acceptor.segs[0].name,
                       'ARC140 3′ hydroxyl joined to the DNA 5′ phosphate')
 joined=g.product('joined','ARC140-ligated target DNA',K.MOLECULAR,state=joined_state)
 g.react('capture','Ligate ARC140 to the phosphorylated DNA end',
         S.LIGATION, ((current, R.TEMPLATE), (a, R.STRUCTURAL), (ligase, R.CATALYST),
                      (ligation_conditions, R.CONDITION)), (joined,), geometry=AdapterLigationGeometry.known(
                          "single-strand",current.state,a.state,statement=geometry().statement))
 g.declare_reviewed_scope(('rna_ligation_conditions',),
                          'Published HydEn-seq Methods and Supplementary Table 1, ARC140')
 current=clean('ligation_cleanup',joined,'HighPrepPCRbeads')
 current=op('heat3','Heat85C3min before second-strand adapter',S.THERMAL_TREATMENT,current,'85C3min',current.state)
 pool=g.input('second_strand_adapter','preannealedARC76/ARC77',K.ADAPTER,state=adapter_pool(),chemical_state={'ARC76':'two terminal phosphorothioate bonds; N6 priming degeneracy, not UMI','ARC77':'two terminal phosphorothioate bonds'})
 primed=g.product('primed','random-primed genomic template class;coordinatesunassigned',K.MOLECULAR,state=current.state)
 retained=g.product('retained_adapter','Same-tube retained ARC76/77 primer components, not fresh stock or physical fraction',K.ADAPTER,state=pool.state,chemical_state=pool.chemical_state)
 g.react('anneal','AnnealARC76/ARC77for5minroomtemperature; template and retained adapter components are same tube',S.HYBRIDIZATION,((current,R.TEMPLATE),(pool,R.STRUCTURAL)),(primed,retained))
 synthesis_nt=g.input('synthesis_nucleotides','Aggregate nucleotide-containing supplies for source T7 synthesis; formulation/dose/packaging unassembled',K.MOLECULAR)
 t7=g.input('t7','T7DNApolymerase4U',K.CATALYST)
 filled=g.product('filled','INFERRED — second-strand end architecture',K.MOLECULAR,state=TEMPLATE,inferred=True)
 g.react('second_strand','INFERRED — T7second-strand synthesis fromsource adapter',S.EXTENSION,((primed,R.TEMPLATE),(retained,R.STRUCTURAL),(t7,R.CATALYST),(synthesis_nt,R.STRUCTURAL)),(filled,))
 current=clean('second_cleanup',filled,'HighPrepPCRbeads')
 f=g.input('arc49','ARC49PCRprimer',K.OLIGO,state=F);r=g.input('arc84','ARC84PCRprimer example',K.OLIGO,state=RPR);kapa_stock=g.input('kapa_stock','Source KAPA HiFi Hotstart ReadyMix; one actual prepared mix addition, volume/cycles unassigned',K.MOLECULAR)
 kapa=g.product('kapa','Copresent ReadyMix polymerase component',K.CATALYST)
 kapa_nt=g.product('kapa_nucleotides','Copresent ReadyMix nucleotide component; concentration unassigned',K.MOLECULAR)
 kapa_buffer=g.product('kapa_buffer','Copresent ReadyMix buffer component',K.CONDITION)
 g.react('kapa_components','Inventory components of one source ReadyMix addition',S.GENERIC,((kapa_stock,R.TEMPLATE),),(kapa,kapa_nt,kapa_buffer),changes_molecule=False)
 amp=g.product('amp','INFERRED — ARC84PCRreference',K.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
 g.react('pcr','INFERRED — indexedPCRwithARC49/ARC84example',S.PCR,((current,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(kapa,R.CATALYST),(kapa_nt,R.STRUCTURAL),(kapa_buffer,R.CONDITION)),(amp,),geometry=GEO)
 validate_pcr_reference(g)
 library=clean('final_cleanup',amp,'HighPrepPCRbeads before pooling',kind=K.LIBRARY)
 def select(i,stock,label):
  chosen=g.product(i+'_selected',label,stock.kind,state=stock.state)
  rest=g.product(i+'_remaining','Untransferred stock; amount/future use unassembled',stock.kind,state=stock.state)
  g.react(i,label,S.SPLIT,((stock,R.TEMPLATE),),(chosen,rest))
  g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source transfer/pooling amounts unresolved; remaining stock outside selected contribution.'))
  return chosen
 own=select('own_pool_aliquot',library,'Selected represented ARC84 library contribution; volume unassigned')
 others=g.input('other_library_stocks','Actual other source libraries for sequencing pool; indices, stock quantities and whole polymers unassembled',K.LIBRARY)
 other=select('other_pool_aliquots',others,'Actual other library aliquots; multiplicity/volumes unassigned')
 pooled=g.product('sequencing_pool','Source library pool; ARC84 is representative component only, other members unexpanded',K.LIBRARY,state=own.state)
 g.react('library_pool','Pool actual library contributions after purification',S.POOL,((own,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,))
 library=select('loading',pooled,'Selected source pool for HiSeq2500; loading amount unassigned')
 acquisition_source='Clausen et al. 2015, associated manuscript PMC4351163, HydEn-seq Methods line 134'
 platform=g.input('hiseq_2500','Illumina HiSeq 2500',K.CONDITION,source=acquisition_source)
 loaded=g.product('loaded_library','Selected HydEn-seq pool presented for paired-end acquisition',
                  K.LIBRARY,state=library.state)
 g.react('load_library','Present the selected pool for paired-end sequencing',S.GENERIC,
         ((library,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
         changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((platform.id,'load_library',loaded.id),acquisition_source)
 g.sequence(loaded,SequencingPlan(
     library=FINAL_LIBRARY, read_lengths={'Read 1': 50, 'Read 2': 50},
     acquired_roles=('Read 1', 'Read 2'),
     read_uses={'Read 1': 'Trim and align as a pair; reuse mate 1 when paired alignment fails',
                'Read 2': 'Trim and align as a pair'},
     limitation=SEQUENCING_UNAVAILABLE+' The 15-base cutoff applies after trimming.'))
 g.declare_reviewed_scope(ADDITIONAL_REVIEWED_SCOPE+('dna','hydrolyze_reagent','hydrolyze_product','hydrolyze','ethanol_condition','ethanol_dna','ethanol_waste','ethanol','heat1_reagent','heat1_product','heat1','phosphorylate_reagent','phosphorylate_product','phosphorylate','pnk_cleanup_condition','pnk_cleanup_dna','pnk_cleanup_waste','pnk_cleanup','heat2_reagent','heat2_product','heat2','arc140','rna_ligase','joined','capture','ligation_cleanup_condition','ligation_cleanup_dna','ligation_cleanup_waste','ligation_cleanup','heat3_reagent','heat3_product','heat3','second_strand_adapter','primed','anneal','t7','filled','second_strand','second_cleanup_condition','second_cleanup_dna','second_cleanup_waste','second_cleanup','arc49','arc84','kapa','amp','pcr','final_cleanup_condition','final_cleanup_dna','final_cleanup_waste','final_cleanup'),g.authority)
 return g.require_publishable()
ADDITIONAL_REVIEWED_SCOPE=('retained_adapter','synthesis_nucleotides','kapa_stock','kapa_nucleotides','kapa_buffer','kapa_components','own_pool_aliquot_selected','own_pool_aliquot_remaining','own_pool_aliquot','other_library_stocks','other_pool_aliquots_selected','other_pool_aliquots_remaining','other_pool_aliquots','sequencing_pool','library_pool','loading_selected','loading_remaining','loading')

def render_page():
 from chemdraw import duplex_rows, protocol_graph_panels

 g=protocol_graph().require_publishable()
 library = g.sequencing["loaded_library"].library
 unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
 return assemble_page(g,(head(TITLE),'<div class="wrap" data-protocol-complete="true"><h1>HydEn-seq</h1>',info(SOURCE),
 '<p>This view of the original assay follows genomic DNA from wild-type yeast. The paper '
 'uses WT.1 to map coverage of endogenous mitochondrial DNA.</p>',
 '<p class="research-notes"><a href="'+NOTES+'">Research notes</a></p>',
 '<h2 id="sequencing-readout">Sequencing readout</h2>',
 sp.read_spec_table(READ_SPECS, "The associated manuscript reports HiSeq 2500 paired-end 50-base reads. "
                    "The 15-base cutoff applies after trimming. The 5′ DNA boundary can reflect a "
                    "hydrolyzed rNMP, native end or other background. The analysis shifts counts "
                    "one base upstream to infer an rNMP position."),
 panel(duplex_rows(library, label="library", unpaired=unpaired),
       caption="Inferred ARC84 indexed duplex. The example index is a source primer member, "
               "with sample assignment open."),
 '<p>The Methods name ARC79 where Supplementary Table 1 prints ARC78. '
 'This diagram uses the unambiguous ARC84 member.</p>',
 '<h2>How a genomic DNA 5′ end becomes a sequencing boundary</h2>',
 '<p>Hydrolysis exposes a 5′ hydroxyl. Phosphorylation lets ARC140 attach at that end. '
 'Random priming makes the complementary strand with its opposite adapter arm. PCR adds the sample index.</p>',
 protocol_graph_panels(g, collapse_precursors=True, first_view=(
     ("hydrolyze_product", "dna"),
     ("phosphorylate_product", "heat1_product"),
     ("joined", "heat2_product"),
     ("filled", "heat3_product"),
     ("amp", "second_cleanup_dna"),
 )),
 '<details><summary>Second-strand adapter, source oligos and limits</summary>',
 info(CAVEAT),
 panel(g.materials['second_strand_adapter'].state.rows(), caption='Source ARC76/77 pairing. The N6 end primes at random genomic positions; its six-base contact becomes the last genomic bases before the Read 2 arm.'),
 '<seq>',''.join('<p>'+row+'</p>' for row in oligos()),'</seq></details>',
 '</div>'))


def selftest():
 import re
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();source=Source(sources_root()/HERE.parent.name/'nsmb.2957_41594_2015_BFnsmb2957_MOESM6_ESM.pdf.txt','publisherTable1renderedpage4')
 if have(c,source,label='HydEnTable1'):
  t=re.sub(r'\s+','',source.path.read_text())
  for n,x in [('ARC140','/5AmMC6/'+A),('ARC76',B+'NNNN*N*N'),('ARC77',ARC77[:-2]+'*'+ARC77[-2]+'*'+ARC77[-1]),('ARC49',P5),('ARC84',P7)]:c('source '+n,x in t,True)
 g=protocol_graph();render_page()
 ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
 c('synthesis uses retained adapter from annealing','retained_adapter' in ports('second_strand'),True)
 c('no fresh adapter added at synthesis','second_strand_adapter' in ports('second_strand'),False)
 c('synthesis nucleotide contribution','synthesis_nucleotides' in ports('second_strand'),True)
 c('PCR uses one ReadyMix nucleotide component','kapa_nucleotides' in ports('pcr'),True)
 c('ReadyMix components derive from single stock',ports('kapa_components'),('kapa_stock',))
 c('pool has actual other source libraries','other_pool_aliquots_selected' in ports('library_pool'),True)
 c('own normalized transfer remainder retained',g.terminals['own_pool_aliquot_remaining'].disposition is Disposition.UNRESOLVED,True)
 c('loading remainder retained',g.terminals['loading_remaining'].disposition is Disposition.UNRESOLVED,True)
 c('ARC140 source chemical modification','C6' in g.materials['arc140'].chemical_state['5_prime'],True)
 c('no publication gate problems',g.publication_problems(),[])
 altered=protocol_graph()
 altered.materials['arc49']=replace(altered.materials['arc49'],state=Construct([Segment('wrong actual primer','ACGT')]))
 try:validate_pcr_reference(altered)
 except ValueError:rejected=True
 else:rejected=False
 c('actual primer-port mutation rejected despite unchanged geometry',rejected,True)
 altered=protocol_graph()
 altered.materials['amp']=replace(altered.materials['amp'],state=Construct([Segment('wrong actual product','ACGT')]))
 try:validate_pcr_reference(altered)
 except ValueError:rejected=True
 else:rejected=False
 c('actual product mutation rejected despite unchanged geometry',rejected,True)
 c.report()
