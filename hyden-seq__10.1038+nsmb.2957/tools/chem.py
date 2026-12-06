"""Original alkaline HydEn-seq; 3-prime-phosphatase-minus PNK is explicit."""
from dataclasses import replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp,complement_segments,MolecularState,Workflow,workflow_panel
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer
from protocol_graph import ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,SequencingPlan,MolecularRelation
from protocol_model import molecule,role
from protocol_graph import Terminal,Disposition
from protocol_views import WorkflowSection,assemble_page
from page import head,info
PAGE_FILE='hyden-seq.html';TITLE='HydEn-seq — hydrolytic 5-prime end capture';NOTES='01_hyden-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nsmb.2957">Clausen et al.(2015)</a>, associated manuscript PMC4351163 and publisher SupplementaryTable1,renderedpage4.'
SUMMARY='Alkaline hydrolysis creates DNA 5′OH ends. 3′-phosphatase-minus PNK phosphorylates them; T4 RNA ligase attaches a 5′amine-blocked adapter. Random-hexamer adapter priming, T7 DNA synthesis and indexed PCR produce the library.'
CAVEAT='INFERRED — fragment assemblies are derived from source oligos; genomic sequence and random priming positions remain unassigned. Source Table1 labels first indexed row ARC78, whereas associated-manuscript Methods names ARC79; this graph uses unambiguous ARC84 example ACATCG. Index lengths vary across source members. ARC76random6 is priming degeneracy,notUMI. Native ends and background can contribute; an aligned end is not automatically a newly incorporated rNMP. Complete publishedVOR and source-linked original details remain unreviewed.'
A=il.TRUSEQ_READ1;B=il.TRUSEQ_READ2
ARC76=B+'N'*6;ARC77=revcomp(B);P5=il.NEBNEXT_UNIVERSAL_PRIMER;I7='ACATCG';P7=il.P7+I7+B
F=Construct([Segment('ARC49',P5)])
RPR=Construct([Segment('P7',il.P7),Segment('ARC84index',I7,'cbc',feature=feature('hyden_i7','sample_index','fixed')),Segment('ARC84arm',B)])
TEMPLATE=Construct([Segment('ARC140',A),role('DNA downstream of hydrolyzed rNMP; random-primer extent unassigned'),Segment('opposite adapter arm',revcomp(B))],name='INFERRED — second-strand template')
GEO=PCRGeometry.exact(TEMPLATE,PCRPrimer('ARC49',P5,len(A)),PCRPrimer('ARC84',P7,len(B)),statement='Source primer polymers and locally derived entry arms; entire genomic role preserved.')
assert GEO.forward_hit.end==len(A) and GEO.reverse_hit.start==len(A)+len(TEMPLATE.segments[1])
FINAL_LIBRARY=Construct(tuple(replace(s,inferred=True,top=s.top.upper() if s.feature else s.top) for s in (*F,TEMPLATE.segments[1],*complement_segments(tuple(RPR)))),name='INFERRED — ARC84 HydEn reference')
FINAL_CAPTION='INFERRED — source ARC84 example, whole genomic interval retained between exact primer arms. No source study-index assignment or universal fragment length implied.'
SEQ_PRIMERS=();SEQUENCING_UNAVAILABLE='Source HiSeq2500 paired-end50; exact loaded run primers/index mask and selected experiment assignment remain unassigned.'
SEQUENCING_ENDING='Read5-prime ends report captured DNA downstream of hydrolysis. Source shifts counts one base upstream to infer rNMP coordinates; computational shift does not change molecular bases.'
READ_SPECS=(sp.read_spec('Read 1',50,'captured downstream DNA5-prime boundary','include'),sp.read_spec('Read 2',50,'opposite fragment/priming end','include'),sp.read_spec('Index 1 (i7)','unassigned','ARC84molecular six-base example ACATCG; acquiredmaskunassigned','undetermined'))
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
 current=op('phosphorylate','Phosphorylate the target 5′ hydroxyl while retaining the 3′ phosphate class',
            S.PHOSPHORYLATION,current,'10 U 3′-phosphatase-minus T4 PNK at 37 °C for 30 minutes',
            end_state('DNA5-P; hydrolysis3-phosphate class preserved'),rk=K.CATALYST,rr=R.CATALYST)
 current=op('inactivate_pnk','Heat-inactivate T4 PNK before bead recovery',S.THERMAL_TREATMENT,
            current,'65 °C for 20 minutes',current.state)
 g.declare_reviewed_scope(('inactivate_pnk_reagent','inactivate_pnk'),
                          'Published HydEn-seq Methods, phosphorylation and bead purification')
 current=clean('pnk_cleanup',current,'HighPrepPCRbeads')
 current=op('heat2','Heat85C3min beforeRNA-ligase capture',S.THERMAL_TREATMENT,current,'85C3min',current.state)
 a=g.input('arc140','ARC1405-amine/C6 adapter',K.ADAPTER,state=Construct([Segment('ARC140',A)]),chemical_state={'5_prime':'amino group via C6 linker; source /5AmMC6/','3_prime':'source unmodified DNA3OH interpretation'})
 ligase=g.input('rna_ligase','10 U T4 RNA ligase',K.CATALYST)
 ligation_conditions = g.input('rna_ligation_conditions',
                               '25% PEG 8000 and 1 mM cobalt hexammine, overnight at room temperature',
                               K.CONDITION)
 adapter_body = Segment('ARC140', A)
 genomic_end = role('captured DNA downstream of rNMP')
 joined_state = Scene()
 joined_state.strand('joined', (adapter_body, genomic_end),
                     label='Selected ARC140-ligated DNA', mod5='AmMC6')
 joined_state.junction('joined', adapter_body.name, genomic_end.name,
                       'ARC140 3′ hydroxyl joined to the DNA 5′ phosphate')
 joined=g.product('joined','ARC140-ligated target DNA',K.MOLECULAR,state=joined_state)
 g.react('capture','Ligate ARC140 to the phosphorylated DNA end',
         S.LIGATION, ((current, R.TEMPLATE), (a, R.STRUCTURAL), (ligase, R.CATALYST),
                      (ligation_conditions, R.CONDITION)), (joined,), geometry=geometry())
 g.declare_reviewed_scope(('rna_ligation_conditions',),
                          'Published HydEn-seq Methods and Supplementary Table 1, ARC140')
 current=clean('ligation_cleanup',joined,'HighPrepPCRbeads')
 current=op('heat3','Heat85C3min before second-strand adapter',S.THERMAL_TREATMENT,current,'85C3min',current.state)
 pool=g.input('second_strand_adapter','preannealedARC76/ARC77',K.ADAPTER,state=adapter_pool(),chemical_state={'ARC76':'two terminal phosphorothioate bonds; N6 priming degeneracy, not UMI','ARC77':'two terminal phosphorothioate bonds'})
 primed=g.product('primed','random-primed genomic template class;coordinatesunassigned',K.MOLECULAR,state=end_state('ARC76random6priming class;exactsiteunassigned'))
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
 g.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,limitation=SEQUENCING_UNAVAILABLE,read_lengths={'Read 1':50,'Read 2':50},acquired_roles=('Read 1','Read 2')))
 g.declare_reviewed_scope(ADDITIONAL_REVIEWED_SCOPE+('dna','hydrolyze_reagent','hydrolyze_product','hydrolyze','ethanol_condition','ethanol_dna','ethanol_waste','ethanol','heat1_reagent','heat1_product','heat1','phosphorylate_reagent','phosphorylate_product','phosphorylate','pnk_cleanup_condition','pnk_cleanup_dna','pnk_cleanup_waste','pnk_cleanup','heat2_reagent','heat2_product','heat2','arc140','rna_ligase','joined','capture','ligation_cleanup_condition','ligation_cleanup_dna','ligation_cleanup_waste','ligation_cleanup','heat3_reagent','heat3_product','heat3','second_strand_adapter','primed','anneal','t7','filled','second_strand','second_cleanup_condition','second_cleanup_dna','second_cleanup_waste','second_cleanup','arc49','arc84','kapa','amp','pcr','final_cleanup_condition','final_cleanup_dna','final_cleanup_waste','final_cleanup'),g.authority)
 return g.require_publishable()
ADDITIONAL_REVIEWED_SCOPE=('retained_adapter','synthesis_nucleotides','kapa_stock','kapa_nucleotides','kapa_buffer','kapa_components','own_pool_aliquot_selected','own_pool_aliquot_remaining','own_pool_aliquot','other_library_stocks','other_pool_aliquots_selected','other_pool_aliquots_remaining','other_pool_aliquots','sequencing_pool','library_pool','loading_selected','loading_remaining','loading')

def walkthrough():
 """Connected source-qualified class explanation; not another preparation graph."""
 def target(label,*,phosphate=False,adapter=False):
  sc=Scene();parts=([Segment('ARC140',A,'r1')] if adapter else [])+[role('downstream genomic DNA; end/extent unassigned',inferred=True)]
  sc.strand('target',parts,label=label,mod5='AmMC6' if adapter else ('5Phos' if phosphate else 'OH'))
  if adapter:sc.note('target','Sealed junction: ARC140 3′OH → captured DNA 5′P; genomic extent not to scale')
  return sc
 initial=Scene();initial.strand('genome',[role('genomic DNA with embedded rNMPs; sites and end chemistry unassigned')],label='Extracted DNA; RNA carryover possible')
 w=Workflow(MolecularState('0 · Extract yeast DNA without RNase A treatment',tuple(initial.rows())),track_graph=False)
 def add(action,sc,name,note):w.react(action,sc.rows(),name=name,note=note)
 hydro=target('Downstream fragment: new 5′OH')
 hydro.strand('upstream',[role('separate upstream DNA / hydrolyzed rNMP end class',inferred=True)],label='Upstream cleavage fragment; blocked 3′ phosphate class')
 add('1 · Alkaline hydrolysis: 0.3 M KOH, 55°C for 2 h',hydro,
     'INFERRED — end classes after cleavage at embedded ribonucleotides',
     'Use 1 µg extracted DNA. The downstream DNA begins immediately after the hydrolyzed rNMP and has a 5′OH. The other cleavage fragment remains a separate molecule. Native ends and RNA-derived material can also be present; no exact genomic cut map or recovery fraction is assigned.')
 add('2 · Ethanol precipitate, then heat 85°C for 3 min',target('Recovered downstream DNA, 5′OH'),
     'INFERRED — selected target class, not complete purified inventory',
     'Recover DNA and denature before end treatment. This panel follows the downstream capture substrate; omission of other products from this focused view does not claim their complete removal.')
 add('3 · Phosphorylate 5′OH with 3′-phosphatase-minus T4 PNK',target('Captured-end precursor: 5′P',phosphate=True),
     'INFERRED — DNA 5′OH → 5′P; blocked 3′ ends are not repaired here',
     '10 U PNK, 37°C for 30 min; 65°C for 20 min inactivation, then HighPrep PCR bead cleanup. The named enzyme lacks 3′-phosphatase activity. Do not substitute ordinary PNK and imply that the hydrolysis-associated blocked 3′ end becomes extendable.')
 ready=geometry().scenes[0]
 # AdapterLigationGeometry owns its actual ligation-ready scene; preserve it.
 add('4 · Heat 85°C for 3 min; add the 5′amine/C6 ARC140 adapter',ready,
     'Two separate ligation substrates before sealing',
     'ARC140 supplies a free 3′OH while captured DNA supplies 5′P. The adapter’s 5′ amino/C6 modification is source-declared and reduces unwanted adapter concatemer formation. These are not a double-stranded adapter or dA-tailed DNA ends.')
 add('5 · T4 RNA ligase seals ARC140 to the captured DNA 5′ end',target('ARC140–captured DNA reference',adapter=True),
     'INFERRED — source-supported adapter order and exact joined boundary',
     '10 U T4 RNA ligase, 25% PEG8000 and 1 mM CoCl3(NH3)6, overnight at room temperature. The bond joins adapter 3′OH to DNA 5′P. Purify with HighPrep PCR beads. Neither the ARC140 block nor this ligation repairs the far genomic end.')
 priming=target('Ligated substrate; genomic priming site unassigned',adapter=True)
 priming.strand('ARC76',[Segment('Read2 handle',B,'r2'),Segment('random hexamer','N'*6,placeholder=True,length_bp=6)],label='Incoming ARC76; terminal two phosphorothioate bonds')
 priming.anneal('ARC77',[Segment('ARC77',ARC77,'r2')],to='ARC76',pair=('ARC77','Read2 handle'),label='Incoming ARC77; terminal two phosphorothioate bonds')
 add('6 · Heat 85°C for 3 min; anneal preformed ARC76/77, room temperature 5 min',priming,
     'INFERRED — incoming adapter duplex; genomic footprint deliberately unassigned',
     'ARC77 pairs with ARC76’s fixed Read2 handle; its N6 3′ tail is available for random genomic priming. N6 is binding degeneracy, not a UMI. The exact complementary genomic site is not fabricated in this diagram; the adapter duplex pairing itself is computed from the published sequences.')
 second=Scene.duplex([replace(seg,inferred=True) for seg in TEMPLATE],unpaired=tuple(s.name+"'" for s in TEMPLATE if s.is_role_token()),label='INFERRED — second-strand reference')
 add('7 · T7 DNA polymerase synthesizes the second strand; bead purify',second,
     'INFERRED — source-derived Read1 / genomic / copied Read2 reference',
     'Use 4 U T7 DNA polymerase after adapter annealing. This is the conditional later primer-arm architecture already declared by the protocol; exact random priming sites, nucleotide formulation and occupied genomic products remain unassigned. The random primer-defined end is distinct from the captured hydrolysis end.')
 final=Scene.duplex(list(FINAL_LIBRARY),unpaired=tuple(s.name+"'" for s in FINAL_LIBRARY if s.is_role_token()),label='INFERRED — ARC84 indexed reference')
 w.pcr('8 · KAPA HiFi indexed PCR: ARC49 + ARC84 example', GEO, final.rows(),
     name='INFERRED — bounded indexed reference after both primer arms are copied', note=
     'ARC49 contributes the full P5/Read1 end. ARC84 is P7 + ACATCG + the Read2 arm; the opposite strand displayed here carries its complement. The conditional PCR geometry checks both footprints and the intervening genomic role. Cycle count is not assigned. ARC84 is a printed source example, not a reconstructed index assignment for all study samples.')
 add('9 · Bead purify, pool selected library aliquots and sequence',final,
     'INFERRED — same library class; paired-end 50-base source readout',
     'HighPrep cleanup precedes pooling. Selected amounts from this and other libraries form the sequencing pool; untransferred stocks remain separate in the full reaction graph. HiSeq 2500 paired-end 50-base acquisition is reported. Exact loaded run primers and index mask remain unassigned. Alignment-end counts are shifted one base upstream only during analysis to infer the original rNMP position.')
 return w


def render_page():
 g=protocol_graph().require_publishable()
 return assemble_page(g,(head(TITLE),'<div class="wrap" data-protocol-complete="true"><h1>HydEn-seq</h1>',info(SOURCE),'<p>'+SUMMARY+'</p>',info(CAVEAT),
 '<h2 id="preparation">Preparation, molecule by molecule</h2>',workflow_panel(walkthrough()),
 '<h2>Capture the hydrolysis-generated end</h2><p>Alkaline hydrolysis exposes DNA 5′OH ends. The source uses 3′-phosphatase-minus T4 PNK, preserving the hydrolysis-associated 3′phosphate class while installing 5′phosphate. T4 RNA ligase joins the 3′OH of ARC140 to that DNA 5′phosphate. ARC140 carries a 5′amine/C6 linker; it is not a free 5′OH adapter.</p>',
 '<h2>Source oligos</h2><seq>',''.join('<p>'+row+'</p>' for row in oligos()),'</seq>',
 '<h2>Library and read setup</h2><p>ARC76/77 is annealed once, then its retained primer component supports T7 DNA synthesis. Its N6 window is random priming, not a UMI. KAPA ReadyMix and ARC49/ARC84 amplify a source-indexed reference. Libraries are purified and actual selected contributions pooled for HiSeq 2500 paired-end 50-base sequencing. ARC84 (ACATCG) is a printed example, not a reconstructed study sample assignment; other pooled members, index read mask and occupied whole fragment remain unassigned.</p>',
 '<p>INFERRED — fragment positions and source-derived primer-arm assemblies are reference states, not an observed genomic molecule. The source shifts aligned end counts one base upstream computationally to infer the hydrolyzed rNMP. Native ends/background can also contribute; no molecular coordinate shift is drawn.</p>',
 '<details><summary>Full preparation workflow and unresolved chemistry</summary>',WorkflowSection('Alkaline hydrolysis → end capture → second strand → indexed library pool'),'</details>',
 '<p><a href="'+NOTES+'">Source notes and remaining questions</a></p></div>'))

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
