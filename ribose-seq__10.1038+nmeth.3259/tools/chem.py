"""Source-local AtRNL terminal chemistry; never pretends the substrate has3-OH."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,oligo,circle_rows,revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from circular import CircularizationGeometry, ClosedCircle
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot,DetailView,Disposition,Terminal,InputRole as R,MaterialKind as K,ProtocolGraph,SequencingPlan,StepKind as S
from protocol_model import molecule,role
PAGE_FILE='ribose-seq.html'
TITLE='Ribose-seq — cyclic-phosphate capture and ribonucleotide-bearing circles'
NOTES='01_ribose-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nmeth.3259">Koh et al. (2015)</a>, associated manuscript PMC4686381; <a href="https://doi.org/10.1038/s41592-019-0505-9">2019 Addendum and corrected Supplementary Table8</a>.'
SUMMARY='Restriction fragments receive a UMI-bearing adapter before alkaline cleavage at embedded ribonucleotides. AtRNL closes compatible fragments; T5 removes unclosed DNA and Tpt1 removes the residual junction2-prime phosphate before PCR.'
CAVEAT='INFERRED — circle segment order is derived from the source adapters and reaction scheme; genomic intervals and ribonucleotide identity are unassigned. AtRNL substrate2-prime/3-prime chemistry is declared explicitly; no free3-primeOH circle helper is used. The2019 Addendum corrects upstream/downstream context plots, Table4 and reverse-strand offsets; those analysis claims are not taken from the uncorrected2015 version. Exact circular-PCR strand assembly and loaded run primers remain unassembled. Adaptor.S has20bases plus terminal amine; Am is not a21st nucleotide.'
L_FIXED='AGATCGGAAGAGCGTCGTGTAGGGAAAGAGGGAGTTCAGACGTGTGCTCTTCCGATCTAGCCAGCGCAGACCGTGAGGT'
SHORT='CCTCACGGTCTGCGCTGGCT'
UMI=feature('ribose_umi','umi','random')
INDEX=feature('ribose_i7','sample_index','fixed')
INDEXES=('CGTGAT','ACATCG','GCCTAA','TGGTCA')
PCR2=il.NEBNEXT_UNIVERSAL_PRIMER
PCR1_ARM=il.TRUSEQ_READ2[:-1]
PCR1=il.P7+INDEXES[0]+PCR1_ARM
PCR2_CIRCLE_FOOTPRINT = 30
CIRCLE_REFERENCE=Construct((Segment('UMI','N'*8,'umi',placeholder=True,feature=UMI,inferred=True),Segment('long adapter',L_FIXED,'r1',inferred=True),role('genomic DNA upstream of captured rNMP'),role('retained terminal rNMP; base identity unassigned')),name='INFERRED — captured circle reference order')
@dataclass(frozen=True)
class RiboseState:
 topology:str
 terminal_chemistry:str
 junction_2prime_phosphate:bool=False
 linear_debris:bool=False
 tpt1_carryover:bool=False
 possible_carryover:bool=False
 reference:Construct=CIRCLE_REFERENCE
 def __post_init__(self):
  if self.topology not in {'linear','circle'}:raise ValueError('unknown Ribose topology')
  if self.topology=='linear' and self.junction_2prime_phosphate:raise ValueError('unclosed fragment cannot have a ligation-junction phosphate')
 def rows(self):
  if self.topology=='circle':
   rows=circle_rows(self.reference,'AtRNL junction; '+('residual2-primeP' if self.junction_2prime_phosphate else '2-primeP removed by Tpt1'))
   if self.linear_debris:rows.extend(molecule('digestion products still in tube',(role('T5-generated linear DNA digestion fragments; not covalently incorporated in circle'),)).rows())
   if self.tpt1_carryover:
    rows.extend(molecule('soluble reaction material',
                         (role('NAD-derived products and residual reagents'),)).rows())
   if self.possible_carryover:
    rows.extend(molecule('Possible retained companion material',
                         (role('Residual linear DNA or soluble remnants; recovery unassigned'),)).rows())
   return rows
  sc=Scene();sc.strand('linear',list(self.reference),label='INFERRED — rNMP-bearing linear reference',mod5='5Phos',mod3=self.terminal_chemistry)
  sc.note('linear','Compatible rNMP end classes are distinct from nonproductive3-primeP and other linear backgrounds; exact fractions unassigned.')
  return sc.rows()
FINAL_LIBRARY=Construct((role('PCR2-derived end; circular amplification assembly unassigned'),Segment('eight UMI cycles','N'*8,'umi',placeholder=True,feature=UMI),role('captured rNMP and upstream DNA, reported as reverse-complement sequence'),Segment('selected sample index',INDEXES[0],'cbc',feature=INDEX),role('PCR1-derived opposite end; exact strand assembly unassigned')),name='Ribose library roles; printed index1 example')
FINAL_CAPTION='Role-level library with source-established eight-cycle UMI and printed Index1 example; full circular-PCR product is not declared sequence-exact.'
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE='MiSeq50-cycle single-end run; exact acquired index mask and loaded run-primer oligos are not assigned. PCR primers are source-known, but full circular-template PCR geometry remains unassembled.'
SOURCE_OLIGO_EXCEPTIONS={'short_adapter':'Rendered corrected Table8 has20-base Adaptor.S followed by-Am(amine). Shared scraper incorrectly consumes the A in Am as base21; local source test checks exact20-base-Am notation and long/PCR polymers.'}

def adapter_scene():
 sc=Scene()
 sc.strand('long',[Segment('UMI','N'*8,'umi',placeholder=True,feature=UMI),Segment('unpaired long adapter',L_FIXED[:-21]),Segment('paired adapter core',L_FIXED[-21:-1]),Segment('terminal T','T')],label='Adaptor.L',mod5='5Phos')
 sc.anneal('short',[Segment('short adapter',SHORT)],to='long',pair=('short adapter','paired adapter core'),label='Adaptor.S',mod5='5Phos',mod3='amine')
 sc.ligation_end('long','terminal T',kind='cohesive',polarity='3-prime',owner='adapter')
 return sc

def primer_copy_references(reference=CIRCLE_REFERENCE):
    """Connect the printed contacts on a conditional, single-traversal window."""
    umi, adapter, _, _ = reference
    footprint = PCR2_CIRCLE_FOOTPRINT
    # Open a display window at the edge of the PCR.2 contact. Its end
    # bounds the drawing rather than fixing where the circular copy stops.
    circle_window = Construct([
        Segment("Far side of Adaptor.L", adapter.top[footprint:], "r2", inferred=True),
        Segment("Unknown genomic interval (schematic width)", "X" * 24, placeholder=True),
        Segment("Captured ribonucleotide position", "N", placeholder=True),
        umi,
        Segment("PCR.2 contact on Adaptor.L", adapter.top[:footprint], "r1", inferred=True),
    ], name="Conditional circle window across the capture junction")
    pcr2_extension = PrimerExtension(
        circle_window, Construct([Segment("PCR.2", PCR2)], name="Printed PCR.2"),
        footprint, "If PCR.2 copies through the junction and reaches the distal Adaptor.L arc, "
        "the window yields a DNA copy spanning the UMI and captured-ribonucleotide position.")
    first_copy = pcr2_extension.product("Conditional first PCR.2 copy")
    distal_copy = revcomp(adapter.top[footprint:])
    pcr1_footprint = next(
        length for length in range(len(PCR1_ARM), 0, -1)
        if distal_copy.endswith(revcomp(PCR1_ARM[-length:]))
    )
    pcr1_extension = PrimerExtension(
        first_copy, Construct([
            Segment("P7", il.P7, "p7"),
            Segment("Printed Index 1", INDEXES[0], "cbc", feature=INDEX),
            Segment("PCR.1 arm", PCR1_ARM, "r2"),
        ], name="Printed PCR.1 Index 1 example"),
        pcr1_footprint, "PCR.1 uses the copied distal Adaptor.L contact on this "
        "conditional PCR.2 product. Actual copy endpoints remain open.")
    return pcr2_extension, pcr1_extension


def oligos():
 rows=[oligo('Adaptor.L',[Segment('UMI','N'*8,'umi',placeholder=True,feature=UMI),Segment('long fixed sequence',L_FIXED)],mods='5Phos'),oligo('Adaptor.S',[Segment('short adapter',SHORT)],mods='5Phos;3-prime amine')]
 rows.extend(oligo('PCR.1.Index'+str(i+1),[Segment('P7',il.P7),Segment('printed index',x,'cbc',feature=feature('ribose_i7','sample_index','fixed')),Segment('PCR1 arm',PCR1_ARM)]) for i,x in enumerate(INDEXES))
 return (*rows,oligo('PCR.2',[Segment('PCR2',PCR2)]))

def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Koh2015 associated manuscript library Methods and sequencing; corrected2019 Table8; Addendum',representation='published_instance')
 dna=g.input('dna','yeast genomic DNA with embedded ribonucleotides',K.MOLECULAR,state=molecule('genomic substrate',(role('DNA with embedded rNMP sites; positions unassigned'),)),primary=True)
 restriction=g.input('restriction_enzymes','SspI,DraI,EcoRV; overnight37C',K.CATALYST)
 insert = Segment('Unassigned genomic duplex interval', 'XXXXXXXX', placeholder=True)
 blunt = Scene.duplex([insert], label='Selected blunt restriction fragment')
 fragments = g.product('fragments', 'Restriction fragments, 500–3000 bp', K.MOLECULAR, state=blunt)
 g.react('restrict','Restriction-fragment genomic DNA before end labeling',S.DIGESTION,((dna,R.TEMPLATE),(restriction,R.CATALYST)),(fragments,))
 klenow=g.input('klenow','Klenow exo-minus;37C30min',K.CATALYST)
 datp=g.input('datp','Source dATP for A-tailing; concentration unassigned',K.MOLECULAR)
 a_tailed_view = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphate=True),
                                label='Selected dA-tailed restriction fragment')
 tailed = g.product('a_tailed', 'A-tailed genomic fragments', K.MOLECULAR, state=a_tailed_view)
 g.react('a_tail','A-tail restriction fragments',S.TAILING,((fragments,R.TEMPLATE),(klenow,R.CATALYST),(datp,R.STRUCTURAL)),(tailed,))
 def clean(prefix,template,label,*,kind=K.MOLECULAR,retained_state=None,chemical_state=None):
  reagent=g.input(prefix+'_condition',label,K.CONDITION)
  retained=g.product(prefix+'_retained','purified DNA',kind,state=template.state if retained_state is None else retained_state,
                     chemical_state=chemical_state)
  waste=g.product(prefix+'_waste','purification removed fractions',K.WASTE)
  g.react(prefix,label,S.CLEANUP,((template,R.TEMPLATE),(reagent,R.CONDITION)),(retained,waste));g.discard(waste,'Source purification removes supernatants/washes; exact recovery unassigned.')
  return retained
 current=clean('a_tail_cleanup',tailed,'QIAGEN spin-column cleanup')
 long_input=g.input('long_adapter','5-phosphorylated Adaptor.L',K.OLIGO,state=Construct((Segment('UMI','N'*8,'umi',placeholder=True,feature=UMI),Segment('long fixed sequence',L_FIXED))))
 short_input=g.input('short_adapter','Adaptor.S;5-phosphate,3-amine',K.OLIGO,state=Construct((Segment('short20nt',SHORT),)))
 adapter=g.product('adapters','preannealed Adaptor.L/Adaptor.S',K.ADAPTER,state=adapter_scene())
 g.react('anneal_adapters','Preanneal source Adaptor.L/Adaptor.S',S.HYBRIDIZATION,((long_input,R.TEMPLATE),(short_input,R.STRUCTURAL)),(adapter,))
 ligase=g.input('t4_ligase','T4DNA ligase;overnight15C',K.CATALYST)
 long_parts = adapter.state.strands['long'].segs
 short_parts = adapter.state.strands['short'].segs
 genomic, _ = current.state.strands['top'].segs
 genomic_bottom, bottom_tail = current.state.strands['bottom'].segs
 joined_view = Scene()
 joined_view.strand('long-adapter side', (*long_parts, genomic),
                    mod5='P', label='INFERRED — one adapter-bearing genomic end')
 joined_view.anneal('short-adapter side', (genomic_bottom, bottom_tail, *short_parts),
                    to='long-adapter side', pair=(genomic_bottom.name, genomic.name),
                    mod3='amine', label='Representative complementary strand')
 joined_view.junction('long-adapter side', long_parts[-1].name, genomic.name,
                      'Inferred seal to restriction-fragment 5′ phosphate')
 joined_view.junction('short-adapter side', bottom_tail.name, short_parts[0].name,
                      'Inferred seal to Adaptor.S 5′ phosphate')
 ligated=g.product('adapter_ligated','UMI-adapter-ligated genomic fragments',K.MOLECULAR,
                   state=joined_view,inferred=True)
 g.react('adapter_ligation','Attach UMI-bearing T-overhang adapter',S.LIGATION,((current,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),geometry=AdapterLigationGeometry.known('cohesive',current.state,adapter.state,statement='CorrectedTable8 and library Methods define20-bp core and3-primeT opposite source A-tail.'))
 current=clean('adapter_cleanup',ligated,'AMPure purification')
 alkali=g.input('alkali','0.3MNaOH,55C2h;neutralize and purify',K.CONDITION)
 cleaved=g.product('cleaved','rNMP-ended single-stranded fragments',K.MOLECULAR,state=RiboseState('linear','mixture:2-prime,3-primecyclicP /2-primeP /nonproductive3-primeP'))
 g.react('alkaline_cleave','Denature and cleave at embedded ribonucleotides',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(alkali,R.CONDITION)),(cleaved,))
 current=clean('alkali_cleanup',cleaved,'Neutralization and AMPure purification')
 atrnl=g.input('atrnl','AtRNL1µM;30C1h',K.CATALYST)
 atp=g.input('atp','Source ATP30µM in AtRNL reaction',K.MOLECULAR)
 circles=g.product('circles','AtRNL-closed rNMP-bearing circles with residual2-primeP',K.MOLECULAR,state=RiboseState('circle','closed',True))
 linear=g.product('unclosed','unclosed/nonproductive linear DNA',K.MOLECULAR,state=cleaved.state)
 g.react('close','AtRNL intramolecular closure of compatible end classes',S.CIRCULARIZATION,((current,R.TEMPLATE),(atrnl,R.CATALYST),(atp,R.STRUCTURAL)),(circles,linear),geometry=CircularizationGeometry.known('single-strand intramolecular ligation',statement='Source AtRNL uses ribonucleotide2-prime,3-primecyclicP/2-primeP substrates and5-primeP; no claim of a pre-existing3-primeOH terminus.'))
 cleanup_condition=g.input('post_atrnl_condition','AMPure purification following AtRNL',K.CONDITION)
 clean_circle=g.product('post_atrnl_circles','recovered circles after AtRNL cleanup',K.MOLECULAR,state=circles.state)
 clean_linear=g.product('post_atrnl_linear','remaining unclosed linear DNA after AtRNL cleanup',K.MOLECULAR,state=linear.state)
 clean_waste=g.product('post_atrnl_waste','AtRNL cleanup removed fractions',K.WASTE)
 g.react('post_atrnl_cleanup','AMPure purification after AtRNL; remaining linears retained for T5 treatment',S.CLEANUP,((circles,R.TEMPLATE),(linear,R.TEMPLATE),(cleanup_condition,R.CONDITION)),(clean_circle,clean_linear,clean_waste));g.discard(clean_waste,'Source AtRNL purification removes wash/supernatant fractions; does not establish complete removal of linear DNA.')
 t5=g.input('t5','T5exonuclease,37C2h',K.CATALYST)
 digested=g.product('exonuclease_resistant','One T5 reaction containing retained circles and digested linear material',K.MOLECULAR,
                    state=RiboseState('circle','closed',True,True))
 g.react('digest_linear','Degrade unclosed linear DNA while retaining circles',S.DIGESTION,((clean_circle,R.TEMPLATE),(clean_linear,R.TEMPLATE),(t5,R.CATALYST)),(digested,))
 tpt=g.input('tpt1','Tpt1 1µM;30C1h',K.CATALYST)
 nad=g.input('nad','Source NAD+10mM in Tpt1 reaction',K.MOLECULAR)
 dephos=g.product('dephosphorylated','Reaction containing circles with the junction phosphate removed',
                  K.MOLECULAR,state=RiboseState('circle','closed',False,True,True))
 g.react('remove_2prime_phosphate','Tpt1 removes residual junction 2′ phosphate',S.CHEMICAL_CONVERSION,((digested,R.TEMPLATE),(tpt,R.CATALYST),(nad,R.STRUCTURAL)),(dephos,))
 recovered_reference = dephos.state.reference
 closed_reference = ClosedCircle(recovered_reference, recovered_reference.segments[-1].name,
                                 recovered_reference.segments[0].name)
 current=clean('circle_cleanup',dephos,'Recover the circle preparation after Tpt1 cleanup',
               retained_state=RiboseState('circle','closed',possible_carryover=True,
                                          reference=recovered_reference),
               chemical_state=closed_reference)
 p1=g.input('pcr1','PCR.1.Index1 example; four source index choices',K.OLIGO,state=Construct([Segment('P7',il.P7),Segment('Index1',INDEXES[0],'cbc',feature=INDEX),Segment('PCR1 arm',PCR1_ARM)]))
 p2=g.input('pcr2','PCR.2',K.OLIGO,state=Construct([Segment('PCR2',PCR2)]))
 polymerase=g.input('polymerase','source alternative:Phusion or EconoTaq',K.CATALYST)
 amplified=g.product('amplified','circle-derived PCR library',K.MOLECULAR,state=FINAL_LIBRARY)
 g.react('pcr','INFERRED contact — amplify with PCR.1 and PCR.2',S.PCR,
         ((current,R.TEMPLATE),(p1,R.STRUCTURAL),(p2,R.STRUCTURAL),(polymerase,R.CATALYST)),
         (amplified,),geometry=StrandPCRGeometry(
             current.chemical_state,
             (PCRStrandContact('circle',p2.id,p2.state,PCR2_CIRCLE_FOOTPRINT),),
             'PCR.2 contacts the recovered circle on the Adaptor.L tract. '
             'Native occupancy, copy endpoints and the subsequent PCR.1 contact remain open.'))
 pcr2_extension, pcr1_extension = primer_copy_references(current.state.reference)
 g.annotate(DetailView('pcr', 'INFERRED — PCR.2 copies across the capture junction',
                       pcr2_extension.statement, state=pcr2_extension.rows()))
 g.annotate(DetailView('pcr', 'INFERRED — PCR.1 binds the conditional PCR.2 copy',
                       pcr1_extension.statement, state=pcr1_extension.rows()))
 daughter = Scene()
 daughter.strand('PCR.2 daughter', list(pcr2_extension.product()),
                 label='INFERRED — new linear PCR.2 copy, schematic interval')
 g.annotate(DetailView('pcr', 'INFERRED — first linear daughter from the circular template',
                       'PCR.1 can use the copied distal interval if the first strand reaches it. '
                       'The shown linear boundaries are a reference window, not native copy endpoints.',
                       state=daughter))
 page_aliquot=g.product('page_aliquot','Analytical aliquot for6%PAGE confirmation; amount unassigned',K.QC,state=amplified.state)
 retained_pcr=g.product('retained_pcr','PCR material retained for library purification',K.MOLECULAR,state=amplified.state)
 g.react('split_page','Reserve analytical PAGE aliquot and retain library material',S.SPLIT,((amplified,R.TEMPLATE),),(page_aliquot,retained_pcr),changes_molecule=False)
 gel = g.input('page_gel', '6% polyacrylamide gel', K.CONDITION)
 ladder = g.input('page_ladder', '100 bp DNA ladder in a separate reference lane', K.MOLECULAR)
 loaded_gel = g.product('page_separated', 'PAGE gel with separated library and reference lanes', K.QC)
 g.react('run_page', 'Separate the analytical DNA by PAGE alongside the size ladder',
         S.GENERIC, ((page_aliquot, R.TEMPLATE), (gel, R.CONDITION), (ladder, R.STRUCTURAL)),
         (loaded_gel,), changes_molecule=False)
 stain = g.input('page_stain', 'SYBR Gold and ultraviolet visualization', K.CONDITION)
 imaged_gel = g.product('page_imaged', 'Visualized analytical gel', K.QC)
 g.react('visualize_page', 'Stain and visualize the PAGE bands under ultraviolet light',
         S.GENERIC, ((loaded_gel, R.TEMPLATE), (stain, R.CONDITION)), (imaged_gel,),
         changes_molecule=False)
 g.mark_terminal(Terminal(imaged_gel.id, Disposition.QC, 'PAGE confirmation of the amplified material.'))
 g.declare_reviewed_scope(('page_gel', 'page_ladder', 'run_page', 'page_stain', 'visualize_page'),
                          'Associated manuscript PMC4686381, Library construction Methods')
 library=clean('final_cleanup',retained_pcr,'Post-PCR purification; source recovery unassigned',kind=K.LIBRARY)
 contribution=g.product('pool_contribution','Selected equimolar contribution of this library',K.LIBRARY,state=library.state)
 library_remainder=g.product('library_remainder','Untransferred purified library stock; amount unassigned',K.LIBRARY,state=library.state)
 g.react('select_pool_contribution','Select contribution for equimolar multi-library pool',S.SPLIT,((library,R.TEMPLATE),),(contribution,library_remainder),changes_molecule=False)
 g.mark_terminal(Terminal(library_remainder.id,Disposition.UNRESOLVED,'Untransferred library stock; selected contribution and residual amounts unassigned.'))
 others=g.input('other_libraries','Other indexed libraries for the source equimolar pool; members/counts unassigned',K.LIBRARY)
 pooled=g.product('pooled','Equimolar sequencing library pool',
                  K.LIBRARY,state=contribution.state)
 g.react('pool','Mix distinct indexed libraries',S.POOL,((contribution,R.TEMPLATE),(others,R.TEMPLATE)),(pooled,),changes_molecule=False)
 normalization=g.input('pool_normalization','Normalize the pooled libraries to 10 nM',K.CONDITION)
 normalized=g.product('normalized_pool','Normalized indexed library pool',K.LIBRARY,state=pooled.state)
 g.react('normalize_pool','Normalize the sequencing pool',S.GENERIC,
         ((pooled,R.TEMPLATE),(normalization,R.CONDITION)),(normalized,),changes_molecule=False)
 g.declare_reviewed_scope(('pool_normalization','normalize_pool'),g.authority)
 loading=g.product('loading_aliquot','Selected sequencing loading aliquot; volume unassigned',K.LIBRARY,state=normalized.state)
 pool_remainder=g.product('pool_remainder','Untransferred sequencing-pool stock; amount unassigned',K.LIBRARY,state=normalized.state)
 g.react('select_loading','Select aliquot from sequencing pool',S.SPLIT,((normalized,R.TEMPLATE),),(loading,pool_remainder),changes_molecule=False)
 g.mark_terminal(Terminal(pool_remainder.id,Disposition.UNRESOLVED,'The source reports pooled sequencing, not consumption of the entire physical stock. Loading and residual volumes unassigned.'))
 acquisition_source='Koh et al. 2015, associated manuscript PMC4686381, Library construction Methods line 113'
 platform=g.input('miseq','Illumina MiSeq, single-end 50 cycles',K.CONDITION,source=acquisition_source)
 loaded=g.product('loaded_library','Selected normalized library pool presented for sequencing',
                  K.LIBRARY,state=loading.state)
 g.react('load_library','Present the selected pooled library for acquisition',S.GENERIC,
         ((loading,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
         changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((platform.id,'load_library',loaded.id),acquisition_source)
 g.sequence(loaded,SequencingPlan(library=loaded.state,limitation=SEQUENCING_UNAVAILABLE,read_lengths={'Read 1':50},acquired_roles=('Read 1',),
                                 read_uses={'Read 1':'Extract the first eight cycles as the UMI, then map the genomic capture sequence'}))
 g.declare_reviewed_scope(('datp','atp','nad','split_page','page_aliquot','select_pool_contribution','library_remainder','other_libraries','pool','select_loading','pool_remainder','loading_aliquot','dna','restriction_enzymes','fragments','restrict','klenow','a_tailed','a_tail','a_tail_cleanup_condition','a_tail_cleanup_retained','a_tail_cleanup_waste','a_tail_cleanup','long_adapter','short_adapter','adapters','anneal_adapters','t4_ligase','adapter_ligated','adapter_ligation','adapter_cleanup_condition','adapter_cleanup_retained','adapter_cleanup_waste','adapter_cleanup','alkali','cleaved','alkaline_cleave','alkali_cleanup_condition','alkali_cleanup_retained','alkali_cleanup_waste','alkali_cleanup','atrnl','circles','unclosed','close','post_atrnl_condition','post_atrnl_circles','post_atrnl_linear','post_atrnl_waste','post_atrnl_cleanup','t5','exonuclease_resistant','digest_linear','tpt1','dephosphorylated','remove_2prime_phosphate','circle_cleanup_condition','circle_cleanup_retained','circle_cleanup_waste','circle_cleanup','pcr1','pcr2','polymerase','amplified','pcr','final_cleanup_condition','final_cleanup_retained','final_cleanup_waste','final_cleanup'),g.authority)
 return g.require_publishable()

def capture_walkthrough(graph):
 from chemdraw import MolecularState,Workflow

 states=graph.materials
 workflow=Workflow(MolecularState('A-tailed genomic fragments',
                                  tuple(states['a_tail_cleanup_retained'].state.rows())),
                   track_graph=False)
 for action, key, title in (
     ('Attach the UMI-bearing adapter', 'adapter_ligated', 'Adapter-bearing DNA duplex'),
     ('Cleavage at an embedded ribonucleotide exposes the capture end', 'cleaved',
      'Linear strand with the terminal ribonucleotide'),
     ('AtRNL closes compatible strands', 'circles', 'Circle with residual 2′ phosphate'),
     ('Select the circles and remove the residual junction phosphate', 'circle_cleanup_retained',
      'Circle recovered after linear DNA digestion and Tpt1 treatment'),
 ):
  workflow.react(action,states[key].state.rows(),name=title)
 library=states['final_cleanup_retained'].state
 workflow.react('Amplify and recover the library',molecule(library.name,tuple(library)).rows(),
                name='Library with assigned read content and partial molecular geometry')
 return workflow


def render_page():
 from page import head,info
 from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
 from protocol_views import assemble_page,WorkflowSection
 g=protocol_graph()
 plan=g.sequencing['loaded_library']
 final = molecule(plan.library.name, tuple(plan.library))
 return assemble_page(g, (
  head(TITLE), '<main class="wrap" data-protocol-complete="true">', f'<h1>{TITLE}</h1>',
  '<p>Map ribonucleotides embedded in yeast genomic DNA. '
  '<a href="https://doi.org/10.1038/nmeth.3259">Koh et al. (2015)</a>.</p>',
  '<h2 id="sequencing-readout">Sequencing readout</h2>',
  sp.read_spec_table((sp.read_spec('Read 1',plan.read_lengths['Read 1'],
      'First eight bases are the UMI. The remaining bases report the captured genomic strand in reverse-complement orientation.',
      'extract_then_include'),),
      'Illumina MiSeq single-end. The first aligned base after UMI removal identifies the captured ribonucleotide by its complement.'),
  panel(final.rows(), caption=FINAL_CAPTION),
  '<p>The six-base index shown is one printed PCR.1 order. Exact acquired index cycles, '
  'loaded primers and full circular-PCR geometry remain open.</p>',
  '<p>The 2019 Addendum corrects upstream/downstream context, Table 4 and reverse-strand '
  'analysis offsets. The read interpretation follows the corrected analysis.</p>',
  '<h2>Retained molecular route</h2>',
  workflow_panel(capture_walkthrough(g)),
  '<details><summary>Known adapter and primer orders</summary><seq>'+''.join(oligos())+'</seq>',
  panel(adapter_scene().rows(), caption='Source adapter pairing and 3′ T overhang. '
        'Adaptor.S has twenty nucleotides and a non-nucleotide 3′ amine.'),
  '</details>',
  '<details><summary>Full preparation, pooling, loading and reference contacts</summary>',
  f'<p>{SOURCE}</p>',
  info(CAVEAT),
  '<p>The workflow follows the associated 2015 manuscript and the corrected publisher supplement. '
  'Complete accepted/final-version equivalence remains unverified.</p>',
  WorkflowSection('Full preparation and molecular validation'),
  AnnotationSlot('after_workflow'), '</details>',
  '<details><summary>Independent analytical PAGE aliquot</summary>',
  workflow_panel(workflow_from_protocol_graph(g, 'page_imaged', stop_steps={'split_page'}), reference=True),
  '</details>',
  f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p></main>',
 ))


def selftest():
 import re
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();src=Source(sources_root()/'doi_10.1038+s41592-019-0505-9'/'s41592-019-0505-9_41592_2019_505_MOESM1_ESM.pdf.txt','corrected2019Table8, rendered page20 verified')
 if have(c,src,label='correctedTable8'):
  t=re.sub(r'\s+','',src.path.read_text())
  for label,seq in [('Adaptor.L','P-'+'N'*8+L_FIXED),('Adaptor.S20nt amine','P-'+SHORT+'-Am'),('PCR2',PCR2)]+[('PCR1.Index'+str(i+1),il.P7+x+PCR1_ARM) for i,x in enumerate(INDEXES)]:c('source '+label,seq in t,True)
 g=protocol_graph();render_page()
 c('source molecular cofactors remain explicit inputs',[(k,g.materials[k].kind) for k in ('datp','atp','nad')],[(k,K.MOLECULAR) for k in ('datp','atp','nad')])
 c('Tpt1 retains molecular NAD contribution',any(p.material=='nad' and p.role is R.STRUCTURAL for p in g.steps['remove_2prime_phosphate'].inputs),True)
 c('PAGE material terminates analytically',g.terminals['page_imaged'].disposition,Disposition.QC)
 c('sequencing consumes the library after instrument handoff',tuple(g.sequencing),('loaded_library',))
 c('instrument handoff receives the selected aliquot',g.steps['load_library'].inputs[0].material,'loading_aliquot')
 c('untransferred pool survives as an explicit terminal',g.terminals['pool_remainder'].disposition,Disposition.UNRESOLVED)
 c('selected pool is a physical combination, not a concatenated molecule',g.steps['pool'].kind,S.POOL)
 c.report()
