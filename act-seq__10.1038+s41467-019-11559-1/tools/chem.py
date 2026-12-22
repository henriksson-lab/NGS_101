"""Published bulk ACT-seq; corrected Supplementary Data2 owns all oligos."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import MolecularRelation, Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S, Terminal
from protocol_model import molecule, role

PAGE_FILE='act-seq.html'
TITLE='ACT-seq — published bulk antibody-guided chromatin tagmentation'
NOTES='01_act-seq.html'
SOURCE='<a href="https://doi.org/10.1038/s41467-019-11559-1">Carter et al. (2019)</a>, published bulk Methods and corrected Supplementary Data2; <a href="https://doi.org/10.1038/s41467-020-18309-8">2020 Author Correction</a>.'
SUMMARY=("The walkthrough starts with antibody-guided, adapter-loaded Protein A–Tn5 "
         "retained on native chromatin after washing. The bulk HiSeq 2500 run reports "
         "paired genomic reads; the paper prints neither cycle counts nor index "
         "acquisition. The printed PCR primers identify physical indexes in the "
         "example library.")
CAVEAT=('INFERRED — the A/B fragment-end assembly is derived from the printed adapters and PCR primers. Tn5 dimer composition, A/A and B/B frequencies and physical fates are unassigned. '
'This page represents bulk ACT-seq and the index pair printed in corrected Data2, not the separate iACT single-cell endpoint. '
'The published correction replaced duplicated Supplementary Data2 with the oligo workbook. The publisher workbook contains oligos; the local PMC mirror remains a stale mapping-statistics workbook. '
'Published bulk Methods print QIAquick Gel Extraction Kit catalog #28506. The July 2002 '
 'QIAGEN handbook lists 28704/28706 for that kit family. The graph shows the shared '
 'gel-dissolution and DNA-recovery sequence conditionally. The precise study kit stock is unassigned. '
 '<a href="https://kirschner.med.harvard.edu/files/protocols/QIAGEN_QIAquickSpin_EN.pdf">QIAGEN handbook</a>. '
 'The source’s single-cell Results describe 5000 cells per first well whereas Methods describe 10000; neither value is used to replace the bulk method.')
A=nx.S5+nx.ME
B=nx.S7+nx.ME
I5='TAGATCGC'
I7='CATGCCTA'
# Corrected workbook bulk library primers include the entire complex oligo.
P5=il.P5+I5+A
P7=il.P7+I7+B

def arm(name,seq,tag): return Segment(name,seq,tag,inferred=True)
def fragment(left=A,right=B):
 return Construct((arm('left adapter',left,'s5'),role('target-proximal genomic DNA'),arm('right adapter reverse complement',revcomp(right),'s7')),name='INFERRED — gap-filled fragment')
TEMPLATE=fragment()
FINAL_LIBRARY=Construct((arm('P5',il.P5,'p5'),Segment('printed i5',I5,'cbc',feature=feature('act_bulk_i5','sample_index','fixed'),inferred=True),arm('A',A,'s5'),role('target-proximal genomic DNA'),arm('B reverse complement',revcomp(B),'s7'),Segment('printed i7 reverse complement',revcomp(I7),'cbc',feature=feature('act_bulk_i7','sample_index','fixed'),inferred=True),arm('P7 reverse complement',il.P7_RC,'p7')),name='INFERRED — bulk A/B indexed library')
FINAL_CAPTION='INFERRED — productive A/B end assembly with the exact index pair printed in corrected Supplementary Data2; other index assignments and same-end product abundances are not implied.'
# Standard Illumina Nextera sequencing primers (inferred; HiSeq 2500 paired-end per bulk
# Methods). The A/B arms are the Nextera S5/S7 + ME sequences printed in corrected Data2.
SEQ_PRIMERS=sp.standard_primers(FINAL_LIBRARY)
SEQUENCING_UNAVAILABLE=('The paper reports HiSeq 2500 paired-end sequencing but prints neither read lengths '
                        'nor index acquisition. The drawn read primers are the standard Illumina Nextera '
                        'primers that land on the printed A/B arms (inferred); the printed PCR primers place '
                        'the two eight-base indexes, whose acquisition in the run is not reported.')
SEQUENCING_ENDING='HiSeq2500 paired-end sequencing (published Sequencing and data analysis).'


def adapters():
 sc=Scene()
 for name,seq in [('A',A),('B',B)]:
  sc.strand(name,[Segment(name+' entry',seq[:-len(nx.ME)],'s5'),Segment(name+' ME',nx.ME,'me')],label='source '+name)
  sc.anneal(name+' complement',[Segment(name+' MErev',nx.ME_RC,'me')],to=name,pair=(name+' MErev',name+' ME'),label='pMENTS',mod5='5Phos')
 return sc

def oligos():
 return tuple(oligo(n,[Segment(n,s)],mods=m) for n,s,m in [('pMENTS',nx.ME_RC,'5Phos'),('Bulk 5-prime complex',A,''),('Bulk 3-prime complex',B,''),('Bulk 5-prime library',P5,''),('Bulk 3-prime library',P7,'')])

def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Carter2019 published bulk Methods; corrected Data2; Author Correction2020')
 cells=g.input('cells','HEK293T cells; published bulk entry',K.BIOLOGICAL,state=molecule('cells',(role('chromatin DNA'),)),primary=True)
 perm=g.input('permeabilization','complex buffer; 10 min on ice',K.CONDITION)
 prepared=g.product('permeabilized','permeabilized cells',K.MOLECULAR,state=cells.state)
 g.react('permeabilize','Permeabilize and prepare 1000-cell aliquots',S.PERMEABILIZATION,((cells,R.TEMPLATE),(perm,R.CONDITION)),(prepared,))
 pool=g.input('adapters','corrected source adapter pool A/B, annealed with phosphorylated pMENTS',K.ADAPTER,state=adapters())
 enzyme=g.input(
     'pa_tnp', 'Purified His₆-tagged Protein A–Tn5 fusion from pET15bpATnp',
     K.MOLECULAR, source='Published ACT-seq Methods and Addgene deposit 121137.',
 )
 antibody=g.input('antibody','target-specific antibody',K.SELECTION)
 loaded=g.product('loaded','adapter-loaded PA-Tnp',K.MOLECULAR,state=adapters())
 g.react('load','Load complex adapters: 10 min at 25 C',S.BINDING,((pool,R.TEMPLATE),(enzyme,R.STRUCTURAL)),(loaded,))
 complexed=g.product('antibody_complex','preassembled antibody–PA-Tnp complex',K.MOLECULAR,state=loaded.state)
 g.react('complex_antibody','Bind antibody to loaded PA-Tnp: 60 min at 25 C',S.BINDING,((loaded,R.TEMPLATE),(antibody,R.SELECTION)),(complexed,))
 selection=g.input('target_binding','antibody-specific chromatin association and removal of unbound complexes',K.SELECTION)
 targeted_state=adapters()
 targeted_state.strand('chromatin',[role('chromatin DNA')],label='antibody-targeted chromatin; loaded adapters remain noncovalently associated')
 target=g.product('targeted','washed antibody-guided adapter-loaded PA-Tnp on chromatin',K.MOLECULAR,state=targeted_state)
 unbound=g.product('unbound','removed unbound complex',K.WASTE,state=molecule('removed complex',(role('unbound antibody and PA-Tnp adapter complexes'),)))
 g.react('target','Bind cells for 60 min at room temperature; three washes and rinse',S.AFFINITY_CAPTURE,((prepared,R.TEMPLATE),(complexed,R.STRUCTURAL),(selection,R.SELECTION)),(target,unbound));g.discard(unbound,'Published bulk washing removes unbound complex before Mg activation.')
 mg=g.input('magnesium','10 mM MgCl2; 30 min at 37 C',K.CONDITION)
 tagged=g.product('tagged','INFERRED — A/B-bearing gapped fragment class',K.MOLECULAR,state=molecule('gapped fragment',(role('A/B-bearing DNA with transposition gaps; strand geometry not assembled'),)),inferred=True)
 same_state=Scene()
 same_state.strand('aa',[role('A/A-bearing fragment')],label='possible A/A class')
 same_state.strand('bb',[role('B/B-bearing fragment')],label='possible B/B class')
 same=g.product('same_ends','INFERRED — same-end classes; fates unassigned',K.MOLECULAR,state=same_state,inferred=True)
 # The catalyst is already present in the washed complex.
 ready = g.product('tagmentation_input', 'Washed chromatin and adapter-loaded fusion',
                   K.MOLECULAR, state=target.state)
 catalytic = g.product('tn5_activity', 'Tn5 catalytic function of the retained fusion', K.CATALYST)
 g.react('target_components', 'Identify the transposase already present on washed chromatin',
         S.GENERIC, ((target,R.TEMPLATE),), (ready,catalytic), changes_molecule=False,
         source='Published ACT-seq Methods and Addgene deposit 121137.')
 g.react('tagment','INFERRED — end classes after source-reported Mg-activated tagmentation',
         S.TAGMENTATION,((ready,R.TEMPLATE),(ready,R.STRUCTURAL),(catalytic,R.CATALYST),
                         (mg,R.CONDITION)),(tagged,same))
 g.mark_terminal(Terminal(same.id,Disposition.UNRESOLVED,'A/A and B/B fragments carry the same printed arm at both ends. Only the bulk P5 or only the bulk P7 primer can amplify them, so their products lack one flow-cell arm and cannot give paired reads. The paper does not report how much of the pool they form.'))
 edta=g.input('stop_edta','Bulk Methods: EDTA contribution',K.MOLECULAR)
 sds=g.input('stop_sds','Bulk Methods: SDS contribution',K.MOLECULAR)
 protease=g.input('stop_pk','Bulk Methods: Proteinase K',K.CATALYST)
 stop_condition=g.input('stop_incubation','Source 60-minute incubation at 55 °C',K.CONDITION)
 stopped=g.product('stopped','Stopped tagmentation mixture after Proteinase K treatment',
                   K.MOLECULAR,state=tagged.state)
 g.react('stop','Quench transposition and digest protein in the same incubation',
         S.DEPROTEINIZATION,((tagged,R.TEMPLATE),(edta,R.STRUCTURAL),(sds,R.STRUCTURAL),
                             (protease,R.CATALYST),(stop_condition,R.CONDITION)),(stopped,))
 solvent=g.input('extraction_solvent','Source phenol/chloroform',K.MOLECULAR)
 phase=g.input('extraction_condition','Physical extraction and aqueous-phase transfer',K.CONDITION)
 aqueous=g.product('aqueous_dna','DNA-containing aqueous fraction',K.MOLECULAR,state=stopped.state)
 organic=g.product('extraction_waste','Excluded nonaqueous extraction fractions',K.WASTE)
 g.react('extract','Extract and retain aqueous DNA',S.EXTRACTION,
         ((stopped,R.TEMPLATE),(solvent,R.STRUCTURAL),(phase,R.CONDITION)),(aqueous,organic))
 g.discard(organic,'Outside the transferred aqueous fraction; exact partition remains open.')
 ethanol=g.input('precipitation_ethanol','Source ethanol for DNA precipitation',K.MOLECULAR)
 resuspend=g.input('resuspension_buffer','Source Tris pH 8.0 for pellet resuspension',K.CONDITION)
 recovered=g.product('recovered','Precipitated then resuspended tagmented DNA',
                     K.MOLECULAR,state=aqueous.state)
 precipitation_waste=g.product('precipitation_waste','Excluded precipitation supernatant',K.WASTE)
 g.react('precipitate','Precipitate the DNA and resuspend the pellet',
         S.CLEANUP,((aqueous,R.TEMPLATE),(ethanol,R.STRUCTURAL),(resuspend,R.CONDITION)),
         (recovered,precipitation_waste))
 g.discard(precipitation_waste,'Excluded during source DNA recovery.')
 mix=g.input('phusion_mix','Source Phusion High-Fidelity PCR Master Mix M0531S',K.MOLECULAR)
 polymerase=g.product('phusion','Phusion polymerase from the single prepared master mix',K.CATALYST)
 nucleotides=g.product('phusion_nts','dNTPs from the same prepared master mix',K.MOLECULAR)
 buffer=g.product('phusion_buffer','HF buffer from the same prepared master mix',K.CONDITION)
 g.react('phusion_components','Represent the supplied master mix contents',
         S.GENERIC,((mix,R.TEMPLATE),),(polymerase,nucleotides,buffer),changes_molecule=False)
 p5=g.input('p5_primer','printed bulk 5-prime library primer',K.OLIGO,state=Construct([Segment('P5 prefix',il.P5),Segment('printed i5',I5,'cbc',feature=feature('act_bulk_i5','sample_index','fixed')),Segment('A annealing arm',A)]))
 p7=g.input('p7_primer','printed bulk 3-prime library primer',K.OLIGO,state=Construct([Segment('P7 prefix',il.P7),Segment('printed i7',I7,'cbc',feature=feature('act_bulk_i7','sample_index','fixed')),Segment('B annealing arm',B)]))
 water=g.input('pcr_water','Source nuclease-free water in the bulk PCR setup',K.CONDITION)
 loaded=g.product('pcr_setup','One reaction containing recovered DNA, both primers and the master mix',
                  K.MOLECULAR,state=recovered.state)
 g.react('assemble_pcr','Combine the recovered DNA and all bulk PCR reagents before the initial hold',
         S.GENERIC,((recovered,R.TEMPLATE),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),
                    (polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),(buffer,R.CONDITION),
                    (water,R.CONDITION)),(loaded,),changes_molecule=False)
 filled=g.product('filled','INFERRED — A/B fragment and co-retained reagents after initial extension',
                  K.MOLECULAR,state=TEMPLATE,inferred=True)
 g.react('initial_extension','INFERRED — fill tagged DNA ends in the prepared PCR',
         S.EXTENSION,((loaded,R.TEMPLATE),(polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL)),(filled,))
 amplified=g.product('amplified','INFERRED — amplified bulk A/B library',K.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
 geometry=PCRGeometry.exact(filled.state,PCRPrimer('bulk P5',P5,anneal_nt=len(A)),PCRPrimer('bulk P7',P7,anneal_nt=len(B)),statement='Corrected Data2 full primers; derived A/B template; bulk Methods PCR.')
 g.react('pcr','INFERRED — add indexes and flow-cell arms to the A/B fragment',S.PCR,((filled,R.TEMPLATE),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),(polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL)),(amplified,),geometry=geometry,relations=(MolecularRelation.PCR_PRODUCT,))
 gel=g.input('gel','Source agarose gel for preparative size selection',K.SELECTION)
 selected_band=g.product('selected_band','Excised agarose fraction containing selected PCR products',
                         K.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
 off_band=g.product('off_band','Agarose outside the physical excision',K.WASTE)
 g.react('select_band','Excise fragments in the desired size range',S.SELECTION,
         ((amplified,R.TEMPLATE),(gel,R.SELECTION)),(selected_band,off_band),changes_molecule=False)
 g.discard(off_band,'Outside the selected gel fraction.')
 extraction_kit=g.input('gel_extraction_kit','QIAquick Gel Extraction Kit (published cat. #28506; see source limits)',K.CONDITION)
 dissolved=g.product('dissolved_gel','INFERRED — dissolved agarose carrying the selected library',
                     K.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
 g.react('dissolve_gel','Dissolve the excised agarose before DNA recovery',S.EXTRACTION,
         ((selected_band,R.TEMPLATE),(extraction_kit,R.CONDITION)),(dissolved,),
         changes_molecule=False,source='Conditional QIAquick kit-family handling; QIAGEN July 2002 pp. 23–27.')
 library=g.product('library','INFERRED — gel-purified bulk A/B library',K.LIBRARY,state=FINAL_LIBRARY,inferred=True)
 outside=g.product('outside_band','material outside excised gel band and purification washes',K.WASTE)
 g.react('gel_select','Recover DNA from the excised agarose fraction',S.EXTRACTION,
         ((dissolved,R.TEMPLATE),(extraction_kit,R.CONDITION)),(library,outside))
 g.discard(outside,'Residual gel and removed purification fractions.')
 g.sequence(library,SequencingPlan(library=FINAL_LIBRARY,primers=SEQ_PRIMERS,acquired_roles=("Read 1","Read 2"),
                                   read_uses={'Read 1':'include','Read 2':'include'},
                                   unassigned_roles=("Index 1 (i7)","Index 2 (i5)"),
                                   limitation=SEQUENCING_UNAVAILABLE))
 g.declare_reviewed_scope(('cells','permeabilization','permeabilized','permeabilize','adapters','pa_tnp','tn5_activity','antibody','loaded','load','antibody_complex','complex_antibody','target_binding','targeted','unbound','target','target_components','magnesium','tagged','same_ends','tagment','stop_edta','stop_sds','stop_pk','stop_incubation','stop','extraction_solvent','extraction_condition','aqueous_dna','recovered','extraction_waste','extract','precipitation_ethanol','resuspension_buffer','precipitate','phusion_mix','phusion_components','phusion','phusion_nts','phusion_buffer','pcr_water','assemble_pcr','pcr_setup','filled','initial_extension','p5_primer','p7_primer','amplified','pcr','gel','select_band','gel_extraction_kit','dissolve_gel','dissolved_gel','library','outside_band','gel_select'),g.authority)
 return g.require_publishable()

def render_page():
 from chemdraw import protocol_graph_panels
 from page import head, info
 from protocol_views import SequencingReadout

 graph = protocol_graph()
 return "\n".join([
     head(TITLE), '<div class="wrap" data-protocol-complete="true">',
     f'<h1>{TITLE}</h1>', info(SOURCE),
     '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
     '<h2>How the reads are built</h2>',
     '<p>The antibody selects the chromatin region where adaptor-loaded transposase '
     'cuts and tags DNA. In the illustrated A/B class, extension fills the tagged '
     'ends, PCR adds the sample indexes and flow-cell arms, and gel selection '
     'retains a library size fraction.</p>',
     protocol_graph_panels(
         graph, collapse_precursors=True,
         first_view=(("tagged", "tagmentation_input"),
                     ("amplified", "pcr_setup"),
                     ("selected_band", "amplified")),
     ),
     SequencingReadout('library', caption=FINAL_CAPTION,
                       note='Paired genomic reads report the DNA flanking cuts made near '
                            'antibody-bound chromatin. Read 1 starts in the A arm and Read 2 in '
                            'the B arm (standard Nextera primers, inferred).').render(graph),
     '<details><summary>Oligo orders and source limits</summary><seq>',
     *oligos(), '</seq>', f'<div class="caveat">{CAVEAT}</div>',
     f'<p><a href="{NOTES}">Research notes</a></p>',
     '</details></div>',
 ])

def selftest():
 import re
 from checks import Check, Source, have
 from storage import sources_root
 c=Check();source=Source(sources_root()/HERE.parent.name/'s41467-019-11559-1_41467_2019_11559_MOESM3_ESM.xlsx.txt','corrected publisher Data2; Author Correction2020')
 if have(c,source,label='corrected Data2 original'):
  text=re.sub(r'\s+','',source.path.read_text())
  for name,seq in [('pMENTS','5\'Phos-'+nx.ME_RC),('bulk A',A),('bulk B',B),('bulk P5',P5),('bulk P7',P7)]:c('source '+name,seq in text,True)
 protocol_graph();render_page();c.report()
