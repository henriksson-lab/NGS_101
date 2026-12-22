"""Original XR-seq, NHF1/CS-B lesion-IP order; source-qualified split-end ligation."""
from dataclasses import replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import InputRole as R,MaterialKind as K,StepKind as S,ProtocolGraph,SequencingPlan,Terminal,Disposition,MolecularRelation
from protocol_model import molecule,role
PAGE_FILE='xr-seq.html'
TITLE='XR-seq — excised UV-repair oligonucleotides'
NOTES='01_xr-seq.html'
SOURCE='<a href="https://doi.org/10.1101/gad.261271.115">Hu et al., Genes & Development (2015)</a>; published Methods, Supplemental Material and Table5.'
SUMMARY=('One 50-base HiSeq read reports the excised repair oligo with adapter sequence. '
         'Trimming recovers the insert. Alignment determines the strand reported in the analysis.')
CAVEAT='INFERRED — representative fragment-end and PCR-reference assemblies follow the printed oligos, with genomic sequence unassigned. Five random bases in each blocked splint are hybridization degeneracy, not UMIs. The displayed lane follows the four NHF1 libraries. NHF1 and CS-B use anti-CPD first and anti-6-4 on the flowthrough. XP-C reverses that order. Exact source-linked lesion-IP buffer recipe, sample index assignments and loaded run primers remain unreviewed. A nominal30mer or mean26nt is not a fixed insert-length constraint.'
A5F=il.TRUSEQ_SMALL_RNA_RA5
A5R='N'*5+revcomp(A5F)
A3F=il.TRUSEQ_SMALL_RNA_RA3
A3R=revcomp(A3F)+'N'*5
RP1=il.P5+A5F[:21]
RPIN_ARM='GTGACTGGAGTTC'+revcomp(A3F)[1:]
INDEX=feature('xr_i7','sample_index','unknown')
FORWARD=Construct([Segment('RP1',RP1)])
REVERSE=Construct([Segment('P7',il.P7),Segment('six-base sample index','N'*6,'cbc',placeholder=True,feature=INDEX),Segment('RPIn annealing arm',RPIN_ARM)])
TEMPLATE=Construct([Segment('A5F',A5F,'r1'),role('photorepaired excised DNA; genomic sequence unassigned'),Segment('A3F',A3F,'r2')],name='INFERRED — repaired adapter-ligated template')
REVERSE_COPY=PrimerExtension(TEMPLATE,REVERSE,len(A3F),
    'Published A3F and RPIn sequences; RPIn first pairs to the adapter-ligated single strand.',
    template_mod3='SpacerC3')
INDEXED_STRAND=REVERSE_COPY.product('INFERRED — RPIn-initiated strand')
FORWARD_COPY=PrimerExtension(INDEXED_STRAND,FORWARD,21,
    'The published RP1 3′ arm pairs to the A5F complement copied in the first extension.')
FINAL_LIBRARY=Construct(tuple(replace(part,inferred=True) for part in FORWARD_COPY.product()),
    name='INFERRED — indexed XR reference library')
DUPLEX_COPY=PrimerExtension(FINAL_LIBRARY,REVERSE,len(A3F),
    'An RPIn-initiated copy of the RP1 strand supplies the complement of the new P5 arm.')
FOUNDER_BOTTOM=DUPLEX_COPY.product('INFERRED — full RPIn-initiated complement')
GEOMETRY=PCRGeometry.exact(FOUNDER_BOTTOM,PCRPrimer('RPIn',REVERSE.top(),len(A3F)),
    PCRPrimer('RP1',RP1,21),
    statement='Subsequent amplification of the RP1/RPIn-derived duplex. Hu et al. do not report which RPIn index member each library used.')


def single_strand(construct, *, mod3=''):
 sc=Scene()
 sc.strand('dna',tuple(construct),label=construct.name,mod3=mod3)
 return sc


REPAIRED_STRAND=single_strand(TEMPLATE,mod3='SpacerC3')
FINAL_CAPTION='INFERRED — product of the printed RP1 and RPIn primers on the adapter-ligated repair oligo. The excised genomic interval varies by molecule; Hu et al. do not report which six-base RPIn index each library carries.'
CAVEAT += (' The XR-seq Methods label the 6-4PP reagent with E. coli, while the '
           '<a href="https://doi.org/10.1021/bi201536w">cited preparation study</a> describes '
           'Drosophila photolyases. The sketch assigns the repair activity and leaves the '
           'protein and expression-stock provenance open.')
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE='Hu et al. report HiSeq 2000 single-end 50-base reads. They do not report index-read cycles or the sequencing primers loaded. Source-known PCR primers are not automatically treated as run primers.'
SEQUENCING_ENDING = (
    "HiSeq acquires one 50-base Read 1. Removing flanking adapter sequence reveals the excised "
    "repair oligonucleotide and determines its insert length. The plus and minus tracks derive "
    "from alignment of those trimmed reads to hg19 and subsequent splitting by mapped strand."
)
READ_SPECS=(sp.read_spec('Read 1', 50, 'Excised repair oligonucleotide with flanking adapter read-through. Length and strand shown in analysis come from trimming and mapping.', 'include'),sp.read_spec('Index 1 (i7)','not reported','six-base RPIn sample index; member and index-read cycles not reported','undetermined'))

def adapter_pool():
 sc=Scene()
 sc.strand('a5f',[Segment('A5F',A5F)],label='A5F')
 sc.anneal('a5r',[Segment('5-end random splint','N'*5),Segment('A5R core',revcomp(A5F))],to='a5f',pair=('A5R core','A5F'),label='A5R',mod3='SpacerC3')
 sc.strand('a3f',[Segment('A3F',A3F)],label='A3F',mod5='5Phos',mod3='SpacerC3')
 sc.anneal('a3r',[Segment('A3R core',revcomp(A3F)),Segment('3-end random splint','N'*5)],to='a3f',pair=('A3R core','A3F'),label='A3R',mod3='SpacerC3')
 return sc

def ligation_geometry():
 five=Scene();five.strand('a5f',[Segment('A5F',A5F)],label='5-end adapter')
 five.anneal('a5r',[Segment('random5','N'*5),Segment('A5R core',revcomp(A5F))],to='a5f',pair=('A5R core','A5F'),mod3='SpacerC3',label='blocked splint')
 five.anneal('dna',[Segment('5-prime genomic end','N'*5),role('remaining excised DNA')],to='a5r',pair=('5-prime genomic end','random5'),label='representative excised5-end')
 five.ligation_end('a5f','A5F',kind='splinted',polarity='3-prime',owner='adapter')
 five.ligation_end('dna','5-prime genomic end',kind='splinted',polarity='5-prime',owner='substrate')
 three=Scene();three.strand('a3f',[Segment('A3F',A3F)],label='3-end adapter',mod5='5Phos',mod3='SpacerC3')
 three.anneal('a3r',[Segment('A3R core',revcomp(A3F)),Segment('random3','N'*5)],to='a3f',pair=('A3R core','A3F'),label='blocked splint',mod3='SpacerC3')
 three.anneal('dna',[role('remaining excised DNA'),Segment('3-prime genomic end','N'*5)],to='a3r',pair=('3-prime genomic end','random3'),label='representative excised3-end')
 three.ligation_end('a3f','A3F',kind='splinted',polarity='5-prime',owner='adapter')
 three.ligation_end('dna','3-prime genomic end',kind='splinted',polarity='3-prime',owner='substrate')
 return AdapterLigationGeometry.known('splinted',five,three,statement='Published Methods: A5F/A5R and A3F/A3R random5nt splinted end ligations, SpacerC3 blocks; two end-detail views of one captured oligomer.')

def oligos():
 return tuple(oligo(n,[Segment(n,s)],mods=m) for n,s,m in [('A5F',A5F,''),('A5R',A5R,'3-primeSpacerC3'),('A3F',A3F,'5Phos;3-primeSpacerC3'),('A3R',A3R,'3-primeSpacerC3'),('RP1',RP1,''),('RPIn family',REVERSE.top(),'sixN=selected sample index')])

def preparation_scene(dna_label,rna_label):
 sc=Scene()
 sc.strand('dna',[role(dna_label)],label='DNA species')
 sc.strand('rna',[role(rna_label)],label='separate RNA material')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Hu2015 original XR-seq Methods; SupplementalMaterial/Table5; NHF1 lane')
 cells=g.input('cells','NHF1 cells after source exposure and recovery',K.BIOLOGICAL,state=molecule('repair-active cells',(role('TFIIH-associated excised UV-damaged DNA oligomers and other cellular material'),)),primary=True)
 lysis=g.input('lysis_condition','bufferA,Dounce lysis,chromatin centrifugation',K.CONDITION)
 soluble=g.product('soluble','soluble fraction containing excision complexes',K.MOLECULAR,state=cells.state)
 pellet=g.product('pellet','separated chromatin pellet',K.WASTE)
 g.react('lysis','Lyse and separate chromatin pellet from soluble material',S.EXTRACTION,((cells,R.TEMPLATE),(lysis,R.CONDITION)),(soluble,pellet));g.discard(pellet,'Only soluble fraction is carried into represented TFIIH capture; no chemical destruction asserted.')
 tf=g.input('tfii h_capture'.replace(' ',''),'anti-p89/XPB,anti-p62,A/Gagarose; RNaseA; source washes',K.SELECTION)
 bound=g.product('tf_bound','TFIIH immunoprecipitated material',K.MOLECULAR,state=molecule('TFIIH-selected pool',(role('protein-associated excision oligonucleotides; purity and conversion unassigned'),)))
 unbound=g.product('tf_unbound','TFIIH capture supernatants/washes',K.WASTE)
 g.react('tf_capture','Capture TFIIH-associated excision oligomers',S.AFFINITY_CAPTURE,((soluble,R.TEMPLATE),(tf,R.SELECTION)),(bound,unbound));g.discard(unbound,'Source capture/washing physically separates unretained material.')
 def recover(prefix,template,label,*,state=None,kind=K.MOLECULAR):
  cond=g.input(prefix+'_condition',label,K.CONDITION)
  retained=g.product(prefix+'_dna','recovered DNA',kind,state=template.state if state is None else state,
                     chemical_state=template.chemical_state if state is None else None)
  waste=g.product(prefix+'_waste','removed purification fractions',K.WASTE)
  g.react(prefix,label,S.EXTRACTION,((template,R.TEMPLATE),(cond,R.CONDITION)),(retained,waste));g.discard(waste,'Source recovery removes separated fractions; no perfect recovery asserted.')
  return retained
 current=recover('tf_elution',bound,'65C SDS elution;PCI extraction/ethanol precipitation',state=preparation_scene('excised UV-damaged DNA oligomers','potential RNA carryover'))
 rnase=g.input('rnase','RNaseA/T1,37C1h',K.CATALYST)
 treated=g.product('rnase_treated','DNA plus RNA digestion products',K.MOLECULAR,state=preparation_scene('UV-damaged excised DNA','RNA digestion fragments remaining in tube'))
 g.react('digest_rna','Digest contaminating RNA before physical recovery',S.DIGESTION,((current,R.TEMPLATE),(rnase,R.CATALYST)),(treated,))
 current=recover('rna_cleanup',treated,'PCI/G50filtration/ethanol recovery',state=molecule('purified excision products',(role('UV-damaged excised DNA,unassigned sequence'),)))
 adapters=g.input('adapters','preannealed5-end and3-end splinted DNA adapters',K.ADAPTER,state=adapter_pool())
 annealing_condition=g.input('splint_hybridization','Source hybridization buffer and staged temperature',
                             K.CONDITION)
 matched=g.product('splinted_excision_oligomers','Excision DNA with end-specific splints paired before ligation',
                   K.MOLECULAR,state=ligation_geometry().scenes)
 g.react('anneal_adapters','Anneal both end-specific splinted adapters to the excised strands',
         S.HYBRIDIZATION,((current,R.TEMPLATE),(adapters,R.STRUCTURAL),
                          (annealing_condition,R.CONDITION)),(matched,))
 ligase=g.input('ligase','T4DNA ligaseHC,PEG8000,overnight16C',K.CATALYST)
 insert = role('excised DNA containing CPD or 6-4PP')
 sealed = single_strand(Construct((Segment('A5F', A5F), insert, Segment('A3F', A3F)),
                                 name='INFERRED — ligated damaged strand'), mod3='SpacerC3')
 sealed.junction('dna', 'A5F', insert.name, 'Sealed 5′ adapter-to-insert boundary')
 sealed.junction('dna', insert.name, 'A3F', 'Sealed insert-to-3′ adapter boundary')
 ligated=g.product('ligated','INFERRED — adapter-ligated damaged excision oligomers',
                   K.MOLECULAR,state=sealed,inferred=True)
 g.react('ligate','INFERRED — seal the annealed end-specific adapters',S.NICK_SEALING,((matched,R.TEMPLATE),(ligase,R.CATALYST)),(ligated,),
         geometry=AdapterLigationGeometry.known(
             'splinted', *matched.state,
             statement='The two views show terminal contacts on one excised strand after source '
                       'hybridization. The sealed strand is the separate ligation product.'))
 current=recover('ligation_cleanup',ligated,'Recover sealed adapter-bearing DNA by PCI extraction and ethanol precipitation')
 cpd_ab=g.input('cpd_antibody','anti-CPD antibody; source-linked IP procedure',K.SELECTION)
 cpd=g.product('cpd_selected','purified CPD-selected adapter-ligated DNA',K.MOLECULAR,state=current.state)
 flow=g.product('cpd_flowthrough','CPD-IP flowthrough for subsequent6-4PP capture',K.MOLECULAR,state=current.state)
 g.react('cpd_capture','Capture CPD; retain flowthrough for6-4PP IP',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(cpd_ab,R.SELECTION)),(cpd,flow))
 pp_ab=g.input('pp_antibody','anti-6-4PP antibody; source-linked IP procedure',K.SELECTION)
 pp=g.product('pp_selected','purified6-4PP-selected adapter-ligated DNA',K.MOLECULAR,state=current.state)
 remaining=g.product('pp_flowthrough','material not selected by subsequent6-4PP capture',K.MOLECULAR,state=current.state)
 g.react('pp_capture','Capture6-4PP from CPD-IP flowthrough',S.AFFINITY_CAPTURE,((flow,R.TEMPLATE),(pp_ab,R.SELECTION)),(pp,remaining))
 g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Remaining unselected flowthrough is not a sequencing branch here; no physical disposal or complete depletion is asserted.'))
 forward=g.input('rp1','RP1 PCR primer',K.OLIGO,state=FORWARD)
 reverse=g.input('rpin','RPIn six-base index family',K.OLIGO,state=REVERSE)
 kapa=g.input('kapa','KAPA HiFi HotStart ReadyMix stock',K.MOLECULAR)
 polymerase=g.product('kapa_polymerase','Polymerase from that ReadyMix',K.CATALYST)
 nucleotides=g.product('kapa_nucleotides','dNTPs from that ReadyMix',K.MOLECULAR)
 pcr_buffer=g.product('kapa_buffer','Buffer and magnesium from that ReadyMix',K.CONDITION)
 g.react('kapa_components','Track copresent ReadyMix components',S.GENERIC,
         ((kapa,R.TEMPLATE),),(polymerase,nucleotides,pcr_buffer),changes_molecule=False)
 g.declare_reviewed_scope(('kapa_components','kapa_polymerase','kapa_nucleotides','kapa_buffer'),
                          'XR-seq Methods and Roche KAPA HiFi HotStart ReadyMix technical data sheet')
 recovered_libraries=[]
 finishing_scope=[]
 for prefix,dna,enzyme in [('cpd',cpd,'20pmol Drosophila CPD photolyase'),
                          ('pp',pp,'1.25pmol 6-4PP photolyase; expression provenance unresolved')]:
  photo=g.input(prefix+'_photolyase',enzyme,K.CATALYST)
  light=g.input(prefix+'_light','366nm18mW/cm2,2h on ice,sourcePLR buffer',K.CONDITION)
  repaired=g.product(prefix+'_repaired','INFERRED — photorepaired adapter-ligated oligomers',K.MOLECULAR,state=REPAIRED_STRAND,chemical_state=TEMPLATE,inferred=True)
  g.react(prefix+'_photorepair','INFERRED — lesion-specific photorepair before PCR',S.CHEMICAL_CONVERSION,((dna,R.TEMPLATE),(photo,R.CATALYST),(light,R.CONDITION)),(repaired,))
  qc_cond=g.input(prefix+'_qc_condition','1% repaired sample for quality check',K.CONDITION)
  qc=g.product(prefix+'_qc','repaired sample QC aliquot',K.QC,state=REPAIRED_STRAND)
  retained=g.product(prefix+'_for_pcr','remaining repaired material',K.MOLECULAR,state=REPAIRED_STRAND,chemical_state=TEMPLATE)
  g.react(prefix+'_qc_split','Reserve1% repaired material for QC',S.SPLIT,((repaired,R.TEMPLATE),(qc_cond,R.CONDITION)),(qc,retained));g.mark_terminal(Terminal(qc.id,Disposition.QC,'Source allows unrepaired or repaired aliquotQC; graph represents repaired-aliquot choice.'))
  purified=recover(prefix+'_repair_cleanup',retained,'PCI extraction/ethanol precipitation after photorepair')
  amplified=g.product(prefix+'_amplified','INFERRED — indexed XR PCR reference',K.MOLECULAR,
                      state=FINAL_LIBRARY,chemical_state=FOUNDER_BOTTOM,inferred=True)
  cycle_label='15 cycles for both NHF1 CPD replicates' if prefix=='cpd' else '11 or 10 cycles for NHF1 6-4PP replicates 1 and 2'
  cycles=g.input(prefix+'_pcr_cycles',cycle_label+' (Supplemental Table 5)',K.CONDITION)
  # These founding copies occur within the same source PCR program.
  common=((polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),(pcr_buffer,R.CONDITION),(cycles,R.CONDITION))
  indexed=g.product(prefix+'_indexed_strand','INFERRED — first copy bearing RPIn index',K.MOLECULAR,
                    state=single_strand(INDEXED_STRAND),chemical_state=INDEXED_STRAND,inferred=True)
  g.react(prefix+'_rp_in_copy','INFERRED — RPIn copies the single-stranded ligation product',S.EXTENSION,
          ((purified,R.TEMPLATE),(reverse,R.STRUCTURAL),*common),(indexed,),geometry=REVERSE_COPY)
  second_copy=g.product(prefix+'_rp1_strand','INFERRED — RP1 strand with full adapter arms',K.MOLECULAR,
                        state=single_strand(FINAL_LIBRARY),chemical_state=FINAL_LIBRARY,inferred=True)
  g.react(prefix+'_rp1_copy','INFERRED — RP1 copies the first indexed strand',S.EXTENSION,
          ((indexed,R.TEMPLATE),(forward,R.STRUCTURAL),*common),(second_copy,),geometry=FORWARD_COPY)
  founder=g.product(prefix+'_founder','INFERRED — fully copied indexed duplex reference',K.MOLECULAR,
                    state=FINAL_LIBRARY,chemical_state=FOUNDER_BOTTOM,inferred=True)
  g.react(prefix+'_duplex_copy','INFERRED — RPIn copies the RP1 strand through the new P5 arm',S.EXTENSION,
          ((second_copy,R.TEMPLATE),(reverse,R.STRUCTURAL),*common),(founder,),geometry=DUPLEX_COPY)
  g.declare_reviewed_scope(tuple(prefix+suffix for suffix in
      ('_indexed_strand','_rp_in_copy','_rp1_strand','_rp1_copy','_founder','_duplex_copy')),g.authority)
  g.react(prefix+'_pcr','INFERRED — amplify the founder within the same KAPA PCR',S.PCR,
          ((founder,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),*common),
          (amplified,),geometry=GEOMETRY,relations=(MolecularRelation.PCR_PRODUCT,))
  # The source runs preparative PAGE on the recovered PCR product.
  extracted=recover(prefix+'_post_pcr_cleanup',amplified,'Recover PCR products by source phenol–chloroform and ethanol workup')
  gel=g.input(prefix+'_gel_condition','10% native PAGE and excision of the 130–155 nt band',K.SELECTION)
  band=g.product(prefix+'_gel_band','Selected gel slice containing indexed PCR products',K.MOLECULAR,state=FINAL_LIBRARY)
  excluded=g.product(prefix+'_gel_waste','Gel regions outside the selected band',K.WASTE)
  g.react(prefix+'_gel','Select the source 130–155 nt library region on native PAGE',S.SELECTION,
          ((extracted,R.TEMPLATE),(gel,R.SELECTION)),(band,excluded))
  g.discard(excluded,'Outside the excised source gel region; exact molecular composition is unassigned.')
  eluted=recover(prefix+'_band_elution',band,'Elute selected DNA with NaCl, precipitate and resuspend in EB',kind=K.LIBRARY)
  qc_cond=g.input(prefix+'_picogreen','Source PicoGreen quantification of recovered library',K.CONDITION)
  qc_material=g.product(prefix+'_picogreen_sample','Library aliquot for PicoGreen concentration measurement',K.QC)
  retained_library=g.product(prefix+'_pool_contribution','Retained quantified NHF1 library contribution',
                             K.LIBRARY,state=FINAL_LIBRARY)
  g.react(prefix+'_quantify','Reserve an analytical aliquot and retain the quantified library',
          S.SAMPLING,((eluted,R.TEMPLATE),(qc_cond,R.CONDITION)),(retained_library,qc_material),changes_molecule=False)
  g.mark_terminal(Terminal(qc_material.id,Disposition.QC,'PicoGreen analytical material stays outside the production pool.'))
  recovered_libraries.append(retained_library)
  finishing_scope.extend(prefix+suffix for suffix in (
      '_post_pcr_cleanup_condition','_post_pcr_cleanup','_gel_condition','_gel','_gel_band','_gel_waste',
      '_band_elution_condition','_band_elution','_picogreen','_quantify','_pool_contribution'))
 companion=[]
 for prefix,label in (('cpd','CPD'),('pp','6-4PP')):
  companion.append(g.input(prefix+'_nhf1_companion','Other NHF1 '+label+' library from the same source workflow',
                           K.LIBRARY,state=FINAL_LIBRARY,inferred=True))
 pool=g.product('nhf1_lane_pool','Four-library NHF1 sequencing pool',K.LIBRARY,state=FINAL_LIBRARY,inferred=True)
 g.react('pool_nhf1','Pool the four independently indexed NHF1 libraries for one HiSeq lane',S.POOL,
         tuple((sample,R.TEMPLATE) for sample in recovered_libraries+companion),(pool,))
 acquisition_source='Hu et al. 2015, published XR-seq assay, PMC4421983 JATS line 184'
 platform=g.input('hiseq_2000','Illumina HiSeq 2000, selected NHF1 lane',K.CONDITION,
                  source=acquisition_source)
 loaded=g.product('loaded_library','NHF1 pool presented for single-end acquisition',
                  K.LIBRARY,state=pool.state)
 g.react('load_nhf1','Present the NHF1 library pool for one single-end sequencing lane',S.GENERIC,
         ((pool,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
         changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((platform.id,'load_nhf1',loaded.id),acquisition_source)
 g.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,limitation=SEQUENCING_UNAVAILABLE,
                               read_lengths={'Read 1':50}, acquired_roles=('Read 1',),
                               read_uses={'Read 1': 'include'}))
 finishing_scope.extend(('cpd_nhf1_companion','pp_nhf1_companion','pool_nhf1','nhf1_lane_pool'))
 g.declare_reviewed_scope(('cells','lysis_condition','soluble','pellet','lysis','tfiih_capture','tf_bound','tf_unbound','tf_capture','tf_elution_condition','tf_elution_dna','tf_elution_waste','tf_elution','rnase','rnase_treated','digest_rna','rna_cleanup_condition','rna_cleanup_dna','rna_cleanup_waste','rna_cleanup','adapters','splint_hybridization','anneal_adapters','splinted_excision_oligomers','ligase','ligated','ligate','ligation_cleanup_condition','ligation_cleanup_dna','ligation_cleanup_waste','ligation_cleanup','cpd_antibody','cpd_selected','cpd_flowthrough','cpd_capture','pp_antibody','pp_selected','pp_flowthrough','pp_capture','rp1','rpin','kapa','cpd_photolyase','cpd_light','cpd_repaired','cpd_photorepair','cpd_qc_condition','cpd_qc','cpd_for_pcr','cpd_qc_split','cpd_repair_cleanup_condition','cpd_repair_cleanup_dna','cpd_repair_cleanup_waste','cpd_repair_cleanup','cpd_amplified','cpd_pcr_cycles','cpd_pcr','pp_photolyase','pp_light','pp_repaired','pp_photorepair','pp_qc_condition','pp_qc','pp_for_pcr','pp_qc_split','pp_repair_cleanup_condition','pp_repair_cleanup_dna','pp_repair_cleanup_waste','pp_repair_cleanup','pp_amplified','pp_pcr_cycles','pp_pcr',*finishing_scope),g.authority)
 return g.require_publishable()

def render_page():
 from batch_page import oligo_rows
 from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                       workflow_from_protocol_graph, workflow_panel)
 from page import head, info
 from protocol_views import sequencing_limitation

 graph = protocol_graph().require_publishable()
 plan = graph.sequencing["loaded_library"]
 library = plan.library
 unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
 return "\n".join((
     head(TITLE), '<div class="wrap" data-protocol-complete="true">',
     f'<h1>{TITLE}</h1>', info(SOURCE),
     f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
     '<h2 id="sequencing-readout">Sequencing readout</h2>',
     '<p><strong>Read 1</strong> maps the excised repair oligonucleotide after adapter '
     'trimming. Its alignment supplies the genomic position, strand and insert length. '
     'The library carries a six-base sample index. The paper does not report whether it was read.</p>',
     panel(duplex_rows(library, label="NHF1 library", unpaired=unpaired),
           caption=FINAL_CAPTION),
     sequencing_limitation(plan),
     '<h2>From recovered repair oligonucleotides to the CPD library</h2>',
     info("TFIIH capture enriches excised DNA from the soluble fraction. The recovered "
          "oligonucleotides receive end-specific adapters. NHF1 first selects CPD fragments "
          "and then selects 6-4PP fragments from the flowthrough. The CPD route below "
          "shows lesion repair, indexed copying and size selection. Four separately "
          "indexed NHF1 libraries enter the selected lane."),
     info("The Methods and cited preparation differ on the source of the 6-4PP photolyase. "
          "Its repair activity is represented and its protein source remains unassigned."),
     workflow_panel(workflow_from_protocol_graph(
         graph, "cpd_gel_band", stop_steps=frozenset({"rna_cleanup"}),
         omit_unchanged=frozenset({"ligation_cleanup", "cpd_qc_split", "cpd_repair_cleanup",
                                   "cpd_post_pcr_cleanup"})),
         caption="From recovered excision products to the selected CPD library"),
     '<details><summary>6-4PP library from the CPD flowthrough</summary>',
     workflow_panel(workflow_from_protocol_graph(
         graph, "pp_gel_band", stop_steps=frozenset({"cpd_capture"}),
         omit_unchanged=frozenset({"pp_qc_split", "pp_repair_cleanup", "pp_post_pcr_cleanup"})),
         caption="From CPD flowthrough to the selected 6-4PP library"), '</details>',
     '<details><summary>Full TFIIH capture, library preparation and lane pooling</summary>',
     protocol_graph_panels(graph, collapse_precursors=True), '</details>',
     '<details><summary>Read settings, adapter trimming and strand assignment</summary>',
     sp.read_spec_table(READ_SPECS), info(SEQUENCING_ENDING), '</details>',
     '<details><summary>Printed splinted adapter and PCR primer orders</summary><seq>',
     *oligo_rows(oligos()), '</seq></details>',
     '<details><summary>Lesion capture variants and photolyase provenance</summary>',
     info(CAVEAT), '</details></div>',
 ))

def selftest():
 import re
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();source=Source(sources_root()/HERE.parent.name/'gad.261271.115_PMC4421983.xml.txt','published Oligonucleotides and adaptors Methods')
 if have(c,source,label='XR source oligos'):
  t=re.sub(r'\s+','',source.path.read_text())
  for label,sequence in [('A5F',A5F),('A5R',A5R+'-SpC3'),('A3F',A3F+'-SpC3'),('A3R',A3R+'-SpC3'),('RP1',RP1),('RPIn',il.P7+'X'*6+RPIN_ARM)]:c('source '+label,sequence in t,True)
 g=protocol_graph()
 c('Both selected gel bands supply the corresponding elutions',
   [g.steps[key+'_band_elution'].inputs[0].material for key in ('cpd','pp')],
   ['cpd_gel_band','pp_gel_band'])
 c('One sequenced NHF1 lane has four physical library contributions',
   (tuple(g.sequencing),g.steps['load_nhf1'].inputs[0].material,len(g.steps['pool_nhf1'].inputs)),
   (('loaded_library',),'nhf1_lane_pool',4))
 render_page()
 c.report()
