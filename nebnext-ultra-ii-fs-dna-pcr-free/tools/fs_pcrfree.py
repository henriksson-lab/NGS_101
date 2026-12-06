"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,blunt_duplex_scene,dA_tailed_scene
from illumina import TRIM_SEEN_IN_READ1, TRIM_SEEN_IN_READ2
SEQ_PRIMERS=()
ACQUIRED_ROLES=()
SEQUENCING_INTRO=''
SEQUENCING_UNAVAILABLE='Native complete primer/adapter strands and selected run are unassigned in this bounded source pass.'
SEQUENCING_ENDING='Illumina-compatible source kit endpoint; complete native primer geometry is unassigned.'
CAVEAT='Unassigned native adapter/primer regions are role tokens. Trim motifs constrain read-through sequence; they do not determine complete kit strands, ends or index placement. Recommendations are distinguished from an acquired run.'
SHOW_READ_CONTENT=False
I5=feature('sample_i5','sample_index','unknown')
I7=feature('sample_i7','sample_index','unknown')
def ss(label,parts):return molecule(label,tuple(parts))
def endpoint(label,payload,left,right):return Construct((left,*payload,right),name=label)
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
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=PCRGeometry.unavailable(template.state,reason='Actual incoming native precursor is shown; first-cycle/end geometry remains unvalidated. Completed library is a separate output.',symmetric_species=symmetric))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product

def sequence(g,current,endpoint):
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=endpoint)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(library=endpoint,limitation=SEQUENCING_UNAVAILABLE))
 return lib

TITLE='NEBNext Ultra II FS DNA PCR-free'
NOTES='01_nebnext-ultra-ii-fs-pcr-free.html'
SOURCE='<a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale7430_e7435.pdf">NEB E7430/E7435 original v2.0_6/25</a>, selected high-input350bp route; <a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale7395_e7874_e7876_e7878.pdf">UDI-UMI original v4.0_6/26</a> is a later dated reference.'
SUMMARY='Selected100–500ng/350bp route: coupled FS fragmentation/endprep, native full-length indexed-UMI adapter ligation and two source bead recoveries. No preparation PCR closes the forked ends.'
CAVEAT+=' The 2025 source reports retained single-stranded adapter regions. INFERRED — the named adapter family’s single-base TA ligation defines a local contact, and the 2025 trimming motifs constrain product sequences. The full stems, placement of the trimming intervals, and lot-specific arrangement remain open.'
FINAL_LIBRARY=None
FINAL_CAPTION='Source PCR-free forked library with local paired junction bases. Distal platform arms, full stems and identifier positions remain unassigned.'
SOURCE_LIMITATION = (
    "The E7430/E7435 manual defines a PCR-free library compatible with Illumina sequencing. "
    "It does not specify a run. The later UDI-UMI adapter guide gives reference settings "
    "of 8 i7 cycles without UMI or 20 with UMI, and 8 i5 cycles in either mode. "
    "Template read lengths are user-defined. The kit schematic cannot assign "
    "those cycles or exact primer sites to a particular library."
)
SEQUENCING_UNAVAILABLE=''
SEQUENCING_ENDING=SOURCE_LIMITATION
UMI=feature('fs_pcrfree_umi','umi','random',note='Source kit contains UMI; native2025 width/position/multiplicity unassigned; later2026reference12bp')
FS_PROGRAMS={350:(10,37,30,65),450:(8,37,30,65)}
SIZE_SELECT_BEADS_UL={350:65,450:58}

def forked_state():
 core=Segment('genomic insert','X'*36,placeholder=True,note='schematic drawing width; source target350bp is not a fixed molecule length')
 left_t=Segment('left adapter ligating dT','T',inferred=True)
 right_t=Segment('right adapter ligating dT','T',inferred=True)
 top_a=Segment('retained insert 3′ dA','A')
 bottom_a=Segment('opposed insert 3′ dA','A')
 sc=Scene()
 left_arm=role('left fork; i5 context/position unassigned',molecular_feature=I5)
 right_arm=role('right fork; i7 context/position unassigned',molecular_feature=I7)
 sc.strand('top',[left_arm,left_t,core,top_a,right_arm,role('native UMI-associated context; placement/multiplicity unassigned',molecular_feature=UMI)],label='sealed PCR-free strand; platform tails remain unpaired')
 bottom_right=role('opposed right fork; exact stem unassigned')
 bottom_left=role('opposed left fork; exact stem unassigned')
 bottom=[bottom_right,right_t,*complement_segments((core,)),bottom_a,bottom_left]
 sc.anneal('bottom',bottom,'top',pair=(core.name+"'",core.name),unpaired=(bottom_right.name,bottom_left.name),label='opposed sealed strand')
 sc.junction('top',left_t.name,core.name,'local adapter–insert junction')
 sc.junction('top',top_a.name,right_arm.name,'local insert–adapter junction')
 sc.junction('bottom',right_t.name,core.name+"'",'local adapter–insert junction')
 sc.junction('bottom',bottom_a.name,bottom_left.name,'local insert–adapter junction')
 sc.note('top','The insert and paired dA/dT junction bases are shown. Distal adapter stem extent and fork sequences remain unresolved.')
 # Read 1 records the forward copy. The Read 2 motif lies in the reverse copy,
 # so represent its reverse complement when displaying this same forward strand.
 # The initial trim A is omitted because its position at the physical seam is open.
 sc.strand('read-through regions',[
  Segment('internal Read 2 trim interval, reverse complement',revcomp(TRIM_SEEN_IN_READ2[1:]),inferred=True),
  role('insert and unassigned junctions'),
  Segment('internal Read 1 trim interval',TRIM_SEEN_IN_READ1[1:],inferred=True),
 ],label='Local sequence view of the forward copy')
 sc.note('read-through regions','Source v2.0_6/25 p. 1. Schematic spacing; stem, index and UMI positions unassigned.')
 return sc

def adaptor_end():
 sc=Scene()
 stem=Segment('adapter stem interval','XXXXX',placeholder=True,inferred=True)
 dt=Segment('ligating dT','T',inferred=True)
 sc.strand('adapter',[stem,dt],label='Local single-base 3′ dT end; distal arms omitted')
 partner,=complement_segments((stem,))
 sc.anneal('opposing adapter strand',[partner],to='adapter',pair=(partner.name,stem.name))
 sc.ligation_end('adapter',dt.name,kind='cohesive',polarity='3-prime')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('dna','100–500ng intact genomicDNA; selected350bp target',M.BIOLOGICAL,state=Scene.duplex((Segment('source DNA','X'*36,placeholder=True),)),primary=True)
 enzyme=g.input('fs','sourceFS enzymes/buffer/DTT; selected37C10min then65C30min',M.CATALYST)
 fragmented=g.product('fragmented','source FS-fragmented DNA',M.MOLECULAR,state=Scene.duplex((Segment('fragment','X'*36,placeholder=True),)))
 g.react('fragment','Fragment DNA in source coupled FS reaction',K.FRAGMENTATION,((dna,I.TEMPLATE),(enzyme,I.CATALYST)),(fragmented,))
 insert=Construct(fragmented.state.strands['top'].segs)
 polished=blunt_duplex_scene(insert,label='INFERRED — blunt end-polished fragment class')
 polished.note('top','Schematic insert width; exact insert length and 5′ chemistry unassigned.')
 repaired=g.product('repaired','INFERRED — blunt class in the same FS reaction',
                    M.MOLECULAR,state=polished,inferred=True)
 g.react('repair','INFERRED — end polishing within the combined FS reaction',
         K.END_REPAIR,((fragmented,I.TEMPLATE),(enzyme,I.CATALYST)),(repaired,))
 prep=EndPreparedDuplex(insert,five_prime_phosphate=None,overhang_inferred=True)
 ready=dA_tailed_scene(prep,label='INFERRED — opposed 3′ dA tails')
 ready.note('top','Schematic insert width; exact length and 5′ chemistry remain unassigned.')
 tailed=g.product('tailed','INFERRED — opposed 3′ dA substrate',
                  M.MOLECULAR,state=ready,inferred=True)
 g.react('tail','INFERRED — compatible 3′ dA ends after the same FS reaction',
         K.TAILING,((repaired,I.TEMPLATE),(enzyme,I.CATALYST)),(tailed,))
 adapter = g.input('adapter', 'Full-length UDI-UMI adapter; distal strands and index arrangement unassigned',
                   M.ADAPTER, state=adaptor_end())
 ligase=g.input('ligase','UltraII LigationMasterMix/enhancer;20C15min',M.CATALYST)
 ligated=g.product('ligated','native sealed forked PCR-free DNA',M.MOLECULAR,state=forked_state())
 other=g.product('other_ligation','other/nonlibrary ligation products',M.MOLECULAR)
 g.react('ligate','INFERRED local contact — ligate full-length UDI–UMI adapters',K.LIGATION,((tailed,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)),(ligated,other),geometry=AdapterLigationGeometry.known(
     'cohesive', tailed.state, adapter.state, statement=
     'The 2025 preparation manual names the coupled End Prep and delegates to the '
     'UDI–UMI adapter sets. Their Rev. 3.0 and 4.0 workflow sections document single-base TA '
     'ligation, supporting the inferred opposing 3′ dA and 3′ dT local contact. Complete adapter '
     'strands and lot-specific index/UMI arrangement remain unresolved.'))
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Nonproductive molecules are not removed merely by failing cluster/PCR eligibility. Actual recovery through the two source beads remains unassigned.'))
 first=recover(g,'cleanup',ligated,'§1.3.1–13 add40µl0.1XTE then50µlbeads; discard supernatant/washes; elute102µl and transfer100µl')
 final=recover(g,'size_select',first,'selected350bp §1.3.14–24 add65µlbeads to100µl; discard supernatant/washes; elute22µl and transfer20µl')
 library=g.product('library','recovered forked PCR-free library',M.LIBRARY,state=final.state)
 qc_source = 'NEB E7430/E7435 manual v2.0_6/25, §1.3.25–26'
 quant = g.product('qpcr_sample', 'Recovered library sample for E7630 qPCR quantification',
                   M.QC, state=final.state)
 sizing = g.product('sizing_sample', '1 µL recovered library for fragment sizing',
                    M.QC, state=final.state)
 g.react('retain_library', 'Allocate independent quantification and sizing samples', K.SPLIT,
         ((final,I.TEMPLATE),),(library,quant,sizing),changes_molecule=False, source=qc_source)
 quant_source = 'NEB E7630S/L Quant Kit v8.0_06/23, Introduction and §§1.2–1.5'
 diluent = g.input('quant_diluent', 'NEBNext Library Quant Dilution Buffer', M.CONDITION,
                   source=quant_source)
 diluted = g.product('diluted_qpcr_sample', 'Independently diluted library sample for analytical PCR',
                     M.QC, state=quant.state)
 g.react('dilute_qpcr_sample', 'Dilute the withdrawn library sample for the quantification range',
         K.GENERIC, ((quant, I.TEMPLATE), (diluent, I.CONDITION)), (diluted,),
         changes_molecule=False, source=quant_source)
 premix = g.input('quant_primer_mix', 'Supplied E7630 Library Quant Primer Mix', M.MOLECULAR)
 mix = g.input('quant_master_mix', 'Supplied E7630 Library Quant Master Mix', M.MOLECULAR)
 prepared = g.product('prepared_quant_mix', 'Quantification master mix with primers',
                      M.MOLECULAR)
 g.react('prepare_quant_mix', 'Combine supplied primer mix and quantification master mix',
         K.GENERIC, ((mix,I.TEMPLATE),(premix,I.STRUCTURAL)), (prepared,),
         changes_molecule=False)
 sample_mix = g.product('sample_quant_mix', 'Prepared mix for the library-sample well',
                        M.MOLECULAR)
 standard_mix = g.product('standard_quant_mix', 'Prepared mix for the separate standard wells',
                          M.MOLECULAR)
 reserve = g.product('quant_mix_reserve', 'Remaining prepared quantification mix',
                     M.MOLECULAR)
 g.react('allocate_quant_mix', 'Allocate the same prepared mix to distinct wells',
         K.SPLIT, ((prepared,I.TEMPLATE),), (sample_mix,standard_mix,reserve),
         changes_molecule=False)
 g.mark_terminal(Terminal(reserve.id, Disposition.STORED, 'Remaining prepared master mix.'))
 forward = g.product('quant_p5_primer', 'P5-targeting primer in the sample aliquot', M.OLIGO)
 reverse = g.product('quant_p7_primer', 'P7-targeting primer in the sample aliquot', M.OLIGO)
 polymerase = g.product('sample_quant_polymerase', 'Polymerase in the same sample aliquot',
                        M.CATALYST)
 g.react('quant_primer_components', 'Identify co-present roles in the sample aliquot',
         K.GENERIC, ((sample_mix, I.TEMPLATE),), (forward, reverse, polymerase),
         changes_molecule=False, source=quant_source)
 counted_template = g.product('amplified_qpcr_sample', 'Amplified analytical library aliquot', M.QC)
 g.react('quantify_library_pcr', 'Amplify the separate library sample for quantification', K.PCR,
         ((diluted, I.TEMPLATE), (forward, I.STRUCTURAL), (reverse, I.STRUCTURAL), (polymerase, I.CATALYST)),
         (counted_template,), source=quant_source,
         geometry=PCRGeometry.unavailable(diluted.state,
             reason='E7630 identifies P5 and P7 as quantification-primer targets. The retained aliquot '
                    'comes from the PCR-free indexed library. The kit stock order and contacts '
                    'on the actual PCR-free strand ends remain unresolved.'))
 standards = g.input('quant_standards', 'E7630 DNA standards in independent wells', M.MOLECULAR,
                     source=quant_source)
 standard_result = g.product('quant_standard_curve', 'Independent DNA standard curve', M.CONDITION)
 g.react('measure_quant_standards', 'Measure DNA standards in separate reference wells',
         K.GENERIC, ((standards, I.TEMPLATE), (standard_mix, I.STRUCTURAL)),
         (standard_result,), changes_molecule=False, source=quant_source)
 observed = g.product('library_qpcr_result', 'Analytical library quantification result', M.QC)
 g.react('read_library_quantification', 'Compare sample signal with the separate standard curve',
         K.GENERIC, ((counted_template, I.TEMPLATE), (standard_result, I.CONDITION)),
         (observed,), changes_molecule=False, source=quant_source)
 g.mark_terminal(Terminal(observed.id, Disposition.QC, 'Independent analytical material. The production library remains PCR-free.'))
 g.declare_reviewed_scope((diluent.id, 'dilute_qpcr_sample', premix.id, 'quant_primer_components', mix.id, 'prepare_quant_mix', 'allocate_quant_mix',
                           'quantify_library_pcr', standards.id, 'measure_quant_standards',
                           'read_library_quantification'), quant_source)
 g.mark_terminal(Terminal(sizing.id, Disposition.QC,
                         'High Sensitivity Bioanalyzer or TapeStation sizing.'))
 g.sequence(library, SequencingPlan(acquisition="unspecified", limitation=SOURCE_LIMITATION))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('dna','fs','fragment','repair','tail','adapter','ligase','ligate','cleanup_selection','cleanup','size_select_selection','size_select','retain_library','library')
