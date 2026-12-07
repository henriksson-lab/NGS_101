"""Published CoTECH source components and ordered first-well labelling."""
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,InputRole as I,MaterialKind as M,StepKind as K,Terminal,Disposition,SequencingPlan
from pcr import PCRGeometry,PCRStrandContact,StrandPCRGeometry
import seqprimers as sp
TITLE='CoTECH — source component-qualified joint chromatin/RNA libraries'
NOTES='01_cotech.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-021-01129-z">Xiong et al., Nature Methods2021</a>; published Supplementary Table 1 and Extended Data Fig. 1; <a href="https://doi.org/10.21203/rs.3.pex-1300/v1">Luo et al. CoTECH protocol v1</a>.'
SUMMARY=("The walkthrough starts with barcoded pA–Tn5 fragments and native RNA in the "
         "same well. Barcoded oligo(dT) adds a separate well identifier and an eight-base "
         "UMI during RNA copying. Published Extended Data Fig. 1 reports 150-base "
         "paired reads for both library branches. DNA uses a TruSeq readout, while RNA "
         "uses both Nextera and TruSeq primers. Individual primer landings, acquired "
         "index cycles and physical branch recovery remain open.")
CAVEAT='INFERRED molecular relationships — the authors’ CoTECH v1 procedure orders targeted tagmentation before reverse transcription. The full shared processing and branch recovery remain bounded. Verified printed oligos are distinct from unassigned enzyme conditions, loading assignments and first-cycle products. Conditional DNA/RNA branch input classes retain both modalities; their physical allocation is unassigned and primer selectivity does not physically purify modalities. No source absence or validated complete protocol is asserted.'
RTBC=feature('cotech_round1_rt','cell_barcode','whitelist',whitelist='published96RTbarcodes')
T5BC=feature('cotech_round1_t5','cell_barcode','whitelist',whitelist='publishedPA-T5family')
T7BC=feature('cotech_round1_t7','cell_barcode','whitelist',whitelist='publishedPA-T7family')
WELL=feature('cotech_round2','cell_barcode','unknown',note='secondary-well library-primer assignment/width unassigned')
UMI=feature('umi','umi','degenerate',note='printed D8 IUPAC window')
SEQ_PRIMERS=()
SHOW_READ_CONTENT=False
SEQUENCING_INTRO = ("Published Extended Data Fig. 1 reports paired-end 150 bases for both library branches. "
                    "Index cycles and occupied run-primer sites remain unresolved.")
SEQUENCING_ENDING=SEQUENCING_INTRO
READ_SPECS = (
    sp.read_spec('Read 1', 150, 'Published paired-end library read; native landing unassigned', 'include'),
    sp.read_spec('Read 2', 150, 'Published paired-end library read; native landing unassigned', 'include'),
    sp.read_spec('Index 1 (i7)', 'unassigned', 'Index acquisition and selected member unassigned', 'undetermined'),
    sp.read_spec('Index 2 (i5)', 'unassigned', 'Index acquisition and selected member unassigned', 'undetermined'),
)
OLIGOS=(('Mosaic-A_primer (MEA)', 'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG'), ('common annealing primer', '5Phos/CTGTCTCTTATACACATCT'), ('TSO', 'AAGCAGTGGTATCAACGCAGAGTACATrGrG+G'), ('IS primer', 'AAGCAGTGGTATCAACGCAGAGT'), ('P2 primer', 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'), ('connector A', 'TCGTCGGCAGCGTCTCCACGC'), ('connector B', 'GTCTCGTGGGCTCGGCTGTCC'), ('Truseq 1st round forward primer', 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTTCGTCGGCAGCGTCTCCACGC'), ('Truseq 1st round reverse primer', 'GACTGGAGTTCAGACGTGTGCTCTTCCGATCTGTCTCGTGGGCTCGGCTGTCCC'), ('T5-1 (one of 24 PA-T5 barcode primers)', 'TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG'), ('T7-1 (one of 25 PA-T7 barcode primers)', 'GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG'), ('RT-barcode_01 (one of 96 barcoded oligo dT)', 'TCAGACGTGTGCTCTTCCGATCTAACGTGATDDDDDDDDttttttttttttttttttttttttt'))
T5=OLIGOS[9][1]
T7=OLIGOS[10][1]
RT_ORDERED=OLIGOS[11][1]
TSO='AAGCAGTGGTATCAACGCAGAGTACATGGG'
ME_REV='CTGTCTCTTATACACATCT'
def rt_parts():
 boundary=RT_ORDERED.index('AACGTGAT')
 return [Segment('printed RT5′handle',RT_ORDERED[:boundary]),Segment('RTwell barcode','AACGTGAT',feature=RTBC),Segment('D8 UMI','D'*8,placeholder=True,feature=UMI),Segment('source poly(dT)',RT_ORDERED[boundary+16:].upper())]
def transfer_parts(seq,t5=True):
 barcode='TATAGCCT' if t5 else 'CGAGTAAT';a=seq.index(barcode)
 return [Segment('native adapter prefix',seq[:a]),Segment('source firstwell barcode',barcode,feature=T5BC if t5 else T7BC),Segment('fixed adapter region',seq[a+8:-19]),Segment('mosaic end',seq[-19:])]
def adapter_scene(seq,t5=True):
 sc=Scene();sc.strand('transfer',transfer_parts(seq,t5),label='published transfer strand')
 sc.anneal('nontransfer',[Segment('MErev',ME_REV)],to='transfer',pair=('MErev','mosaic end'),mod5='p',label='source5′phosphorylated common annealing primer');return sc

def mixed_state(stage='initial',indexed=False):
 sc=Scene()
 if stage=='initial':
  sc.strand('DNA',[role('chromatin DNA population')],label='DNA within cell container');sc.strand('RNA',[role('independent poly(A) RNA population; physicalU')],label='RNA within same cell container');return sc
 for key,seq,t5 in (('T5native',T5,True),('T7native',T7,False)):
  sc.strand(key,[*transfer_parts(seq,t5),role('native tagged chromatin strand; gap/other end not reconstructed')]+([role('library-primer index context',molecular_feature=WELL)] if indexed else []),label='INFERRED source-component chromatin reference; '+stage)
 if stage == 'after targeted tagmentation':
  sc.strand('RNA',[role('native poly(A) RNA still available for copying')],
            label='RNA template in the first-well mixture')
  return sc
 sc.strand('cDNA',[*rt_parts(),role('RNA-complement cDNA; native extent unassigned'),Segment('TSO-complement reference',revcomp(TSO))]+([role('library-primer index context',molecular_feature=WELL)] if indexed else []),label='INFERRED actual ss-cDNA component relationship; complete template-switch and first-cycle geometry unresolved')
 sc.strand('residual originals',[role('possible original RNA/DNA/nonproductive/background molecules; component recovery unassigned')],label='independent possible original population')
 return sc

def endpoint(name):
 parts=[role('native '+name+' end A'),role('native sourcefirstwell barcode region',length_bp=8,molecular_feature=T5BC if name=='chromatin' else RTBC),role(name+' insert')]
 if name=='chromatin':parts.append(role('opposite firstwell T7 identifier; global order unassigned',length_bp=8,molecular_feature=T7BC))
 else:parts.append(role('UMI identifier; global native readout placement unassigned',length_bp=8,molecular_feature=UMI))
 parts.extend([role('native secondarywell index context',molecular_feature=WELL),role('opposite native end B')])
 return Construct(parts,name='CoTECH '+name+' source-bounded endpoint')
DNA_LIB=endpoint('chromatin');RNA_LIB=endpoint('RNA')
FINAL_LIBRARY=None
FINAL_LIBRARIES=(('Chromatin component reference',DNA_LIB,(),'INFERRED — native global assembly and published reaction order remain unverified.',SEQUENCING_ENDING),('RNA component reference',RNA_LIB,(),'INFERRED — native global assembly and published reaction order remain unverified.',SEQUENCING_ENDING))
def oligos():return tuple(name+' —5′-'+seq+'-3′' for name,seq in OLIGOS)

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cells=g.input('cells','mixed cell/nucleus DNA and poly(A)RNA; published cell handling unverified',M.BIOLOGICAL,state=mixed_state(),primary=True)
 t5=g.input('t5','published T5-1 transfer/common pair',M.ADAPTER,state=adapter_scene(T5));t7=g.input('t7','published T7-1 transfer/common pair',M.ADAPTER,state=adapter_scene(T7,False))
 rt=g.input('rt_primer','published RTbarcode01, D8 UMI and printed T tract',M.OLIGO,state=Scene());rt.state.strand('RTprimer',rt_parts())
 tso=g.input('tso','published TSO withrGrG+G physical tail',M.OLIGO,state=Scene());tso.state.strand('TSO',[Segment('TSO DNA prefix',TSO[:-3]),Segment('physical TSO terminal GGG',TSO[-3:],note='source rGrG+G; two RNA G and terminal modified +G')])
 tagging = g.input("firstwell_pa_tn5", "Barcoded pA–Tn5 for targeted chromatin labelling",
                   M.CATALYST)
 tagged = g.product("firstwell_tagged", "Targeted Tn5-labelled chromatin and native RNA",
                    M.MOLECULAR, state=mixed_state("after targeted tagmentation"), inferred=True)
 g.react("firstwell_tag", "Targeted chromatin tagmentation in the first well",
         K.TAGMENTATION,
         ((cells,I.TEMPLATE),(t5,I.STRUCTURAL),(t7,I.STRUCTURAL),(tagging,I.CATALYST)),
         (tagged,), source=SOURCE)
 rt_enzyme = g.input("firstwell_rt_enzyme", "Reverse transcriptase for modified Smart-seq2",
                     M.CATALYST)
 first = g.product("firstwell", "Chromatin and first-strand cDNA in the same well",
                   M.MOLECULAR, state=mixed_state("after reverse transcription"), inferred=True)
 g.react("firstwell_rt", "INFERRED cDNA ends — reverse-transcribe the first-well RNA",
         K.REVERSE_TRANSCRIPTION,
         ((tagged,I.TEMPLATE),(rt,I.STRUCTURAL),(tso,I.STRUCTURAL),(rt_enzyme,I.CATALYST)),
         (first,), source=SOURCE)
 redistribution_source = (
     'Luo et al., CoTECH author protocol v1, DOI 10.21203/rs.3.pex-1300/v1, '
     'Redistributing cells and Releasing DNA'
 )
 redistributed = g.product('secondary_well_cells', 'Indexed cells transferred to the next well',
                           M.MOLECULAR, state=first.state)
 other_wells = g.product('other_secondary_wells', 'Indexed cells in the other redistributed wells',
                        M.MOLECULAR, state=first.state)
 g.react('redistribute_cells', 'Redistribute the indexed cells before DNA release', K.SPLIT,
         ((first, I.TEMPLATE),), (redistributed, other_wells), changes_molecule=False,
         source=redistribution_source)
 g.mark_terminal(Terminal(other_wells.id, Disposition.UNRESOLVED,
                          'Parallel wells stay outside this representative preamplification.'))
 shared = g.input('native_shared_processing', 'Common DNA release conditions; details open',
                  M.CONDITION, source=redistribution_source)
 released = g.product('released_common_material', 'Mixed source material before preamplification',
                      M.MOLECULAR,state=mixed_state('pre-amplification input'),inferred=True)
 g.react('native_common_boundary','INFERRED — release the material in the selected secondary well',K.MAGIC,
         ((redistributed,I.TEMPLATE),(shared,I.CONDITION)),(released,), source=redistribution_source,
         reason='The author procedure places DNA release after redistribution and before '
                'preamplification. Detailed release chemistry and recovery remain open.')
 g.declare_reviewed_scope(('redistribute_cells', shared.id, 'native_common_boundary'),
                          redistribution_source)
 preamp_source = 'Xiong et al. 2021 Extended Data Fig. 3a, K562 comparison; Supplementary Table 1'
 is_primer = g.input('preamp_is', 'IS cDNA preamplification primer', M.OLIGO,
                     state=Construct([Segment('IS', OLIGOS[3][1])]), source=preamp_source)
 p2_primer = g.input('preamp_p2', 'P2 cDNA preamplification primer', M.OLIGO,
                     state=Construct([Segment('P2', OLIGOS[4][1])]), source=preamp_source)
 preamp_mix = g.input('preamp_mix', 'Preamplification polymerase contribution; formulation open',
                      M.CATALYST)
 is_contact = StrandPCRGeometry(
     released.state, (PCRStrandContact('cDNA', is_primer.id, is_primer.state, len(OLIGOS[3][1])),),
     "INFERRED — the printed IS primer pairs to the copied TSO on the selected released cDNA strand. "
     "P2 occupancy and the complete native product remain open.",
 )
 first_copy, = is_contact.bindings()
 copy = first_copy.product("Representative first IS copy")
 prepared_state = mixed_state('possible carried precursor classes')
 prepared_state.strand('cDNA products', list(copy),
                       label='INFERRED — first IS-primed copy within the cDNA preamplification')
 prepared = g.product('native_prepared', 'Mixture after the reported cDNA preamplification',
                      M.MOLECULAR,state=prepared_state,inferred=True)
 g.react('cdna_preamp','Preamplify cDNA with IS and P2 in the published comparison',K.PCR,
         ((released,I.TEMPLATE),(is_primer,I.STRUCTURAL),(p2_primer,I.STRUCTURAL),
          (preamp_mix,I.CATALYST)),(prepared,),source=preamp_source,
         geometry=is_contact)
 g.declare_reviewed_scope((is_primer.id,p2_primer.id,preamp_mix.id,'cdna_preamp'),preamp_source)
 aliquot=g.input('aliquot_condition','conditional branch allocation reference; actual physical allocation/amounts/recovery unassigned',M.CONDITION)
 dna=g.product('dna_aliquot','conditional mixed native input class for chromatin finishing',M.MOLECULAR,state=prepared.state);rna=g.product('rna_aliquot','conditional mixed native input class for RNA finishing',M.MOLECULAR,state=prepared.state)
 g.react('branch_inputs','INFERRED — unknown native branch allocation relation; no physical split asserted',K.MAGIC,((prepared,I.TEMPLATE),(aliquot,I.CONDITION)),(dna,rna),reason='Published branch allocation/preparation was not inspected. These are conditional input-class references retaining both modalities, not evidence of a physical aliquot split or modality purification.')
 for key,x,lib in (('dna',dna,DNA_LIB),('rna',rna,RNA_LIB)):
  branch_source = 'Xiong et al. published Nature Methods, Extended Data Fig. 1a–b'
  pre=g.product(key+'_precursor','Actual library-directed mixture entering the final indexing PCR',
                M.MOLECULAR,state=mixed_state('unassigned native '+key+' precursor'),inferred=True)
  if key == 'rna':
   transposome=g.input('rna_mea_adapter','MEA adapter class for RNA-library tagmentation',M.ADAPTER,
                       source=branch_source)
   enzyme=g.input('rna_library_tn5','Tn5 for tagmenting pre-amplified cDNA',M.CATALYST,
                  source=branch_source)
   g.react('rna_native_finish','Tagment the pre-amplified cDNA with Tn5-MEA',K.TAGMENTATION,
           ((x,I.TEMPLATE),(transposome,I.STRUCTURAL),(enzyme,I.CATALYST)),(pre,),source=branch_source)
   g.declare_reviewed_scope((transposome.id,enzyme.id,'rna_native_finish'),branch_source)
  else:
   primer_source = 'Xiong et al. Supplementary Table 1, Custom_primers rows 10–11'
   common_forward = g.input('dna_first_forward','Published TruSeq first-round forward primer',M.OLIGO,
                            state=Construct([Segment(OLIGOS[7][0],OLIGOS[7][1])]),source=primer_source)
   common_reverse = g.input('dna_first_reverse','Published TruSeq first-round reverse primer',M.OLIGO,
                            state=Construct([Segment(OLIGOS[8][0],OLIGOS[8][1])]),source=primer_source)
   common_polymerase=g.input('dna_first_polymerase','First enrichment PCR polymerase class',M.CATALYST)
   g.react('dna_native_finish','Amplify the DNA-directed preparation in the first enrichment PCR',K.PCR,
           ((x,I.TEMPLATE),(common_forward,I.STRUCTURAL),(common_reverse,I.STRUCTURAL),
            (common_polymerase,I.CATALYST)),(pre,),
           geometry=PCRGeometry.unavailable(x.state,reason='The source reports two enrichment rounds. '
                                           'Supplementary Table 1 identifies both first-round oligos. Their 3′ portions include '
                                           'the published connector families. Occupied native sites and complete input strands remain open.'),
           source=branch_source)
   g.declare_reviewed_scope((common_forward.id,common_reverse.id),primer_source)
   g.declare_reviewed_scope((common_polymerase.id,'dna_native_finish'),branch_source)
  f=g.input(key+'_forward','native '+key+' forward-library primer assignment/member unverified',M.OLIGO);r=g.input(key+'_reverse','native '+key+' opposite-library primer assignment/member unverified',M.OLIGO);pol=g.input(key+'_polymerase','native '+key+' library PCRenzyme/cycling unverified',M.CATALYST)
  amp=g.product(key+'_library',lib.name,M.LIBRARY,state=mixed_state('native amplified/cocarried classes',True),inferred=True)
  g.react(key+'_pcr','INFERRED — native '+key+' library amplification relation',K.PCR,((pre,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST)),(amp,),geometry=PCRGeometry.unavailable(pre.state,reason=('The RNA index PCR uses the tagmented cDNA fraction. Primer contacts on the '
                    'recovered transposon ends remain open.' if key == 'rna' else
                    'The DNA index PCR uses the first enrichment product. Native first-round '
                    'ends and index-primer landing sites remain open.')),source=branch_source)
  instrument = ('HiSeq X Ten or NovaSeq 6000, standard Illumina TruSeq acquisition'
                if key == 'dna' else 'NovaSeq 6000 with both Nextera and TruSeq read primers')
  g.sequence(amp, SequencingPlan(library=lib, acquired_roles=('Read 1', 'Read 2'),
                                  read_lengths={'Read 1': 150, 'Read 2': 150},
                                  limitation=instrument + ' per published Extended Data Fig. 1. '
                                             'Index cycles and physical primer landing remain unresolved.'))
 g.declare_reviewed_scope(('cells','t5','t7','rt_primer','tso','firstwell_pa_tn5','firstwell_tag','firstwell_rt_enzyme','firstwell_rt','aliquot_condition','branch_inputs','dna_forward','dna_reverse','dna_polymerase','dna_pcr','dna_library','rna_forward','rna_reverse','rna_polymerase','rna_pcr','rna_library'),SOURCE)
 return g.require_publishable()
