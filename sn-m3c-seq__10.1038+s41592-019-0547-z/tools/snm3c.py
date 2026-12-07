"""Lee2019 sn-m3C-seq: owned contact front end and source-qualified2018 native finish."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature, complement_segments, revcomp
from restriction import DPNII
from protocol_model import role
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import ProtocolGraph, MaterialKind, InputRole, StepKind, SequencingPlan, Terminal, Disposition
import seqprimers as sp
TITLE='sn-m3C-seq — contacts and DNA methylation from one nucleus'
NOTES='01_sn-m3c-seq.html'
SOURCE='Lee et al., Nature Methods2019, <a href="https://doi.org/10.1038/s41592-019-0547-z">doi:10.1038/s41592-019-0547-z</a>; published PMC6765423 SupplementalMethods Hi-C/3C, FANS, library preparation and data processing.'
CITATION=SOURCE
SUMMARY='Fixed chromatin is DpnII-digested and proximity-ligated without biotin fill-in. Sorted nuclei enter bisulfite conversion and the explicitly inherited Luo2018 snmC-seq2 native finishing procedure.'
CAVEAT='The inherited2018 scope is random-priming/Adaptase/indexing/recovery, applied here to contact DNA. Native index/random-primer members and Adaptase end geometry remain unassigned. An inferred regional PCR view shows the P5 footprint after the initial copy reaches RP-H. PE150 and computational25-base5′/3-base3′ trims do not establish molecular adapter lengths or exact primer landing. The original contact motif can become physical U/C at bisulfite-converted cytosines; its unconverted drawing is not the pre-PCR substrate.'
WORKFLOW=SimpleNamespace(amplification='bisulfite-PCR',marking='none')
RANDOM_PRIMER_TRIM_NT=25
ADAPTASE_TAIL_TRIM_NT=3
RP_HANDLE='TTCCCTACACGACGCTCTTCCGATCT'
# Invariant 3′ blocks in the explicitly delegated Luo 2018 Supplementary Table 2.
P5_TABLE_SUFFIX='ACTCTTTCCCTACACGACGCTCT'
P7_TABLE_SUFFIX='GTGACTGGAGTTCAGACGTGTGCTCTT'
NATIVE_P7_REGION='Adaptase-derived tail and P7 stub; landing unassigned'

CELL_FEATURE=feature('snm3c_inline','cell_barcode','unknown',group='cell_identity',note='2018-family inline cell identifier; selected native member unassigned.')
I5_FEATURE=feature('snm3c_i5','sample_index','unknown',group='cell_identity',note='Dual library-pool index; member/width allocation unassigned for this study.')
I7_FEATURE=feature('snm3c_i7','sample_index','unknown',group='cell_identity',note='Dual library-pool index; member/width allocation unassigned for this study.')
def random_parts():
 return [Segment('inherited2018 RP-H handle',RP_HANDLE),role('inline cell barcode; member unassigned',molecular_feature=CELL_FEATURE),Segment('inherited2018 H9 tract','H'*9,placeholder=True)]
def copied_p5_reference():
 return Construct([Segment('copied RP-H handle',RP_HANDLE,inferred=True),*random_parts()[1:],
                   role('contact-derived path to the opposite end'),role(NATIVE_P7_REGION)],
                  name='Inferred regional paired RP-H reference')

def p5_footprint_length():
 return max(length for length in range(1,len(RP_HANDLE)+1)
            if P5_TABLE_SUFFIX.endswith(RP_HANDLE[:length]))

def contact_product():
 return Construct([role('contact locus A'),Segment('unfilled cohesive contact junction',DPNII.site),role('contact locus B')],name='unconverted DpnII contact-product example')
FINAL_LIBRARY=Construct([role('native P5/indexed end; geometry/member unassigned',molecular_feature=I5_FEATURE),*random_parts()[1:],role('contact-derived DNA copy; converted-parent signal encoded in bases'),role('native Adaptase-dependent span and P7/index end; geometry/member unassigned',molecular_feature=I7_FEATURE)],name='sn-m3C native source-limited library')
SEQ_PRIMERS=()
FINAL_CAPTION='Native contact-library endpoint roles; complete opposite-end geometry remains unassigned.'
SEQUENCING_INTRO='PE150: MiSeq/HiSeq4000 for cultured-cell samples and HiSeq4000/NovaSeq6000 for human cortex. Both reads are computationally trimmed25bases at5′ and3bases at3′; this is not a molecular tail-length claim.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SHOW_READ_CONTENT=False
READ_SPECS=(sp.read_spec('Read 1',150,'Contact/methylation sequence; source processing trims first25 and last3 bases','extract_then_include'),sp.read_spec('Read 2',150,'Contact/methylation sequence; source processing trims first25 and last3 bases','include'),sp.read_spec('Index 1 (i7)','unassigned','Native pool-index acquisition unassigned','undetermined'),sp.read_spec('Index 2 (i5)','unassigned','Native pool-index acquisition unassigned','undetermined'))
def final_library():return FINAL_LIBRARY

def role_scene(text,label):
 sc=Scene();sc.strand('DNA',[role(text)],label=label);return sc

def copied_state(*,adapted=False):
 sc=Scene();sc.strand('original',[role('original converted contact DNA; physical U at converted C; protected methyl-C retained')],label='independent original template; later fate unassigned')
 parts=[*random_parts(),role('new contact-DNA copy; methylation represented by copied base sequence, not retained chemical5mC')]
 if adapted:parts.append(role('native Adaptase-added3′ end; extent/sequence unassigned'))
 sc.strand('copy',parts,label='single-strand Adaptase/PCR precursor' if adapted else 'new copy; original/copy duplex occupancy unassigned before denaturation',mod5='SpC3')
 return sc

def post_pcr_state():
 sc=Scene.duplex(list(FINAL_LIBRARY),label='expected amplified library population',unpaired=tuple(p.name+"'" for p in FINAL_LIBRARY if p.is_role_token()))
 sc.strand('residual0',[role('possible co-carried original converted contact DNA; U/C chemistry/integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual1',[role('possible co-carried5′C3 RP-H/Adaptase contact-copy templates; integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 return sc

POST_PCR_STATE=post_pcr_state()

def cut_scene():
 sc=Scene()
 left=[role('left chromosomal flank; sequence/length unassigned')]
 left_bottom=[Segment('left fragment5′ cohesive end',revcomp(DPNII.overhang)),*complement_segments(left)]
 sc.strand('left top',left,label='left DpnII fragment',mod3='OH')
 sc.anneal('left bottom',left_bottom,to='left top',pair=(left[0].name+"'",left[0].name),unpaired=(left[0].name+"'",),label='left DpnII fragment',mod5='p')
 sc.overhang('left bottom','left fragment5′ cohesive end',polarity='5-prime',owner='substrate',text='DpnII5′ GATC')
 right=[Segment('right fragment5′ cohesive end',DPNII.overhang),role('right chromosomal flank; sequence/length unassigned')]
 right_bottom=complement_segments(right[1:])
 sc.strand('right top',right,label='right DpnII fragment',mod5='p')
 sc.anneal('right bottom',right_bottom,to='right top',pair=(right[1].name+"'",right[1].name),unpaired=(right[1].name+"'",),label='right DpnII fragment',mod3='OH')
 sc.overhang('right top','right fragment5′ cohesive end',polarity='5-prime',owner='substrate',text='DpnII5′ GATC')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 sample=g.input('sample','formaldehyde-fixed chromatin sample',MaterialKind.BIOLOGICAL,state=role_scene('chromosomal DNA in fixed chromatin','fixed chromatin'),primary=True)
 dpnii=g.input('dpnii','DpnII',MaterialKind.CATALYST)
 cut=g.product('cut','DpnII-cut chromatin',MaterialKind.MOLECULAR,state=cut_scene())
 g.react('digest','DpnII digestion37°C overnight',StepKind.DIGESTION,((sample,InputRole.TEMPLATE),(dpnii,InputRole.CATALYST)),(cut,))
 heat=g.input('heat','62°C10min DpnII inactivation',MaterialKind.CONDITION)
 inactive=g.product('inactive','enzyme-inactivated DpnII-cut chromatin',MaterialKind.MOLECULAR,state=cut.state,chemical_state=cut.state)
 g.react('inactivate','Heat-inactivate DpnII; no biotin fill-in',StepKind.THERMAL_TREATMENT,((cut,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),(inactive,))
 ligase=g.input('ligase','T4 DNA ligase',MaterialKind.CATALYST)
 contact=contact_product();contact_scene=Scene.duplex(list(contact),label='unconverted expected cohesive contact',unpaired=tuple(s.name+"'" for s in contact if s.is_role_token()))
 contacts=g.product('contacts','unselected in situ contact products',MaterialKind.MOLECULAR,state=contact_scene)
 g.react('ligate_contacts','Contact ligation4h room temperature; no biotin pull-down',StepKind.PROXIMITY_LIGATION,((inactive,InputRole.TEMPLATE),(ligase,InputRole.CATALYST)),(contacts,))
 qc_source = "Lee et al. associated manuscript PMC6765423, in situ 3C Methods, pp. 10–11"
 strainer = g.input('nucleus_strainer', 'Nylon cell strainer before sorting',
                    MaterialKind.SELECTION, source=qc_source)
 strained = g.product('strained_contacts', 'Filtered contact-bearing preparation',
                      MaterialKind.MOLECULAR, state=contacts.state)
 excluded = g.product('straining_excluded', 'Material retained by the cell strainer', MaterialKind.WASTE)
 g.react('strain_contacts', 'Filter the contact-bearing preparation before QC allocation',
         StepKind.CLEANUP, ((contacts, InputRole.TEMPLATE), (strainer, InputRole.SELECTION)),
         (strained, excluded), changes_molecule=False, source=qc_source)
 g.discard(excluded, 'Excluded by straining; molecular composition unassigned.')
 g.declare_reviewed_scope((strainer.id, 'strain_contacts'), qc_source)
 qc_amount=g.input('qc_amount','10% sample for conventional-library shallow MiSeq QC',MaterialKind.CONDITION)
 remainder=g.product('remaining_contacts','contact-bearing sample for nucleus sorting',MaterialKind.MOLECULAR,state=contacts.state)
 qc=g.product('qc_fraction','10% sample withdrawn for conventional-library preparation',MaterialKind.MOLECULAR)
 g.react('take_qc','Take source 10% conventional-library QC aliquot',StepKind.SAMPLING,
         ((strained,InputRole.TEMPLATE),(qc_amount,InputRole.CONDITION)),(remainder,qc),
         changes_molecule=False, source=qc_source)
 qc_library=g.product('conventional_qc_library','Conventional library from the separate 10% QC fraction',
                      MaterialKind.LIBRARY, source=qc_source)
 g.react('prepare_conventional_qc','Prepare the separate conventional library',StepKind.MAGIC,
         ((qc,InputRole.TEMPLATE),),(qc_library,), source=qc_source,
         reason='The in situ 3C Methods name conventional library preparation for the shallow MiSeq QC '
                'aliquot before single-nucleus sorting. The conventional operation order and oligos '
                'remain open. The snmC-seq2 preparation described separately does not specify this QC aliquot.')
 miseq=g.input('miseq_qc','MiSeq for the separate shallow QC run',MaterialKind.CONDITION)
 acquired_qc=g.product('shallow_miseq_qc','Shallow MiSeq QC result',MaterialKind.QC)
 g.react('acquire_shallow_qc','Sequence the conventional library for quality control',StepKind.GENERIC,
         ((qc_library,InputRole.TEMPLATE),(miseq,InputRole.CONDITION)),(acquired_qc,),
         changes_molecule=False)
 g.mark_terminal(Terminal(acquired_qc.id,Disposition.QC,
                         reason='Separate quality-control acquisition. Read lengths remain unassigned.'))
 gates=g.input('sorting','Hoechst/singlet/DNA-content FANS gates;384-well deposition',MaterialKind.CONDITION)
 nucleus=g.product('nucleus','single contact-bearing nucleus',MaterialKind.BIOLOGICAL,state=contacts.state)
 others=g.product('other_nuclei','nuclei outside selected single-nucleus lineage',MaterialKind.BIOLOGICAL)
 g.react('sort_nucleus','Sort individual intact Hoechst-labelled nuclei',StepKind.SAMPLING,((remainder,InputRole.TEMPLATE),(gates,InputRole.CONDITION)),(nucleus,others));g.mark_terminal(Terminal(others.id,Disposition.UNRESOLVED,reason='Other nuclei are outside this selected lineage; no physical discard inference.'))
 protease=g.input('protease','sorted-nucleus proteinase treatment; detailed input conditions unassigned',MaterialKind.CATALYST)
 released=g.product('released','released contact DNA',MaterialKind.MOLECULAR,state=role_scene('unconverted contact DNA; native fragments and junctions','released DNA'))
 g.react('release_dna','Digest sorted-nucleus proteins before inherited bisulfite workflow',StepKind.DEPROTEINIZATION,((nucleus,InputRole.TEMPLATE),(protease,InputRole.CATALYST)),(released,))
 bs=g.input('bisulfite','inherited2018 bisulfite conversion reagents',MaterialKind.CONDITION)
 converted=g.product('converted','physical converted contact DNA strands',MaterialKind.MOLECULAR,state=role_scene('converted contact DNA: original unmethylated C→U; protected methyl-C retained; contact junction C/U unassigned','original converted strands'))
 g.react('convert','Bisulfite convert contact DNA before library copying',StepKind.CHEMICAL_CONVERSION,((released,InputRole.TEMPLATE),(bs,InputRole.CONDITION)),(converted,))
 binding=g.input('binding','inherited2018 binding/desulfonation/wash recovery',MaterialKind.SELECTION)
 recovered=g.product('recovered','recovered converted contact DNA',MaterialKind.MOLECULAR,state=converted.state)
 bs_waste=g.product('bs_waste','conversion-recovery non-retained fractions',MaterialKind.WASTE)
 g.react('recover_bs','Bind/desulfonate/wash and recover converted contact DNA',StepKind.CLEANUP,((converted,InputRole.TEMPLATE),(binding,InputRole.SELECTION)),(recovered,bs_waste));g.discard(bs_waste,'Source-method physical recovery fraction; composition unassigned.')
 primer=g.input('random_primer','inherited2018 blocked RP-H indexed random primer; native member unassigned',MaterialKind.OLIGO)
 denature=g.input('denature','95°C3min then ice2min',MaterialKind.CONDITION)
 annealed=g.product('annealed','denatured converted contact templates with RP-H',MaterialKind.MOLECULAR,state=recovered.state)
 g.react('denature_originals','Inherited2018 converted-DNA denaturation',StepKind.THERMAL_TREATMENT,((recovered,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(denature,InputRole.CONDITION)),(annealed,))
 klenow=g.input('klenow','inherited2018 Klenow exo-minus random extension',MaterialKind.CATALYST)
 copied=g.product('copied','indexed contact-DNA copies alongside original templates',MaterialKind.MOLECULAR,state=copied_state())
 g.react('random_prime','Inherited random extension4°C5min,25°C5min,37°C60min',StepKind.EXTENSION,((annealed,InputRole.TEMPLATE),(klenow,InputRole.CATALYST)),(copied,))
 exo=g.input('exo','ExonucleaseI',MaterialKind.CATALYST);rsap=g.input('rsap','rSAP',MaterialKind.CATALYST)
 treated=g.product('treated','treated expected contact-DNA copies',MaterialKind.MOLECULAR,state=copied.state)
 chemical=g.product('chemical_products','ExoI/rSAP chemical products; physical partition unassigned',MaterialKind.MOLECULAR)
 g.react('exo_rsap','Inherited ExoI/rSAP37°C30min',StepKind.DIGESTION,((copied,InputRole.TEMPLATE),(exo,InputRole.CATALYST),(rsap,InputRole.CATALYST)),(treated,chemical))
 other_reactions=g.input('other_reactions','seven independently inline-indexed reactions for inherited eight-way pooling',MaterialKind.MOLECULAR)
 pooled=g.product('pooled','pooled contact libraries; selected nucleus lineage shown',MaterialKind.MOLECULAR,state=treated.state)
 g.react('pool_eight','Inherited2018 eight-way inline-indexed reaction pooling',StepKind.POOL,((treated,InputRole.TEMPLATE),(chemical,InputRole.TEMPLATE),
          (other_reactions,InputRole.TEMPLATE)),(pooled,))
 spri=g.input('spri','SPRI beads',MaterialKind.SELECTION)
 clean=g.product('clean','recovered native copies in10µlEB',MaterialKind.MOLECULAR,state=pooled.state);waste=g.product('priming_waste','0.8×SPRI non-retained fraction',MaterialKind.WASTE)
 g.react('clean_primed','Inherited0.8×SPRI before Adaptase',StepKind.CLEANUP,((pooled,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(clean,waste));g.discard(waste,'Physical recovery fraction; molecular depletion unassigned.')
 adapt_heat=g.input('adapt_heat','95°C3min then ice2min',MaterialKind.CONDITION)
 ss=g.product('ss_copies','denatured contact-DNA copies for Adaptase',MaterialKind.MOLECULAR,state=clean.state)
 g.react('denature_copies','Denature recovered copies before Adaptase',StepKind.THERMAL_TREATMENT,((clean,InputRole.TEMPLATE),(adapt_heat,InputRole.CONDITION)),(ss,))
 adapter=g.input('adapter','native Adaptase3′ completion end; bases unassigned',MaterialKind.ADAPTER);adaptase=g.input('adaptase','Adaptase module',MaterialKind.CATALYST)
 adapted=g.product('adapted','native single-strand Adaptase-completed copies',MaterialKind.MOLECULAR,state=copied_state(adapted=True))
 g.react('adaptase_tag','Inherited Adaptase37°C30min,95°C2min',StepKind.ADAPTER_ATTACHMENT,((ss,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(adaptase,InputRole.CATALYST)),(adapted,))
 primer_source='Lee et al. sn-m3C-seq Methods and delegated Luo 2018 Library preparation, Table 2'
 primer_stock=g.input('index_primer_stock','Inherited custom P5/P7 indexing primer mix',MaterialKind.MOLECULAR,
                      source=primer_source)
 f=g.product('forward','inherited P5 indexed primer family; invariant Table 2 suffix',
           MaterialKind.OLIGO,state=Construct([
               role('P5 and unassigned i5 tail',molecular_feature=I5_FEATURE),
               Segment('P5 invariant 3′ block',P5_TABLE_SUFFIX)]))
 r=g.product('reverse','inherited P7 indexed primer family; invariant Table 2 suffix',
           MaterialKind.OLIGO,state=Construct([
               role('P7 and unassigned i7 tail',molecular_feature=I7_FEATURE),
               Segment('P7 invariant 3′ block',P7_TABLE_SUFFIX)]))
 g.react('index_mix_components','Identify the co-present inherited indexing primer contributions',
         StepKind.GENERIC,((primer_stock,InputRole.TEMPLATE),),(f,r),changes_molecule=False,source=primer_source)
 g.declare_reviewed_scope((primer_stock.id,'index_mix_components'),primer_source)
 kapa=g.input('kapa','KAPA HiFi HotStart library PCR',MaterialKind.CATALYST)
 reference=copied_p5_reference()
 copied=g.product('pcr_copied_rp','Representative local pair after copying through RP-H',
                  MaterialKind.MOLECULAR,state=reference,inferred=True)
 g.react('copy_rp','INFERRED — P7-mediated first copy exposes complementary RP-H',
         StepKind.EXTENSION,((adapted,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),
                             (r,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),(copied,),
         reason='Conditional on extension across the RP-H region within the same 15-cycle PCR. '
                'Native P7 footprint and complete first-copy boundaries remain unassigned.')
 amp=g.product('amplified','indexed contact-library pool',MaterialKind.LIBRARY,state=POST_PCR_STATE)
 g.react('library_pcr','INFERRED — amplify from the locally paired RP-H region',
         StepKind.PCR,((copied,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),
                       (r,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),(amp,),
         geometry=PCRGeometry.regional(
             copied.state,PCRPrimer('invariant P5 3′ block',P5_TABLE_SUFFIX,p5_footprint_length()),
             reverse_pool='Luo 2018 Table 2 P7 family; native member unassigned',
             reverse_region=NATIVE_P7_REGION,
             statement='The P5 footprint pairs with copied RP-H after successful initial copying. '
                       'The native P7 binding site and whole-template geometry remain open.'))
 cleanup_source = 'Lee et al. 2019 library Methods citing Luo et al. 2018 Supplementary Methods steps 17–22'
 paired_amp=g.input('paired_amp','Indexed contact library in the corresponding PCR plate well',
                    MaterialKind.MOLECULAR,
                    state=role_scene('independently indexed DNA from corresponding PCR well',
                                     'Other well before the first cleanup'),
                    source=cleanup_source)
 first_pool_view = deepcopy(amp.state)
 first_pool_view.strand('paired PCR well', paired_amp.state.strands["DNA"].segs,
                        label='Corresponding indexed PCR well contribution')
 clean1=g.product('clean1','First recovered pool',MaterialKind.LIBRARY,state=first_pool_view)
 w1=g.product('waste1','First cleanup non-retained fraction',MaterialKind.WASTE)
 magnet_workup = g.input('magnet_workup', 'Magnetic separation, washes and elution',
                         MaterialKind.CONDITION, source=cleanup_source)
 round1 = g.product('first_plate_pool', 'Corresponding indexed PCR well contents combined with SPRI beads',
                    MaterialKind.LIBRARY, state=first_pool_view)
 g.react('pool_first_plate_pairs', 'Combine corresponding PCR wells from four plates into two',
         StepKind.POOL, ((amp, InputRole.TEMPLATE), (paired_amp, InputRole.TEMPLATE),
                        (spri, InputRole.SELECTION)), (round1,),
         changes_molecule=False, source=cleanup_source)
 g.react('cleanup1', 'Recover the first combined plate eluates',
         StepKind.CLEANUP, ((round1, InputRole.TEMPLATE), (magnet_workup, InputRole.CONDITION)),
         (clean1, w1), source=cleanup_source)
 g.discard(w1,'Physical cleanup fraction.')
 paired_eluate=g.input('paired_eluate','First cleanup eluate from the corresponding well of the other plate',
                       MaterialKind.MOLECULAR,
                       state=role_scene('two independently indexed PCR-well lineages after first cleanup',
                                        'Other plate eluate'),
                       source=cleanup_source)
 second_pool_view = deepcopy(clean1.state)
 second_pool_view.strand('paired first-cleanup eluate', paired_eluate.state.strands["DNA"].segs,
                         label='Corresponding eluate from the other plate')
 clean2=g.product('clean2','Second recovered pool',MaterialKind.LIBRARY,state=second_pool_view)
 w2=g.product('waste2','Second cleanup non-retained fraction',MaterialKind.WASTE)
 round2 = g.product('second_plate_pool', 'Corresponding first-cleanup eluates combined with fresh SPRI beads',
                    MaterialKind.LIBRARY, state=second_pool_view)
 g.react('pool_second_plate_pairs', 'Combine corresponding eluates from two plates into one',
         StepKind.POOL, ((clean1, InputRole.TEMPLATE), (paired_eluate, InputRole.TEMPLATE),
                        (spri, InputRole.SELECTION)), (round2,),
         changes_molecule=False, source=cleanup_source)
 g.react('cleanup2', 'Recover the second combined plate eluates',
         StepKind.CLEANUP, ((round2, InputRole.TEMPLATE), (magnet_workup, InputRole.CONDITION)),
         (clean2, w2), source=cleanup_source)
 g.declare_reviewed_scope((magnet_workup.id, 'pool_first_plate_pairs', 'pool_second_plate_pairs',
                           round1.id, round2.id), cleanup_source)
 g.discard(w2,'Physical cleanup fraction.')
 other_wells=g.input('other_column_wells','Other SPRI-recovered well eluates in the plate column',
                     MaterialKind.MOLECULAR,
                     state=role_scene('separately recovered material from the other column wells',
                                      'Other eluates from this column'),
                     source=cleanup_source)
 column_pool_view = deepcopy(clean2.state)
 column_pool_view.strand('other column eluates', other_wells.state.strands["DNA"].segs,
                          label='Other recovered column eluates')
 column=g.product('column_pool','Combined library eluates from one plate column',
                  MaterialKind.LIBRARY,state=column_pool_view)
 g.react('pool_column','Pool recovered well eluates by column before the third cleanup',
         StepKind.POOL,((clean2,InputRole.TEMPLATE),(other_wells,InputRole.TEMPLATE)),(column,))
 clean3=g.product('clean3','Third SPRI-recovered column pool',MaterialKind.LIBRARY,state=column_pool_view)
 w3=g.product('waste3','Third final cleanup non-retained fraction',MaterialKind.WASTE)
 g.react('cleanup3','Inherited final 0.8× SPRI cleanup',StepKind.CLEANUP,
         ((column,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(clean3,w3))
 g.discard(w3,'Physical cleanup fraction.')
 measured=g.product('measured_pool','Recovered column pool retained for sequencing',
                    MaterialKind.LIBRARY,state=column_pool_view)
 normalization_source = 'Lee et al. 2019 library Methods and Luo et al. 2018 Supplementary Methods step 26'
 qc = g.product('qubit_qc', 'Analytical column-pool aliquot', MaterialKind.QC,
                state=clean3.state)
 g.react('quantify_pool', 'Sample the recovered column pool for quantification', StepKind.SPLIT,
         ((clean3, InputRole.TEMPLATE),), (measured, qc), changes_molecule=False,
         source=normalization_source)
 assay = g.input('qubit_assay', 'Qubit dsDNA BR Assay Kit', MaterialKind.CONDITION,
                 source=normalization_source)
 assayed = g.product('assayed_pool_sample', 'Measured analytical aliquot', MaterialKind.QC)
 concentration = g.product('measured_pool_concentration', 'Measured column-pool concentration',
                           MaterialKind.CONDITION)
 g.react('measure_pool_concentration', 'Measure the column-pool concentration',
         StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
         (assayed, concentration), changes_molecule=False, source=normalization_source)
 g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Analytical material outside the sequencing pool.'))
 siblings = g.input('other_measured_pools', 'Other measured column pools', MaterialKind.MOLECULAR)
 library = g.product('library', FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=measured.state)
 g.react('pool_sequencing', 'Normalize column pools by measured concentration and combine for sequencing',
         StepKind.POOL, ((measured, InputRole.TEMPLATE), (siblings, InputRole.TEMPLATE),
                         (concentration, InputRole.CONDITION)), (library,),
         source=normalization_source)
 g.declare_reviewed_scope((assay.id, 'measure_pool_concentration'), normalization_source)
 acquisition_source = 'Published PMC6765423 Methods, Bulk and single-cell methylome library preparation'
 platform = g.input('sequencing_platform',
                    'MiSeq or HiSeq 4000 for cultured-cell libraries; HiSeq 4000 or NovaSeq 6000 for human prefrontal cortex',
                    MaterialKind.CONDITION, source=acquisition_source)
 submitted = g.product('submitted_pool', 'Normalized column-pool library at paired-end acquisition',
                       MaterialKind.LIBRARY, state=library.state)
 g.react('submit_pool', 'Submit the normalized column-pool library for PE150 sequencing',
         StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
         (submitted,), changes_molecule=False, source=acquisition_source)
 g.declare_reviewed_scope((platform.id, 'submit_pool', submitted.id), acquisition_source)
 g.sequence(submitted, SequencingPlan(
     library=FINAL_LIBRARY, acquired_roles=('Read 1', 'Read 2'),
     read_lengths={'Read 1': 150, 'Read 2': 150},
     limitation='Published PE150 acquisition. Native sequencing primer landing and index '
                'acquisition remain unassigned. Analysis trims 25 bases from the 5′ end and '
                'three from the 3′ end of each mate.',
 ))
 g.declare_reviewed_scope(('sample','dpnii','digest','cut','heat','inactivate','inactive','ligase','ligate_contacts','contacts','qc_amount','take_qc','prepare_conventional_qc','miseq_qc','acquire_shallow_qc','remaining_contacts','sorting','sort_nucleus','nucleus','protease','release_dna','released','bisulfite','convert','converted','binding','recover_bs','recovered','random_primer','denature','denature_originals','annealed','klenow','random_prime','copied','exo','rsap','exo_rsap','treated','other_reactions','pool_eight','pooled','spri','clean_primed','clean','adapt_heat','denature_copies','ss_copies','adapter','adaptase','adaptase_tag','adapted','forward','reverse','kapa','copy_rp','pcr_copied_rp','library_pcr','amplified','paired_amp','cleanup1','clean1','paired_eluate','cleanup2','clean2','other_column_wells','pool_column','cleanup3',
                           'quantify_pool','other_measured_pools','pool_sequencing','library'),SOURCE)
 return g.require_publishable()
