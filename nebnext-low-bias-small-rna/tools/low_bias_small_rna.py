"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from copy import deepcopy
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,dA_tailed_scene
import seqprimers as sp
SEQ_PRIMERS=()
ACQUIRED_ROLES=()
SEQUENCING_INTRO=''
SEQUENCING_UNAVAILABLE='Native complete primer/adapter strands and selected run are unassigned in this bounded source pass.'
SEQUENCING_ENDING=("Read 1 can continue from the small-RNA insert into the right-hand trimming interval. "
                  "In paired-end sequencing, Read 2 can read through into the opposite interval on the other strand. "
                  "The trimming intervals establish these local orientations. Exact primer sites remain unassigned.")
CAVEAT='The amplified library shows the two read-through intervals specified in the kit guide. Full adapter and splint orders, primer binding sites and index placement remain open. The read-length recommendation describes a possible run.'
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
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=PCRGeometry.unavailable(template.state,reason='The guide adds the LV UDI pair and master mix directly to the size-selected first-strand preparation. Both oligos are contributions of the named primer pair. Neither occupied first-copy contact nor the selected UDI member is established.',symmetric_species=symmetric))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product

def sequence(g,current,endpoint):
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=endpoint)
 qc=g.product('library_qc','Analytical sample for library size and concentration',M.QC,state=endpoint)
 g.react('allocate_library_qc','Allocate a sample for fragment analysis (§9)',K.SPLIT,
         ((current,I.TEMPLATE),),(lib,qc))
 analyzer=g.input('library_qc_analyzer','TapeStation, Bioanalyzer or comparable fragment analyzer',
                  M.CONDITION,source=SOURCE+' §9')
 assessed=g.product('library_qc_result','Analytical size distribution and concentration',M.QC)
 diluent=g.input('optional_qc_diluent','Dilution for the instrument range, where needed',
                 M.CONDITION,source=SOURCE+' §9')
 presented=g.product('presented_qc_sample','Analytical sample in the instrument range',M.QC,state=qc.state)
 g.react('prepare_library_qc','Prepare the analytical sample for the instrument range',
         K.GENERIC,((qc,I.TEMPLATE),(diluent,I.CONDITION)),(presented,),
         changes_molecule=False,source=SOURCE+' §9',
         reason='The manual advises dilution only when needed. The selected condition and dilution factor remain unassigned.')
 g.react('measure_library_qc','Assess size distribution and concentration',
         K.GENERIC,((presented,I.TEMPLATE),(analyzer,I.CONDITION)),(assessed,),
         changes_molecule=False,source=SOURCE+' §9')
 g.mark_terminal(Terminal(
     assessed.id, Disposition.QC,
     'Dilute the analytical sample if needed for the instrument range; retain separate sequencing stock.'))
 g.sequence(lib,SequencingPlan(library=lib.state,limitation=SEQUENCING_UNAVAILABLE))
 return lib

TITLE='NEBNext Low-bias Small RNA'
NOTES='01_nebnext-low-bias-small-rna.html'
SOURCE='<a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale3420.pdf">NEB E3420 manual v2.0_5/26</a>; LV UDI manual v2.0_6/26.'
SUMMARY=('The recommended read reports the small-RNA insert and may continue into the adapter. '
         'The opening RNA comes from the earlier heat denaturation. The workflow retains the manual’s '
         'two adapter ligations and short-insert selection in route 8A.')
MANUAL_TRIM={'Read 1':'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA','Read 2':'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'}
INPUT=ss('eligible small RNA',(role('native smallRNA less than120nt'),))
INPUT.strands['molecule'].mod5='p';INPUT.strands['molecule'].mod3='OH'
INPUT.ligation_end('molecule', INPUT.strands['molecule'].segs[0].name,
                   kind='single-strand', polarity='3-prime', owner='substrate',
                   text='Eligible RNA 3′ hydroxyl')
INPUT.note('molecule','Native RNA supplies the known 3′ hydroxyl; the first adapter contact remains open.')
LEFT=role('native LV UDI end A; exemplar i5 width eight, member/placement unassigned',molecular_feature=I5)
RIGHT=role('native LV UDI end B; exemplar i7 width eight, member/placement unassigned',molecular_feature=I7)
FINAL_LIBRARY = endpoint("Low-bias Small RNA 8A library, Read 1 strand orientation", (
    Segment("Read 2 read-through interval on the opposite strand",
            revcomp(MANUAL_TRIM["Read 2"]), inferred=True),
    role("copied small RNA insert"),
    Segment("Read 1 read-through interval", MANUAL_TRIM["Read 1"], inferred=True),
), LEFT, RIGHT)
FINAL_CAPTION='INFERRED library intervals from the two manual-specified trimming sequences. The remaining adapter sequences and exact index member remain open.'
READ_SPECS=(sp.read_spec('Read 1', '56 (recommendation)',
                         'Small RNA insert, with adapter read-through for short inserts', 'include'),)

def three_prime_product(substrate):
 insert, = substrate.strands['molecule'].segs
 adapter = role('native 3′ adapter; exact strand and bond unassigned')
 sc = molecule('source RNA with linked 3′ adapter', (insert, adapter),
               junctions=((insert.name, adapter.name, 'Reported 3′ attachment'),))
 sc.strands['molecule'].mod5 = substrate.strands['molecule'].mod5
 sc.ligation_end('molecule', insert.name, kind='splinted',
                 polarity='5-prime', owner='substrate', text='RNA 5′ phosphate')
 return sc


def dual_adapter_product(substrate):
 insert, adapter3 = substrate.strands['molecule'].segs
 adapter5 = role('native 5′ adapter; randomized-splint junction unassigned')
 return molecule('source RNA with linked 5′ and 3′ adapter regions',
                 (adapter5, insert, adapter3),
                 junctions=((adapter5.name, insert.name, 'Reported 5′ attachment'),
                            (insert.name, adapter3.name, 'Previously joined 3′ region')))


def cdna_state(template):
 sc = deepcopy(template)
 sc.note('molecule', 'RNA template retained. Connectivity to the modified 3′ adapter priming moiety is unresolved.')
 sc.strand('cDNA',[role('generated3-adapter-derived RT primer'),role('antisense copy of smallRNA'),role('native copied5-adapter boundary')],label='ssDNA extension class; free/tethered primer topology unassigned; not completed library')
 return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 rna=g.input('rna','eligible5-primeP/3-primeOH smallRNA; enrichedinput route',M.BIOLOGICAL,state=INPUT,primary=True)
 heat=g.input('heat','§1 RNA denaturation; native reaction preparation',M.CONDITION)
 melted=g.product('melted','denatured eligible RNA',M.MOLECULAR,state=INPUT)
 g.react('denature','RNA denaturation §1',K.THERMAL_TREATMENT,((rna,I.TEMPLATE),(heat,I.CONDITION)),(melted,),changes_molecule=False)
 donor_3 = role('commercial 3′ adapter; full strand and activation unresolved')
 adapter3_view = ss('native 3′ adapter', (donor_3,))
 adapter3_view.note('molecule', 'Its 5′ end joins the RNA 3′ hydroxyl in the productive junction. '
                    'Exact adapter chemistry remains unresolved.')
 a3=g.input('adapter3','1 µL prepared NEBNext LB 3′ adapter; dilution depends on input',M.ADAPTER,
            state=adapter3_view)
 l3=g.input('ligase3','NEBNextLB3-prime ligase',M.CATALYST)
 buffer3=g.input('ligation3_buffer','NEBNext LB Ligation Reaction Buffer',M.CONDITION,source=SOURCE+' §2.2')
 ligation3_program=g.input('ligation3_program','25 °C for 30 min, then hold at 4 °C',M.CONDITION,
                           source=SOURCE+' §2.4')
 three=g.product('three','3-prime-adapter-ligated RNA',M.MOLECULAR,state=three_prime_product(melted.state))
 free=g.product('free_adapter','excess unligated3-prime adapter',M.MOLECULAR,state=a3.state)
 g.react('ligate3','Ligate native3-prime adapter §2',K.LIGATION,((melted,I.TEMPLATE),(a3,I.STRUCTURAL),(l3,I.CATALYST),(buffer3,I.CONDITION),(ligation3_program,I.CONDITION)),(three,free),geometry=AdapterLigationGeometry.unavailable(
     'The template RNA 3′ hydroxyl is shown. Commercial adapter terminal chemistry and occupancy remain unresolved.',
     melted.state,a3.state))
 nuc=g.input('adapter_processing','LBAdaptorRemovalEnzymeMix:30C15min/75C5min',M.CATALYST)
 processed=g.product('processed','ligated RNA after enzyme processing',M.MOLECULAR,state=three.state)
 debris=g.product('processed_adapter','enzymatically processed excess adapter products',M.MOLECULAR)
 g.react('process_adapter','Enzymatically process excess adapter §3',K.DIGESTION,((three,I.TEMPLATE),(free,I.TEMPLATE),(nuc,I.CATALYST)),(processed,debris))
 acceptor_5 = role('commercial 5′ adapter; full strand and splint register unresolved')
 adapter5_view = ss('native 5′ adapter', (acceptor_5,))
 adapter5_view.note('molecule', 'Its 3′ end joins the retained RNA 5′ phosphate in the productive junction. '
                    'Exact adapter chemistry and splint contacts remain unresolved.')
 a5=g.input('adapter5','nativeLB5-prime adapter',M.ADAPTER,state=adapter5_view)
 l5=g.input('ligase5','NEBNext LB 5′ ligase',M.CATALYST)
 atp5=g.input('ligation5_atp','ATP for 5′ adapter ligation',M.MOLECULAR,source=SOURCE+' §4.2')
 enhancer5=g.input('ligation5_enhancer','NEBNext LB Ligation Enhancer',M.CONDITION,source=SOURCE+' §4.2')
 ligation5_program=g.input('ligation5_program','37 °C for 30 min, then hold at 4 °C',
                            M.CONDITION,source=SOURCE+' §4.4')
 g.declare_reviewed_scope((ligation5_program.id,), SOURCE+' §4.4')
 dual=g.product('dual','both adapters on target RNA',M.MOLECULAR,state=dual_adapter_product(processed.state))
 carried_debris=g.product('adapter_products_after_ligation','Processed excess adapter products remain in the ligation mixture',M.MOLECULAR)
 generated=g.product('generated_rt_primer','RT priming contribution modified from the previously ligated 3′ adapter in the same reaction; topology open',M.OLIGO,state=ss('native priming component; topology unassigned',(role('3-adapter-derived RT priming moiety; chemistry/connectivity unassigned'),)))
 g.react('ligate5','Ligate the 5′ adapter and generate the RT priming contribution (§4, Fig. 1)',K.LIGATION,
     ((processed,I.TEMPLATE),(debris,I.TEMPLATE),(a5,I.STRUCTURAL),(l5,I.CATALYST),
      (atp5,I.STRUCTURAL),(enhancer5,I.CONDITION),(ligation5_program,I.CONDITION)),
     (dual,generated,carried_debris),geometry=AdapterLigationGeometry.unavailable(
     'NEB describes a randomized splint-based workflow. The §4.2 mixture names the adapter, '
     'ATP, enhancer and ligase stocks. The splint stock assignment, its contacts and the '
     'connectivity of the 3′-adapter-derived priming contribution remain unassigned.',
     processed.state,a5.state),source=SOURCE+' §4 and Fig. 1')
 rt_source = SOURCE + ' §5.1–3'
 rt = g.input('rt', 'NEBNext LB RT Enzyme Mix', M.CATALYST, source=rt_source)
 rt_buffer = g.input('rt_buffer', 'NEBNext LB RT Reaction Buffer', M.CONDITION, source=rt_source)
 dtt = g.input('rt_dtt', '100 mM DTT stock', M.CONDITION, source=rt_source)
 rt_program = g.input('rt_program', '42 °C for 15 minutes, then 70 °C for 10 minutes',
                      M.CONDITION, source=rt_source)
 copied=g.product('copied','native RNA/ss-cDNA reaction',M.MOLECULAR,state=cdna_state(dual.state))
 rt_debris=g.product('adapter_products_after_rt','Adapter-product fraction carried into the first bead separation',M.MOLECULAR)
 g.react('rt_copy','Reverse-transcribe from generated native RT primer §5',K.REVERSE_TRANSCRIPTION,((dual,I.TEMPLATE),(carried_debris,I.TEMPLATE),(generated,I.STRUCTURAL),
     (rt,I.CATALYST),(rt_buffer,I.CONDITION),(dtt,I.CONDITION),(rt_program,I.CONDITION)),
     (copied,rt_debris),source=rt_source)
 beads1=g.input('rt_beads1','§6.2 53µl1X beads',M.SELECTION)
 short=g.product('rt_supernatant','retained cDNA-containing supernatant',M.MOLECULAR,state=copied.state)
 large=g.product('large_rt','discarded first-bind large-fragment beads',M.WASTE)
 g.react('rt_first_bind','Bind large products; retain supernatant §6.6',K.SELECTION,((copied,I.TEMPLATE),(rt_debris,I.TEMPLATE),(beads1,I.SELECTION)),(short,large),changes_molecule=False)
 g.discard(large,'Physically discarded first beads carrying unwanted large fragments.')
 bound=recover(g,'rt_second_bind',short,'§6.7–6.17 add53µl1X beads+40µl isopropanol; retain boundcDNA; discard supernatant/washes')
 elution_source = SOURCE + ' §§6.18–6.19 and 7.1'
 eluent = g.input('rt_eluent', '22 µL 0.1× TE for bead elution', M.CONDITION,
                  source=elution_source)
 selected = g.product('rt_eluate', '20 µL cleared size-selected cDNA transferred to the PCR tube',
                      M.MOLECULAR, state=bound.state)
 retained_beads = g.product('rt_elution_residual', 'Remaining bead suspension and non-transferred material',
                            M.MOLECULAR)
 g.react('elute_size_selected_cdna', 'Elute the bead-bound cDNA and transfer 20 µL',
         K.CLEANUP, ((bound,I.TEMPLATE),(eluent,I.CONDITION)),
         (selected,retained_beads), changes_molecule=False, source=elution_source)
 g.mark_terminal(Terminal(retained_beads.id, Disposition.UNRESOLVED,
                          'Non-transferred material; recovery and later disposition remain unassigned.'))
 g.declare_reviewed_scope((eluent.id,'elute_size_selected_cdna'),elution_source)
 primer_source = SOURCE + " §7.1, NEBNext LV UDI Primer Pair"
 pair = g.input('lv_udi_primer_pair', '5 µL of the supplied LV UDI Primer Pair for the selected well',
                M.MOLECULAR, source=primer_source)
 f = g.product('forward', 'Forward contribution of the supplied LV UDI primer pair', M.OLIGO)
 r = g.product('reverse', 'Reverse contribution of the supplied LV UDI primer pair', M.OLIGO)
 g.react('index_primer_components', 'Identify the two co-present primer contributions',
         K.GENERIC, ((pair, I.TEMPLATE),), (f, r), changes_molecule=False,
         source=primer_source)
 g.declare_reviewed_scope((pair.id, 'index_primer_components'), primer_source)
 pol = g.input('polymerase', '25 µL NEBNext Ultra II Q5 PCR Master Mix',
               M.CATALYST, source=SOURCE + ' §7.1')
 amp=pcr(g,'pcr',selected,FINAL_LIBRARY,'INFERRED read-through intervals — amplify size-selected cDNA with LV UDI primers (9–22 cycles by input, §7)',f,r,pol)
 for name, value in (('i5 forward-workflow', 'CCTTTCAC'), ('i7 expected read', 'TCTTGTTT')):
  indexed = Segment('E3390 A1 ' + name, value,
                    feature=feature('low_bias_e3390_a1_' + name[:2], 'sample_index', 'fixed'))
  index_reference = Scene.duplex([indexed], label=indexed.name)
  g.annotate(DetailView('pcr', 'LV UDI Set 2A reference ' + name,
                        'E3420 v2.0 §7.1 uses one premixed pair. E3390 v2.0 Table 3.1 '
                        'defines this eight-base interval for example well A1. Native primer '
                        'contacts and the actual selected well remain open.',
                        state=index_reference))
 b=g.input('post_first_beads','selected§8A 60µl1.2X beads',M.SELECTION)
 sup=g.product('post_supernatant','retained short-library supernatant',M.MOLECULAR,state=amp.state)
 large2=g.product('post_large','discarded large-fragment first beads',M.WASTE)
 g.react('post_first_bind','INFERRED library intervals — retain supernatant and discard large-fragment beads §8A.6',K.SELECTION,((amp,I.TEMPLATE),(b,I.SELECTION)),(sup,large2),changes_molecule=False)
 g.discard(large2,'Physically discarded1.2X first-bind beads; no complete class depletion asserted.')
 wash_source = SOURCE + ' §8A.7–14'
 second_beads = g.input('post_second_bind_selection', '40 µL (0.8×) purification beads; two 80% ethanol washes',
                        M.SELECTION, source=wash_source)
 washed_beads = g.product('post_second_bind_kept', 'Short-library DNA retained on washed beads',
                          M.MOLECULAR, state=sup.state)
 washes = g.product('post_second_bind_waste', 'Second-bind supernatant and ethanol washes', M.WASTE)
 g.react('post_second_bind', 'Bind short-library DNA and wash the retained beads', K.SELECTION,
         ((sup,I.TEMPLATE),(second_beads,I.SELECTION)), (washed_beads,washes),
         changes_molecule=False,source=wash_source)
 g.discard(washes,'Discarded supernatant and washes; residual DNA is unassigned.')
 elution_source = SOURCE + ' §8A.15–17'
 te = g.input('post_elution_te', '17 µL 0.1× TE', M.CONDITION, source=elution_source)
 final = g.product('post_elution_transfer', '15 µL cleared eluate transferred to a new PCR tube',
                   M.MOLECULAR, state=washed_beads.state)
 residual = g.product('post_elution_residual', 'Beads and untransferred fraction', M.MOLECULAR)
 g.react('post_library_elution', 'Elute the prepared library and transfer the cleared supernatant',
         K.EXTRACTION, ((washed_beads,I.TEMPLATE),(te,I.CONDITION)), (final,residual),
         changes_molecule=False,source=elution_source)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,
                          'The amount of DNA remaining with the beads is unassigned.'))
 sequence(g,final,FINAL_LIBRARY)
 g.declare_reviewed_scope((rt_buffer.id, dtt.id, rt_program.id), rt_source)
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('rna','heat','denature','adapter3','ligase3','ligation3_buffer','ligation3_program','ligate3','adapter_processing','process_adapter','adapter5','ligase5','ligation5_atp','ligation5_enhancer','ligate5','generated_rt_primer','rt','rt_copy','rt_beads1','rt_first_bind','rt_second_bind_selection','rt_second_bind','forward','reverse','polymerase','pcr','post_first_beads','post_first_bind','post_second_bind_selection','post_second_bind','post_elution_te','post_library_elution','allocate_library_qc','optional_qc_diluent','prepare_library_qc','library_qc_analyzer','measure_library_qc','library')
