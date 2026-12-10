"""Published time-ChIP0hr arm; local partial preparation graph, not a full library model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                            InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
                            SourceItem, StepKind as S, Terminal)

CONTROLS={'GC30': 'CAATTTGTGTTAGAATCGTTTGATTATACATAGTTTTCTGCTAATGACTCAACATATGCTATCTTTCTATATTCAGAGTCACCTTCATAATTGTCTATCATAGTTCGTATTATACAGTATATTAGTCGTGACTATTAATGTGGAATACCA', 'GC40': 'CCTATTCTCCTACGATACTATATATGATCCGCGTTATGGAACGTCCATATAAGTAGAAGTAAGTAGTTGATTGGTACTACGTAGAGCCAAGTGTCCGTTATACCCGAACGTGCTACACTTGCACATCAGGTAATTATAGAACGTCATTAA', 'GC50': 'CCTCATAGATACTTGTCCTTGCGAGGAAGTTTCGTTCGCTTGGCTTCTGCAAGAAGGCCGAAGCGCGCCTTAGCTAAGTTGTATCGGGGTCTTATACCTTGTAGCGACGGATAATGTGCGCACTAAGCAATAACGTTGCAACGACCCTAG', 'GC60': 'CGGCTACCGCTGCCATGCCGTATTATCGATAGGAACACGGGTCAGGGAGGACCTGCTCCACTGCCACGTTTGCAGCGACATCTCGGTCGTCGTCGCATAGGGTTGCTTCGGTTAGCGCCTACTGTGCGCTATTCCAAGTTCGCCGCCGAG', 'GC70': 'CGGCGGAATTGCCAGCACCGCGTGGGCTCTGGGAGCTTCACCCGCCCAACACGGTCACGCCGCCGGATACTGCGTGGATTGGCTCGGCCAGCGCTCCACCGGCTCCCTGCTGCCCGCGGTTGGGTTTTGTGGCTGCGCGGTGAGGCCAGA'}
SOURCE='PublishedDeaton2016 eLife15316v2 mainMethods349–355/385, originalPDFp18 units; publishedS5wholeworkbook. Only source0hr H3.3ESC arm here; othertimes/variantsnotanotherprotocol.'

PAGE_FILE = 'time-chip.html'
BOWMAN_FIGURE = 'Bowman et al. (2013), doi:10.1186/1471-2164-14-466, Figure 2 and Additional file 1'
BOWMAN_WORKUP = 'Bowman et al. (2013), Additional file 2, library steps 1–4 and SPRI cleanup'
BARCODED_PRIMER_HEAD = 'CAAGCAGAAGACGGCATACGAGAT'
BARCODED_PRIMER_END = 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'
A_U1 = 'ACACTCTTTCCCTACACGACGCTCTTCCGATCT'
A_U2 = 'GATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
PCR_U = 'AATGATACGGCGACCACCGAGATCT' + A_U1
PE50_ARCHIVE = DepositedReadLayout('SRR3203856', (('Read 1', 50), ('Read 2', 50)),
                                    'https://www.ncbi.nlm.nih.gov/sra/SRR3203856')


def bowman_adapter():
    stem_size = 12
    a1_body = Segment('A.U1 outside the paired stem', A_U1[:-stem_size-1])
    a1_stem = Segment('A.U1 stem', A_U1[-stem_size-1:-1])
    tail = Segment('A.U1 terminal dT', A_U1[-1], note='Terminal phosphorothioate bond')
    a2_stem = Segment('A.U2 stem', A_U2[:stem_size])
    a2_body = Segment('A.U2 outside the paired stem', A_U2[stem_size:])
    adapter = Scene()
    adapter.strand('A.U1', (a1_body, a1_stem, tail), mod3='terminal PS bond')
    adapter.anneal('A.U2', (a2_stem, a2_body), to='A.U1',
                   pair=(a2_stem.name, a1_stem.name), unpaired=(a2_body.name,), mod5='p')
    adapter.ligation_end('A.U1', tail.name, kind='cohesive', polarity='3-prime',
                         owner='adapter', text='3′ dT')
    return adapter


def selected_ligation(insert, adapter):
    a1 = adapter.strands['A.U1'].segs
    a2 = adapter.strands['A.U2'].segs
    parts = (*a1, insert, Segment('Retained genomic dA', 'A', inferred=True), *a2)
    scene = Scene()
    scene.strand('top', parts, label='INFERRED — conditional two-ended Bowman ligation product')
    scene.anneal('bottom', parts, to='top', pair=(insert.name, insert.name),
                 unpaired=(a1[0].name, a2[-1].name))
    return scene


def render_page():
 from page import head
 from protocol_views import deposited_read_layouts, render_annotations
 from seqprimers import read_spec, read_spec_table

 graph = protocol_graph()
 plan = graph.sequencing['submitted']
 start = graph.materials['quantified']
 route = Workflow(MolecularState('Recovered 0 h ESC chromatin DNA', tuple(start.state.rows())),
                  track_graph=False)
 for key, title, caption in (
     ('bowman_blunt', 'Polish the genomic duplex ends',
      'The cited method gives the selected duplex blunt ends with a 5′ phosphate on each strand.'),
     ('bowman_tailed', 'Add the compatible 3′ dA ends',
      'The selected duplex acquires one 3′ dA at each end.'),
     ('bowman_adapted', 'Join the universal adapters',
      'The cited Bowman oligo table supports the paired stem and the dT junction. '
      'The two fork arms remain separate until copying.'),
     ('bowman_amplified', 'Add the sample index during amplification',
      'The indexed primer places a six-base sample barcode in the copied library. '
      'The actual barcode member used for this sample remains open.'),
 ):
  output = graph.materials[key]
  route.react(title, output.state.rows(), name=title, note=caption)
 return '\n'.join((
     head(graph.name), '<main class="wrap"><h1>time-ChIP</h1>',
     '<p><a href="01_time-chip.html">Research notes</a></p>',
     '<p>The 0 h mouse ESC library measures DNA associated with the pulse-labeled H3.3 cohort.</p>',
     '<h2 id="sequencing-readout">Sequencing readout</h2>',
     read_spec_table((
         read_spec('Read 1', plan.read_lengths['Read 1'],
                   'Genomic fragment from one end, or synthetic normalization DNA', 'include'),
         read_spec('Read 2', plan.read_lengths['Read 2'],
                   'Genomic fragment from the opposite end, or the corresponding spike-in mate', 'include'),
     ), plan.limitation),
     '<p>Spike-in pairs measure normalization counts. The study does not specify when the '
     'synthetic control entered library preparation. The printed wash-buffer value of '
     '500 M NaCl is unresolved.</p>',
     '<h2>From the recovered chromatin DNA to the indexed library</h2>',
     workflow_panel(route),
     '<details><summary>Full 0 h capture, library preparation and submission</summary>',
     workflow_panel(workflow_from_protocol_graph(graph, 'submitted')),
     '</details>',
     '<details><summary>Synthetic normalization control mixture</summary>',
     workflow_panel(workflow_from_protocol_graph(graph, 'spike_aliquot'), reference=True),
     '</details>',
     '<details><summary>Bowman contacts and matched run</summary>',
     render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
     deposited_read_layouts(plan), '</details>',
     '</main>',
 ))


def control_state(name):
 sc=Scene();sc.strand(name+' listed strand; partner and end chemistry unassigned',[Segment(name,CONTROLS[name])]);return sc

def cleanup(g,key,x,label):
 c=g.input(key+'_buffer',label,K.CONDITION);y=g.product(key+'_kept','Source retained preparation; yield/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physical removed fraction; complete molecular inventory unassembled',K.WASTE)
 g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical source wash/separation, not computational filtering.');return y

def treatment(g,key,x,label,kind=S.MAGIC,reagent='Source condition',role=R.CONDITION):
 c=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.MOLECULAR if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; exact states and residual components unassembled',K.MOLECULAR)
 kw={'reason':'Source operation known, complete source molecular states and transfer geometry not assembled.'}if kind==S.MAGIC else {}
 inputs=[(x,R.TEMPLATE),(c,role)]
 if role==R.STRUCTURAL:
  medium=g.input(key+'_medium','Sourcecomplete medium andincubationconditions; distinctsolventcomponent ofCP-biotinpulse',K.CONDITION);inputs.append((medium,R.CONDITION))
 g.react(key,label,kind,inputs,(y,),**kw);return y

def protocol_graph():
 g=ProtocolGraph('time-ChIP — source H3.3ESC0hr arm',authority=SOURCE,representation='published_instance')
 x=g.input('induced_cells','Source independently cultured H3.3_SNAP_HA ESC cells;500ng/ml doxycycline48h induction upstream. Genetic integration/selection/culture not molecularlyassembled.',K.BIOLOGICAL,primary=True)
 x=treatment(g,'pulse',x,'CP-biotin pulse10uM40min37C in50ulcomplete medium; source0.5–2x10^8cells/50ul literal scale retained, no silent unit correction',S.CHEMICAL_CONVERSION,'Source CP-biotin labeling reagent in medium; tag covalently contributes to protein, complete protein-DNA complex states unassembled',R.STRUCTURAL)
 for n in (1,2):x=cleanup(g,'pulse_wash'+str(n),x,'Source10mlmedium wash'+str(n))
 x=treatment(g,'free_label_release',x,'Resuspend10mlcomplete medium20min37C toremoveunboundCP-biotin',S.THERMAL_TREATMENT,'Sourcecomplete medium and37C incubation')
 x=cleanup(g,'final_medium_wash',x,'Source final mediumwash beforetimeallocation')
 zero=g.product('zero_hour','Source one-fifth labeled cells at0hr',K.BIOLOGICAL);chase=g.product('chase_cohort','Remainingfour-fifthslabeledcells platedfor3/6/12hrharvests; allocation/proliferation notassembled',K.BIOLOGICAL)
 g.react('time_allocation','Source one-fifth0hr harvest; remainingcellsplated',S.SPLIT,((x,R.TEMPLATE),),(zero,chase));g.mark_terminal(Terminal(chase.id,Disposition.UNRESOLVED,'Other three source temporal arms and their separate libraries outside selected0hrgraph; not discarded.'))
 x=treatment(g,'nuclei',zero,'Extract/count nuclei andselectequalcellnumberper timepoint; exacttransfer/recoveryunassembled',S.EXTRACTION,'Source500ul20mMHepespH7.7/20mMKCl/0.5mMEDTA/300mMNaCl/1mMDTT/proteaseinhibitors after nuclei extraction')
 x=treatment(g,'mnase',x,'Source120–140UMNase,3mMCaCl2,20min25C; nativechromatin, notcrosslinktitrationbranch',S.DIGESTION,'SourceMNaseWorthington',R.CATALYST)
 x=treatment(g,'quench',x,'StopMNasewithEDTA/EGTA',S.QUENCHING,'SourceEDTA/EGTA; fullfinalconcentrationsunassigned')
 detergent=g.input('detergent','Source0.05%NP40',K.CONDITION)
 soluble=g.product('soluble','Source12000g5min supernatant',K.MOLECULAR);pellet=g.product('pellet','Physical centrifugation pellet',K.WASTE)
 g.react('solubilize_spin','Source0.05%NP40 solubilization followedby12000g5min',S.SOLUBILIZATION,((x,R.TEMPLATE),(detergent,R.CONDITION)),(soluble,pellet));g.discard(pellet,'Source downstream uses resulting supernatant; completepelletinventory unassembled.')
 used=g.product('capture_aliquot','Source400ul supernatant to capture',K.MOLECULAR);rest=g.product('supernatant_rest','Untransferredsupernatant; recoveredvolumeunassigned',K.MOLECULAR)
 g.react('capture_allocation','Source400ulactualsupernatanttransfer',S.SPLIT,((soluble,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No perfect500ulrecovery/100ulrestassumption.'))
 beads=g.input('beads','Source15ulstreptavidinmagneticbeadsprebocked50mgBSA/200ugmlyeasttRNA; literal50mgretained',K.SELECTION)
 bound=g.product('bound','Sourcebead-associatednativehistone/DNAcomplexes; capture/carryover notperfect',K.MOLECULAR);unbound=g.product('unbound','Sourcecaptureflowthrough',K.WASTE)
 g.react('capture','Source1h4C streptavidincapture',S.AFFINITY_CAPTURE,((used,R.TEMPLATE),(beads,R.SELECTION)),(bound,unbound));g.discard(unbound,'Physicalsupernatant removal forsource beadwashes; notassumedallunlabeledDNA.')
 x=bound
 for n in (1,2,3):x=cleanup(g,'bead_wash'+str(n),x,'Source5minwash:20mMHepespH7.7/20mMKCl/500 M NaCl LITERALPUBLISHEDVALUE/3mMCaCl2/5mMEGTA/0.5%NP40/1mMDTT/proteaseinhibitors; NaCl formulationunresolved, notnormalizedto500mM')
 rnase=g.input('rnase','SourceDNase-freeRNaseA',K.CATALYST);buffer=g.input('elution_buffer','Source250ul10mMTrispH8/100mMNaCl/10mMEDTA/0.5%SDS',K.CONDITION)
 eluted=g.product('eluate','SourceDNA-bearingeluate includingreleasedmaterial; completeprotein/RNA/beadfates notassembled',K.MOLECULAR);beadrest=g.product('spent_beads','Physicaluntransferredbead-associatedfraction; capture/releaseyieldunknown',K.WASTE)
 g.react(
  'elute', 'DNA elution with RNase A present during the 10 min incubation at 30 °C', S.EXTRACTION,
  ((x, R.TEMPLATE), (rnase, R.CATALYST), (buffer, R.CONDITION)),
  (eluted, beadrest),
 )
 g.discard(beadrest, 'Physical bead fraction excluded from downstream DNA purification.')
 x=cleanup(g,'phenol_chloroform',eluted,'Sourcephenol/chloroformextraction')
 x=cleanup(g,'chloroform',x,'Sourcechloroformextraction')
 x=cleanup(g,'column',x,'SourceQiagenPCRpurificationcolumn')
 insert_segment = Segment('Selected ChIP DNA insert', 'X'*16, placeholder=True)
 recovered_state = Scene.duplex([insert_segment], label='Selected recovered ChIP DNA')
 retained = g.product('quantified', 'Purified DNA retained for library preparation',
                      K.MOLECULAR, state=recovered_state)
 qc = g.product('picogreen_sample', 'Purified DNA portion for PicoGreen', K.QC)
 g.react('picogreen_allocation', 'Allocate DNA for PicoGreen quantification', S.SPLIT,
         ((x, R.TEMPLATE),), (retained, qc), changes_molecule=False)
 dye = g.input('picogreen_dye', 'Molecular Probes PicoGreen reagent', K.MOLECULAR)
 measured = g.product('picogreen_result', 'Measured amount of recovered 0 h DNA', K.CONDITION)
 assay = g.product('picogreen_assay', 'DNA and dye from the analytical portion', K.QC)
 g.react('picogreen_measure', 'Quantify recovered DNA using PicoGreen', S.GENERIC,
         ((qc, R.TEMPLATE), (dye, R.STRUCTURAL)), (measured, assay), changes_molecule=False)
 g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material outside library preparation.'))
 stocks = [
  g.input('control_' + name.lower(), 'Supplementary file 5 synthetic DNA control ' + name,
          K.MOLECULAR, state=control_state(name), source=SOURCE)
  for name in CONTROLS
 ]
 mixture = Scene()
 for name, sequence in CONTROLS.items():
  mixture.strand(name, [Segment(name, sequence)], label='Source-listed ' + name + ' strand')
 pool = g.product('control_pool', 'Synthetic control mixture', K.MOLECULAR, state=mixture)
 g.react('controls_pool', 'Mix the five synthetic DNA controls', S.POOL,
         tuple((stock, R.TEMPLATE) for stock in stocks), (pool,), source=SOURCE)
 spike = g.product('spike_aliquot', 'Synthetic control aliquot allocated for library preparation',
                  K.MOLECULAR, state=pool.state)
 spikerest = g.product('spike_remainder', 'Untransferred control stock', K.MOLECULAR, state=pool.state)
 g.react('spike_allocation', 'Allocate synthetic control using the measured 0 h DNA amount',
         S.SPLIT, ((pool, R.TEMPLATE), (measured, R.CONDITION)), (spike, spikerest),
         changes_molecule=False, source=SOURCE)
 g.mark_terminal(Terminal(spikerest.id, Disposition.UNRESOLVED, 'Unused stock amount and fate unassigned.'))
 bowman='Bowman et al. 2013, doi:10.1186/1471-2164-14-466, Methods: End preparation and adapter ligation; Library amplification by qPCR'
 insert=Construct([insert_segment])
 end_mix=g.input('bowman_end_mix','T4 DNA polymerase, Klenow polymerase and T4 PNK in the cited method',
                 K.CATALYST,source=BOWMAN_WORKUP)
 blunt=g.product('bowman_blunt','Representative blunt ChIP DNA',K.MOLECULAR,
                 state=blunt_duplex_scene(insert, five_prime_phosphates=(True, True)),
                 inferred=True)
 g.react('bowman_polish','INFERRED from cited method — end-polish ChIP DNA',S.END_REPAIR,
         ((retained,R.TEMPLATE),(end_mix,R.CATALYST)),(blunt,),source=bowman)
 blunt=cleanup(g,'bowman_polish_cleanup',blunt,'Bowman 1.8× SPRI recovery after polishing')
 tail_mix=g.input('bowman_tail_mix','Klenow exo-minus and dATP in the cited method',
                  K.CATALYST,source=BOWMAN_WORKUP)
 tailed=g.product('bowman_tailed','Representative dA-tailed ChIP DNA',K.MOLECULAR,
                  state=dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=True,
                                                          overhang_inferred=True)),inferred=True)
 g.react('bowman_tail','INFERRED from cited method — dA-tail ChIP DNA',S.TAILING,
         ((blunt,R.TEMPLATE),(tail_mix,R.CATALYST)),(tailed,),source=bowman)
 tailed=cleanup(g,'bowman_tail_cleanup',tailed,'Bowman 1.8× SPRI recovery after dA-tailing')
 adapter_state = bowman_adapter()
 adapter_geometry = AdapterLigationGeometry.known(
     'cohesive', adapter_state, tailed.state,
     statement='The delegated Bowman Additional file 1 gives A.U1 with a 3′ dT and '
               'A.U2 with a 5′ phosphate. Its Figure 2 supports a conditional two-ended product.')
 adapter=g.input('bowman_adapter','Bowman universal adapter',K.ADAPTER,
                 state=adapter_state,source=BOWMAN_FIGURE,inferred=True)
 ligase=g.input('bowman_ligase','Bowman rapid T4 ligase',K.CATALYST,source=bowman)
 adapted_state = selected_ligation(insert_segment, adapter_state)
 adapted=g.product('bowman_adapted','Representative adapter-bearing ChIP DNA',K.MOLECULAR,
                   state=adapted_state,inferred=True,source=bowman)
 g.react('bowman_ligation','INFERRED from cited method — attach universal adapters',
         S.LIGATION,((tailed,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(adapted,),
         geometry=adapter_geometry,source=bowman)
 adapted=cleanup(g,'bowman_ligation_cleanup',adapted,'Bowman 1.6× SPRI recovery after adapter ligation')
 universal_order = Construct([Segment('Bowman PCR.U', PCR_U,
                                     note='Terminal phosphorothioate bond in Additional file 1')],
                             name='Universal PCR.U')
 indexed_family = Construct([
     Segment('Fixed P7 arm', BARCODED_PRIMER_HEAD),
     Segment('Six-base Bowman sample index', 'N'*6, placeholder=True,
             feature=feature('time_chip_sample_index','sample_index','unknown',
                             note='The selected member of the printed primer family is unresolved.')),
     Segment('Fixed indexed-primer tail', BARCODED_PRIMER_END,
             note='Terminal phosphorothioate bond in Additional file 1'),
 ], name='Bowman indexed PCR family')
 universal=g.input('bowman_universal_primer','Bowman PCR.U universal primer',K.OLIGO,
                   chemical_state=universal_order,source=BOWMAN_FIGURE,inferred=True)
 indexed=g.input('bowman_index_primer','Bowman PCR.1–6 family; sample member open',K.OLIGO,
                 chemical_state=indexed_family,source=BOWMAN_FIGURE,inferred=True)
 pcr_mix = g.input('bowman_phusion', 'Phusion HF master mix in the cited method',
                   K.MOLECULAR, source=bowman)
 polymerase = g.product('bowman_polymerase', 'Polymerase from that master mix', K.CATALYST)
 nucleotides = g.product('bowman_nts', 'Nucleotides from that master mix', K.MOLECULAR)
 buffer = g.product('bowman_pcr_buffer', 'Buffer from that master mix', K.CONDITION)
 g.react('bowman_phusion_inventory', 'Identify copresent Phusion master-mix components',
         S.GENERIC, ((pcr_mix, R.TEMPLATE),), (polymerase, nucleotides, buffer),
         changes_molecule=False, source=bowman)
 monitoring = g.input('bowman_sybr', 'SYBR Green I amplification monitoring in the cited method',
                      K.MOLECULAR, source=bowman)
 reference_dye = g.input('bowman_rox', 'ROX reference dye in the cited method',
                         K.MOLECULAR, source=bowman)
 landing = StrandPCRGeometry(adapted.state, (
     PCRStrandContact('top', indexed.id, indexed_family, 13),
     PCRStrandContact('bottom', universal.id, universal_order, 13),
 ), 'INFERRED from Bowman Figure 2; 12-base stem and junction nucleotide provide each local founding contact.')
 first_copy = landing.bindings()[0].product('Conditional first indexed copy')
 second_copy = PrimerExtension(first_copy, universal_order, len(A_U1),
                               'INFERRED universal contact after the first indexed copy')
 selected_product = Scene.duplex(list(second_copy.product()),
                                 label='INFERRED — selected indexed ChIP library')
 amplified=g.product('bowman_amplified','Library amplicons from selected ChIP DNA',
                     K.MOLECULAR,state=selected_product,inferred=True)
 g.react('bowman_pcr','INFERRED from cited method — amplify with universal and indexed primers',
         S.PCR,((adapted,R.TEMPLATE),(universal,R.STRUCTURAL),(indexed,R.STRUCTURAL),
                (polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),(buffer,R.CONDITION),
                (monitoring,R.STRUCTURAL),(reference_dye,R.STRUCTURAL)),(amplified,),
         geometry=landing, source=BOWMAN_FIGURE)
 g.annotate(DetailView('bowman_pcr', 'INFERRED — PCR.U after the first indexed copy',
                       'The first conditional copy supplies the full A.U1 complement. '
                       'The selected index and actual occupied geometry remain open.',
                       state=second_copy.rows()))
 recovered=cleanup(g,'bowman_pcr_cleanup',amplified,'Bowman 1.0× SPRI recovery after amplification')
 library=g.product('library','Source time-ChIP library containing spike-in DNA',K.LIBRARY,
                   state=recovered.state)
 g.react('library_preparation','Represent the reported spike-in contribution with timing unresolved',
         S.MAGIC,((recovered,R.TEMPLATE),(spike,R.SPIKE_IN)),(library,),
         reason='The spike is a dependency of the reported library. Its addition stage and processing '
                'relative to the inherited molecular steps remain unassigned.')
 run_source = 'Published eLife.15316 v2, Illumina HiSeq library preparation and sequencing'
 instrument = g.input('hiseq2500', 'Illumina HiSeq 2500', K.CONDITION, source=run_source)
 submitted = g.product('submitted', 'Selected time-ChIP library at sequencing submission',
                       K.LIBRARY, state=library.state)
 g.react('submit_library', 'Submit the time-ChIP library to the HiSeq 2500',
         S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
         changes_molecule=False, source=run_source)
 g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), run_source)
 g.sequence(submitted,SequencingPlan(
         acquired_roles=('Read 1', 'Read 2'),
         read_lengths={'Read 1': 50, 'Read 2': 50},
         read_uses={'Read 1': 'Map one end of the genomic or spike-in insert',
                    'Read 2': 'Map the opposite end of the same insert'},
         deposited_reads=(PE50_ARCHIVE,),
         limitation='Matched 0 h H3.3 ESC run SRR3203856 records two fixed 50-base reads '
                    'on HiSeq 2500. The inferred sample index comes from the delegated '
                    'PCR primer family. Its selected identity and acquired index cycles '
                    'remain open.'))
 g.declare_reviewed_scope((adapter.id, 'bowman_ligation', universal.id, indexed.id, 'bowman_pcr'),
                          BOWMAN_FIGURE)
 g.declare_reviewed_scope((
     'bowman_end_mix', 'bowman_polish', 'bowman_polish_cleanup', 'bowman_polish_cleanup_buffer',
     'bowman_tail_mix', 'bowman_tail', 'bowman_tail_cleanup', 'bowman_tail_cleanup_buffer',
     ligase.id, 'bowman_ligation_cleanup', 'bowman_ligation_cleanup_buffer',
     pcr_mix.id, 'bowman_phusion_inventory', monitoring.id, reference_dye.id,
     'bowman_pcr_cleanup', 'bowman_pcr_cleanup_buffer',
 ), BOWMAN_WORKUP)
 g.declare_reviewed_scope((
     'induced_cells', 'pulse', 'pulse_stock', 'pulse_medium', 'pulse_wash1', 'pulse_wash1_buffer',
     'pulse_wash2', 'pulse_wash2_buffer', 'free_label_release', 'free_label_release_stock',
     'final_medium_wash', 'final_medium_wash_buffer', 'time_allocation', 'nuclei',
     'nuclei_stock', 'mnase', 'mnase_stock', 'quench', 'quench_stock', detergent.id,
     'solubilize_spin', 'capture_allocation', beads.id, 'capture', 'bead_wash1',
     'bead_wash1_buffer', 'bead_wash2', 'bead_wash2_buffer', 'bead_wash3', 'bead_wash3_buffer',
     rnase.id, 'elution_buffer', 'elute', 'phenol_chloroform', 'phenol_chloroform_buffer',
     'chloroform', 'chloroform_buffer', 'column', 'column_buffer', 'picogreen_allocation',
     dye.id, 'picogreen_measure',
 ), 'Published eLife.15316 v2, Time-ChIP biotin labeling and histone pulldown. '
    'The printed wash-buffer concentration remains unresolved.')
 g.declare_reviewed_scope((*[stock.id for stock in stocks], 'controls_pool', 'spike_allocation'),
                          'Published eLife.15316 v2 line 385 and Supplementary file 5. '
                          'The controls and scaling rule are reported; addition stage stays open.')
 g.declare_reviewed_scope(('library_preparation',),
                          'Published eLife.15316 v2 line 385 establishes the control contribution '
                          'and leaves its physical transfer relative to Bowman library preparation open.')
 g.add_source_item(SourceItem('pending','Native control transfer and selected sample index',
                              'Bowman Additional files 1 and 2 supply the oligo family and '
                              'reference workup. Native spike-in addition and end chemistry, '
                              'actual occupied sites and selected index remain open.'))
 return g

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 import re
 import zipfile,xml.etree.ElementTree as ET
 c=Check();g=protocol_graph()
 c('KnownNaClsourceambiguitynotpromotedtofinishedgraph',bool(g.publication_problems()),True)
 c('Actual400ultransferhasseparatestockfate','supernatant_rest'in g.terminals,True)
 c('Otherphysicaltimecohortisnotdiscarded',g.terminals['chase_cohort'].disposition,Disposition.UNRESOLVED)
 src=Source(sources_root()/'time-chip__10.7554+eLife.15316'/'eLife.15316_elife-15316-supp5-v2.xlsx','OriginalS5Sheet1controlrows')
 if have(c,src,label='PublishedS5original'):
  ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
  with zipfile.ZipFile(src.path)as z:
   strings=[''.join(el.itertext())for el in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)];rows=[]
   for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('s:sheetData/s:row',ns):
    vals=[]
    for cell in row.findall('s:c',ns):
     v=cell.find('s:v',ns);vals.append(strings[int(v.text)]if cell.get('t')=='s'and v is not None else v.text if v is not None else '')
    rows.append(vals)
  actual={r[0]:r[2]for r in rows if r and r[0].startswith('GC')}
  c('Allfivewholecontrolsagreewithindependentoriginalworkbook',CONTROLS,actual)
 src=Source(sources_root()/'time-chip__10.7554+eLife.15316'/'eLife.15316_v2.xml.txt','PublishedMethods353/385')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('Literal500MNaClnotextractionrepair','500MNaCl'in t,True);c('SourcePE50readout','Paired-end50'in t,True)
 archive = Source(src.path.parent / 'sra-SRX1613233-full.xml', 'Official SRA XML for SRX1613233')
 if have(c,archive,label='Matched 0 h ESC archive'):
  record = ET.parse(archive.path)
  stats = record.findall(f".//RUN[@accession='{PE50_ARCHIVE.accession}']/Statistics/Read")
  c('Matched archive describes two fixed 50-base reads',
    [(row.get('average'), row.get('stdev')) for row in stats], [('50','0'),('50','0')])
 supplement = Source(src.path.parent / '1471-2164-14-466-S1.pdf.txt',
                     'Original Bowman Additional file 1 from PMC Cloud')
 if have(c,supplement,label='Original Bowman oligo table'):
  original = ''.join(supplement.path.read_text().split())
  c('Printed adapter and PCR.U include the specified phosphate or phosphorothioate',
    ('Phos/' + A_U2 in original,
     A_U1[:-1] + '*T' in original, PCR_U[:-1] + '*T' in original),
    (True, True, True))
  c('All printed indexed primers carry six variable bases between the shared regions',
    re.findall(BARCODED_PRIMER_HEAD + '([ACGT]{6})' + BARCODED_PRIMER_END[:-1] + r'\*T', original),
    ['CGTGAT', 'ACATCG', 'GCCTAA', 'TGGTCA', 'CACTGT', 'ATTGGC'])
 c('PCR founding contacts belong to retained ligation product',
   g.steps['bowman_pcr'].geometry.template is g.materials['bowman_ligation_cleanup_kept'].state,
   True)
 c('Selected sequenced duplex retains the six-base sample index',
   [(part.feature.id, len(part.top)) for part in g.materials['submitted'].state.strands['top'].segs if part.feature],
   [('time_chip_sample_index', 6)])
 c('The selected repair product carries both 5′ phosphates before A-tailing',
   tuple(strand.mod5 for strand in g.materials['bowman_blunt'].state.strands.values()),
   ('p', 'p'))
 c.report()
if __name__=='__main__':selftest()
