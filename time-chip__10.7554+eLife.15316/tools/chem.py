"""Published time-ChIP0hr arm; local partial preparation graph, not a full library model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem

CONTROLS={'GC30': 'CAATTTGTGTTAGAATCGTTTGATTATACATAGTTTTCTGCTAATGACTCAACATATGCTATCTTTCTATATTCAGAGTCACCTTCATAATTGTCTATCATAGTTCGTATTATACAGTATATTAGTCGTGACTATTAATGTGGAATACCA', 'GC40': 'CCTATTCTCCTACGATACTATATATGATCCGCGTTATGGAACGTCCATATAAGTAGAAGTAAGTAGTTGATTGGTACTACGTAGAGCCAAGTGTCCGTTATACCCGAACGTGCTACACTTGCACATCAGGTAATTATAGAACGTCATTAA', 'GC50': 'CCTCATAGATACTTGTCCTTGCGAGGAAGTTTCGTTCGCTTGGCTTCTGCAAGAAGGCCGAAGCGCGCCTTAGCTAAGTTGTATCGGGGTCTTATACCTTGTAGCGACGGATAATGTGCGCACTAAGCAATAACGTTGCAACGACCCTAG', 'GC60': 'CGGCTACCGCTGCCATGCCGTATTATCGATAGGAACACGGGTCAGGGAGGACCTGCTCCACTGCCACGTTTGCAGCGACATCTCGGTCGTCGTCGCATAGGGTTGCTTCGGTTAGCGCCTACTGTGCGCTATTCCAAGTTCGCCGCCGAG', 'GC70': 'CGGCGGAATTGCCAGCACCGCGTGGGCTCTGGGAGCTTCACCCGCCCAACACGGTCACGCCGCCGGATACTGCGTGGATTGGCTCGGCCAGCGCTCCACCGGCTCCCTGCTGCCCGCGGTTGGGTTTTGTGGCTGCGCGGTGAGGCCAGA'}
SOURCE='PublishedDeaton2016 eLife15316v2 mainMethods349–355/385, originalPDFp18 units; publishedS5wholeworkbook. Only source0hr H3.3ESC arm here; othertimes/variantsnotanotherprotocol.'

PAGE_FILE = 'time-chip.html'


def render_page():
 from page import head, info

 graph = protocol_graph()
 return '\n'.join((
     head(graph.name), '<main class="wrap"><h1>time-ChIP</h1>',
     '<p><a href="01_time-chip.html">Research notes</a></p>',
     info('Private 0 h H3.3 ESC schematic. The source prints 500 M NaCl for the wash '
          'buffer. Its intended concentration and the spike-in addition stage remain open.'),
     '<h2>Prepare the synthetic spike-in mixture</h2>',
     workflow_panel(workflow_from_protocol_graph(graph, 'spike_aliquot')),
     '<h2>Prepare the ChIP sequencing library</h2>',
     workflow_panel(workflow_from_protocol_graph(graph, 'submitted')),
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
 retained = g.product('quantified', 'Purified DNA retained for library preparation', K.MOLECULAR)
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
 insert=Construct([Segment('Selected ChIP DNA insert', 'X'*16, placeholder=True)])
 end_mix=g.input('bowman_end_mix','Bowman end-polishing preparation',K.CATALYST,source=bowman)
 blunt=g.product('bowman_blunt','Representative blunt ChIP DNA',K.MOLECULAR,
                 state=Scene.duplex(list(insert)),inferred=True)
 g.react('bowman_polish','INFERRED from cited method — end-polish ChIP DNA',S.END_REPAIR,
         ((retained,R.TEMPLATE),(end_mix,R.CATALYST)),(blunt,),source=bowman)
 blunt=cleanup(g,'bowman_polish_cleanup',blunt,'Bowman SPRI recovery after polishing')
 tail_mix=g.input('bowman_tail_mix','Bowman A-tailing preparation',K.CATALYST,source=bowman)
 tailed=g.product('bowman_tailed','Representative dA-tailed ChIP DNA',K.MOLECULAR,
                  state=dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=True,
                                                          overhang_inferred=True)),inferred=True)
 g.react('bowman_tail','INFERRED from cited method — dA-tail ChIP DNA',S.TAILING,
         ((blunt,R.TEMPLATE),(tail_mix,R.CATALYST)),(tailed,),source=bowman)
 tailed=cleanup(g,'bowman_tail_cleanup',tailed,'Bowman SPRI recovery after dA-tailing')
 # The directly delegated method ligates its universal adapter to the recovered
 # A-tailed DNA. Show the compatible end as an inference, with the body open.
 adapter_geometry = reported_adapter_end(
     'Bowman universal adapter end', kind='cohesive', polarity='3-prime',
     terminal_sequence='T', substrate_scenes=(tailed.state,), inferred=True,
     statement='Bowman Methods use an annealed universal adapter directly on the '
               'recovered A-tailed library. The compatible 3′ dT shown here is inferred. '
               'The exact ordered adapter strands and occupied junction remain unresolved.')
 adapter=g.input('bowman_adapter','Bowman universal adapter',K.ADAPTER,
                 state=adapter_geometry.scenes[0],source=bowman,inferred=True)
 ligase=g.input('bowman_ligase','Bowman rapid T4 ligase',K.CATALYST,source=bowman)
 adapted_state = Scene.duplex(list(insert), label='Selected duplex from the adapter-bearing class')
 adapted_state.note('top', 'Adapter-associated region; complete junction and end occupancy unassigned.')
 adapted=g.product('bowman_adapted','Representative adapter-bearing ChIP DNA',K.MOLECULAR,
                   state=adapted_state,inferred=True,source=bowman)
 g.react('bowman_ligation','INFERRED from cited method — attach universal adapters',
         S.LIGATION,((tailed,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(adapted,),
         geometry=adapter_geometry,source=bowman)
 adapted=cleanup(g,'bowman_ligation_cleanup',adapted,'Bowman SPRI recovery after adapter ligation')
 universal=g.input('bowman_universal_primer','Bowman universal PCR primer',K.OLIGO,source=bowman)
 indexed=g.input('bowman_index_primer','Bowman barcoded PCR primer',K.OLIGO,source=bowman)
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
 amplified=g.product('bowman_amplified','Library amplicons from selected ChIP DNA',K.MOLECULAR)
 g.react('bowman_pcr','INFERRED from cited method — amplify with universal and indexed primers',
         S.PCR,((adapted,R.TEMPLATE),(universal,R.STRUCTURAL),(indexed,R.STRUCTURAL),
                (polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),(buffer,R.CONDITION),
                (monitoring,R.STRUCTURAL),(reference_dye,R.STRUCTURAL)),(amplified,),
         geometry=PCRGeometry.unavailable(adapted.state,reason='The cited amplification consumes the recovered adaptor-ligated preparation. Applied to time-ChIP, the historical primer orders, selected index, occupied sites and spike-in timing remain unresolved.'),
         source=bowman)
 recovered=cleanup(g,'bowman_pcr_cleanup',amplified,'Bowman 1.0× SPRI recovery after amplification')
 library=g.product('library','Source time-ChIP library containing spike-in DNA',K.LIBRARY)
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
         limitation='HiSeq 2500, four barcoded samples per lane. Index cycles, sequencing '
                    'primer contacts and complete library geometry remain unresolved.'))
 g.add_source_item(SourceItem('pending','WholeBowman2013librarychemistry/source5controlsphysicalends/other3timepointlibraryarms','Selectedsourcepreparativefront-end only; notfullsourceorabsenceaudit.'))
 return g

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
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
 c.report()
if __name__=='__main__':selftest()
