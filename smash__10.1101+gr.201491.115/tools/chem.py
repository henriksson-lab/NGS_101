from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from restriction import RestrictionEnzyme
from endprep import EndPreparedDuplex, dA_tailed_scene
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None,inferred=False):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('source products unassembled','[unassembled]',placeholder=True)]);return s
AUTHORITY = ("Published PMC4889966, Methods 120 and Figure 1. The published supplement's "
             "SMASH2 route is separate. Cited Iossifov adapter supplement remains unread.")
NLAIII_SOURCE = "NEB NlaIII product note 2 (cleavage geometry only)"
NLAIII = RestrictionEnzyme("NlaIII", "CATG", 4, 0)


def restriction_views():
    left = Segment("Unknown left genomic flank", "X" * 12, placeholder=True)
    right = Segment("Unknown right genomic flank", "X" * 12, placeholder=True)
    site = Segment("NlaIII recognition site", NLAIII.site, inferred=True)
    incoming = Scene.duplex([left, site, right], label="Selected NlaIII site in sheared DNA")

    left_copy, = complement_segments([left])
    right_copy, = complement_segments([right])
    overhang = Segment("NlaIII 3′ overhang", NLAIII.overhang, inferred=True)
    products = Scene()
    products.strand("fragment left top", [left, overhang], label="Left restriction fragment")
    products.anneal("fragment left bottom", [left_copy], to="fragment left top",
                     pair=(left_copy.name, left.name))
    products.mark("fragment left top", overhang.name, "3′ overhang")
    products.strand("fragment right top", [right], label="Right restriction fragment")
    products.anneal("fragment right bottom", [right_copy, overhang], to="fragment right top",
                     pair=(right_copy.name, right.name))
    products.mark("fragment right bottom", overhang.name, "3′ overhang")
    products.note("fragment right bottom", "The view follows one local cleavage by NlaIII. "
                  "CviKI-1 products and the actual genomic cut distribution remain open.")
    return incoming, products


def qc(b,key,label):
    g = b.g
    analytical = g.product(key + '_analytical', label, K.QC, state=b.x.state)
    retained = g.product(key + '_stock', 'Preparation remaining after analytical allocation',
                         K.MOLECULAR, state=b.x.state)
    g.react(key, label, S.SPLIT, ((b.x, R.TEMPLATE),), (analytical, retained),
            changes_molecule=False)
    g.mark_terminal(Terminal(analytical.id, Disposition.QC, label))
    b.x = retained

def keep_supernatant(b,key,label,beadlabel):
    g=b.g;y=g.product(key+'_supernatant','Actualretainedsupernatant; recovery/sizeselectivityunassigned',K.MOLECULAR,state=b.x.state);w=g.product(key+'_bead_fraction','Actualremovedbead-boundfraction',K.WASTE);g.react(key,label,S.CLEANUP,((b.x,R.TEMPLATE),b.stock(key+'_beads',beadlabel,K.SELECTION,R.SELECTION),b.cond(key+'_condition','SourceRT5min; physicalfractionselectionnotperfectsizepurity')),(y,w));g.discard(w,'Actualbead-boundfractionexcludedbyselectedsourceoperation');b.x=y

def polish(b,key):
    body = (b.x.state.strands['top'].segs if key == 'polish2'
            else (Segment('Unassigned fragment interior', 'XXXXXXXX', placeholder=True),))
    blunt = Scene.duplex(body, label='Selected blunt fragment')
    b.op(key,'INFERRED — polish fragment ends to a blunt duplex',S.END_REPAIR,(b.stock(key+'_t4pol','ActualT4DNApolymerase'),b.stock(key+'_klenow','ActualDNApolymeraseIlargeKlenowfragment'),b.stock(key+'_pnk','ActualT4PNK'),b.stock(key+'_supplies','Actualendpolishbuffer/nucleotide/cofactorsupplies; identities/doses/packagingunassigned',K.MOLECULAR,R.STRUCTURAL)),product='End-polished DNA preparation; residual heterogeneous end classes remain unassigned', state=blunt, inferred=True)

def ligase_supply(b,key):
    g=b.g;st=g.input(key+'_kit','ActualQuickLigationKitallocation; formulation/doseunassembled',K.MOLECULAR);enzyme=g.product(key+'_ligase','Ligationcatalystcomponentofsameactualkitallocation; completeformunassigned',K.CATALYST);other=g.product(key+'_supplies','Otheractualsamekitbuffer/cofactorcomponents; identities/dosesunassigned',K.MOLECULAR);g.react(key+'_parts','Copresentcomponentsofoneactualkitallocation; no extraexternalenzyme',S.GENERIC,((st,R.TEMPLATE),),(enzyme,other),changes_molecule=False);return((enzyme,R.CATALYST),(other,R.STRUCTURAL))
def clean(b,key,label):b.clean(key,label,extra=(b.stock(key+'_selection','Actual'+label+'selectionmaterial',K.SELECTION,R.SELECTION),))
def ligation_geometry(substrate, adapter):
    return AdapterLigationGeometry.unavailable(
        'The selected fragment has 3′ dA ends. The cited Iossifov main text was checked. '
        'The exact adapter ends, modifications and sealed junctions remain unresolved.',
        substrate, adapter,
    )

def protocol_graph():
    b=B('SMASHinitialSSC-familysonication/restrictionpartialpreparation',AUTHORITY,'Actualselected1ugwholeblood-derivedSSCgenomicDNAin75ul10mMTris8.5');g=b.g
    sheared, digested = restriction_views()
    b.op('shear', 'Shear genomic DNA with Covaris E210', S.FRAGMENTATION,
         (b.cond('covaris', 'Covaris parameters delegated to manufacturer'),), state=sheared)
    b.op('restriction', 'INFERRED — representative NlaIII cut in the CviKI-1/NlaIII digest',
         S.DIGESTION, (b.stock('cviki', 'CviKI-1'),
                       b.stock('nlaiii', 'NlaIII', source=NLAIII_SOURCE),
                       b.cond('restriction_buffer', 'Reported CutSmart digest at 37 °C for 1 h')),
         state=digested)
    b.op('concentrate','SpeedVacreducesvolumetoabout30ul',S.GENERIC,product='Concentrated digest retaining the representative restriction fragments',
         state=digested)
    keep_supernatant(b, 'short_select',
                      'Long fragments bind to beads, leaving short fragments in the supernatant',
                      'Reported AMPure allocation for short-fragment selection')
    clean(b,'short_column','QIAquicknucleotideremovalkit/elute30ulwater');qc(b,'short_qc','SourceBioanalyzerfragmentmeasurement; source40–50bpaverage, analyticalamountunassigned')
    polish(b,'polish1');clean(b,'polish1_clean','QIAquicknucleotideremovalkit/elute30ulwater')
    fragment_a = g.product('concat_fragment_a', 'One fragment in the end-polished mixture',
                           K.MOLECULAR, state=b.x.state)
    other_fragments = g.product('concat_other_fragments', 'Other fragments in the same mixture',
                                K.MOLECULAR, state=b.x.state)
    g.react('concat_fragment_inventory', 'Identify distinct fragment inputs within the mixture',
            S.GENERIC, ((b.x, R.TEMPLATE),), (fragment_a, other_fragments),
            changes_molecule=False)
    b.x = fragment_a
    first = fragment_a.state.strands['top'].segs[0]
    second = replace(other_fragments.state.strands['top'].segs[0], name='Second genomic fragment')
    concatemer = Scene.duplex([first, second], label='Representative random two-fragment concatemer')
    concatemer.junction('top', first.name, second.name, 'Representative concatemer joint')
    b.op('concatenate', 'Ligate end-polished fragments to make chimeric DNA', S.LIGATION,
         ((other_fragments, R.STRUCTURAL), *ligase_supply(b, 'concat'),
          b.cond('concat_time', '15 min at room temperature')),
         geometry=AdapterLigationGeometry.unavailable(
             'The reference fragments show the intended blunt ends. Actual partners, '
             'terminal phosphorylation and sealed junctions remain unassigned.',
             fragment_a.state, other_fragments.state),
         product='Chimeric DNA with residual unligated fragments and other products',
         state=concatemer, inferred=True)
    clean(b,'concat_clean','1.6xAMPureXP');polish(b,'polish2')
    inserts = Construct(b.x.state.strands['top'].segs)
    tailed = dA_tailed_scene(EndPreparedDuplex(inserts, five_prime_phosphate=None),
                             label='Selected dA-tailed concatemer')
    b.op('a_tail','Add a single 3′ dA to polished fragments',S.TAILING,(b.stock('tail_klenow','PrintedKlenowfragment(3prime→5primeexo); sourceenzymeformunassigned'),b.stock('tail_supplies','ActualA-tailingreactionbuffer/nucleotidesupplies; identities/amounts/packagingunassigned',K.MOLECULAR,R.STRUCTURAL)),product='DNA preparation with 3′ dA-tailed fragments; Klenow variant and end distribution remain unassigned', state=tailed)
    clean(b,'tail_clean','1.6xAMPureXP')
    barcode=feature('smash.sample','sample_index','unknown',note='Sourcebarcodedsequencingadapters/samplemultiplexing; fullorders/orientation/widthunassembled, notUMI')
    ad=Scene();ad.strand('source',[Segment('Sourcebarcodedadapter','[wholebarcodedadapterunassembled]',placeholder=True,feature=barcode)])
    adapted = Scene()
    adapted.strand('adapted', (
        Segment('adapter-derived end', '[adapter]', placeholder=True),
        *b.x.state.strands['top'].segs,
        Segment('opposite adapter-derived end', '[adapter]', placeholder=True),
    ), label='Representative adapter-bearing concatemer')
    adapted.note('adapted', 'Exact junctions, complementary strand arrangement and residual product classes remain unresolved.')
    adapter = b.stock('adapter', 'Barcoded adapter stock attributed to Iossifov et al. 2012',
                      K.ADAPTER, R.STRUCTURAL, state=ad)
    b.op('adapter_ligate','Ligate barcoded sequencing adapters with the Quick Ligation kit',
         S.LIGATION,ligase_supply(b,'adapter_kit')+(adapter,),
         geometry=ligation_geometry(b.x.state,adapter[0].state),state=adapted)
    clean(b,'adapter_clean','1.6xAMPureXP/elute50ulwater')
    keep_supernatant(b, 'large_reject',
                      'The first bead fraction removes longer adapter-bearing DNA',
                      'Reported AMPure allocation for upper size selection')
    clean(b,'target_capture','Add 8 µL AMPure to the first supernatant and retain the bead fraction')
    clean(b,'target_bead_wash','Wash the retained beads twice with the reported 80% ethanol')
    clean(b,'target_elution','Elute the selected DNA from the washed beads in 30 µL water')
    b.split('pcr_select','ActualselectedDNAallocationfor8cyclePCR; amountunassigned','ActualPCRtemplateallocation','Untransferredsize-selectedstock')
    stock=g.input('phusion_stock','Actual1xPhusionHighFidelityPCRMasterMixwithHFbuffer allocation; volumeunassigned',K.MOLECULAR);pol=g.product('phusion_enzyme','PolymerasecomponentofsameactualPhusionmastermix',K.CATALYST);nt=g.product('phusion_nt','Nucleotidecomponentsofsameactualmastermix',K.MOLECULAR);buf=g.product('phusion_buffer','HFbuffercomponentofsameactualmastermix',K.CONDITION);g.react('phusion_parts','Copresentcomponentsofoneactualmastermixallocation; no freshindependentadditions',S.GENERIC,((stock,R.TEMPLATE),),(pol,nt,buf),changes_molecule=False)
    primers=g.input('pcr_primers','ActualPCRprimer supplies aggregateinventory; exactbodies/speciescount/packaging/stocknumbersunassigned',K.MOLECULAR)
    f=g.product('pcr_forward','ActualfunctionalforwardPCRprimerclass; wholeorders/speciescountunassembled',K.OLIGO,state=unknown_scene());r=g.product('pcr_reverse','ActualfunctionalreversePCRprimerclass; wholeorders/speciescountunassembled',K.OLIGO,state=unknown_scene());g.react('pcr_primer_parts','Exposefunctionalcomponents ofactualaggregatePCRprimerinventory; not claimedcopackagingoradditionalfreshdoses',S.GENERIC,((primers,R.TEMPLATE),),(f,r),changes_molecule=False)
    amplified = Scene.duplex([
        Segment('Unassigned amplified adapter flank', 'XXXX', placeholder=True),
        *b.x.state.strands['adapted'].segs[1:-1],
        Segment('Unassigned opposite amplified adapter flank', 'XXXX', placeholder=True),
    ], label='Selected amplified host concatemer duplex in the PCR mixture')
    amplified.note('top', 'The joined genomic intervals persist in the amplified class. '
                          'The complete junctions and indexed arm sequences remain unassigned.')
    b.op('pcr', 'Amplify the selected material for eight cycles', S.PCR,
         ((pol, R.CATALYST), (nt, R.STRUCTURAL), (buf, R.CONDITION),
          (f, R.STRUCTURAL), (r, R.STRUCTURAL)),
         geometry=PCRGeometry.unavailable(
             b.x.state, reason='The selected adapter-bearing concatemer eluate supplies this PCR. Study primer orders, '
             'species counts and native active contacts remain open.'),
         state=amplified)

    size_pcr_source = 'Published SMASH Methods, Sequencing, PMC4889966 JATS line 120'
    g.declare_reviewed_scope(
        ('adapter_clean', 'adapter_clean_condition', 'adapter_clean_selection', 'large_reject',
         'target_capture', 'target_capture_condition', 'target_capture_selection', 'target_bead_wash',
         'target_bead_wash_condition', 'target_bead_wash_selection', 'target_elution',
         'target_elution_condition', 'target_elution_selection', 'pcr_select', 'phusion_stock',
         'phusion_parts', 'pcr_primers', 'pcr_primer_parts', 'pcr'), size_pcr_source,
    )
    qc_source = 'Published SMASH Methods, Sequencing, PMC4889966'
    analytical = g.product('library_qc_analytical', 'Separate analytical library aliquot',
                           K.QC, state=b.x.state)
    retained = g.product('library_qc_stock', 'Production stock remaining after QC allocation',
                         K.MOLECULAR, state=b.x.state)
    g.react('library_qc', 'Allocate material for Bioanalyzer quantification', S.SPLIT,
            ((b.x, R.TEMPLATE),), (analytical, retained), changes_molecule=False, source=qc_source)
    device = g.input('library_qc_device', 'Agilent Bioanalyzer', K.CONDITION, source=qc_source)
    measured = g.product('library_measured_concentration', 'Bioanalyzer concentration estimate',
                         K.CONDITION)
    spent = g.product('library_qc_result', 'Analytical Bioanalyzer sample', K.QC)
    g.react('library_qc_measure', 'Quantify the analytical library on the Bioanalyzer', S.GENERIC,
            ((analytical, R.TEMPLATE), (device, R.CONDITION)), (spent, measured),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'Separate analytical material.'))
    b.x = retained
    b.op('normalize', 'Dilute the production library to 10 nM', S.GENERIC,
         ((measured, R.CONDITION),), product='Normalized indexed library stock', state=retained.state)
    g.declare_reviewed_scope(('library_qc', device.id, 'library_qc_measure', 'normalize'), qc_source)
    b.split('sample_pool_select','Actualsampleallocationforindexedsequencingpool; amountunassigned','Selectedsampleshare','Untransferrednormalizedsamplestock')
    other = g.input('other_samples', 'Other normalized indexed library aliquots', K.MOLECULAR)
    pool = g.product('pool_product', 'Physical pool of sample-indexed libraries', K.MOLECULAR, state=b.x.state)
    g.react('pool', 'Pool indexed libraries for multiplexed sequencing', S.POOL,
            ((b.x, R.TEMPLATE), (other, R.TEMPLATE)), (pool,))
    b.x = pool
    library = g.product('library', 'SSC initial SMASH sequencing library', K.LIBRARY, state=b.x.state)
    sequencing_source = 'Published SMASH Methods, PMC4889966 line 120, SSC families'
    instrument = g.input('ssc_hiseq', 'Illumina HiSeq 2000 for SSC-family libraries',
                         K.CONDITION, source=sequencing_source)
    g.react('load', 'Submit the selected SSC library to HiSeq 2000', S.GENERIC,
            ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((instrument.id, 'load', library.id), sequencing_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 101, 'Read 2': 101},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The published Methods specify HiSeq 2000 paired-end 101 for the SSC families. '
                   'Eight matched HiSeq 2000 SMASH archive rows are paired and report 93 mean '
                   'deposited bases per spot. The archive fields leave the reason for the '
                   'different aggregate length open. The published 76-base clipping applies to '
                   'the WGS comparator. SMASH mapping uses signatures from both mates. '
                   'Native primer contacts, adapter orders '
                   'and index acquisition remain open.',
    ))
    g.declare_reviewed_scope(
        ('source', 'covaris', 'shear', 'cviki', 'nlaiii', 'restriction',
         'restriction_buffer', 'concentrate', 'short_select', 'short_select_beads',
         'short_select_condition', 'short_column', 'short_column_condition',
         'short_column_selection', 'short_qc', 'concat_fragment_inventory',
         'concat_kit', 'concat_parts', 'concat_time', 'concatenate', 'concat_clean',
         'concat_clean_condition', 'concat_clean_selection', 'a_tail', 'tail_klenow',
         'tail_supplies', 'tail_clean', 'tail_clean_condition', 'tail_clean_selection',
         'adapter', 'adapter_kit_kit', 'adapter_kit_parts', 'adapter_ligate',
         'large_reject_beads', 'large_reject_condition', 'sample_pool_select',
         'other_samples', 'pool',
         *(name + suffix for name in ('polish1', 'polish2')
           for suffix in ('', '_t4pol', '_klenow', '_pnk', '_supplies')),
         'polish1_clean', 'polish1_clean_condition', 'polish1_clean_selection'),
        'Published SMASH Methods, Sequencing, PMC4889966 line 120 and Figure 1. '
        'Coverage identifies the stated operations and stocks; exact chemistry at open junctions is unassigned.',
    )
    g.add_source_item(SourceItem('size_scope','PublishedFig1caption250–700bp; Results/Methods300–700bp.','Actualbeadfractionoperationsrepresentedwithoutclaimingperfectcutoffs; no silent250/300repair.'))
    g.cover_source_item(SourceCoverage('size_scope', 'modelled', 'target_capture'))
    g.add_source_item(SourceItem('source_scope',AUTHORITY,'Privatepartialsourcepositivepreparation; no predecessoradaptersequenceinheritance/fullchemistry/acceptedabsence.'));return g
PAGE_FILE = 'smash.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'SMASH human SSC-family library'
    reads = (
        read_spec('Read 1', 101, 'Joined genomic fragments used for mapping', 'include'),
        read_spec('Read 2', 101, 'Joined genomic fragments used for mapping', 'include'),
    )
    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="#sequencing-readout">Sequencing readout</a> · '
        '<a href="01_smash.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both mates can span multiple genomic fragments. SMASH maps their '
        'segment signatures and counts matches across the genome to estimate '
        'copy number. The SSC Methods report two 101-base reads. The fixed '
        'mate lengths of the archived reads and index acquisition remain open.</p>',
        panel(graph.materials['library'].state.rows(), cls='long',
              caption='INFERRED — representative native genomic concatemer in the '
                      'amplified library. Ordered adapters, primer contacts and '
                      'exact read starts remain open.'),
        '<h2>From fragmented genomic DNA to the sequencing library</h2>',
        '<p>The preparation shears and cuts genomic DNA, retains short fragments '
        'and polishes their ends. Joining produces chimeric DNA. End repair and '
        'dA tailing make this DNA the input to barcoded adapter ligation. '
        'Only the retained size-selected fraction goes into library PCR.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, 'restriction_product')),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'short_select_supernatant', stop_steps={'concentrate'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'concatenate_product', stop_steps={'short_qc'},
            omit_unchanged={'polish1_clean'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'adapter_ligate_product', stop_steps={'concatenate'},
            omit_unchanged={'concat_clean', 'tail_clean'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'target_capture_kept', stop_steps={'adapter_clean'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'pcr_product', stop_steps={'pcr_select'})),
        '<p>Figure 1 gives a nominal 250–700 bp selection and the Results and Methods '
        'give 300–700 bp. The workflow preserves the observed bead fraction order.</p>',
        '<details><summary>Read acquisition and archive comparison</summary>',
        read_spec_table(reads, graph.sequencing['library'].limitation),
        '</details>',
        '<details><summary>Specimen preparation, fraction recovery and library pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('EarlyshortfragmentselectionRETURNSsupernatant',g.steps['short_column'].inputs[0].material,'short_select_supernatant')
    c('Finalsecondbeadadditionusesfirstsupernatant',g.steps['target_capture'].inputs[0].material,'large_reject_supernatant')
    c('Physicalchimeraproductionbeforeadapterligation',g.steps['concat_clean'].inputs[0].material,'concatenate_product')
    c('Secondpolishusescleanedchimerastock',g.steps['polish2'].inputs[0].material,'concat_clean_kept')
    c('Phusionenzymefromactualsamepremix',g.producer_of('phusion_enzyme').id,'phusion_parts')
    c('PCRusesselectedfractionnotwholepreparedstock',g.steps['pcr'].inputs[0].material,'pcr_select_selected')
    c('AnalysisQCexcludedfromproduction',
      (g.terminals['library_qc_result'].disposition, g.materials['library_qc_result'].kind),
      (Disposition.QC,K.QC))
    c('Sequencing consumes the pooled library', g.steps['load'].inputs[0].material, 'pool_product')
    c('Wholeadapterunassembled',g.materials['adapter'].state.strands['source'].segs[0].placeholder,True)
    c('PCRforwardandreversecomefromoneaggregateinventory',g.producer_of('pcr_forward').id==g.producer_of('pcr_reverse').id=='pcr_primer_parts',True)
    c('PCRstepistypedwithunassembledgeometry',g.steps['pcr'].kind,S.PCR)
    c('Both known A-tail ends belong to the substrate',
      [(end.owner, end.polarity)
       for scene in g.steps['adapter_ligate'].geometry.scenes for end in scene.ligation_ends],
      [('substrate', '3-prime'), ('substrate', '3-prime')])
    c('SourceSSCrunselected',g.sequencing['library'].read_lengths,{'Read 1': 101, 'Read 2': 101})
    c('Privatepartialnotpublicationready',bool(g.publication_problems()),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'gr.201491.115_PMC4889966.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1101/gr.201491.115')):
        t=p.read_text()
        for name,needle in [('Originalsecondadditiondenominator','0.16× the original 50 µL'),('Originalphysicalconcatligation','randomly ligated to form longer stretches of chimeric DNA'),('OriginalPhusionHFmix','Phusion high-fidelity PCR master mix with HF buffer'),('OriginalSSCrun','HiSeq 2000 (2 × 101 bp run mode')]:c(name,needle in t,True)
    c.report()
if __name__=='__main__':selftest()
