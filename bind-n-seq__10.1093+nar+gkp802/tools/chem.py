from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature,
                      panel, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head
import seqprimers as sp
from pcr import PCRGeometry
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',
                    K.MOLECULAR,state=x.state if state is None else state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=False);return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,
                    state=x.state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def incomplete(g,branch):
    g.declare_reviewed_scope(COMMON_SCOPE+(RESIN_SCOPE if branch=='resin' else GEL_SCOPE),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition

def join(g,key,inputs,label,kind=S.BINDING):
    y=g.product(key+'_product',label+';unremoved companion species remain',K.MOLECULAR,
                state=inputs[0].state)
    g.react(key,label,kind,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,),reason='Source-positive primer extension with named TaqPro Complete stock; complete primer/template and stock chemistry unassembled.' if kind is S.MAGIC else '');return y

def split(g,key,x,labels):
    out=[g.product(key+'_'+str(i+1),label,K.MOLECULAR,state=x.state) for i,label in enumerate(labels)]
    g.react(key,'Physical source allocation;amounts explicit only where inspected',S.SPLIT,((x,R.TEMPLATE),),tuple(out));return out

def render_page():
    graph = protocol_graph()
    start = graph.materials['ss_template']
    read_region = Scene()
    template = start.state.strands['template']
    read_region.strand('read interval', template.segs[1:],
                       label='Reported AA, condition barcode and binding-target order')
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('second_strand_product', 'Copy the synthetic binding substrate',
         'Second-strand synthesis preserves the condition barcode next to the randomized binding target.'),
        ('resin_capture_product', 'Retain the protein–DNA fraction',
         'Amylose retains protein-associated DNA. The selected duplex keeps its barcode and binding region.'),
        ('eluate_repeat', 'Recover retained DNA in the eluate',
         'Maltose releases the retained fraction. Supernatant transfer separates it from the pelleted resin.'),
        ('normalized', 'Amplify the recovered barcoded DNA',
         'The concentration measurement sets the production cycle count. Whole production primer orders remain open.'),
        (ENDPOINT, 'Pool libraries from different binding conditions',
         'Distinct barcodes preserve condition identity during sequencing and sorting.'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=action, note=note)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(
            (sp.read_spec('Sequencing output', None,
                          'AA and flank B check the read. The three-base barcode assigns the '
                          'condition, and the 21-base region supplies the binding motif.',
                          'extract_then_include'),), READOUT),
        panel(read_region.rows(), caption='ATG-tagged example from Table S1A. Flank B is unassigned.'),
        '<h2>From the barcoded binding substrate to the pool</h2>',
        workflow_panel(retained),
        '<details><summary>Full resin preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details>',
        '<details><summary>Separate quantitative PCR</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'qpcr_result',
                                                    stop_steps={'qc_allocate'}), reference=True),
        '</details>',
        '</main>',
    ))


TITLE='Bind-n-Seq — source DNA selection and sequencing'
SOURCE='Published PMC2794170 Methods25–59/Results63–77,Fig1originalPDFp3;published SI TableS1A/B'
LIMIT='Private incomplete graph;whole93mer andsourcePr4-f/Pr3-r primers/read sites unassembled. Selected resin/gel workups kept distinct,no predicted affinity/yield/ideal purity. Real-timePCR of DNA is quantification,not RNA reverse transcription. Optional second-round selection not inserted into baseline route.'
READOUT = ('Published Illumina Genome Analyzer GA I (run 1) and GA II (run 2), version 1 reagents. '
            'The Discussion reports a 35-base sequenced region. Results and Figure 1 describe '
            '5′ AA and a 3-base condition barcode upstream of the 21-base binding target, '
            'with primer-binding region B checked on the 3′ side. '
            'Run-specific cycle counts, exact read offsets and loaded primer sites remain open.')
ENDPOINT='pool_product'
TARGET_LENGTH = 93  # Defining Methods, Binding reactions.

@dataclass(frozen=True)
class SourceTarget:
    barcode:str='ATG'
    def __post_init__(self):
        if len(self.barcode)!=3 or set(self.barcode)-set('ACGT'):raise ValueError('Source3ntbarcode required')
    def encoded_region(self):
        return Construct([Segment('source5primeAAleader','AA'),Segment('source condition barcode',self.barcode,feature=feature('bindnseq.condition.'+self.barcode.lower(),'sample_index','fixed',note='Reaction condition identity,not molecule or binding motif.')),Segment('source21randompositions','N'*21,placeholder=True)])

def branch_graph(branch='resin'):
    if branch not in {'resin','gel'}:raise ValueError('Published resin or gel enrichment branch required')
    g=ProtocolGraph(TITLE+' ('+branch+')',authority=SOURCE);op,clean=operations(g)
    encoded = SourceTarget('ATG' if branch == 'resin' else 'CAT').encoded_region()
    flank_length = TARGET_LENGTH - sum(map(len, encoded))
    if flank_length <= 0:
        raise ValueError('The source target must leave room for both primer-binding regions')
    region = [
        Segment('Primer A flank; local length unassigned', 'XXX...XXX', placeholder=True),
        *encoded,
        Segment('Primer B flank; local length unassigned', 'XXX...XXX', placeholder=True),
    ]
    single = Scene()
    single.strand('template', region, label=(
        f'Representative {TARGET_LENGTH}-base synthesis product; '
        f'{flank_length} bases across both flanks, individual lengths unassigned'))
    dna=g.input('ss_template','Synthetic 93-mer with source leader, condition barcode and Illumina flanks',
                K.OLIGO,state=single,primary=True)
    rp=g.input('extension_primer','Source reverse primer88µM;wholebodyunreviewed',K.OLIGO)
    supply = g.input('extension_supplies', 'Source TaqPro Complete extension mix',
                     K.CATALYST)
    view = Scene.duplex(region, label='Selected paired leader, condition barcode and binding region')
    x = g.product('second_strand_product', 'Duplex library from the selected template pool',
                  K.MOLECULAR, state=view)
    remaining = g.product('possible_unextended_templates', 'Possible remaining single-stranded 93-mers',
                          K.MOLECULAR, state=dna.state)
    g.react('second_strand', 'Copy the synthetic single-stranded binding library',
            S.EXTENSION, ((dna,R.TEMPLATE),(rp,R.STRUCTURAL),(supply,R.CATALYST)),(x,remaining))
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                             'The fraction remaining unextended and its subsequent fate are unassigned.'))
    protein=g.input('binding_protein','Source purified MBP-tagged Zif268 binding domain',K.MOLECULAR)
    x=join(g,'binding',(x,protein),'Source50µL protein/DNA equilibrium incubation23°C2h;herringDNA/Zn/DTT/BSA/KClconditions')
    if branch=='resin':
        resin = g.input('amylose', '50 µL packed amylose resin', K.MOLECULAR)
        for key, label in RESIN_PREWASHES:
            resin = clean(key, resin, label)
        x = join(g, 'resin_capture', (x, resin),
                 'Bind to the prepared amylose resin; unbound DNA and protein coexist')
        for number in range(1, 4):
            x = clean(f'wash_bound_{number}', x,
                      f'Wash the retained resin with condition-specific buffer for 10 minutes ({number} of 3)')
        x=op('maltose',x,'Source50µL10mMmaltose10min elution;releasedMBPprotein/DNAclasses+resinremainuntilpellet','10mMmaltose/10mMTrispH8.5',reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL)
        for pass_number in (1, 2):
            suffix = '' if pass_number == 1 else '_repeat'
            y = g.product('eluate' + suffix,
                          'Transferred supernatant; protein–DNA association and resin carryover remain possible',
                          K.MOLECULAR, state=x.state)
            residue = g.product('resin_residue' + suffix, 'Pelleted resin and retained material', K.WASTE)
            g.react('pellet_collect' + suffix,
                    f'Pellet resin and transfer the supernatant (pass {pass_number})',
                    S.CLEANUP, ((x, R.TEMPLATE),), (y, residue), source=SOURCE)
            g.discard(residue, 'The transferred liquid is retained; resin removal is not assumed complete.')
            x = y
    else:
        x=op('emsa',x,'Source5%TBEpolyacrylamidegel120V30min;FAMcontrol indicatescomplexmobility','FAM-labelledcontrolbindingreaction is separate marker,notlabeloneverylibrarymolecule')
        x=clean('band',x,'Exciseprotein–DNAcomplexband;unbound/othergelregions not baseline sequencing fraction')
        x=op('elute_gel',x,'Sourceovernight23°CgelDNAelution400µL ammoniumacetate/Mgacetate/0.1%SDS;protein/remnants notmagicallyremoved')
        x=clean('gel_liquid',x,'Transfer source liquid awayfromgel')
        x=clean('ethanol',x,'Source2volumesethanol−80°C20min,pellet/wash500µLethanol/dry/resuspend50µL')
    analytical,production=split(g,'qc_allocate',x,('Source1µLanalyticalreal-timePCRinput','Retained production preparation,analyticaltube notsequencinglibrary'))
    f = g.input('pcr_forward', 'Pr4-f primer; full sequence unresolved', K.OLIGO)
    r = g.input('pcr_reverse', 'Pr3-r primer; full sequence unresolved', K.OLIGO)
    qa = g.input('qpcr_supplies', 'SYBR Green PCR Master Kit', K.CATALYST)
    calibration_source = 'Published Bind-n-Seq, Methods, Output DNA normalization and quantification'
    standards = g.input('qpcr_template_standards',
                        'Template DNA standards at 300, 30, 3 and 0.3 nM',
                        K.MOLECULAR, source=calibration_source)
    curve = g.product('qpcr_standard_curve', 'Standard curve from the separate template DNA series', K.CONDITION)
    g.react('calibrate_qpcr', 'Generate a standard curve from the four template concentrations',
            S.GENERIC, ((standards, R.TEMPLATE), (qa, R.CATALYST)), (curve,),
            changes_molecule=False, source=calibration_source)
    assay = g.product('qpcr_products', 'Analytical PCR mixture', K.MOLECULAR)
    g.react('qpcr', 'Quantify the analytical DNA aliquot by real-time PCR', S.PCR,
            ((analytical, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (qa, R.CATALYST)),
            (assay,), geometry=PCRGeometry.unavailable(
                analytical.state, reason='Methods name Pr4-f and Pr3-r for this analytical aliquot. '
                                  'Figure 1 fixes the order of target flanks A and B but does '
                                  'not give the occupied 3′ landing sequences.'))
    q = g.product('qpcr_result', 'Measured analytical PCR result', K.QC)
    cycle_count = g.product('production_cycles', 'Production cycle count determined by analytical qPCR',
                            K.CONDITION)
    g.react('choose_cycles', 'Use the quantitative DNA assay to choose production cycles',
            S.GENERIC, ((assay, R.TEMPLATE), (curve, R.CONDITION)), (q, cycle_count),
            changes_molecule=False,
            source='Published Methods, Output DNA normalization and quantification.')
    g.mark_terminal(Terminal(q.id, Disposition.QC, 'Analytical reaction excluded from sequencing.'))
    production_mix = g.input('production_polymerase', 'Polymerase supply for production PCR; '
                             'identity and formulation unassigned', K.CATALYST, inferred=True)
    production_forward = g.input('production_forward', 'Production forward primer; whole order open',
                                 K.OLIGO, inferred=True)
    production_reverse = g.input('production_reverse', 'Production reverse primer; whole order open',
                                 K.OLIGO, inferred=True)
    normalized = g.product('normalized', 'Production DNA amplified to the target concentration',
                           K.LIBRARY, state=view)
    g.react('normalization', 'INFERRED — amplify the retained DNA using qPCR-guided cycle counts',
            S.PCR, ((production, R.TEMPLATE), (production_forward, R.STRUCTURAL),
                    (production_reverse, R.STRUCTURAL),
                    (production_mix, R.CATALYST), (cycle_count, R.CONDITION)), (normalized,),
            geometry=PCRGeometry.unavailable(
                production.state, reason='The starting material is the retained 93-mer-derived duplex population '
                                  'from this recovery branch. Methods identify the primers only for '
                                  'the separate cycle-estimating assay. Native production stock, '
                                  'occupied sites and per-sample cycle counts remain open.'),
            source='Published Methods, Output DNA normalization and quantification.')
    sequencing_source = 'Published Bind-n-Seq, Sequencing and Results: Experimental design'
    others = g.input('other_barcoded_libraries', 'Normalized DNA libraries from other barcoded experiments',
                     K.LIBRARY, source=sequencing_source)
    pool = Scene.duplex(region, label='Representative Zif268 sample from the pooled libraries')
    pool.strand('other experiments',
                [Segment('Other barcoded DNA libraries', '[distinct barcode groups]', placeholder=True)],
                label='Independent DNA library populations')
    x = g.product('pool_product', 'Physical pool of normalized barcoded sequencing libraries',
                  K.LIBRARY, state=pool)
    g.react('pool', 'Pool DNA from different barcoded experiments', S.POOL,
            ((normalized, R.TEMPLATE), (others, R.TEMPLATE)), (x,), changes_molecule=False,
            source=sequencing_source)
    g.sequence(x, SequencingPlan(acquisition='unspecified', limitation=READOUT))
    return incomplete(g,branch)

# Independently curated source inventory: main Methods25-59, with actual opaque
# production/primer/linked-original limits still behind the unassembled item.
COMMON_SCOPE=tuple('ss_template extension_primer extension_supplies second_strand binding_protein binding qc_allocate qpcr_supplies qpcr pcr_forward pcr_reverse qpcr_template_standards calibrate_qpcr choose_cycles production_polymerase production_forward production_reverse normalization other_barcoded_libraries pool pool_product'.split())
RESIN_PREWASHES = (
    ('resin_water_1', 'Wash packed amylose resin with water'),
    ('resin_water_2', 'Repeat the water wash of the retained resin'),
    ('resin_buffer_1', 'Wash the retained resin with the condition-specific buffer'),
    ('resin_buffer_2', 'Repeat the condition-specific buffer wash'),
)
RESIN_SCOPE = ('amylose', 'resin_capture', 'maltose_reagent', 'maltose',
               'pellet_collect', 'pellet_collect_repeat') + tuple(
    item
    for key in (*[name for name, _ in RESIN_PREWASHES], 'wash_bound_1', 'wash_bound_2', 'wash_bound_3')
    for item in (key, key + '_selection')
)
GEL_SCOPE=tuple('emsa_reagent emsa band_selection band elute_gel gel_liquid_selection gel_liquid ethanol_selection ethanol'.split())

def protocol_graph():return branch_graph()
def selftest():
    from checks import Check
    c=Check();g=protocol_graph();gel=branch_graph('gel')
    c('DNA binding is not unspecified generic chemistry',g.steps['binding'].kind,S.BINDING)
    c('TaqPro source stock participates in primer extension',g.steps['second_strand'].inputs[-1].material,'extension_supplies')
    companion = g.materials['possible_unextended_templates']
    c('Possible unextended templates preserve the original single strand as a separate outcome',
      (companion.state is g.materials['ss_template'].state, g.terminals[companion.id].disposition),
      (True, Disposition.UNRESOLVED))
    c('Physical elution/pooling preserve molecular identity',(g.steps['maltose'].changes_molecule,g.steps['pool'].changes_molecule),(False,False))
    c('Analytical PCR receives actual assay supplies',g.steps['qpcr'].inputs[-1].material,'qpcr_supplies')
    c('Source reaction barcode is structuredsampleidentity',SourceTarget().encoded_region().segments[1].feature.role,'sample_index')
    try:SourceTarget('AAAA');bad=False
    except ValueError:bad=True
    c('Sourceconditionbarcode rejectswrongwidth',bad,True)
    c('Maltoseelution precedes actual resin separation',g.steps['pellet_collect'].inputs[0].material,'maltose_product')
    c('Production excludes qPCR tube',g.steps['normalization'].inputs[0].material,'qc_allocate_2')
    c('Quantitative PCR retainedasQC',g.terminals['qpcr_result'].disposition,Disposition.QC)
    c('Gel fraction eluted before ethanol cleanup',gel.steps['ethanol'].inputs[0].material,'gel_liquid_kept')
    c('Baseline doesnotrepeatselection','second_selection' in g.steps,False)
    c('Sourcegeometry limits preventpublication',g.publishable,False);c.report()
