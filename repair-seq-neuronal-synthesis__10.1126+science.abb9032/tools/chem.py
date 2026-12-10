"""Private neuronal Repair-seq: scoped Figure 1 and author-reported library handoff."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, complement_segments
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.BIOLOGICAL,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture with incomplete/unreacted classes; occupancy and recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; whole source-specific molecular inputs/products unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,*,kind=K.MOLECULAR):
        y=self.g.product(key+'_kept','Actual retained source fraction; yield/carryover unassigned',kind,state=self.x.state);w=self.g.product(key+'_waste','Actual separated workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual separation only, not perfect specificity or complete molecular cleanup.');self.x=y

AUTHORITY='Associated AM NIHMS1747554/PMC9179101 Fig. 1A; complementary author protocol Reid and Gage 2021.'
PUBLISHED_SUPPLEMENT = (
    'Science doi:10.1126/science.abb9032, published Supplementary Materials, '
    'Repair-Seq section, pp. 4–5.'
)
LIBRARY_SOURCE='Reid and Gage, Bio-protocol prep1011 (2021), steps 24–61, explicitly associated with doi:10.1126/science.abb9032.'


def repair_fragment(label, *, biotinylated=False, arms=(), copied=False):
    """Draw the selected genomic window while leaving its flanks and junctions open."""
    modification = 'normal daughter DNA thymine' if copied else (
        'EdU-derived base with clicked Biotin-TEG' if biotinylated else 'incorporated physical EdU'
    )
    interval = (
        Segment('Unknown genomic 5′ flank', 'X' * 8, placeholder=True),
        Segment(modification, 'T' if copied else 'U', inferred=True),
        Segment('Unknown genomic 3′ flank', 'X' * 8, placeholder=True),
    )
    adapters = [Segment(role, 'X' * 8, placeholder=True) for role in arms]
    top = (*adapters[:1], *interval, *adapters[1:])
    scene = Scene()
    scene.strand('selected genomic window', top, label=label)
    partner = complement_segments(interval)
    scene.anneal('opposite genomic window', partner, to='selected genomic window',
                 pair=(partner[1].name, interval[1].name), label='Paired genomic interval')
    if biotinylated:
        scene.mark('selected genomic window', modification, 'Biotin marks the original repair tract')
    if arms:
        scene.note('selected genomic window', 'Adapter polarity and exact occupied junctions remain open.')
    return scene


def protocol_graph():
    b=B('Repair-seq neuronal synthesis, associated-manuscript coarse preparation',AUTHORITY,'Source prepared ESC-induced postmitotic neurons; differentiation chemistry outside graph');g=b.g
    edu = repair_fragment('INFERRED — representative neuronal repair tract with EdU')
    b.op('incorporate','Source culture neurons with EdU for24h',S.MAGIC,
       (b.stock('edu','5-ethynyl-2′-deoxyuridine supplied to postmitotic neurons',
                K.MOLECULAR,R.STRUCTURAL,source=PUBLISHED_SUPPLEMENT),
        b.cond('culture_conditions','Published 24-hour EdU incubation for the selected one-day sample')),
       reason='Positive cellular nonreplicative incorporation; uptake/phosphorylation/metabolic intermediates, repair pathways and molecular occupancies unassembled. Not a fresh in-vitro EdUTP addition.',product='Source cellular genomic DNA contains EdU-incorporated repair classes; cellular metabolites/unincorporated precursor retained until actual extraction',state=edu)
    b.op('extract','Isolate neuronal genomic DNA',S.EXTRACTION,
         (b.cond('extract_conditions','Published Dynabeads MyOne Silane extraction of genomic DNA'),),
         product='Extracted genomic DNA including the representative EdU-bearing interval',state=edu)
    b.op('sonicate','Fragment isolated genomes by sonication',S.FRAGMENTATION,
         (b.cond('sonication_conditions','Published Covaris m220 and TapeStation fragment sizing'),),state=edu)
    b.clean('sheared_cleanup', 'Recover the sonicated fragment preparation before click labeling')
    clicked = repair_fragment('INFERRED — biotin-clicked neuronal DNA', biotinylated=True)
    b.op('click','Source click reaction adds biotin to EdU',S.CHEMICAL_CONVERSION,
       (b.stock('biotin_reagent','Published Biotin-TEG-azide in place of fluorescent azide',
                K.MOLECULAR,R.STRUCTURAL,source=PUBLISHED_SUPPLEMENT),
        b.cond('click_conditions','Published Click-iT EdU imaging chemistry with the biotin substitution')),
       product='Biotin-labeled EdU DNA with unlabelled and incomplete reaction classes',state=clicked)
    b.clean('clicked_cleanup','Recover the clicked DNA eluate after the pre-library AMPure cleanup')
    for key, label, enzymes in (
        ('repair_i', 'Repair I', 'Enzyme W2'),
        ('repair_ii', 'Repair II', 'Enzymes G3 and G4'),
    ):
        b.op(key, 'Run Swift Accel-NGS 2S ' + label, S.END_REPAIR, (
            b.stock(key + '_enzymes', enzymes + ' in the kit premix', source=LIBRARY_SOURCE),
            b.cond(key + '_mix', 'Other co-present ' + label + ' premix components'),
        ), product='DNA in the ' + label + ' reaction mixture; end groups remain open',
            state=b.x.state)
        b.clean(key + '_cleanup', 'Recover the bead-retained material after ' + label)
    arms = ()
    for key, label, adapter in (
        ('ligation_i', 'Ligation I', 'Y2 truncated adapter'),
        ('ligation_ii', 'Ligation II', 'B2 non-indexed adapter'),
    ):
        adapter_view = Scene()
        adapter_view.strand('kit adapter', [Segment('Source ' + adapter, '[adapter]', placeholder=True)])
        arms += (adapter + ' region',)
        attached = repair_fragment('INFERRED — selected genomic interval after ' + label,
                                   biotinylated=True, arms=arms)
        b.op(key, 'Run Swift Accel-NGS 2S ' + label, S.LIGATION, (
            b.stock(key + '_adapter', adapter + ' contribution to the premix',
                    K.ADAPTER, R.STRUCTURAL, source=LIBRARY_SOURCE),
            b.stock(key + '_mix', 'Other co-present ' + label + ' premix components',
                    K.MOLECULAR, R.STRUCTURAL, source=LIBRARY_SOURCE),
        ), geometry=AdapterLigationGeometry.unavailable(
            'The author protocol identifies this adapter in the premix. Exact historical '
            'strand ends and the joined product remain open.',
            b.x.state, adapter_view,
        ), product='DNA after ' + label + ' with residual reaction components', state=attached)
        b.clean(key + '_cleanup', 'Recover the ' + label + ' DNA fraction before the next operation')
    additional = g.input('same_sample_libraries', 'Other same-sample kit preparations after elution',
                         K.MOLECULAR, source=LIBRARY_SOURCE)
    prep = g.product('pooled_library', 'Pooled adapter-bearing DNA from the same sample',
                     K.MOLECULAR, state=b.x.state)
    g.react('pool_same_sample', 'Pool the recovered preparations for streptavidin enrichment',
            S.POOL, ((b.x, R.TEMPLATE), (additional, R.TEMPLATE)), (prep,), source=LIBRARY_SOURCE)
    bound=g.product('bound','Streptavidin-bead retained biotinylated adapter-bearing DNA',
                    K.MOLECULAR,state=prep.state)
    unbound=g.product('unbound','Physically non-retained capture fraction',K.WASTE)
    beads=b.stock('streptavidin','Source streptavidin beads',K.SELECTION,R.SELECTION)
    g.react('capture','Enrich adapter-bearing biotin-DNA on streptavidin beads',S.AFFINITY_CAPTURE,
            ((prep,R.TEMPLATE),beads),(bound,unbound))
    g.discard(unbound,'The linked author protocol removes the pull-down supernatant.')
    b.x=bound
    b.clean('bound_wash','Wash and retain the adapter-bearing DNA on streptavidin beads')
    pcr_source = LIBRARY_SOURCE + ' Steps 54–55, indexing and PCR master mix.'
    enzyme_stock = g.input('pcr_enzyme_stock', 'Author-protocol Enzyme R4', K.CATALYST, source=pcr_source)
    reagent_stock = g.input('pcr_reagent_stock', 'Author-protocol Reagent R2', K.MOLECULAR, source=pcr_source)
    buffer_stock = g.input('pcr_buffer_stock', 'Author-protocol Buffer R3', K.CONDITION, source=pcr_source)
    diluent = g.input('pcr_diluent', 'Low-EDTA TE for the indexing PCR premix', K.CONDITION, source=pcr_source)
    mix = g.product('pcr_mix', 'Prepared 25 µL indexing PCR master mix', K.MOLECULAR)
    g.react('prepare_pcr_mix','Assemble the indexing PCR master mix', S.GENERIC,
            ((reagent_stock,R.TEMPLATE),(enzyme_stock,R.CATALYST),(buffer_stock,R.CONDITION),
             (diluent,R.CONDITION)),(mix,),changes_molecule=False,source=pcr_source)
    enzyme = g.product('pcr_enzyme','R4 activity in the indexing PCR premix',K.CATALYST)
    reagent = g.product('pcr_reagent','R2 contribution in the indexing PCR premix',K.MOLECULAR)
    buffer = g.product('pcr_buffer','R3 and low-EDTA TE in the indexing PCR premix',K.CONDITION)
    g.react('pcr_mix_inventory','Identify co-present PCR master mix contributions',S.GENERIC,
            ((mix,R.TEMPLATE),),(enzyme,reagent,buffer),changes_molecule=False,source=pcr_source)
    g.declare_reviewed_scope((enzyme_stock.id,reagent_stock.id,buffer_stock.id,diluent.id,
                              'prepare_pcr_mix','pcr_mix_inventory'),pcr_source)
    b.op('amplify', 'Amplify the washed bead-associated DNA', S.PCR, (
        b.stock('index_d50x', 'Selected Index D50X primer', K.OLIGO, R.STRUCTURAL),
        b.stock('index_d7xx', 'Selected Index D7XX primer', K.OLIGO, R.STRUCTURAL),
        (enzyme,R.CATALYST), (reagent,R.STRUCTURAL), (buffer,R.CONDITION),
    ), geometry=PCRGeometry.unavailable(
        b.x.state, reason='The study primer members, contacts and exact bead allocation remain open.'),
        product='Amplified library mixture',
        state=repair_fragment('INFERRED — copied genomic interval without the biotin label',
                              arms=arms, copied=True))
    b.clean('pcr_cleanup','Recover the amplified library eluate after post-PCR AMPure cleanup',kind=K.LIBRARY)
    peers = g.input('peer_libraries', 'Other prepared dual-index neuronal libraries',
                    K.LIBRARY, source=PUBLISHED_SUPPLEMENT)
    pooled = g.product('sequencing_pool', 'Pooled neuronal Repair-seq libraries', K.LIBRARY,
                       state=b.x.state)
    g.react('pool_for_sequencing', 'Pool dual-index libraries before sequencing', S.POOL,
            ((b.x, R.TEMPLATE), (peers, R.TEMPLATE)), (pooled,),
            changes_molecule=False, source=PUBLISHED_SUPPLEMENT)
    sequencer = g.input('nextseq_500', 'Illumina NextSeq 500', K.CONDITION,
                        source=PUBLISHED_SUPPLEMENT)
    loaded = g.product('loaded_library_pool', 'Library pool at paired-end acquisition',
                        K.LIBRARY, state=pooled.state)
    g.react('load_pool', 'Load the neuronal library pool onto the NextSeq 500', S.GENERIC,
            ((pooled, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
            changes_molecule=False, source=PUBLISHED_SUPPLEMENT)
    g.declare_reviewed_scope((peers.id, 'pool_for_sequencing', sequencer.id,
                              'load_pool', loaded.id), PUBLISHED_SUPPLEMENT)
    g.declare_reviewed_scope(('source', 'edu', 'culture_conditions', 'incorporate',
                              'extract_conditions', 'extract', 'sonication_conditions', 'sonicate',
                              'sheared_cleanup_condition', 'sheared_cleanup', 'biotin_reagent',
                              'click_conditions', 'click', 'clicked_cleanup_condition', 'clicked_cleanup',
                              'streptavidin', 'capture', 'bound_wash_condition', 'bound_wash'),
                             PUBLISHED_SUPPLEMENT)
    g.declare_reviewed_scope((
        'repair_i', 'repair_i_enzymes', 'repair_i_mix', 'repair_i_cleanup', 'repair_i_cleanup_condition',
        'repair_ii', 'repair_ii_enzymes', 'repair_ii_mix', 'repair_ii_cleanup', 'repair_ii_cleanup_condition',
        'ligation_i', 'ligation_i_adapter', 'ligation_i_mix', 'ligation_i_cleanup', 'ligation_i_cleanup_condition',
        'ligation_ii', 'ligation_ii_adapter', 'ligation_ii_mix', 'ligation_ii_cleanup', 'ligation_ii_cleanup_condition',
        'same_sample_libraries', 'pool_same_sample', 'index_d50x', 'index_d7xx', 'amplify',
        'pcr_cleanup', 'pcr_cleanup_condition',
    ), LIBRARY_SOURCE + ' Named kit operations and reagent roles only. Published applicability of '
       'the detailed oligo and bead geometry remains open.')
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The published supplement reports paired-end acquisition on Illumina '
                   'NextSeq 500 using pooled dual-index libraries. Matched SRR12810020 '
                   'is a processed BAM deposit with a NovaSeq 6000 and SINGLE header, but '
                   'reports two variable read fields averaging 75.00 and 74.92 bases. '
                   'The acquisition discrepancy remains open. Read and index cycle '
                   'counts, index acquisition and physical primer contacts remain open. The author '
                   'workflow describes TapeStation QC, AMPure size selection and Qubit '
                   'quantification before sequencing; exact study applicability remains open.',
    ))
    g.add_source_item(SourceItem(
        'matmeth', 'Reconcile the published library preparation with the associated author protocol.',
        PUBLISHED_SUPPLEMENT + ' Catalog 21096 is stated. Its historical oligo and '
        'junction geometry and the author protocol bead-volume discrepancy remain open.',
    ))
    return g

PAGE_FILE = 'repair-seq-neuronal-synthesis.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'Repair-seq neuronal synthesis'
    plan = graph.sequencing['loaded_library_pool']
    states = graph.materials
    first = states['incorporate_product']
    retained = Workflow(MolecularState(first.label, tuple(first.state.rows())), track_graph=False)
    for key, label, note in (
        ('click_product', 'Fragment the neuronal DNA and attach biotin to incorporated EdU',
         'The added biotin marks the original repair tract.'),
        ('ligation_ii_product', 'Repair the fragment ends and install the Swift adapters',
         'The two source adapter regions are shown with unassigned junctions.'),
        ('bound_wash_kept', 'Keep the biotin-tagged DNA on streptavidin beads',
         'The labeled parental molecules supply the bead-bound library template.'),
        ('loaded_library_pool', 'Amplify the selected genomic fragments with sample indexes',
         'The copied library records genomic sequence without carrying the parental chemical label.'),
    ):
        output = states[key]
        retained.react(label, output.state.rows(), name=output.label, note=note)
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_repair-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info('Paired genomic reads locate enriched fragments from neuronal repair synthesis. '
             'The EdU-derived biotin determines which templates are retained during capture. '
             'Read coverage measures enrichment over genomic intervals.'),
        '<h2>From the labeled neuronal DNA to the selected library</h2>',
        workflow_panel(retained),
        '<details><summary>Read assignments and matched archive discrepancy</summary>',
        read_spec_table((
            read_spec('Read 1', 'Instrument cycles open', 'Genomic sequence from one end of the enriched fragment', 'include'),
            read_spec('Read 2', 'Instrument cycles open', 'Opposite genomic end of the enriched fragment', 'include'),
        ), plan.limitation),
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/SRR12810020">H1 one-day EdU archive record</a></p>',
        '</details>',
        '<details><summary>Full extraction, adapter preparation, capture and indexed PCR</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_library_pool')), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Source click follows the published post-sonication recovery',
      (g.steps['sheared_cleanup'].inputs[0].material, g.steps['click'].inputs[0].material),
      ('sonicate_product', 'sheared_cleanup_kept'))
    c('Biotin reactant contributes matter',next(x.role for x in g.steps['click'].inputs if x.material=='biotin_reagent'),R.STRUCTURAL)
    c('Adapter installation precedes the biotin pull-down',
      g.steps['capture'].inputs[0].material,'pooled_library')
    c('Amplification uses washed bead-associated DNA',g.steps['amplify'].inputs[0].material,'bound_wash_kept')
    c('Non-retained pull-down fraction is discarded by the source',g.terminals['unbound'].disposition,Disposition.DISCARD)
    c('PCR cleanup supplies the pool used for acquisition',
      (g.steps['pool_for_sequencing'].inputs[0].material, set(g.sequencing)),
      ('pcr_cleanup_kept', {'loaded_library_pool'}))
    c('Cellular precursor not fresh EdUTP',g.materials['edu'].label.find('deoxyuridine')>=0,True)
    before = g.materials['bound'].state.strands['selected genomic window'].segs[2]
    after = g.materials['loaded_library_pool'].state.strands['selected genomic window'].segs[2]
    c('The captured label stays on the original while the copied site is normal DNA',
      (before.name, before.top, after.name, after.top),
      ('EdU-derived base with clicked Biotin-TEG', 'U', 'normal daughter DNA thymine', 'T'))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'science.abb9032_PMC9179101.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1126/science.abb9032')):
        t=p.read_text();c('Original positive Fig1 process scope','fragmented with sonication, a click reaction adds biotin to the EdU' in t,True)
        c('Actual whole recipe delegated','Materials and methods are available as supplementary materials.' in t,True)
    c('Partial model cannot claim public readiness',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
