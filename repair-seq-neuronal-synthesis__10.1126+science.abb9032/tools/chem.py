"""Private neuronal Repair-seq: scoped Figure 1 and author-reported library handoff."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,revcomp,feature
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
def protocol_graph():
    b=B('Repair-seq neuronal synthesis, associated-manuscript coarse preparation',AUTHORITY,'Source prepared ESC-induced postmitotic neurons; differentiation chemistry outside graph');g=b.g
    b.op('incorporate','Source culture neurons with EdU for24h',S.MAGIC,
       (b.stock('edu','Actual5-ethynyl-2prime-deoxyuridine supplied to cellular culture; dose unassembled',K.MOLECULAR,R.STRUCTURAL),b.cond('culture_conditions','Source24h culture; medium/formulation unassembled')),
       reason='Positive cellular nonreplicative incorporation; uptake/phosphorylation/metabolic intermediates, repair pathways and molecular occupancies unassembled. Not a fresh in-vitro EdUTP addition.',product='Source cellular genomic DNA contains EdU-incorporated repair classes; cellular metabolites/unincorporated precursor retained until actual extraction')
    b.op('extract','Source isolate genomes',S.EXTRACTION,(b.cond('extract_conditions','Actual source genome extraction; internal reagents/fractions delegated to gatedMatMeth'),),product='Source extracted genomic DNA mixture; exact extraction molecular classes unassembled')
    b.op('sonicate','Source fragment isolated genomes by sonication',S.FRAGMENTATION,(b.cond('sonication_conditions','Actual source sonication; fragment sizes/end chemistry unassembled'),))
    b.op('click','Source click reaction adds biotin to EdU',S.CHEMICAL_CONVERSION,
       (b.stock('biotin_reagent','Actual source biotin-bearing click reactant; exact linker/formulation unassembled',K.MOLECULAR,R.STRUCTURAL),b.cond('click_conditions','Source click catalyst/conditions delegated to gatedMatMeth')),
       product='Source biotin-labelled EdU DNA, unlabelled DNA, incomplete reaction and free-label classes; no quantitative specificity/yield claim')
    b.clean('clicked_cleanup','Recover the clicked DNA eluate after the pre-library AMPure cleanup')
    for key, label, enzymes in (
        ('repair_i', 'Repair I', 'Enzyme W2'),
        ('repair_ii', 'Repair II', 'Enzymes G3 and G4'),
    ):
        repaired = Scene()
        repaired.strand('sample DNA', [Segment('Unassigned genomic strand interval',
                                              '[sample DNA]', placeholder=True)],
                        label='Regional DNA view after ' + label)
        b.op(key, 'Run Swift Accel-NGS 2S ' + label, S.END_REPAIR, (
            b.stock(key + '_enzymes', enzymes + ' in the kit premix', source=LIBRARY_SOURCE),
            b.cond(key + '_mix', 'Other co-present ' + label + ' premix components'),
        ), product='DNA in the ' + label + ' reaction mixture; end groups remain open',
            state=repaired)
        b.clean(key + '_cleanup', 'Recover the bead-retained material after ' + label)
    for key, label, adapter in (
        ('ligation_i', 'Ligation I', 'Y2 truncated adapter'),
        ('ligation_ii', 'Ligation II', 'B2 non-indexed adapter'),
    ):
        adapter_view = Scene()
        adapter_view.strand('kit adapter', [Segment('Source ' + adapter, '[adapter]', placeholder=True)])
        attached = Scene()
        attached.strand('adapted DNA', [Segment('DNA with unresolved adapter junction',
                                                '[adapter-bearing sample DNA]', placeholder=True)],
                        label='Regional adapted DNA view after ' + label)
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
    precursor = Scene()
    precursor.strand('Bead-associated DNA', [
        Segment('first adapter region', '[adapter]', placeholder=True),
        Segment('biotinylated sample DNA', '[sample DNA]', placeholder=True),
        Segment('second adapter region', '[adapter]', placeholder=True),
    ], label='Selected bead-bound PCR precursor')
    bound=g.product('bound','Streptavidin-bead retained biotinylated adapter-bearing DNA',K.MOLECULAR,state=precursor)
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
        state=Scene.duplex([
            Segment('Unassigned amplified genomic region and adapter ends',
                    'XXXXXXXX', placeholder=True),
        ], label='Selected amplified library duplex'))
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
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        limitation='The published supplement reports paired-end acquisition on Illumina '
                   'NextSeq 500 using pooled dual-index libraries. Read and index cycle '
                   'counts, index acquisition and physical primer contacts remain open. The author '
                   'workflow describes TapeStation QC, AMPure size selection and Qubit '
                   'quantification before sequencing; exact study applicability remains open.',
    ))
    g.add_source_item(SourceItem(
        'matmeth', 'Reconcile the published library preparation with the associated author protocol.',
        PUBLISHED_SUPPLEMENT + ' Historical kit geometry and applicability remain open.',
    ))
    return g

PAGE_FILE = 'repair-seq-neuronal-synthesis.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    title = 'Repair-seq neuronal synthesis'
    workflow = workflow_from_protocol_graph(graph, 'loaded_library_pool', stop_steps={'clicked_cleanup'})
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_repair-seq.html">Research notes</a></p>',
        info('Library preparation starts with recovered neuronal DNA. Swift adapter and primer assignments remain limited to the named kit components.'),
        workflow_panel(workflow),
        info(graph.sequencing['loaded_library_pool'].limitation),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Source click follows physical sonication',g.steps['click'].inputs[0].material,'sonicate_product')
    c('Biotin reactant contributes matter',next(x.role for x in g.steps['click'].inputs if x.material=='biotin_reagent'),R.STRUCTURAL)
    c('Adapter installation precedes the biotin pull-down',
      g.steps['capture'].inputs[0].material,'pooled_library')
    c('Amplification uses washed bead-associated DNA',g.steps['amplify'].inputs[0].material,'bound_wash_kept')
    c('Non-retained pull-down fraction is discarded by the source',g.terminals['unbound'].disposition,Disposition.DISCARD)
    c('PCR cleanup supplies the pool used for acquisition',
      (g.steps['pool_for_sequencing'].inputs[0].material, set(g.sequencing)),
      ('pcr_cleanup_kept', {'loaded_library_pool'}))
    c('Cellular precursor not fresh EdUTP',g.materials['edu'].label.find('deoxyuridine')>=0,True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'science.abb9032_PMC9179101.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1126/science.abb9032')):
        t=p.read_text();c('Original positive Fig1 process scope','fragmented with sonication, a click reaction adds biotin to the EdU' in t,True)
        c('Actual whole recipe delegated','Materials and methods are available as supplementary materials.' in t,True)
    c('Partial model cannot claim public readiness',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
