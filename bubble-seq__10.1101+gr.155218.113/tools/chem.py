"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import DepositedReadLayout, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem
from adapter_ligation import AdapterLigationGeometry
from restriction import ECORI
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import seqprimers as sp

    graph = protocol_graph()
    start = graph.materials['replication_intermediates'].state
    route = Workflow(MolecularState('Replication-intermediate DNA from human GM06990 cells',
                                     tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('ecori_fragments', 'EcoRI bounds the genomic fragments',
         'Fragments spanning a replication bubble are present alongside other digest products.'),
        ('trapped', 'Agarose trapping enriches the bubble-bearing fragments',
         'This retained fraction supplies the library. Replicon mapping samples it separately.'),
        ('joined_origin_dna', 'INFERRED — the trapped fragments enter the cloned library',
         'The cited pGem7 preparation supplies a local EcoRI insert–vector junction.'),
        ('pooled', 'The origin library pools DNA from the recovered clones',
         'Propagated genomic inserts carry the origin-associated sequence into the pooled B1 DNA.'),
        ('b1_lane_library', 'Two technical acquisitions sequence the B1 preparation',
         'The genomic reads derive from the same origin library. The adapter attachment and first copying remain open.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        f'<p><a href="{NOTES}">Research notes</a></p>', info(SOURCE),
        info('Private preview of the genomic B1 library. ' + CAVEAT),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec('Read 1', 'Unassigned',
                                       'Cloned genomic DNA used to estimate coverage across EcoRI fragments.',
                                       'include'),), B1_READOUT),
        '<h2>From the recovered replication intermediates to the B1 library</h2>',
        workflow_panel(route),
        '<details><summary>Full selected B1 preparation and library handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'b1_lane_library')), '</details>',
        '<details><summary>Technical lane records and processing</summary>',
        info(graph.sequencing['b1_lane_library'].limitation),
        info(graph.sequencing['b1_other_lane'].limitation),
        f'<p><a href="{ACQUISITION_SOURCE}">First B1 acquisition in GEO</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM949927">'
        'Second B1 technical acquisition in GEO</a></p></details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues to an operation or explicit terminal',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('Unselected source preparation fractions remain explicitly unresolved',g.terminals['isolation_other'].disposition is Disposition.UNRESOLVED)
    c('2D gel aliquot ends at QC and cloning receives its sister fraction',
      (g.terminals['replicon_mapping_assayed'].disposition, g.steps['clone_boundary'].inputs[0].material),
      (Disposition.QC, 'trapped_for_clone'))
    c('Bubble topology is not inherited as native topology of propagated clones',isinstance(g.materials['clones'].state,BubblePopulation) and g.materials['clones'].state.stage=='cloned')
    c.report()

def unassembled(label):
    return mixture(('source-derived DNA',(role(label),)),('possible carryover',(role('other original DNA/RNA, reaction fragments or protein carryover; quantities and exact partition unassigned'),)))

def operation(g,ident,label,kind,x,state,reagent,*,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    stock=g.input(ident+'_stock',reagent,reagent_kind)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular geometry/mixture relation not computed.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((x,R.TEMPLATE),(stock,reagent_role)),(out,),**kw)
    return out

PAGE_FILE='bubble-seq.html'
TITLE='Bubble-seq'
NOTES='01_bubble-seq.html'
SOURCE='<a href="https://doi.org/10.1101/gr.155218.113">Defining article</a>; Published PMC3814878 Introduction41–45, Results49 and Methods221–233; EuropePMC archive member inventory'
CLONING_SOURCE = 'Mesner et al. 2011, Methods, Bubble trapping and origin library preparation, p. 388'
ACQUISITION_SOURCE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM949926'
B1_READOUT = ('The paper describes Genome Analyzer II sequencing. The two B1 records identify '
              'single-end Genome Analyzer IIx and store '
              'fixed 63-base reads for SRR504313 and fixed 43-base reads for SRR504314. Reads are mapped '
              'to hg18 and the lanes are combined during analysis. Native primer placement, acquisition '
              'cycles and index reads remain open.')
CAVEAT = ('Selected genomic replication-bubble route. INFERRED — the EcoRI cloning junction '
          'is a local reference from the cited pGem7 preparation. Study-specific cloning details '
          'and genomic sequencing-library chemistry remain open.')

@dataclass(frozen=True)
class BubblePopulation:
    stage:str
    def __post_init__(self):
        if self.stage not in {'genomic','restricted','trapped','cloned','pooled','library'}:raise ValueError('unsupported bubble-seq state')
    def rows(self):
        sc=Scene()
        if self.stage in {'genomic','restricted','trapped'}:
            region = ('Genomic replication intermediates before restriction digestion' if self.stage=='genomic'
                      else 'EcoRI-bounded replication-bubble fragments; exact topology unassigned')
            sc.strand('bubble',[role(region)],label='replication-intermediate DNA class')
            sc.strand('other',[role('nonbubble genomic DNA and other original material; selected fraction not perfectly pure')],label='other physical material')
            if self.stage == 'genomic':
                sc.strand('native cut-site reference', [Segment('EcoRI recognition site', ECORI.site)],
                          label='Local EcoRI site reference; genomic coordinate unassigned')
            else:
                end = Segment('EcoRI 5′ overhang', ECORI.overhang, inferred=True)
                sc.strand('native cut-end reference', (end, role('genomic fragment')),
                          label='INFERRED — local EcoRI cut-end reference')
                sc.overhang('native cut-end reference', end.name, polarity='5-prime', owner='substrate')
        elif self.stage in {'cloned', 'pooled'}:
            sc = Scene.duplex([
                Segment('pGem7-reference flank', 'N', placeholder=True),
                Segment('Rejoined EcoRI site', ECORI.site, inferred=True),
                Segment('Captured genomic insert', 'N', placeholder=True),
            ], on='Rejoined EcoRI site', label='Inferred local EcoRI cloning junction')
            if self.stage == 'pooled':
                sc.strand('other origin clones', [role('independent pooled clone DNA')],
                          label='Other contributions to the genomic origin library')
        else:
            sc.strand('clones',[role('pooled cloned origin-associated restriction-fragment DNA; host/vector propagation and exact cloned topology unassembled')],label='cloned genomic origin-associated DNA')
            sc.strand('other',[role('possible vector/host/background molecules; exact removal/partition unassigned')],label='other physical DNA')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    dna=g.input('genomic','source log-phaseGM06990 chromosomalDNA; ten RI isolations per duplicate library',K.MOLECULAR,state=BubblePopulation('genomic'),primary=True)
    isolation=g.input('ri_predecessors','Source replication-intermediate preparation',K.CONDITION)
    intermediates=g.product('replication_intermediates','Genomic preparation for EcoRI digestion',
                            K.MOLECULAR,state=BubblePopulation('genomic'))
    g.react('isolate_ri','Recover replication-intermediate DNA',S.EXTRACTION,
            ((dna,R.TEMPLATE),(isolation,R.CONDITION)),(intermediates,),
            source='Mesner et al. 2013 Methods and cited Mesner et al. 2011 preparation')
    ecori=g.input('ecori','EcoRI used in the cited origin-library preparation',K.CATALYST)
    fragments=g.product('ecori_fragments','Restriction fragments including bubble-bearing molecules',
                        K.MOLECULAR,state=BubblePopulation('restricted'))
    g.react('ecori_digest','Digest with EcoRI to create the restriction-fragment population',S.DIGESTION,
            ((intermediates,R.TEMPLATE),(ecori,R.CATALYST)),(fragments,),
            source='Mesner et al. 2011, Bubble trapping and origin library preparation')
    agarose=g.input('agarose_trap','Agarose trapping and fragment recovery',K.SELECTION)
    trapped=g.product('trapped','Recovered bubble-trapped origin preparation',
                      K.MOLECULAR,state=BubblePopulation('trapped'))
    other=g.product('isolation_other','Other DNA and workup fractions',K.MOLECULAR,
                    state=unassembled('material outside the recovered origin fraction'))
    g.react('isolate_trap','Select and recover bubble-containing fragments from agarose',S.SELECTION,
            ((fragments,R.TEMPLATE),(agarose,R.SELECTION)),(trapped,other),
            changes_molecule=False,source='Mesner and Hamlin 2009, §§2.1–2.2 and 3.1–3.2')
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Exact fate of the material outside the recovered fraction remains unassigned.'))
    qc = g.product('trapped_qc', 'Trapped origin material reserved for 2D gel replicon mapping', K.QC,
                   state=trapped.state)
    primary_source = 'Mesner et al. 2013 Methods, Preparation of bubble libraries (PMC3814878 line 229)'
    g.declare_reviewed_scope(('genomic', 'ri_predecessors', 'isolate_ri'), primary_source)
    g.declare_reviewed_scope(
        ('ecori', 'ecori_digest', 'agarose_trap', 'isolate_trap'),
        'Mesner et al. 2013 Methods line 229 and cited Mesner et al. 2011 p. 388, '
        'Bubble trapping and origin library preparation. Native recovery and detailed '
        'workup conditions remain open.')
    cloning_input = g.product('trapped_for_clone', 'Trapped origin material carried to cloning',
                              K.MOLECULAR, state=trapped.state)
    g.react('allocate_trapped', 'Reserve a trapped-material aliquot for 2D gel replicon mapping',
            S.SPLIT, ((trapped, R.TEMPLATE),), (qc, cloning_input), changes_molecule=False,
            source='Mesner et al. 2013 Methods; ' + CLONING_SOURCE)
    gel = g.input('replicon_mapping_gel', 'Two-dimensional gel replicon-mapping assay',
                  K.CONDITION, source=primary_source)
    assayed = g.product('replicon_mapping_assayed', 'Assayed trapped-material aliquot',
                        K.QC, state=qc.state)
    g.react('assess_trapped_material', 'Assess the trapped material by 2D gel replicon mapping',
            S.GENERIC, ((qc, R.TEMPLATE), (gel, R.CONDITION)), (assayed,),
            changes_molecule=False, source=primary_source)
    g.declare_reviewed_scope(('allocate_trapped', gel.id, 'assess_trapped_material'),
                             primary_source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC,
                             'Analytical material outside the cloned library.'))
    vector = g.input('cloning_vector', 'EcoRI-digested pGem7 reference vector', K.MOLECULAR,
                     source=CLONING_SOURCE, inferred=True)
    cloning = g.input('cloning', 'Conditions for EcoRI-site cloning; exact mix unassigned', K.CONDITION)
    contact = Scene()
    insert_end = Segment('insert EcoRI 5′ overhang', ECORI.overhang, inferred=True)
    vector_end = Segment('vector EcoRI 5′ overhang', ECORI.overhang, inferred=True)
    contact.strand('insert', [insert_end], label='Selected insert end')
    contact.anneal('vector', [vector_end], to='insert', pair=(vector_end.name, insert_end.name),
                   label='Cited vector end')
    recipient = contact.ligation_end('insert', insert_end.name, kind='cohesive',
                                     polarity='5-prime', owner='substrate')
    donor = contact.ligation_end('vector', vector_end.name, kind='cohesive',
                                 polarity='5-prime', owner='adapter')
    joined = g.product('joined_origin_dna', 'Representative insert–vector junction before propagation',
                       K.MOLECULAR, state=BubblePopulation('cloned'), inferred=True)
    g.react('clone_boundary', 'INFERRED — join the insert at the vector EcoRI site', S.LIGATION,
            ((cloning_input, R.TEMPLATE), (vector, R.STRUCTURAL), (cloning, R.CONDITION)),
            (joined,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', contact, contact_pairs=((donor, recipient),),
                statement='The cited EcoRI/pGem7 preparation supplies matching 5′ overhangs '
                'for this local reference. The full study vector and cloning mixture remain open.'),
            source=CLONING_SOURCE)
    growth = g.input('clone_growth', 'Minimal growth on plates and in liquid medium; host unassigned',
                     K.CONDITION, source=CLONING_SOURCE)
    clones = g.product('clones', 'Selected propagated origin-library clones',
                       K.MOLECULAR, state=joined.state, inferred=True)
    g.react('propagate_clones', 'Propagate the origin-library clones before pooling',
            S.GENERIC, ((joined, R.TEMPLATE), (growth, R.CONDITION)), (clones,),
            changes_molecule=False, source=CLONING_SOURCE,
            reason='Propagated copies retain the displayed local junction; clone recovery is unassigned.')
    g.declare_reviewed_scope(('cloning_vector', 'cloning', 'clone_boundary',
                              'clone_growth', 'propagate_clones'), CLONING_SOURCE)
    pooling_source = 'Published Bubble-seq Results, preparation of the B1 and B2 genomic origin libraries'
    peer_clones = g.input('peer_cloned_dna', 'Other cloned DNA contributions from the same origin library',
                         K.MOLECULAR, source=pooling_source)
    pooled = g.product('pooled', 'Pooled DNA from the selected origin-library preparation',
                       K.MOLECULAR, state=BubblePopulation('pooled'))
    g.react('pool', 'Pool cloned DNA within the selected genomic origin library', S.POOL,
            ((clones, R.TEMPLATE), (peer_clones, R.TEMPLATE)), (pooled,),
            changes_molecule=False, source=pooling_source)
    g.declare_reviewed_scope((peer_clones.id, 'pool'), pooling_source)
    kit=g.input('ngs_reagents','Origin-library construction kit and version remain unassigned',K.CONDITION)
    library=g.product('library','source IlluminaGenomeAnalyzerII origin-DNA sequencing library',K.LIBRARY,state=BubblePopulation('library'))
    g.react('ngs_boundary','Unassembled genomic NGS preparation boundary',S.MAGIC,((pooled,R.TEMPLATE),(kit,R.CONDITION)),(library,),reason='Primary source establishes NGS readout; actual origin-DNA NGS preparation is deferred, not imported from RNA-seq or vendor overview.')
    g.declare_reviewed_scope((kit.id, 'ngs_boundary'),
        'GEO GSM949926 extraction protocol delegates the genomic library preparation to '
        'Illumina instructions. This scope covers the handoff only. The instructions remain open.')
    lane_source = 'Published Genome Research article, sequencing of GM06990 origin libraries'
    lane = g.input('technical_lane', 'Parallel lanes for two samples of the cloned B1 genomic library',
                   K.CONDITION, source=lane_source)
    loaded = g.product('b1_lane_library', 'Indexed status unassigned; B1 origin library for its technical lane',
                       K.LIBRARY, state=library.state)
    second_lane = g.product('b1_other_lane', 'Other reported parallel-lane B1 library sample',
                            K.LIBRARY, state=library.state)
    g.react('allocate_b1_lane', 'Allocate two samples of B1 to parallel sequencing lanes',
            S.SPLIT, ((library, R.TEMPLATE), (lane, R.CONDITION)), (loaded, second_lane),
            changes_molecule=False, source=lane_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Map cloned origin DNA to hg18 with BWA.'},
        deposited_reads=(DepositedReadLayout('SRR504313', (('Read 1', 63),),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRR504313'),),
        limitation='GSM949926 identifies single-end Genome Analyzer IIx run SRR504313. GEO lists CASAVA 1.7 '
                   'base calling for the library. Native adapter '
                   'and primer positions, exact instrument cycles and index acquisition remain open.'))

    g.sequence(second_lane, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Map cloned origin DNA to hg18 with BWA.'},
        deposited_reads=(DepositedReadLayout('SRR504314', (('Read 1', 43),),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRX151595'),),
        limitation='The technical BubbleSeq2 record GSM949927 links SRX151595 and reports '
                   'single-end Genome Analyzer IIx run SRR504314. B1A and B1B are combined during '
                   'analysis after separate lane acquisitions. Instrument cycles, '
                   'index acquisition and primer geometry remain open. '
                   'The B2 sample came from a separate origin-trapping experiment.'))
    g.declare_reviewed_scope((lane.id, 'allocate_b1_lane', loaded.id, second_lane.id), lane_source)

    g.add_source_item(SourceItem('supporting_methods','Exact genomic library finishing and full cloning recipe','Defining Methods and publisher Supplemental_Material.pdf were reviewed. The cited 2011 preparation establishes an EcoRI/pGem7 reference. GEO GSM949926 delegates to manufacturer instructions whose applicable version and precise genomic library setup remain open.'))
    return g
