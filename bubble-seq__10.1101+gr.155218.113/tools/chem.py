"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from pcr import PCRGeometry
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

def end_boundary(label):
    sc = molecule('unassembled ligation-ready geometry', (role(label),))
    return AdapterLigationGeometry('unavailable', 'unavailable', (sc,), label + '; no source-absence claim.')

def render_page():
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             info('Private incomplete model. ' + CAVEAT)]
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend([info(READOUT),
                  f'<p><a href="{ACQUISITION_SOURCE}">First B1 acquisition in GEO</a> · '
                  '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM949927">'
                  'Second B1 technical acquisition in GEO</a></p>',
                  info(g.sequencing['b1_other_lane'].limitation), '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues to an operation or explicit terminal',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('Unselected source preparation fractions remain explicitly unresolved',g.terminals['isolation_other'].disposition is Disposition.UNRESOLVED)
    c('2D gel aliquot ends at QC and cloning receives its sister fraction',
      (g.terminals['trapped_qc'].disposition, g.steps['clone_boundary'].inputs[0].material),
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

def ligate(g,ident,label,x,adapter_label):
    adapter_scene=molecule(adapter_label,(role('source adapter; exact historical sequence/modifications and geometry unassembled'),))
    adapter=g.input(ident+'_adapter',adapter_label,K.ADAPTER,state=adapter_scene)
    enzyme=g.input(ident+'_enzyme','source T4DNA ligase',K.CATALYST)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=unassembled('source adapter-ligated product roles; no exact sealed junction claimed'))
    geometry=AdapterLigationGeometry('unavailable','unavailable',(adapter_scene,), 'Historical exact end/junction assembly remains unreviewed; no source-absence claim.')
    g.react(ident,label,S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST)),(out,),geometry=geometry)
    return out

def amplify(g,ident,label,x,primer_label):
    f=g.input(ident+'_forward',primer_label+' forward member; exact member unassigned',K.OLIGO,state=molecule('forward primer',(role('source primer identity unassembled'),)))
    r=g.input(ident+'_reverse',primer_label+' reverse member; exact member unassigned',K.OLIGO,state=molecule('reverse primer',(role('source primer identity unassembled'),)))
    enzyme=g.input(ident+'_enzyme','source Q5DNApolymerase',K.CATALYST)
    out=g.product(ident+'_product',label,K.LIBRARY,state=unassembled('source amplified library and residual original templates/cleaved species; no molecular deletion assigned to PCR'))
    g.react(ident,label,S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST)),(out,),geometry=PCRGeometry.unavailable(x.state,reason='Exact original adapters/primer/member/strand geometry unassembled.'))
    return out

PAGE_FILE='bubble-seq.html'
TITLE='Bubble-seq'
NOTES='01_bubble-seq.html'
SOURCE='<a href="https://doi.org/10.1101/gr.155218.113">Defining article</a>; Published PMC3814878 Introduction41–45, Results49 and Methods221–233; EuropePMC archive member inventory'
CLONING_SOURCE = 'Mesner et al. 2011, Methods, Bubble trapping and origin library preparation, p. 388'
ACQUISITION_SOURCE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM949926'
CAVEAT = ('Selected genomic replication-bubble route. INFERRED — the EcoRI cloning junction '
          'is a local reference from the cited pGem7 preparation. Study-specific cloning details '
          'and genomic sequencing-library chemistry remain open.')
READOUT = ('The paper describes sequencing pooled cloned genomic-origin DNA on a Genome Analyzer II. '
           'GEO sample GSM949926 links to single-end Genome Analyzer IIx run SRR504313, '
           'which reports a mean deposited length of 63 bases. The exact instrument '
           'cycle mask, index acquisition and adapter chemistry remain unresolved.')
PREVIEWS=(("Source-qualified operation graph","b1_lane_library"),)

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
        elif self.stage == 'cloned':
            sc = Scene.duplex([
                Segment('pGem7-reference flank', 'N', placeholder=True),
                Segment('Rejoined EcoRI site', ECORI.site, inferred=True),
                Segment('Captured genomic insert', 'N', placeholder=True),
            ], on='Rejoined EcoRI site', label='Inferred local EcoRI cloning junction')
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
    cloning_input = g.product('trapped_for_clone', 'Trapped origin material carried to cloning',
                              K.MOLECULAR, state=trapped.state)
    g.react('allocate_trapped', 'Reserve a trapped-material aliquot for 2D gel replicon mapping',
            S.SPLIT, ((trapped, R.TEMPLATE),), (qc, cloning_input), changes_molecule=False,
            source='Mesner et al. 2013 Methods; ' + CLONING_SOURCE)
    g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Physical analytical aliquot outside the cloned library.'))
    vector = g.input('cloning_vector', 'EcoRI-digested pGem7 reference vector', K.MOLECULAR,
                     source=CLONING_SOURCE, inferred=True)
    cloning = g.input('cloning', 'Conditions for EcoRI-site cloning; exact mix unassigned', K.CONDITION)
    contact = Scene()
    insert_end = Segment('insert EcoRI 5′ overhang', ECORI.overhang, inferred=True)
    vector_end = Segment('vector EcoRI 5′ overhang', ECORI.overhang, inferred=True)
    contact.strand('insert', [insert_end], label='Selected insert end')
    contact.anneal('vector', [vector_end], to='insert', pair=(vector_end.name, insert_end.name),
                   label='Cited vector end')
    contact.ligation_end('insert', insert_end.name, kind='cohesive', polarity='5-prime', owner='substrate')
    contact.ligation_end('vector', vector_end.name, kind='cohesive', polarity='5-prime')
    joined = g.product('joined_origin_dna', 'Representative insert–vector junction before propagation',
                       K.MOLECULAR, state=BubblePopulation('cloned'), inferred=True)
    g.react('clone_boundary', 'INFERRED — join the insert at the vector EcoRI site', S.LIGATION,
            ((cloning_input, R.TEMPLATE), (vector, R.STRUCTURAL), (cloning, R.CONDITION)),
            (joined,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', contact, statement='The cited EcoRI/pGem7 preparation supplies matching 5′ overhangs '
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
    kit=g.input('ngs_reagents','actual origin-library NGS construction pending SupplementalMethods; do not substitute adjacent cDNA GenomeAnalyzerIIx paragraph',K.CONDITION)
    library=g.product('library','source IlluminaGenomeAnalyzerII origin-DNA sequencing library',K.LIBRARY,state=BubblePopulation('library'))
    g.react('ngs_boundary','Unassembled genomic NGS preparation boundary',S.MAGIC,((pooled,R.TEMPLATE),(kit,R.CONDITION)),(library,),reason='Primary source establishes NGS readout; actual origin-DNA NGS preparation is deferred, not imported from RNA-seq or vendor overview.')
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
        read_uses={'Read 1': 'include'},
        limitation='GSM949926 identifies single-end Genome Analyzer IIx run SRR504313, '
                   'with a reported mean length of 63 deposited bases. Native adapter '
                   'and primer positions, exact instrument cycles and index acquisition remain open.'))

    g.sequence(second_lane, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        limitation='The technical BubbleSeq2 record GSM949927 links SRX151595 and reports '
                   'single-end Genome Analyzer IIx sequencing. Its deposited length, '
                   'exact instrument cycles, index acquisition and primer geometry remain open. '
                   'The B2 sample came from a separate origin-trapping experiment.'))
    g.declare_reviewed_scope((lane.id, 'allocate_b1_lane', loaded.id, second_lane.id), lane_source)

    g.add_source_item(SourceItem('supporting_methods','Exact genomic library finishing and full cloning recipe','Defining Methods and publisher Supplemental_Material.pdf were reviewed. The cited 2011 preparation establishes an EcoRI/pGem7 reference. GEO GSM949926 delegates to manufacturer instructions whose applicable version and precise genomic library setup remain open.'))
    return g
