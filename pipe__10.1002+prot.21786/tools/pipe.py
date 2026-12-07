"""PIPE: a population-level assembly boundary, with no invented end coordinates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Row, Scene, Segment, Workflow, revcomp, workflow_panel
from protocol_graph import ProtocolGraph, Disposition, InputRole as R, MaterialKind as K, StepKind as S
from protocol_model import Drawing, role, closed_circle, unsealed_circular_duplex
from protocol_views import WorkflowSection, assemble_page
from page import head, info

PAGE_FILE='pipe.html'
TITLE='PIPE — incomplete-extension fragment populations'
URL='https://onlinelibrary.wiley.com/doi/10.1002/prot.21786'
SOURCE='Klock et al., Proteins 71:982–994, DOI 10.1002/prot.21786; Methods PIPE overview and PIPE cloning; Results Application of PIPE; Figure 1 caption.'
SPEEDET_OVERLAP = 'CTGGAAGTACAGGTT'


def parts():
    return (role('insert',inferred=True),role('backbone',inferred=True))


def population(label):
    return Drawing((Row(chunks=[(label+': heterogeneous partial duplex population; individual strand ends and base coordinates unassigned.',None,False)]),))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,required_output=Disposition.CONSTRUCT)
    vector=g.input('vector_population','vector PCR population',K.MOLECULAR,primary=True,state=population('vector'))
    insert=g.input('insert_population','insert PCR population',K.MOLECULAR,primary=True,state=population('insert'))
    hybrid=g.product('hybrid','INFERRED — intended unsealed vector/insert hybrid class',K.MOLECULAR,
        state=unsealed_circular_duplex(parts(),statement='Candidate circular assembly only; variable gaps and nicks remain unassigned. No sealed strand is implied.'))
    g.react('anneal','Mix and anneal complementary fragment populations',S.HYBRIDIZATION,
        [(vector,R.TEMPLATE),(insert,R.STRUCTURAL)],[hybrid])
    host=g.input('host','recipient host',K.BIOLOGICAL)
    repaired=g.product('repaired','INFERRED — intended repaired construct class',K.MOLECULAR,
        state=closed_circle('intended host-repaired construct',parts()))
    g.react('recover','Host recovery',S.MAGIC,[(hybrid,R.TEMPLATE),(host,R.TEMPLATE)],[repaired],
        reason='Host repair is a source-qualified boundary; intracellular reactions and clone identity are not resolved.')
    g.constructed(repaired,'Intended constructed-DNA class; no genotype or clone purity guarantee.')
    g.declare_reviewed_scope(('vector_population','insert_population','anneal','host','recover','repaired'),SOURCE)
    return g.require_publishable()


def example_overlap_panel(graph):
    """Project one published, vector-defined overlap from the mixed population."""
    vector = Segment('Vector-defined overlap', SPEEDET_OVERLAP)
    insert = Segment('Complementary interval', revcomp(SPEEDET_OVERLAP))
    vector_input = Scene()
    vector_input.strand('vector fragment', [vector])
    insert_input = Scene()
    insert_input.strand('insert fragment', [insert])
    joined = Scene()
    joined.strand('vector fragment', [vector])
    joined.anneal('insert fragment', [insert], to='vector fragment',
                  pair=(insert.name, vector.name))
    workflow = Workflow(MolecularState('Local complementary intervals in the PCR inputs',
                          tuple(vector_input.rows()) + tuple(insert_input.rows())),
                        track_graph=False)
    workflow.react(graph.steps['anneal'].label, joined.rows(),
                   name='One locally paired interval',
                   note='This example shows the shared interval of the published pSpeedET '
                        'vector reverse and insert-forward primers. The rest of each '
                        'molecule and the extent of actual annealing remain open.')
    return workflow_panel(workflow, caption='Published vector-defined PIPE overlap')


def render_page():
    graph = protocol_graph()
    return assemble_page(graph,(head(TITLE),'<div class="wrap">','<h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="01_pipe.html">Research notes</a></p>',
        '<h2>Constructed DNA</h2>',
        info('The endpoint is the intended host-repaired vector–insert construct. Clone genotype and purity remain unassigned.'),
        info('<a href="'+URL+'">Klock et al., published original</a>.'),
        info('INFERRED — the candidate topology uses generic roles. The extent of annealing and the cohesive-end geometry remain unassigned.'),
        WorkflowSection('Population assembly boundary'),
        '<h2>Sequence detail for the annealing step</h2>',
        example_overlap_panel(graph),
        '<details><summary>Diagnostic experiment and example scope</summary>',
        info('The diagnostic nuclease and ligation experiment is outside the illustrated branch. Complete primers and target maps are unassigned.'),
        '</details></div>'))


def selftest():
    from checks import Check,Source,have
    from chemistry_validation import Status,check_graph
    from storage import sources_root
    check=Check()
    check('no contradictory declared molecular relation',[c for c in check_graph(protocol_graph()) if c.status is Status.CONTRADICTORY],[])
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/'prot.21786.txt','published Wiley original; browser read, ordinary fetch403')
    if have(check,source,label='local original source availability'):
        check('original DOI identity','10.1002/prot.21786' in source.path.read_text(),True)
    check.report()
