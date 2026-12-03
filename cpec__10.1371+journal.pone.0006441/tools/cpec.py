"""CPEC: source-scoped lacZα reporter assembly."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, complement_segments
from protocol_graph import Disposition, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S
from protocol_model import role, closed_circle, unsealed_circular_duplex
from protocol_views import WorkflowSection, assemble_page
from page import head, info

PAGE_FILE='cpec.html'
TITLE='CPEC — circular polymerase extension cloning'
SOURCE = ('Quan and Tian (2009), doi:10.1371/journal.pone.0006441, Figure 1A, '
          'Results “Single gene cloning using CPEC,” and Methods S1, pSOS-LacZhis6 plasmid.')

# Methods S1, pSOS-LacZhis6 forward reference strand. These are the
# two junction intervals printed in bold uppercase.
INSERT_START = Segment('LacZhis6 start overlap', 'CAATTTCACACAGGAAACAGCTATG')
INSERT_END = Segment('LacZhis6 end overlap', 'CATCATCATCACCACCACTAGTTA')
BACKBONE_BODY = role('pUC19stop interior')
INSERT_BODY = role('LacZhis6 reporter interior')


def duplex(label, parts):
    bottom = complement_segments(parts)
    sc = Scene()
    sc.strand('top', parts, label=label)
    sc.anneal('bottom', bottom, to='top', pair=(bottom[-1].name, parts[0].name),
              unpaired=tuple(segment.name for segment in bottom if segment.placeholder))
    return sc


def parts():
    return (INSERT_START, INSERT_BODY, INSERT_END, BACKBONE_BODY)


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,required_output=Disposition.CONSTRUCT)
    vector=g.input('vector','linear duplex backbone with source-required terminal overlaps',K.MOLECULAR,primary=True,state=duplex('linear pUC19stop backbone', (INSERT_END, BACKBONE_BODY, INSERT_START)))
    insert=g.input('insert','linear duplex insert with matching terminal overlaps',K.MOLECULAR,primary=True,state=duplex('linear LacZhis6 reporter insert', (INSERT_START, INSERT_BODY, INSERT_END)))
    polymerase=g.input('polymerase','source high-fidelity DNA polymerase; identity outside this scope',K.CATALYST)
    nicked=g.product('nicked','INFERRED unsealed circular duplex; one nick per strand',K.MOLECULAR,state=unsealed_circular_duplex(parts(),statement='Figure1A defines mutual fragment-templated extension and one nick per strand. Methods S1 supplies both shared overlap intervals. Individual nick coordinates remain unassigned.'))
    g.react('extension','INFERRED topology — overlapping fragments prime extension on each other',S.EXTENSION,[(vector,R.TEMPLATE),(insert,R.TEMPLATE),(polymerase,R.CATALYST)],[nicked])
    host=g.input('host','source transformation host; intracellular processes outside scope',K.BIOLOGICAL)
    recovered=g.product('construct','INFERRED intended recovered insert-containing plasmid',K.MOLECULAR,state=closed_circle('intended recovered reference strand',parts()))
    g.react('recovery','INFERRED intended construct — host recovery after transformation',S.MAGIC,[(nicked,R.TEMPLATE),(host,R.TEMPLATE)],[recovered],reason='Source reports recovered sequence-verified clones. Intracellular repair and clone selection are an explicit unexpanded boundary; extension alone is not covalent closure.')
    g.constructed(recovered,'Intended single-insert reporter construct; exact clone sequence and recovery efficiency remain unassigned.')
    g.declare_reviewed_scope(('vector','insert','polymerase','extension','host','recovery','construct'),SOURCE)
    return g.require_publishable()

def render_page():
    return assemble_page(protocol_graph(),(head(TITLE),'<div class="wrap"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="01_cpec.html">Research notes</a></p>',
        info('<a href="https://doi.org/10.1371/journal.pone.0006441">Quan and Tian (2009)</a>, Results, Figure 1A and Methods S1.'),
        info('Methods S1 gives both overlap sequences for pUC19stop and LacZhis6. INFERRED: the unsealed extension intermediate and its nicked topology follow Figure 1A. Fragment interiors and individual nick positions are left symbolic.'),
        WorkflowSection('Linear fragments → nicked circular duplex → host recovery'),
        info('Source fragment-templated extension uses no added PCR primers. This scope begins with prepared linear fragments and excludes their preparation, multi-fragment/library variants and sequencing.'),'</div>'))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from chemistry_validation import Status,check_graph
    check=Check()
    check('no contradictory molecular claims',[c for c in check_graph(protocol_graph()) if c.status is Status.CONTRADICTORY],[])
    src=Source(sources_root()/Path(__file__).resolve().parents[1].name/'journal.pone.0006441_PMC2713398.xml.txt','Published article Results and Figure1A')
    if have(check,src,label='published CPEC mechanism'):
        text=' '.join(src.path.read_text().split())
        check('original specifies nicked duplex','leaving only one nick in each strand' in text,True)
        check('original excludes added PCR primers','without adding any PCR primers' in text,True)
    methods = Source(src.path.with_name('journal.pone.0006441_supp_pone.0006441.s001.doc.txt'),
                     'Published Methods S1 pSOS-LacZhis6 construct sequence')
    if have(check, methods, label='published reporter overlap intervals'):
        import re
        construct = methods.path.read_text().split('>pSOS-LacZhis6 plasmid (circular)\n', 1)[1]
        first_record = construct.split('\n>', 1)[0]
        check('published bold overlap intervals', re.findall(r'[ACGT]{20,}', first_record),
              [INSERT_START.top, INSERT_END.top])
    check.report()
