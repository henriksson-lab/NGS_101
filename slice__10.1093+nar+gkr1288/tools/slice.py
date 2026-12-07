from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Row, Scene, Segment, revcomp, strand_row
from cohesive_assembly import CohesiveFragment, CircularCohesiveAssembly
from assembly_geometry import StrandRetention
from protocol_graph import ProtocolGraph, Disposition, Terminal, InputRole as R, MaterialKind as K, StepKind as S, MolecularRelation as M
from protocol_model import Drawing
from protocol_views import WorkflowSection, assemble_page
from page import head,info

REPRESENTATION='illustrative_example'
EXAMPLE='Invented short, nonfunctional DNA parts demonstrate the declared molecular relationships. They were not used in the cited experiments and are not a working vector or validated laboratory design.'

def base(name,sequence):
    return Segment(name,sequence,inferred=True)

def duplex(top,bottom=None):
    topseq=top.top(); bottomseq=revcomp(topseq) if bottom is None else bottom
    sc=Scene();sc.strand('top',(base('top reference',topseq),))
    sc.anneal('bottom',(base('bottom reference',bottomseq),),to='top',pair=('bottom reference','top reference'))
    return sc

PAGE_FILE='slice.html'
TITLE='SLiCE — illustrative extract-mediated assembly'
SOURCE='Zhang, Werling and Edelmann2012 doi10.1093/nar/gkr1288; published abstract, Introduction and Discussion generic end-homology/extract mechanism. Exact extract activities and molecular intermediates are not assigned.'
LEFT='ACGTAT'
RIGHT='AGCTAT'
A='CGATGACCTG'
B='TCAGGATCGA'

def references():
    a=Construct((base('left overlap',LEFT),base('body A',A),base('right overlap',RIGHT)),'toy part A')
    b=Construct((base('left overlap',RIGHT),base('body B',B),base('right overlap',LEFT)),'toy part B')
    # Explicit example overlap identity; this does not predict an extract reaction.
    if a.top()[:len(LEFT)]!=b.top()[-len(LEFT):] or a.top()[-len(RIGHT):]!=b.top()[:len(RIGHT)]:
        raise ValueError('invented overlap identities disagree')
    product=Construct((base('overlap 1',LEFT),base('body A',A),base('overlap 2',RIGHT),base('body B',B)),'intended toy reference')
    return a,b,product

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,required_output=Disposition.CONSTRUCT,representation=REPRESENTATION,example_description=EXAMPLE)
    a,b,con=references()
    ma=g.input('a','invented overlapping duplex A',K.MOLECULAR,primary=True,state=duplex(a),inferred=True,source=EXAMPLE)
    mb=g.input('b','invented overlapping duplex B',K.MOLECULAR,primary=True,state=duplex(b),inferred=True,source=EXAMPLE)
    extract=g.input('extract','source bacterial cell extract; activities unresolved',K.CATALYST)
    joined = g.product('joined', 'INFERRED — conditional sequence reference after extract treatment',
                       K.MOLECULAR, chemical_state=con,
                       state=Drawing((
                           strand_row(con, prefix='', suffix=''),
                           Row(chunks=[('Intended reference order only. Strand ends and covalent closure are unresolved.', None, False)]),
                       )))
    g.react('extract_reaction', 'INFERRED — extract-mediated assembly boundary', S.MAGIC,
            [(ma, R.TEMPLATE), (mb, R.TEMPLATE), (extract, R.CATALYST)], [joined],
            reason='The source describes extract-mediated end-homology assembly. The illustrative '
                   'reference records overlap order with the molecular intermediate unresolved.')
    g.constructed(joined, 'Conditional sequence reference for the extract-treated assembly.')
    g.declare_reviewed_scope(('a', 'b', 'extract', 'extract_reaction', 'joined'),
                             SOURCE + ' Exact short DNA and intended example order are invented.')
    return g.require_publishable()

def render_page():
    return assemble_page(protocol_graph(),(head(TITLE),'<div class="wrap"><h1>'+TITLE+'</h1>',
        '<p>The example ends at the intended sequence order for an extract-treated DNA assembly. '
        'Its strand ends and covalent closure remain unresolved.</p>',
        '<p class="research-notes"><a href="01_slice.html">Research notes</a></p>',
        info('<a href="https://doi.org/10.1093/nar/gkr1288">Zhang et al. (2012)</a>. '
             'The short parts and their order are illustrative.'),
        WorkflowSection('From overlapping parts to the sequence reference'),'</div>'))

def selftest():
    from checks import Check
    from chemistry_validation import check_graph,Status
    c=Check();c('no contradictory declared molecular relations',[x for x in check_graph(protocol_graph()) if x.status is Status.CONTRADICTORY],[]);c.report()
