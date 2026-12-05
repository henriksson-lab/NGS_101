"""Source-scoped non-mutagenic GFP reporter comparison."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Row, Scene, Segment, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_model import Drawing
from protocol_graph import ProtocolGraph, Disposition, InputRole as R, MaterialKind as K, SourceItem, StepKind as S, Terminal
from page import head,info
PAGE_FILE='megawhop.html'
TITLE = 'MEGAWHOP — non-mutagenic GFP reporter'
PUBLISHER = 'https://www.tandfonline.com/doi/pdf/10.2144/02335st03'
SOURCE = ('Miyazaki and Takenouchi (2002), DOI 10.2144/02335st03, pp. 1033–1034: '
          'PCR, Figure 1 and Non-Mutagenic PCR Library of GFP')
GFP_FORWARD = 'AGCGGATAACAATTTCACACAGG'
GFP_REVERSE = 'GTAAACGACGGCCAGTGCC'


def reporter_fragment():
    return Scene.duplex([
        Segment('Derived pTD-fwd end', GFP_FORWARD, inferred=True),
        Segment('GFP reporter insert', 'X' * 24, placeholder=True,
                note='Symbolic width. Complete reporter allele unassigned.'),
        Segment('Derived pTD-rev end', revcomp(GFP_REVERSE), inferred=True),
    ], label='INFERRED — non-mutagenic GFP amplicon')

def unknown(statement):
    return Drawing((Row(chunks=[(statement,None,False)]),))

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,required_output=Disposition.CONSTRUCT)
    parent = g.input('parent', 'Reported non-fluorescent pTGFP+ derivative', K.MOLECULAR,
                     primary=True, state=unknown('Parental GFP reporter plasmid; native map unassigned.'))
    fragment = g.input('megaprimer', 'Non-mutagenic GFP amplicon', K.MOLECULAR, primary=True,
                       state=reporter_fragment(), inferred=True, source=SOURCE)
    polymerase = g.input('polymerase', 'Source high-fidelity DNA polymerase', K.CATALYST)
    product = g.product('product', 'Whole-plasmid synthesis product class', K.MOLECULAR,
                        state=unknown('Figure 1 depicts nicked circular DNA before clone recovery. '
                                      'Exact study plasmid strands and nick positions remain open.'))
    g.react('synthesis', 'INFERRED input — GFP fragment-primed synthesis', S.EXTENSION,
            ((parent, R.TEMPLATE), (fragment, R.STRUCTURAL), (polymerase, R.CATALYST)),
            (product,), source=SOURCE)
    g.mark_terminal(Terminal(product.id, Disposition.UNRESOLVED,
                             'Synthesis intermediate; downstream recovered clone is outside this model.'))
    g.declare_reviewed_scope(('parent', 'megaprimer', 'polymerase', 'synthesis'), SOURCE)
    g.add_source_item(SourceItem(
        'reporter_map', 'Study-specific pTGFP+ and non-fluorescent derivative maps and recovered construct',
        'Miyazaki and Takenouchi (2002), PCR and Non-Mutagenic PCR Library of GFP. '
        'The pTD-tac predecessor is reference 6. The two printed flanking primers '
        'give only the amplicon termini and do not assign an empirical full plasmid.'))
    return g


def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head(TITLE), f'<div class="wrap"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_megawhop.html">Research notes</a></p>',
        info(f'<a href="{PUBLISHER}">Original published Methods and reporter comparison</a>'),
        info('Private schematic of the non-mutagenic GFP reporter comparison. The inferred '
             'amplicon ends follow the original flanking primers. The exact parental '
             'plasmid and recovered construct remain open.'),
        panel(graph.materials['megaprimer'].state.rows(), caption='INFERRED — non-mutagenic GFP amplicon'),
        workflow_panel(workflow_from_protocol_graph(graph, 'product')),
        '</div>'))

def selftest():
    from checks import Check
    from chemistry_validation import Status,check_graph
    check=Check()
    check('no contradictory molecular claims',[c for c in check_graph(protocol_graph()) if c.status is Status.CONTRADICTORY],[])
    check.report()
