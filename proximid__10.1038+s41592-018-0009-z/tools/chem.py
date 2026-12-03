"""Private source-qualified ProximID intestinal plate workflow."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import (
    InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind as S,
)

PAGE_FILE = 'proximid.html'
TITLE = 'ProximID mouse intestinal crypt plate route'
PAPER = 'https://doi.org/10.1038/s41592-018-0009-z'
DELEGATE = 'https://doi.org/10.1016/j.cels.2016.09.002'


def capture_primer():
    """Muraro STAR Methods specifies the identifier widths and capture tail."""
    scene = Scene()
    scene.strand('capture primer', [
        Segment('T7 and sequencing handles', '[handles]', placeholder=True),
        Segment('well barcode', 'N' * 8, placeholder=True,
                feature=feature('proximid.well', 'cell_barcode', 'unknown',
                                note='Plate well identifier; exact code unassigned.')),
        Segment('UMI', 'N' * 4, placeholder=True,
                feature=feature('proximid.umi', 'umi', 'random')),
        Segment('poly(dT)', 'T' * 24),
    ])
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=f'{PAPER} Methods p. 8, plate route; '
                          f'{DELEGATE} STAR Methods p. e2',
                          representation='published_instance')
    prior = graph.input('plate', 'Source picked intestinal doublet or triplet under '
                       'mineral oil in its 384-well plate. ERCC spike-in, IGEPAL, '
                       'RNase inhibitor and dNTPs are already present.',
                       K.BIOLOGICAL, primary=True)
    primer_scene = capture_primer()
    primer = graph.input('capture_primer', 'CEL-Seq2 capture primer',
                         K.OLIGO, state=primer_scene)
    annealed = capture_primer()
    annealed.anneal('mRNA', [Segment('tail binding window', 'A' * 24)], 'capture primer', pair=('tail binding window', 'poly(dT)'))
    primed = graph.product('primed_rna', 'Representative poly(A)-primed RNA with '
                           'a local 24-base binding window', K.MOLECULAR, state=annealed)
    graph.react('prime', 'Anneal the capture primer to RNA', S.HYBRIDIZATION,
                ((prior, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed,))
    prior = primed
    for key, label, reagent, kind, scene in (
        ('first_strand', 'Reverse transcribe each well', 'Reverse-transcription reagents',
         K.MOLECULAR, None),
        ('second_strand', 'Produce double-stranded cDNA in each well',
         'Second-strand synthesis reagents', K.MOLECULAR, None),
        ('pool', 'Pool well products and separate the aqueous phase',
         'Other prepared wells from the same library', K.MOLECULAR, None),
        ('ivt', 'Linearly amplify pooled cDNA by transcription',
         'T7 transcription reagents', K.MOLECULAR, None),
        ('library_prep', 'Prepare sequencing library from amplified RNA',
         'TruSeq small RNA primers and downstream library reagents',
         K.MOLECULAR, None),
    ):
        stock = graph.input(key + '_stock', reagent, kind, state=scene)
        product = graph.product(key + '_product', label + ' product', K.MOLECULAR)
        stock_role = R.TEMPLATE if key == 'pool' else R.STRUCTURAL
        graph.react(key, label, S.MAGIC, ((prior, R.TEMPLATE), (stock, stock_role)),
                    (product,), reason='Source-qualified preparation; precise occupied '
                    'polymers, additional reagent allocation and carryover remain open.')
        prior = product
    library = graph.product('sequencing_library', 'Mouse intestinal CEL-Seq library', K.LIBRARY)
    graph.react('load', 'Sequence library on a reported Illumina instrument', S.GENERIC,
                ((prior, R.TEMPLATE),), (library,), changes_molecule=False)
    graph.sequence(library, SequencingPlan(limitation='ProximID reports HiSeq 2500 and '
                   'NextSeq 500 across libraries; this library’s assigned instrument, '
                   'cycles and primer binding sites remain open.'))
    graph.add_source_item(SourceItem(
        'pending_library_sources', 'Complete plate library chemistry and run assignment',
        'The Muraro reference uses Hashimshony CEL-Seq2 and TruSeq small RNA primers. '
        'Complete original dependencies and selected ProximID orders remain open.'))
    return graph


def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_proximid.html">Research notes</a></p>',
        info('Private intestinal 384-well preview. The cited Muraro method supplies '
             'the capture tail and barcode widths. Study-specific orders and read '
             'geometry are still open. The bone marrow tube route uses a separate reference.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'sequencing_library')),
        '</main>',
    ))


def selftest():
    from checks import Check
    check = Check()
    graph = protocol_graph()
    check('Reread plate route retains the source obligation', bool(graph.publication_problems()), True)
    check('Source first-strand primer precedes second-strand workup',
          graph.steps['second_strand'].inputs[0].material, 'first_strand_product')
    check.report()
