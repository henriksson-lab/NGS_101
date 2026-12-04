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
    copied = Segment('RNA-derived cDNA', 'XXXX', placeholder=True,
                     note='Representative region; length and sequence unassigned')
    first_parts = (*primer_scene.strands['capture primer'].segs, copied)
    first_view = Scene()
    first_view.strand('first-strand cDNA', first_parts)
    rt = graph.input('first_strand_stock', 'Reverse-transcription enzyme component',
                     K.CATALYST)
    first = graph.product('first_strand_product', 'Barcoded first-strand cDNA in the original well',
                          K.MOLECULAR, state=first_view)
    graph.react('first_strand', 'Reverse transcribe each well', S.REVERSE_TRANSCRIPTION,
                ((primed, R.TEMPLATE), (primer, R.STRUCTURAL), (rt, R.CATALYST)),
                (first,))
    duplex_parts = (Segment('T7 and sequencing handles', 'XXXX', placeholder=True,
                            note='Representative paired region; complete orders unassigned'),
                    *first_parts[1:])
    duplex = Scene.duplex(duplex_parts, label='Representative barcoded double-stranded cDNA')
    second_stock = graph.input('second_strand_stock', 'Second-strand synthesis enzyme component',
                               K.CATALYST)
    second = graph.product('second_strand_product', 'Double-stranded cDNA per well',
                           K.MOLECULAR, state=duplex)
    graph.react('second_strand', 'Produce double-stranded cDNA in each well', S.EXTENSION,
                ((first, R.TEMPLATE), (second_stock, R.CATALYST)), (second,))
    other_wells = graph.input('pool_stock', 'Other prepared wells from the same plate',
                              K.MOLECULAR)
    pooled = graph.product('pool_product', 'Pooled well products under oil', K.MOLECULAR,
                           state=duplex)
    graph.react('pool', 'Pool well products from the plate', S.POOL,
                ((second, R.TEMPLATE), (other_wells, R.TEMPLATE)), (pooled,),
                changes_molecule=False)
    aqueous = graph.product('aqueous_pool', 'Pooled aqueous cDNA fraction', K.MOLECULAR,
                            state=duplex)
    oil = graph.product('oil_fraction', 'Separated oil phase', K.WASTE)
    graph.react('separate_oil', 'Separate the aqueous phase from the oil', S.CLEANUP,
                ((pooled, R.TEMPLATE),), (aqueous, oil), changes_molecule=False)
    graph.discard(oil, 'Separated from the retained aqueous fraction.')
    t7 = graph.input('ivt_stock', 'T7 RNA polymerase component', K.CATALYST)
    amplified = graph.product('ivt_product', 'Amplified RNA from the pooled cDNA',
                              K.MOLECULAR)
    graph.react('ivt', 'Linearly amplify pooled cDNA by transcription', S.TRANSCRIPTION,
                ((aqueous, R.TEMPLATE), (t7, R.CATALYST)), (amplified,))
    stock = graph.input('library_prep_stock', 'TruSeq small RNA primers and downstream library reagents',
                        K.MOLECULAR)
    prior = graph.product('library_prep_product', 'Library prepared from amplified RNA',
                          K.MOLECULAR)
    graph.react('library_prep', 'Prepare sequencing library from amplified RNA', S.MAGIC,
                ((amplified, R.TEMPLATE), (stock, R.STRUCTURAL)), (prior,),
                reason='The plate method delegates downstream library construction. Study-specific '
                       'reagent orders and occupied library junctions remain open.')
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
