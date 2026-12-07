"""Private source-qualified ProximID intestinal plate workflow."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind as S, Terminal,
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
    plate_source = 'ProximID Methods, CEL-Seq library preparation; cited Muraro et al. STAR Methods p. e2'
    other_wells = graph.input('pool_stock', 'Double-stranded cDNA in independently processed wells under oil',
                              K.MOLECULAR, source=plate_source)
    pooled = graph.product('pool_product', 'Pooled well products under oil', K.MOLECULAR,
                           state=duplex)
    graph.react('pool', 'Pool well products from the plate', S.POOL,
                ((second, R.TEMPLATE), (other_wells, R.TEMPLATE)), (pooled,),
                changes_molecule=False, source=plate_source)
    aqueous = graph.product('aqueous_pool', 'Pooled aqueous cDNA fraction', K.MOLECULAR,
                            state=duplex)
    oil = graph.product('oil_fraction', 'Separated oil phase', K.WASTE)
    graph.react('separate_oil', 'Separate the aqueous phase from the oil', S.CLEANUP,
                ((pooled, R.TEMPLATE),), (aqueous, oil), changes_molecule=False, source=plate_source)
    graph.discard(oil, 'Separated from the retained aqueous fraction.')
    t7 = graph.input('ivt_stock', 'T7 RNA polymerase component', K.CATALYST)
    amplified = graph.product('ivt_product', 'Amplified RNA from the pooled cDNA',
                              K.MOLECULAR)
    graph.react('ivt', 'Linearly amplify pooled cDNA by transcription', S.TRANSCRIPTION,
                ((aqueous, R.TEMPLATE), (t7, R.CATALYST)), (amplified,))
    delegate = 'Hashimshony et al., CEL-Seq2 Additional file 4, RNA fragmentation and library preparation'
    fragment_buffer = graph.input('fragmentation_buffer', 'CEL-Seq2 aRNA fragmentation conditions',
                                  K.CONDITION, source=delegate)
    fragmented = graph.product('fragmented_rna', 'Fragmented amplified RNA', K.MOLECULAR, inferred=True)
    graph.react('fragment_rna', 'INFERRED — fragment the amplified RNA', S.FRAGMENTATION,
                ((amplified, R.TEMPLATE), (fragment_buffer, R.CONDITION)), (fragmented,), source=delegate)
    beads = graph.input('rna_cleanup_beads', 'CEL-Seq2 RNAClean XP beads', K.SELECTION, source=delegate)
    recovered = graph.product('recovered_rna', 'Retained RNA for library RT', K.MOLECULAR, inferred=True)
    excluded = graph.product('rna_cleanup_excluded', 'RNA cleanup supernatant and washes', K.WASTE)
    graph.react('clean_rna', 'INFERRED — recover fragmented RNA', S.CLEANUP,
                ((fragmented, R.TEMPLATE), (beads, R.SELECTION)), (recovered, excluded), source=delegate)
    graph.discard(excluded, 'Separated fractions from the delegate cleanup.')
    primer = graph.input('library_rt_primer', 'CEL-Seq2 random hexamer with a sequencing adapter tail',
                         K.OLIGO, inferred=True, source=delegate)
    rt = graph.input('library_rt_enzyme', 'CEL-Seq2 reverse transcriptase', K.CATALYST, source=delegate)
    cdna = graph.product('library_cdna', 'Random-primed library cDNA', K.MOLECULAR, inferred=True)
    graph.react('library_rt', 'INFERRED — copy RNA using an adapter-tailed random primer',
                S.REVERSE_TRANSCRIPTION, ((recovered, R.TEMPLATE), (primer, R.STRUCTURAL),
                                          (rt, R.CATALYST)), (cdna,), source=delegate)
    rp1 = graph.input('rp1', 'TruSeq Small RNA RP1 primer family', K.OLIGO, inferred=True, source=delegate)
    rpix = graph.input('rpix', 'TruSeq Small RNA indexed RPIX primer family', K.OLIGO,
                       inferred=True, source=delegate)
    pcr_mix = graph.input('library_pcr_mix', 'CEL-Seq2 Phusion HF master mix',
                          K.MOLECULAR, source=delegate)
    polymerase = graph.product('library_pcr_polymerase', 'Phusion in that master mix', K.CATALYST)
    components = graph.product('library_pcr_mix_components', 'Other co-present master mix components',
                               K.MOLECULAR)
    graph.react('library_pcr_mix_inventory', 'Identify the co-present master mix contributions',
                S.GENERIC, ((pcr_mix,R.TEMPLATE),), (polymerase,components),
                source=delegate, changes_molecule=False)
    water = graph.input('library_pcr_water', 'Water added to the library PCR preparation',
                        K.CONDITION, source=delegate)
    pcr_product = graph.product('library_pcr_product', 'Indexed library PCR mixture', K.MOLECULAR, inferred=True)
    graph.react('library_pcr', 'INFERRED — amplify and index the cDNA', S.PCR,
                ((cdna, R.TEMPLATE), (rp1, R.STRUCTURAL), (rpix, R.STRUCTURAL),
                 (polymerase, R.CATALYST), (components,R.STRUCTURAL),
                 (water,R.CONDITION)), (pcr_product,), source=delegate,
                geometry=PCRGeometry.unavailable(None, reason='The delegate names the two primer families. '
                                                 'The study product and occupied contacts remain unresolved.'))
    recovered = pcr_product
    for repeat in (1, 2):
        cleanup_stock = graph.input(f'library_cleanup_beads_{repeat}',
                                    f'CEL-Seq2 AMPure XP for cleanup {repeat}', K.SELECTION,
                                    source=delegate)
        eluate = graph.product(f'library_eluate_{repeat}', f'Indexed library eluate after cleanup {repeat}',
                               K.MOLECULAR, inferred=True)
        cleanup_waste = graph.product(f'library_cleanup_excluded_{repeat}', 'Excluded cleanup fractions',
                                      K.WASTE)
        graph.react(f'library_cleanup_{repeat}', f'INFERRED — recover the library from AMPure cleanup {repeat}',
                    S.CLEANUP, ((recovered, R.TEMPLATE), (cleanup_stock, R.SELECTION)),
                    (eluate, cleanup_waste), source=delegate)
        graph.discard(cleanup_waste, 'Separated fractions from the delegate PCR cleanup.')
        recovered = eluate
    library = graph.product('sequencing_library', 'Mouse intestinal library retained for sequencing',
                            K.LIBRARY, inferred=True)
    qubit = graph.product('qubit_qc', 'Delegate Qubit quantification aliquot', K.QC)
    bioanalyzer = graph.product('bioanalyzer_qc', 'Delegate Bioanalyzer size-check aliquot', K.QC)
    graph.react('allocate_library_qc', 'INFERRED — reserve Qubit and Bioanalyzer aliquots',
                S.SPLIT, ((recovered, R.TEMPLATE),), (library, qubit, bioanalyzer),
                changes_molecule=False, source=delegate)
    graph.mark_terminal(Terminal(qubit.id, Disposition.QC, 'Delegate analytical concentration check.'))
    graph.mark_terminal(Terminal(bioanalyzer.id, Disposition.QC, 'Delegate analytical size check.'))
    run_source = 'Boisset et al. 2018, published Methods, single-cell RNA sequencing'
    platform = graph.input('illumina_platforms', 'Reported HiSeq 2500 and NextSeq 500 instruments',
                           K.CONDITION, source=run_source)
    submitted = graph.product('submitted_library', 'Intestinal plate library at sequencing submission',
                              K.LIBRARY, state=library.state)
    graph.react('submit_library', 'Submit the retained library for sequencing',
                S.GENERIC, ((library, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, 'submit_library', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(limitation='ProximID reports HiSeq 2500 and '
                   'NextSeq 500 across libraries; this library’s assigned instrument, '
                   'cycles and primer binding sites remain open.'))
    graph.add_source_item(SourceItem(
        'pending_library_sources', 'Complete plate library chemistry and run assignment',
        'The Muraro reference uses Hashimshony CEL-Seq2 and TruSeq small RNA primers. '
        'The CEL-Seq2 protocol supports this reference order. Historical kit originals and selected ProximID orders remain open.'))
    return graph


def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_proximid.html">Research notes</a></p>',
        info('Private intestinal 384-well preview. The cited Muraro method supplies '
             'the capture tail and barcode widths. Study-specific orders and read '
             'geometry are still open. The bone marrow tube route uses a separate reference.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')),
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
