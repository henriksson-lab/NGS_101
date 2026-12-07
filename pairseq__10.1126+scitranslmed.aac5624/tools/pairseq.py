"""Private source-bounded workflow for endogenous human blood TCR molecules."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (InputRole as R, MaterialKind as K, ProtocolGraph,
                            Disposition, SequencingPlan, SourceItem, StepKind as S, Terminal)

TITLE = 'pairSEQ — endogenous TCR sequencing from human blood'
PAGE_FILE = 'pairseq.html'
SOURCE = 'Howie et al. 2015, corrected Methods pp. 6–7, Amplification of cognate pairs'
TARGETS = 'Supplementary Tables S1–S2 remain unread. The oligo orders and binding sites are unresolved.'
INDEXES = 'Supplementary Table S3 remains unread. The barcode identities and primer-end geometry are unresolved.'


def interval(label, *, duplex=False):
    segment = Segment('Representative rearranged TCR interval', 'N' * 24, placeholder=True)
    if duplex:
        return Scene.duplex([segment], label=label)
    view = Scene()
    view.strand('strand', [segment], label=label)
    return view


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input('well_rna', 'Endogenous human blood RNA from one well', K.MOLECULAR,
                      primary=True, state=interval('Representative TCR RNA'))
    primer_mix = graph.input('rt_primers', 'SuperScript VILO priming mixture', K.OLIGO)
    rt = graph.input('rt', 'SuperScript VILO reverse transcriptase contribution', K.CATALYST)
    cdna = graph.product('cdna', 'First-strand TCR cDNA in the same well', K.MOLECULAR,
                         state=interval('Representative single-stranded TCR cDNA'))
    graph.react('reverse_transcribe', 'Reverse-transcribe the RNA independently in each well',
                S.REVERSE_TRANSCRIPTION,
                ((rna, R.TEMPLATE), (primer_mix, R.STRUCTURAL), (rt, R.CATALYST)), (cdna,))
    forward = graph.input('target_forward', 'TCRA and TCRB V-specific forward primer pool', K.OLIGO)
    reverse = graph.input('target_reverse', 'One C-segment reverse primer per receptor chain', K.OLIGO)
    multiplex = graph.input('multiplex_mix', 'Qiagen Multiplex PCR Plus enzyme mix', K.CATALYST)
    product = graph.product('multiplex_product', 'Separate TCRA or TCRB amplicons in one well',
                            K.MOLECULAR, state=interval('Representative amplicon', duplex=True))
    graph.react('target_pcr', 'Amplify TCRA and TCRB cDNA by multiplex PCR', S.PCR,
                ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (multiplex, R.CATALYST)), (product,),
                geometry=PCRGeometry.unavailable(cdna.state, reason=TARGETS))
    beads = graph.input('spri', 'SPRIselect cleanup beads', K.SELECTION)
    cleaned = graph.product('cleaned_product', 'Purified amplicons from the same well',
                            K.MOLECULAR, state=product.state)
    removed = graph.product('cleanup_reject', 'Material excluded by SPRIselect cleanup', K.WASTE)
    graph.react('spri_cleanup', 'Purify first-PCR products before indexing', S.CLEANUP,
                ((product, R.TEMPLATE), (beads, R.SELECTION)), (cleaned, removed), changes_molecule=False)
    graph.discard(removed, 'Material outside the retained first-PCR product.')
    index_input = graph.product('index_input', 'Aliquot of purified amplicons from this well',
                                K.MOLECULAR, state=cleaned.state)
    reserve = graph.product('untransferred_amplicons', 'Untransferred first-PCR product',
                            K.MOLECULAR, state=cleaned.state)
    graph.react('allocate_index_pcr', 'Withdraw the aliquot for the second PCR', S.SPLIT,
                ((cleaned, R.TEMPLATE),), (index_input, reserve), changes_molecule=False,
                source=SOURCE)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 'The original Methods do not assign a downstream use.'))
    left = graph.input('index_forward', 'Forward well-indexed Illumina adapter primer', K.OLIGO)
    right = graph.input('index_reverse', 'Reverse well-indexed Illumina adapter primer', K.OLIGO)
    well_state = Scene.duplex([
        Segment('Illumina adapter end', 'X' * 8, placeholder=True),
        Segment('First 8-base well tag', 'N' * 8, placeholder=True,
                feature=feature('pairseq.well.first', 'sample_index', 'unknown')),
        Segment('Rearranged receptor insert', 'X' * 24, placeholder=True),
        Segment('Opposite 8-base well tag', 'N' * 8, placeholder=True,
                feature=feature('pairseq.well.opposite', 'sample_index', 'unknown')),
        Segment('Opposite Illumina adapter end', 'X' * 8, placeholder=True),
    ], label='Representative indexed duplex; code identities and occupied sites unassigned')
    indexed = graph.product('indexed_well', 'Adapter-bearing duplexes with an 8-base well tag at each end',
                            K.LIBRARY, state=well_state, inferred=True)
    graph.react('index_pcr', 'Add adapter and well-barcode sequences by second PCR', S.PCR,
                ((index_input, R.TEMPLATE), (left, R.STRUCTURAL), (right, R.STRUCTURAL)), (indexed,),
                geometry=PCRGeometry.unavailable(index_input.state, reason=INDEXES))
    others = graph.input('other_indexed_wells', 'Independently prepared and indexed libraries from other wells',
                         K.LIBRARY, primary=True)
    pool = graph.product('plate_pool', 'Pooled indexed libraries from the plate', K.LIBRARY)
    graph.react('pool_wells', 'Combine aliquots from the indexed wells', S.POOL,
                ((indexed, R.TEMPLATE), (others, R.TEMPLATE)), (pool,))
    sequencer = graph.input('sequencer', 'Illumina HiSeq 2500 or MiSeq, reported Rapid Run format',
                            K.CONDITION, source=SOURCE)
    submitted = graph.product('submitted_pool', 'Plate pool at sequencing submission',
                              K.LIBRARY, state=pool.state)
    graph.react('submit_pool', 'Submit the indexed plate pool for sequencing',
                S.GENERIC, ((pool, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
                changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope((sequencer.id, 'submit_pool', submitted.id), SOURCE)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=('Well barcode', 'Receptor insert'),
        read_lengths={'Well barcode': 15, 'Receptor insert': 150},
        limitation='Reported cycle counts. The insert read is primed from the C segment in '
                   'one orientation. Physical landing and barcode-cycle positions remain open.'))
    graph.add_source_item(SourceItem('target_oligos', 'Supplementary Tables S1 and S2', TARGETS))
    graph.add_source_item(SourceItem('well_barcodes', 'Supplementary Table S3', INDEXES))
    return graph


def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_pairseq.html">Research notes</a></p>',
        info('Private workflow. Unknown insert bases are schematic placeholders. '
             'Receptor pairing is computed from shared wells after sequencing.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_pool')),
        '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check('Second PCR consumes the aliquot from the purified product of this well',
          (graph.steps['allocate_index_pcr'].inputs[0].material,
           graph.steps['index_pcr'].inputs[0].material), ('cleaned_product', 'index_input'))
    check('Wells meet only after indexing',
          graph.steps['pool_wells'].inputs[0].material, 'indexed_well')
    check.report()
