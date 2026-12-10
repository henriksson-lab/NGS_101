"""Private source-bounded workflow for endogenous human blood TCR molecules."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import MolecularState, Scene, Segment, Workflow, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (InputRole as R, MaterialKind as K, ProtocolGraph,
                            Disposition, SequencingPlan, SourceItem, StepKind as S, Terminal)
from seqprimers import ReadContent, read_spec_table

TITLE = 'pairSEQ — endogenous TCR sequencing from human blood'
PAGE_FILE = 'pairseq.html'
SOURCE = 'Howie et al. 2015, corrected Methods pp. 6–7, Amplification of cognate pairs'
VILO_REFERENCE = ('Invitrogen SuperScript VILO cDNA Synthesis Kit, part 100002609, '
                  '15 April 2008, Description and First-Strand cDNA Synthesis')
TARGETS = 'Supplementary Tables S1–S2 remain unread. The oligo orders and binding sites are unresolved.'
INDEXES = 'Supplementary Table S3 remains unread. The barcode identities and primer-end geometry are unresolved.'


def interval(label, segments, *, duplex=False):
    if duplex:
        return Scene.duplex(segments, label=label)
    view = Scene()
    view.strand('strand', segments, label=label)
    return view


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    receptor = Segment('Rearranged V(D)J region of one receptor chain', 'N' * 24, placeholder=True)
    constant = Segment('C-segment side of the same chain', 'N' * 8, placeholder=True)
    selected_chain = (receptor, constant)
    rna = graph.input('well_rna', 'Endogenous human blood RNA from one well', K.MOLECULAR,
                      primary=True, state=interval('Representative single-chain TCR RNA', selected_chain))
    primer_mix = graph.input('rt_primers', 'VILO Reaction Mix with random primers',
                             K.MOLECULAR, source=VILO_REFERENCE, inferred=True)
    rt = graph.input('rt', 'SuperScript Enzyme Mix containing SuperScript III and RNaseOUT',
                     K.CATALYST, source=VILO_REFERENCE, inferred=True)
    cdna = graph.product('cdna', 'First-strand TCR cDNA in the same well', K.MOLECULAR,
                         state=interval('Representative single-stranded TCR cDNA',
                                        (constant, receptor)))
    graph.react('reverse_transcribe', 'Reverse-transcribe the RNA independently in each well',
                S.REVERSE_TRANSCRIPTION,
                ((rna, R.TEMPLATE), (primer_mix, R.STRUCTURAL), (rt, R.CATALYST)), (cdna,),
                source=SOURCE)
    graph.declare_reviewed_scope(('rt_primers', 'rt'), VILO_REFERENCE)
    graph.declare_reviewed_scope(('reverse_transcribe', 'cdna'), SOURCE)
    forward = graph.input('target_forward', 'TCRA and TCRB V-specific forward primer pool', K.OLIGO)
    reverse = graph.input('target_reverse', 'One C-segment reverse primer per receptor chain', K.OLIGO)
    multiplex = graph.input('multiplex_mix', 'Qiagen Multiplex PCR Plus enzyme mix', K.CATALYST)
    product = graph.product('multiplex_product', 'Separate TCRA or TCRB amplicons in one well',
                            K.MOLECULAR, state=interval('Representative amplicon of one chain',
                                                       selected_chain, duplex=True))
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
        *selected_chain,
        Segment('Opposite 8-base well tag', 'N' * 8, placeholder=True,
                feature=feature('pairseq.well.opposite', 'sample_index', 'unknown')),
        Segment('Opposite Illumina adapter end', 'X' * 8, placeholder=True),
    ], label='Representative indexed duplex; code identities and occupied sites unassigned')
    indexed = graph.product('indexed_well', 'Adapter-bearing duplexes with an 8-base well tag at each end',
                            K.LIBRARY, state=well_state, inferred=True)
    graph.react('index_pcr', 'Add adapter and well-barcode sequences by second PCR', S.PCR,
                ((index_input, R.TEMPLATE), (left, R.STRUCTURAL), (right, R.STRUCTURAL)), (indexed,),
                geometry=PCRGeometry.unavailable(index_input.state, reason=INDEXES))
    plate_aliquot = graph.product('plate_aliquot', '5 µL contribution from the selected indexed well',
                                  K.LIBRARY, state=indexed.state)
    indexed_reserve = graph.product('indexed_reserve', 'Material outside the pooling aliquot',
                                    K.LIBRARY, state=indexed.state)
    graph.react('withdraw_pool_aliquot', 'Withdraw the reported 5 µL after the second PCR', S.SPLIT,
                ((indexed, R.TEMPLATE),), (plate_aliquot, indexed_reserve), source=SOURCE)
    graph.mark_terminal(Terminal(indexed_reserve.id, Disposition.UNRESOLVED,
                                 'The source does not assign remaining indexed-well material.'))
    others = graph.input('other_indexed_wells', 'Independently indexed 5 µL contributions from the other wells',
                         K.LIBRARY, primary=True)
    pool = graph.product('plate_pool', 'Pooled indexed libraries from the 96-well plate',
                         K.LIBRARY, state=plate_aliquot.state)
    graph.react('pool_wells', 'Combine reported aliquots across the plate', S.POOL,
                ((plate_aliquot, R.TEMPLATE), (others, R.TEMPLATE)), (pool,), source=SOURCE)
    qc = graph.product('caliper_aliquot', 'Analytical material from the indexed plate pool',
                       K.QC, state=pool.state, inferred=True)
    retained = graph.product('acquisition_stock', 'Plate pool material retained for sequencing',
                             K.LIBRARY, state=pool.state)
    graph.react('allocate_caliper', 'INFERRED — distinguish molarity measurement material and retained pool',
                S.SPLIT, ((pool, R.TEMPLATE),), (qc, retained), source=SOURCE)
    assay = graph.input('caliper_dna_1k', 'Caliper DNA 1K assay', K.CONDITION, source=SOURCE)
    result = graph.product('caliper_result', 'Analytical fraction measured for molarity',
                           K.QC, state=qc.state)
    graph.react('measure_caliper', 'Measure molarity of the indexed plate pool', S.GENERIC,
                ((qc, R.TEMPLATE), (assay, R.CONDITION)), (result,), changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(result.id, Disposition.QC, 'Measurement volume is unassigned.'))
    graph.declare_reviewed_scope(('withdraw_pool_aliquot', 'pool_wells', 'allocate_caliper',
                                  assay.id, 'measure_caliper'), SOURCE)
    sequencer = graph.input('sequencer', 'Illumina HiSeq 2500 or MiSeq, reported Rapid Run format',
                            K.CONDITION, source=SOURCE)
    submitted = graph.product('submitted_pool', 'Plate pool at sequencing submission',
                              K.LIBRARY, state=retained.state)
    graph.react('submit_pool', 'Submit the indexed plate pool for sequencing',
                S.GENERIC, ((retained, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
                changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope((sequencer.id, 'submit_pool', submitted.id), SOURCE)
    graph.declare_reviewed_scope((
        'well_rna', forward.id, reverse.id, multiplex.id, 'target_pcr',
        beads.id, 'spri_cleanup', 'allocate_index_pcr', left.id, right.id,
        'index_pcr', others.id,
    ), SOURCE)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=('Well barcode', 'Receptor insert'),
        read_lengths={'Well barcode': 15, 'Receptor insert': 150},
        read_uses={
            'Well barcode': 'Assign the receptor read to its original well.',
            'Receptor insert': 'Determine a TCRA or TCRB sequence. Infer pairing from shared wells.',
        },
        limitation='Reported cycle counts. The insert read is primed from the C segment in '
                   'one orientation. Physical landing and barcode-cycle positions remain open.'))
    graph.add_source_item(SourceItem('target_oligos', 'Supplementary Tables S1 and S2', TARGETS))
    graph.add_source_item(SourceItem('well_barcodes', 'Supplementary Table S3', INDEXES))
    graph.add_source_item(SourceItem(
        'vendor_versions', 'Historical extraction, cDNA and sequencing guides',
        'The VILO guide establishes the kit-family stock roles. The study does not '
        'identify its guide revision or random primer members. The historical '
        'QIAsymphony RNA and Illumina loading instructions remain unread.'))
    return graph


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['submitted_pool']
    start = graph.materials['well_rna']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('cdna', 'Copy receptor RNA independently in each well',
         'One represented cDNA carries one receptor chain. Both chain populations remain distinct.'),
        ('cleaned_product', 'Amplify and recover single-chain receptor fragments',
         'Multiplex primers select the receptor regions. The shown duplex keeps its C-segment side.'),
        ('indexed_well', 'Add the well tags and Illumina ends',
         'The second PCR incorporates an eight-base well tag at each end. Exact codes and bonds remain open.'),
        ('submitted_pool', 'Pool indexed molecules across wells',
         'Pooling keeps well identity on the individual molecules. Shared wells support computational chain pairing.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_pairseq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info('A 15-cycle barcode read locates the well. A 150-cycle read starts from '
             'the receptor constant-region side and covers the receptor sequence in one '
             'direction. Pairing is inferred from shared wells across the plate. The '
             'two receptor chains remain separate molecules.'),
        read_spec_table((
            ReadContent('Well barcode', str(plan.read_lengths['Well barcode']),
                        'Well identifier for one receptor molecule', plan.read_uses['Well barcode']),
            ReadContent('Receptor insert', str(plan.read_lengths['Receptor insert']),
                        'One unidirectionally read receptor chain from its C-segment side',
                        plan.read_uses['Receptor insert']),
        ), plan.limitation),
        '<h2>From the recovered RNA to the indexed well library</h2>',
        workflow_panel(retained),
        '<details><summary>Full per-well preparation and plate measurements</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_pool')),
        '</details>',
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
          (graph.steps['withdraw_pool_aliquot'].inputs[0].material,
           graph.steps['pool_wells'].inputs[0].material), ('indexed_well', 'plate_aliquot'))
    check('The selected rearranged and constant intervals persist through both PCRs',
          graph.materials['indexed_well'].state.strands['top'].segs[2:4],
          graph.materials['cleaned_product'].state.strands['top'].segs)
    check.report()
