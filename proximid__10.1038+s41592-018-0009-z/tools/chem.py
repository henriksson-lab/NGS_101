"""Private source-qualified ProximID intestinal plate workflow."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from dataclasses import replace

from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments, feature,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (
    AnnotationSlot, DetailView, Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind as S, Terminal,
)

PAGE_FILE = 'proximid.html'
TITLE = 'ProximID mouse intestinal crypt plate route'
PAPER = 'https://doi.org/10.1038/s41592-018-0009-z'
DELEGATE = 'https://doi.org/10.1016/j.cels.2016.09.002'
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89379'
RANDOMHEX_TAIL = 'GCCTTGGCACCCGAGAATTCCA'  # Hashimshony Additional file 4, Reagents

TRUSEQ_REFERENCE = ('https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/'
                    'illumina-adapter-sequences_1000000002694-00.pdf#page=18')
RP1_REFERENCE = 'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA'
RPI_PREFIX = 'CAAGCAGAAGACGGCATACGAGAT'
RPI_SPACER = 'GTGACTGGAGTT'
RPI_CONTACT = 'CCTTGGCACCCGAGAATTCCA'


def rpix_contact(cdna):
    tail = cdna.strands['selected random-primed cDNA'].segs[0].top
    if not tail.endswith(RPI_CONTACT):
        raise ValueError('The retained cDNA must contain the common RPIX footprint')
    contact = Scene()
    contact.strand('conditional daughter', [Segment('copied RT-primer interval', revcomp(RPI_CONTACT), inferred=True)],
                   label='INFERRED complement of the retained cDNA handle')
    contact.anneal('reference RPIX', [
        Segment('reference P7 interval', RPI_PREFIX, inferred=True),
        Segment('unassigned 6-base index', 'N' * 6, placeholder=True),
        Segment('reference spacer upstream of the match', RPI_SPACER, inferred=True),
        Segment('RPIX common 3′ contact', RPI_CONTACT, inferred=True),
    ], to='conditional daughter', pair=('RPIX common 3′ contact', 'copied RT-primer interval'),
       unpaired=('reference P7 interval', 'unassigned 6-base index', 'reference spacer upstream of the match'))
    return contact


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
    rna_parts = (
        Segment('Unassigned transcribed 5′ leader', 'XXXX', placeholder=True,
                note='Only the transcribed region is represented.'),
        *(replace(part, name='copied poly(U)' if part.name == 'poly(dT)' else part.name,
                   top=part.top.replace('T', 'U'), inferred=True)
          for part in duplex_parts[1:]),
    )
    rna = Scene()
    rna.strand('amplified antisense RNA', rna_parts)
    amplified = graph.product('ivt_product', 'Amplified RNA from the pooled cDNA',
                              K.MOLECULAR, state=rna, inferred=True)
    graph.react('ivt', 'Linearly amplify pooled cDNA by transcription', S.TRANSCRIPTION,
                ((aqueous, R.TEMPLATE), (t7, R.CATALYST)), (amplified,))
    delegate = 'Hashimshony et al., CEL-Seq2 Additional file 4, RNA fragmentation and library preparation'
    fragment_buffer = graph.input('fragmentation_buffer', 'CEL-Seq2 aRNA fragmentation conditions',
                                  K.CONDITION, source=delegate)
    retained_rna = Scene()
    retained_rna.strand('selected barcode-bearing RNA fragment', rna_parts)
    fragmented = graph.product('fragmented_rna', 'Fragmented amplified RNA',
                               K.MOLECULAR, state=retained_rna, inferred=True)
    graph.react('fragment_rna', 'INFERRED — fragment the amplified RNA', S.FRAGMENTATION,
                ((amplified, R.TEMPLATE), (fragment_buffer, R.CONDITION)), (fragmented,), source=delegate)
    beads = graph.input('rna_cleanup_beads', 'CEL-Seq2 RNAClean XP beads', K.SELECTION, source=delegate)
    recovered = graph.product('recovered_rna', 'Retained RNA for library RT', K.MOLECULAR, state=retained_rna, inferred=True)
    excluded = graph.product('rna_cleanup_excluded', 'RNA cleanup supernatant and washes', K.WASTE)
    graph.react('clean_rna', 'INFERRED — recover fragmented RNA', S.CLEANUP,
                ((fragmented, R.TEMPLATE), (beads, R.SELECTION)), (recovered, excluded), source=delegate)
    graph.discard(excluded, 'Separated fractions from the delegate cleanup.')
    randomhex = (Segment('RandomhexRT adapter tail', RANDOMHEX_TAIL, inferred=True),
                 Segment('RNA contact window', 'NNNNNN', placeholder=True))
    primer_view = Scene()
    primer_view.strand('CEL-Seq2 randomhexRT reference oligo', randomhex)
    primer = graph.input('library_rt_primer', 'CEL-Seq2 random hexamer with a sequencing adapter tail',
                         K.OLIGO, state=primer_view, inferred=True, source=delegate)
    rt = graph.input('library_rt_enzyme', 'CEL-Seq2 reverse transcriptase', K.CATALYST, source=delegate)
    copied_parts = (*rna_parts[:-1], replace(rna_parts[-1], name='Antisense RNA insert'))
    cdna_parts = (*randomhex, *(
        replace(part, top=part.top.upper()) if part.placeholder else part
        for part in complement_segments([
            replace(part, top=part.top.replace('U', 'T')) for part in copied_parts
        ])
    ))
    cdna_view = Scene()
    cdna_view.strand('selected random-primed cDNA', cdna_parts)
    cdna = graph.product('library_cdna', 'Random-primed library cDNA',
                         K.MOLECULAR, state=cdna_view, inferred=True)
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
    library_view = Scene.duplex((
        Segment('Unassigned amplified arm at the random-primer side', 'XXXX', placeholder=True),
        *cdna_parts[2:-1],
        Segment('Unassigned amplified arm at the well-barcode side', 'XXXX', placeholder=True),
    ), label='Representative indexed duplex retaining the well barcode')
    library_view.note('top', 'The copied barcode, UMI and transcript interval represent '
                      'one retained product. The amplified arms and exact junctions remain open.')
    pcr_product = graph.product('library_pcr_product', 'Indexed library PCR mixture',
                                K.MOLECULAR, state=library_view, inferred=True)
    graph.react('library_pcr', 'INFERRED — amplify and index the cDNA', S.PCR,
                ((cdna, R.TEMPLATE), (rp1, R.STRUCTURAL), (rpix, R.STRUCTURAL),
                 (polymerase, R.CATALYST), (components,R.STRUCTURAL),
                 (water,R.CONDITION)), (pcr_product,), source=delegate,
                geometry=PCRGeometry.unavailable(cdna_view, reason='The delegate names the two primer families. '
                                                 'The study product and occupied contacts remain unresolved.'))
    graph.annotate(DetailView(
        'library_pcr', 'INFERRED — common TruSeq RPIX interval on a conditional copied handle',
        'The vendor RPIX family can bind once the opposite daughter copies the known randomhexRT handle. '
        'Founding RP1 occupancy and native RPIX index assignment remain open.',
        state=rpix_contact(cdna_view),
    ))
    recovered = pcr_product
    for repeat in (1, 2):
        cleanup_stock = graph.input(f'library_cleanup_beads_{repeat}',
                                    f'CEL-Seq2 AMPure XP for cleanup {repeat}', K.SELECTION,
                                    source=delegate)
        eluate = graph.product(f'library_eluate_{repeat}', f'Indexed library eluate after cleanup {repeat}',
                               K.MOLECULAR, state=library_view, inferred=True)
        cleanup_waste = graph.product(f'library_cleanup_excluded_{repeat}', 'Excluded cleanup fractions',
                                      K.WASTE)
        graph.react(f'library_cleanup_{repeat}', f'INFERRED — recover the library from AMPure cleanup {repeat}',
                    S.CLEANUP, ((recovered, R.TEMPLATE), (cleanup_stock, R.SELECTION)),
                    (eluate, cleanup_waste), source=delegate)
        graph.discard(cleanup_waste, 'Separated fractions from the delegate PCR cleanup.')
        recovered = eluate
    library = graph.product('sequencing_library', 'Mouse intestinal library retained for sequencing',
                            K.LIBRARY, state=library_view, inferred=True)
    qubit = graph.product('qubit_qc', 'Delegate Qubit quantification aliquot', K.QC)
    bioanalyzer = graph.product('bioanalyzer_qc', 'Delegate Bioanalyzer size-check aliquot', K.QC)
    graph.react('allocate_library_qc', 'INFERRED — reserve Qubit and Bioanalyzer aliquots',
                S.SPLIT, ((recovered, R.TEMPLATE),), (library, qubit, bioanalyzer),
                changes_molecule=False, source=delegate)
    graph.mark_terminal(Terminal(qubit.id, Disposition.QC, 'Delegate analytical concentration check.'))
    graph.mark_terminal(Terminal(bioanalyzer.id, Disposition.QC, 'Delegate analytical size check.'))
    run_source = ('Boisset et al. Methods, with GSE89379 selected intestinal samples '
                  'GSM2772977–79 and matched runs SRR6007366–68')
    platform = graph.input('illumina_platforms', 'NextSeq 500 for the selected intestinal plates',
                           K.CONDITION, source=run_source)
    submitted = graph.product('submitted_library', 'Intestinal plate library at sequencing submission',
                              K.LIBRARY, state=library.state)
    graph.react('submit_library', 'Submit the retained library for sequencing',
                S.GENERIC, ((library, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, 'submit_library', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        read_uses={'Read 1': 'extract', 'Read 2': 'include'},
        limitation='GEO reports nominal paired-end 75 for the intestinal plates. The '
                   'matched archive mates have variable lengths around 75 bases. '
                   'Actual library primer contacts, UMI cycles and index acquisition remain open.',
    ))
    graph.declare_reviewed_scope(
        ('plate', 'capture_primer', 'prime', 'first_strand_stock', 'first_strand',
         'second_strand_stock', 'second_strand', 'pool_stock', 'pool', 'separate_oil',
         'ivt_stock', 'ivt'), plate_source)
    graph.declare_reviewed_scope(
        ('fragmentation_buffer', 'fragment_rna', 'rna_cleanup_beads', 'clean_rna',
         'library_rt_primer', 'library_rt_enzyme', 'library_rt', 'rp1', 'rpix',
         'library_pcr_mix', 'library_pcr_mix_inventory', 'library_pcr_water',
         'library_pcr', 'library_cleanup_beads_1', 'library_cleanup_1',
         'library_cleanup_beads_2', 'library_cleanup_2', 'allocate_library_qc'), delegate)
    graph.add_source_item(SourceItem(
        'pending_library_sources', 'Complete plate library adapter and primer assignments',
        'The Muraro reference uses Hashimshony CEL-Seq2 and TruSeq small RNA primers. '
        'Historical kit applicability, occupied native contacts and acquired index remain open.'))
    return graph


def render_page():
    from chemdraw import panel
    from seqprimers import read_spec, read_spec_table
    from protocol_views import render_annotations

    graph = protocol_graph()
    start = graph.materials['primed_rna']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action in (
        ('first_strand_product', 'Copy RNA into well-barcoded cDNA'),
        ('second_strand_product', 'Make the duplex for T7 transcription'),
        ('ivt_product', 'Transcribe the pooled cDNA into amplified RNA'),
        ('recovered_rna', 'Recover a fragment carrying the identifiers'),
        ('library_cdna', 'Copy the fragment with the adapter-tailed random primer'),
        ('library_pcr_product', 'Amplify the indexed cDNA library'),
    ):
        material = graph.materials[key]
        retained.react(action, material.state.rows(), name=material.label)
    reads = (
        read_spec('Read 1', 75, 'The first eight bases identify the picked well', 'extract'),
        read_spec('Read 2', 75, 'Transcript sequence aligned to genes', 'include'),
    )
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="#sequencing-readout">Sequencing readout</a> · '
        '<a href="01_proximid.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 starts with the eight-base well barcode. A well can contain a picked '
        'doublet or triplet. Read 2 identifies the expressed gene. The four-base molecular '
        'identifier is carried by the cDNA. Its exact sequenced position and any separate '
        'index acquisition remain open.</p>',
        panel(graph.materials['submitted_library'].state.rows(), cls='long',
              caption='INFERRED — retained barcode-bearing duplex for the native intestinal '
                      'plate. The library arms and primer contacts remain unassigned.'),
        read_spec_table(reads, 'GSE89379 reports nominal paired-end 75 on NextSeq 500. '
                        'The matched deposits contain variable-length mates near 75 bases.'),
        '<h2>From the picked well to the indexed cDNA</h2>',
        '<p>The well primer copies RNA into barcoded cDNA. After pooling, transcription '
        'copies the barcode and transcript into amplified RNA. Random-primed cDNA from '
        'a retained barcode-bearing fragment supplies the library PCR.</p>',
        workflow_panel(retained),
        '<details><summary>Plate pooling, RNA fragmentation and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_pcr_product')),
        '</details>',
        '<details><summary>Matched archives and the conditional RPIX contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        f'<p>The Illumina reference prints RP1 as <code>{RP1_REFERENCE}</code>. '
        f'The exact local RT leader and founding RP1 contact remain open. '
        f'<a href="{TRUSEQ_REFERENCE}">Illumina TruSeq Small RNA oligo specification</a></p>',
        f'<p><a href="{GEO}">GSE89379</a></p>',
        '</details>',
        '<details><summary>Library recovery and quality-control aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'submitted_library', stop_steps={'library_pcr'})),
        '</details></main>',
    ))


def selftest():
    from checks import Check
    check = Check()
    graph = protocol_graph()
    check('Reread plate route retains the source obligation', bool(graph.publication_problems()), True)
    check('Source first-strand primer precedes second-strand workup',
          graph.steps['second_strand'].inputs[0].material, 'first_strand_product')
    reference = rpix_contact(graph.materials['library_cdna'].state)
    check('The common RPIX 3′ interval matches the copied RT handle',
          reference.strands['conditional daughter'].segs[0].top, revcomp(RANDOMHEX_TAIL[1:]))
    check.report()
