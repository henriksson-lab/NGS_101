"""ProximID intestinal 384-well plate route (Muraro SORT-seq / CEL-Seq2 library)."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from dataclasses import replace

import illumina as il
import seqprimers as sp
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceCoverage, SourceItem, StepKind as S, Terminal,
)

PAGE_FILE = 'proximid.html'
TITLE = 'ProximID mouse intestinal crypt plate route'
PAPER = 'https://doi.org/10.1038/s41592-018-0009-z'
PAPER_PDF = 'https://www.hubrecht.eu/app/uploads/2017/11/NATURE_METHODS2018.pdf'
DELEGATE = 'https://doi.org/10.1016/j.cels.2016.09.002'
CELSEQ2 = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/#MOESM4'
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89379'

# Muraro et al. STAR Methods p. e2: 24-base poly(T), 4-base UMI, 8-base cell barcode,
# the 5' Illumina TruSeq small RNA adapter and a T7 promoter.  GSE89379 processing
# records put the 8-base barcode first in Read 1, followed by the 4-base UMI.
BARCODE_NT, UMI_NT, POLYT_NT = 8, 4, 24
# Canonical T7 promoter through the transcribed GGG, as printed in the CEL-Seq2 RT
# primers (Hashimshony Additional file 4, lines 51-146).
T7_PROMOTER = 'TAATACGACTCACTATAGGG'
# The 3' 20 bases of TruSeq Small RNA RA5. They are common to the full adapter and to
# the shortened CEL-Seq2 primer form, so they are drawn as the shared interval.
RA5_SHARED = il.TRUSEQ_SMALL_RNA_RA5[-20:]
RA5_OPTIONAL = il.TRUSEQ_SMALL_RNA_RA5[:-20]          # GTTCAG, present only in the full form
RANDOMHEX_TAIL = 'GCCTTGGCACCCGAGAATTCCA'  # Hashimshony Additional file 4, Reagents

TRUSEQ_REFERENCE = ('https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/'
                    'illumina-adapter-sequences_1000000002694-00.pdf#page=18')
VENDOR = 'Illumina Adapter Sequences #1000000002694 v00 p. 18 (TruSeq Small RNA) and v22 (Small RNA Sequencing Primer)'
RP1 = 'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA'
RPI_ARM = 'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
RPI_INDEX_NT = 6
RPIX = il.P7 + 'N' * RPI_INDEX_NT + RPI_ARM
SMALL_RNA_READ1 = 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC'
if not RP1.startswith(il.P5) or not RPI_ARM.endswith(RANDOMHEX_TAIL[1:]):
    raise ValueError('TruSeq Small RNA primers no longer match the CEL-Seq2 handles')

WELL = feature('proximid.well', 'cell_barcode', 'whitelist',
               whitelist='GSE89379 cel-seq_barcodes.csv (96 barcodes)',
               note='Plate-well identifier; the member for a given well is not drawn.')
UMI = feature('proximid.umi', 'umi', 'random')
INDEX = feature('proximid.i7', 'sample_index', 'unknown',
                note='Six-base RPIX index; the member used for each plate is unassigned.')


def identifier_segments(suffix=''):
    return [Segment('well barcode' + suffix, 'N' * BARCODE_NT, 'cbc', placeholder=True, feature=WELL),
            Segment('UMI' + suffix, 'N' * UMI_NT, 'umi', placeholder=True, feature=UMI)]


def capture_segments():
    """Capture primer, 5'->3'. Handle bases are INFERRED from the CEL-Seq2 primer family."""
    return [
        Segment('unassigned 5′ leader', 'XXXX', placeholder=True,
                note='Bases upstream of the T7 promoter are not printed for this plate primer.'),
        Segment('T7 promoter', T7_PROMOTER, 't7', inferred=True),
        Segment('possible RA5 5′ bases', 'XXX', placeholder=True, inferred=True,
                note='The full RA5 adds GTTCAG here; the CEL-Seq2 form omits it.'),
        Segment('small-RNA RA5 3′ interval', RA5_SHARED, 'r1', inferred=True),
        *identifier_segments(),
        Segment('poly(dT)', 'T' * POLYT_NT),
    ]


def arna_segments():
    """Released antisense RNA, 5'->3', from the transcribed GGG onward."""
    to_rna = str.maketrans('T', 'U')
    return [
        Segment('transcribed GGG', 'GGG', 't7', inferred=True),
        Segment('possible RA5 5′ bases', 'XXX', placeholder=True, inferred=True),
        Segment('small-RNA RA5 3′ interval', RA5_SHARED.translate(to_rna), 'r1', inferred=True),
        *identifier_segments(),
        Segment('copied poly(U)', 'U' * POLYT_NT, inferred=True),
        Segment('antisense RNA insert', 'XXXXXXXX', placeholder=True,
                note='Representative transcript-derived interval; sequence and length unassigned.'),
    ]


def library_cdna():
    """Random-primed library cDNA, 5'->3', complementary to a barcode-bearing aRNA fragment."""
    copied = [replace(part, top=part.top.replace('U', 'T')) for part in arna_segments()]
    copied = [part for part in copied if part.name not in {'transcribed GGG', 'possible RA5 5′ bases'}]
    return Construct([
        Segment('randomhexRT tail', RANDOMHEX_TAIL, inferred=True),
        Segment('random priming site', 'NNNNNN', placeholder=True),
        *[replace(part, top=part.top.upper(), inferred=True) if part.placeholder
          else replace(part, inferred=True) for part in complement_segments(copied)],
        Segment('possible RA5 5′ complement and CCC', 'XXXXXX', placeholder=True, inferred=True,
                note='Complement of the transcribed GGG and any full-RA5 bases.'),
    ], name='Random-primed library cDNA')


def final_library():
    """RP1/RPIX product. RP1 restores the full RA5 whichever primer form was used."""
    return Construct([
        Segment('Illumina P5', il.P5, 'p5', inferred=True),
        Segment('small-RNA RA5', il.TRUSEQ_SMALL_RNA_RA5, 'r1', inferred=True),
        *identifier_segments(),
        Segment('poly(T)', 'T' * POLYT_NT),
        Segment('transcript-derived insert', 'XXXXXXXX', placeholder=True),
        Segment('random priming site', 'NNNNNN', placeholder=True),
        Segment('RPI arm reverse complement', revcomp(RPI_ARM), 'r2', inferred=True),
        Segment('RPIX index reverse complement', 'N' * RPI_INDEX_NT, 'cbc', placeholder=True,
                feature=INDEX),
        Segment('P7 reverse complement', il.P7_RC, 'p7', inferred=True),
    ], name='ProximID intestinal plate library (TruSeq Small RNA ends inferred)')


FINAL_LIBRARY = final_library()


def single_strand(construct, label=None):
    view = Scene()
    view.strand('copy', list(construct), label=label or construct.name)
    return view


def sequencing_primers():
    return (
        sp.custom('Read 1', 'Illumina Small RNA Sequencing Primer (compatible)', SMALL_RNA_READ1,
                  VENDOR, 'Its 3′ end matches the RA5 restored by RP1. GSE89379 places the well '
                  'barcode in the first eight Read 1 cycles, followed by the UMI.'),
        sp.custom('Index 1 (i7)', 'Candidate index primer (RPI arm complement)', revcomp(RPI_ARM),
                  VENDOR, 'Would read the RPIX index; an index read is not reported.'),
        sp.custom('Read 2', 'Candidate Read 2 primer (RPI arm)', RPI_ARM, VENDOR,
                  'Reads from the random-primed end into the transcript.'),
    )


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=f'{PAPER} Methods p. 8, plate route; '
                          f'{DELEGATE} STAR Methods p. e2; {CELSEQ2}',
                          representation='published_instance')
    prior = graph.input('plate', 'Source picked intestinal doublet or triplet under '
                        'mineral oil in its 384-well plate. ERCC spike-in, IGEPAL, '
                        'RNase inhibitor and dNTPs are already present.',
                        K.BIOLOGICAL, primary=True)
    primer_view = Scene()
    primer_view.strand('capture primer', capture_segments(),
                       label='INFERRED — well-barcoded T7 capture primer')
    primer = graph.input('capture_primer', 'Well-barcoded T7 capture primer',
                         K.OLIGO, state=primer_view, inferred=True)
    annealed = Scene()
    annealed.strand('capture primer', capture_segments())
    annealed.anneal('mRNA', [Segment('poly(A) tail', 'A' * POLYT_NT),
                             Segment('mRNA body', 'XXXXXXXX', placeholder=True)],
                    'capture primer', pair=('poly(A) tail', 'poly(dT)'),
                    unpaired=('mRNA body',), label='mRNA 3′ end')
    primed = graph.product('primed_rna', 'Poly(A) RNA with the annealed capture primer',
                           K.MOLECULAR, state=annealed, inferred=True)
    graph.react('prime', 'Anneal the capture primer to the mRNA poly(A) tail', S.HYBRIDIZATION,
                ((prior, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed,))
    first_parts = (*capture_segments(), Segment('copied mRNA (cDNA)', 'XXXXXXXX', placeholder=True,
                                                note='Representative region; length and sequence unassigned'))
    first_view = Scene()
    first_view.strand('first-strand cDNA', first_parts)
    rt = graph.input('first_strand_stock', 'Reverse-transcription enzyme component', K.CATALYST)
    first = graph.product('first_strand_product', 'Barcoded first-strand cDNA in the original well',
                          K.MOLECULAR, state=first_view, inferred=True)
    graph.react('first_strand', 'Reverse transcribe each well', S.REVERSE_TRANSCRIPTION,
                ((primed, R.TEMPLATE), (primer, R.STRUCTURAL), (rt, R.CATALYST)), (first,))
    duplex = Scene.duplex(first_parts, label='Barcoded double-stranded cDNA with a duplex T7 promoter')
    second_stock = graph.input('second_strand_stock', 'Second-strand synthesis enzyme component',
                               K.CATALYST)
    second = graph.product('second_strand_product', 'Double-stranded cDNA per well',
                           K.MOLECULAR, state=duplex, inferred=True)
    graph.react('second_strand', 'Produce double-stranded cDNA in each well', S.EXTENSION,
                ((first, R.TEMPLATE), (second_stock, R.CATALYST)), (second,))
    plate_source = 'ProximID Methods, CEL-Seq library preparation; cited Muraro et al. STAR Methods p. e2'
    other_wells = graph.input('pool_stock', 'Double-stranded cDNA in independently processed wells under oil',
                              K.MOLECULAR, source=plate_source)
    pooled = graph.product('pool_product', 'Pooled well products under oil', K.MOLECULAR,
                           state=duplex, inferred=True)
    graph.react('pool', 'Pool well products from the plate', S.POOL,
                ((second, R.TEMPLATE), (other_wells, R.TEMPLATE)), (pooled,),
                changes_molecule=False, source=plate_source)
    aqueous = graph.product('aqueous_pool', 'Pooled aqueous cDNA fraction', K.MOLECULAR,
                            state=duplex, inferred=True)
    oil = graph.product('oil_fraction', 'Separated oil phase', K.WASTE)
    graph.react('separate_oil', 'Separate the aqueous phase from the oil', S.CLEANUP,
                ((pooled, R.TEMPLATE),), (aqueous, oil), changes_molecule=False, source=plate_source)
    graph.discard(oil, 'Separated from the retained aqueous fraction.')
    t7 = graph.input('ivt_stock', 'T7 RNA polymerase component', K.CATALYST)
    rna = Scene()
    rna.strand('amplified antisense RNA', arna_segments(),
               label='Antisense RNA from the transcribed GGG')
    amplified = graph.product('ivt_product', 'Amplified RNA from the pooled cDNA',
                              K.MOLECULAR, state=rna, inferred=True)
    graph.react('ivt', 'Linearly amplify pooled cDNA by transcription', S.TRANSCRIPTION,
                ((aqueous, R.TEMPLATE), (t7, R.CATALYST)), (amplified,))
    delegate = 'Hashimshony et al., CEL-Seq2 Additional file 4, RNA fragmentation and library preparation'
    fragment_buffer = graph.input('fragmentation_buffer', 'CEL-Seq2 aRNA fragmentation conditions',
                                  K.CONDITION, source=delegate)
    retained_rna = Scene()
    retained_rna.strand('selected barcode-bearing RNA fragment', arna_segments())
    fragmented = graph.product('fragmented_rna', 'Fragmented amplified RNA',
                               K.MOLECULAR, state=retained_rna, inferred=True)
    graph.react('fragment_rna', 'INFERRED — fragment the amplified RNA', S.FRAGMENTATION,
                ((amplified, R.TEMPLATE), (fragment_buffer, R.CONDITION)), (fragmented,), source=delegate)
    beads = graph.input('rna_cleanup_beads', 'CEL-Seq2 RNAClean XP beads', K.SELECTION, source=delegate)
    recovered = graph.product('recovered_rna', 'Retained RNA for library RT', K.MOLECULAR,
                              state=retained_rna, inferred=True)
    excluded = graph.product('rna_cleanup_excluded', 'RNA cleanup supernatant and washes', K.WASTE)
    graph.react('clean_rna', 'INFERRED — recover fragmented RNA', S.CLEANUP,
                ((fragmented, R.TEMPLATE), (beads, R.SELECTION)), (recovered, excluded), source=delegate)
    graph.discard(excluded, 'Separated fractions from the delegate cleanup.')
    randomhex = (Segment('randomhexRT tail', RANDOMHEX_TAIL, inferred=True),
                 Segment('random priming site', 'NNNNNN', placeholder=True))
    hex_view = Scene()
    hex_view.strand('CEL-Seq2 randomhexRT oligo', randomhex)
    hex_primer = graph.input('library_rt_primer', 'CEL-Seq2 randomhexRT primer (adapter-tailed random hexamer)',
                             K.OLIGO, state=hex_view, inferred=True, source=delegate)
    library_rt = graph.input('library_rt_enzyme', 'CEL-Seq2 reverse transcriptase', K.CATALYST, source=delegate)
    native = library_cdna()
    cdna_view = Scene()
    cdna_view.strand('selected random-primed cDNA', list(native))
    cdna = graph.product('library_cdna', 'Random-primed library cDNA',
                         K.MOLECULAR, state=cdna_view, chemical_state=native, inferred=True)
    graph.react('library_rt', 'INFERRED — copy RNA using the adapter-tailed random primer',
                S.REVERSE_TRANSCRIPTION, ((recovered, R.TEMPLATE), (hex_primer, R.STRUCTURAL),
                                          (library_rt, R.CATALYST)), (cdna,), source=delegate)
    rp1_construct = Construct([Segment('RP1 P5 arm', il.P5, 'p5'),
                               Segment('RP1 RA5 arm', RP1[len(il.P5):], 'r1')], name='Illumina RP1')
    rpix_construct = Construct([Segment('RPIX P7 arm', il.P7, 'p7'),
                                Segment('RPIX index', 'N' * RPI_INDEX_NT, 'cbc', placeholder=True,
                                        feature=INDEX),
                                Segment('RPIX priming arm', RPI_ARM, 'r2')], name='Illumina RPIX')
    rp1 = graph.input('rp1', 'Illumina RP1 library PCR primer', K.OLIGO, inferred=True,
                      state=single_strand(rp1_construct), chemical_state=rp1_construct, source=VENDOR)
    rpix = graph.input('rpix', 'Illumina indexed RPIX library PCR primer', K.OLIGO, inferred=True,
                       state=single_strand(rpix_construct), chemical_state=rpix_construct, source=VENDOR)
    polymerase = graph.input('library_pcr_mix', 'CEL-Seq2 Phusion HF PCR master mix',
                             K.CATALYST, source=delegate)
    pcr_source = 'CEL-Seq2 Additional file 4, PCR amplification; Illumina TruSeq Small RNA primer orders'
    first_copy = PrimerExtension(native, rp1_construct, 15,
                                 statement='RP1 pairs with the copied shared RA5 interval at the cDNA 3′ end.')
    rp1_copy = first_copy.product('RP1-derived copy')
    second_copy = PrimerExtension(rp1_copy, rpix_construct, 21,
                                  statement='RPIX pairs with the copied randomhexRT tail.')
    rpix_copy = second_copy.product('RPIX copy carrying both primer arms')
    third_copy = PrimerExtension(rpix_copy, rp1_construct, len(RP1),
                                 statement='Full-length RP1 completes the opposite strand.')
    completed = third_copy.product('completed library strand')
    if not PrimerExtension.matches_reference(completed, FINAL_LIBRARY):
        raise ValueError('Staged RP1/RPIX copies disagree with the declared ProximID library')
    stages = (
        ('rp1_first', first_copy, rp1_copy, single_strand(rp1_copy, 'RP1-derived copy'),
         'RP1 copies the random-primed cDNA'),
        ('rpix_copy', second_copy, rpix_copy, single_strand(rpix_copy, 'RPIX copy'),
         'RPIX copies the RP1-derived strand'),
        ('rp1_complete', third_copy, completed, Scene.duplex(list(FINAL_LIBRARY),
                                                           label='Indexed library duplex'),
         'RP1 completes the indexed duplex'),
    )
    template = cdna
    reagents = (rp1, rpix, polymerase)
    for key, geometry, product, state, label in stages:
        copied = graph.product(key + '_product', product.name, K.MOLECULAR, state=state,
                               chemical_state=product, inferred=True)
        carried = tuple(graph.product(key + '_carried_' + name, material.label, material.kind,
                                      state=material.state, chemical_state=material.chemical_state,
                                      source=pcr_source)
                        for name, material in zip(('rp1', 'rpix', 'polymerase'), reagents))
        graph.react(key, 'INFERRED within PCR — ' + label, S.EXTENSION,
                    ((template, R.TEMPLATE), (reagents[0], R.STRUCTURAL), (reagents[1], R.STRUCTURAL),
                     (reagents[2], R.CATALYST)), (copied, *carried), geometry=geometry,
                    source=pcr_source, reason='Both primers and the polymerase are in the same PCR tube.')
        template, reagents = copied, carried
    pcr_product = graph.product('library_pcr_product', 'Indexed library PCR product', K.MOLECULAR,
                                state=template.state, chemical_state=FINAL_LIBRARY, inferred=True)
    graph.react('library_pcr', 'INFERRED — amplify and index the cDNA', S.PCR,
                ((template, R.TEMPLATE), (reagents[0], R.STRUCTURAL), (reagents[1], R.STRUCTURAL),
                 (reagents[2], R.CATALYST)), (pcr_product,), source=delegate,
                geometry=PCRGeometry.exact(
                    FINAL_LIBRARY, PCRPrimer('Illumina RP1', RP1, anneal_nt=len(RP1), inferred=True),
                    PCRPrimer('Illumina RPIX', RPIX, anneal_nt=21, inferred=True),
                    statement='Muraro names TruSeq Small RNA library primers; CEL-Seq2 names RP1 and RPIX. '
                              'Illumina prints both orders. The RPIX index member is unassigned.'))
    recovered = pcr_product
    for repeat in (1, 2):
        cleanup_stock = graph.input(f'library_cleanup_beads_{repeat}',
                                    f'CEL-Seq2 AMPure XP for cleanup {repeat}', K.SELECTION,
                                    source=delegate)
        eluate = graph.product(f'library_eluate_{repeat}', f'Indexed library eluate after cleanup {repeat}',
                               K.MOLECULAR, state=pcr_product.state, chemical_state=FINAL_LIBRARY,
                               inferred=True)
        cleanup_waste = graph.product(f'library_cleanup_excluded_{repeat}', 'Excluded cleanup fractions',
                                      K.WASTE)
        graph.react(f'library_cleanup_{repeat}', f'INFERRED — recover the library from AMPure cleanup {repeat}',
                    S.CLEANUP, ((recovered, R.TEMPLATE), (cleanup_stock, R.SELECTION)),
                    (eluate, cleanup_waste), source=delegate)
        graph.discard(cleanup_waste, 'Separated fractions from the delegate PCR cleanup.')
        recovered = eluate
    library = graph.product('sequencing_library', 'Mouse intestinal library retained for sequencing',
                            K.LIBRARY, state=pcr_product.state, chemical_state=FINAL_LIBRARY, inferred=True)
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
                              K.LIBRARY, state=library.state, chemical_state=FINAL_LIBRARY, inferred=True)
    graph.react('submit_library', 'Submit the retained library for sequencing',
                S.GENERIC, ((library, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, 'submit_library', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        library=FINAL_LIBRARY, primers=sequencing_primers(),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        read_uses={'Read 1': 'extract', 'Read 2': 'include', 'Index 1 (i7)': 'demultiplex'},
        unassigned_roles=('Index 1 (i7)',),
        limitation='GEO reports nominal paired-end 75 on NextSeq 500 for the intestinal plates; the '
                   'matched archive mates have variable lengths around 75 bases. The sequencing '
                   'primers are the compatible TruSeq Small RNA primers; an index read is not reported.',
    ))
    graph.declare_reviewed_scope(
        ('plate', 'capture_primer', 'prime', 'first_strand_stock', 'first_strand',
         'second_strand_stock', 'second_strand', 'pool_stock', 'pool', 'separate_oil',
         'ivt_stock', 'ivt'), plate_source)
    graph.declare_reviewed_scope(
        ('fragmentation_buffer', 'fragment_rna', 'rna_cleanup_beads', 'clean_rna',
         'library_rt_primer', 'library_rt_enzyme', 'library_rt', 'rp1', 'rpix',
         'library_pcr_mix', 'rp1_first', 'rpix_copy', 'rp1_complete',
         'library_pcr', 'library_cleanup_beads_1', 'library_cleanup_1',
         'library_cleanup_beads_2', 'library_cleanup_2', 'allocate_library_qc'), delegate)
    graph.add_source_item(SourceItem(
        'pending_library_sources', 'Complete plate library adapter and primer assignments',
        'The Muraro reference uses Hashimshony CEL-Seq2 and TruSeq small RNA primers. '
        'Historical kit applicability, occupied native contacts and acquired index remain open.'))
    graph.cover_source_item(SourceCoverage(
        'pending_library_sources', 'modelled', 'library_pcr',
        reason='Reviewed 2026-12-21 against the published ProximID PDF (Methods p. 8), Muraro STAR '
               'Methods p. e2, CEL-Seq2 Additional file 4 and GSE89379. RP1, RPIX and the Small RNA '
               'sequencing primer are standard TruSeq Small RNA chemistry, drawn as inferred from Illumina '
               'documents. The capture-primer T7 and RA5 handle is inferred from the CEL-Seq2 primer family; '
               'the barcode/UMI order follows GSE89379. RP1 restores the full RA5 either way. The index '
               'member and any index read stay unassigned.'))
    return graph


def render_page():
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    graph.require_publishable()
    start = graph.materials['primed_rna']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action in (
        ('first_strand_product', 'Copy the mRNA into well-barcoded cDNA'),
        ('second_strand_product', 'Make the cDNA double-stranded, completing the T7 promoter'),
        ('ivt_product', 'Transcribe the pooled cDNA into antisense RNA'),
        ('library_cdna', 'Copy a barcode-bearing RNA fragment with the tailed random primer'),
        ('rp1_first_product', 'RP1 copies the cDNA from its RA5 end'),
        ('rpix_copy_product', 'RPIX copies that strand and adds P7 and the index'),
        ('library_pcr_product', 'Amplify the indexed library'),
    ):
        material = graph.materials[key]
        retained.react(action, material.state.rows(), name=material.label)
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>ProximID picks interacting cells (doublets or triplets) from mildly dissociated tissue '
        'and sequences each structure in one plate well. In the intestinal plates the well '
        'primer gives every mRNA copy an eight-base well barcode and a four-base UMI. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the capture primer’s T7 promoter and RA5 interval follow the CEL-Seq2 primer '
             'family, because Muraro et al. list these parts without printing the plate primer. Whether '
             'the full RA5 (six more bases) is present is open; RP1 restores it in the library either way. '
             'RP1, RPIX and the sequencing primers are standard Illumina TruSeq Small RNA oligos. The '
             'index member is unassigned.'),
        '<h2>From the picked well to the indexed library</h2>',
        '<p>The well primer copies mRNA into barcoded cDNA. After pooling, T7 transcription '
        'copies the barcode and transcript into antisense RNA. A random-primed copy of a '
        'barcode-bearing fragment is amplified with RP1 and RPIX.</p>',
        workflow_panel(retained),
        '<details><summary>Plate pooling, RNA fragmentation, PCR and quality-control aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')),
        '</details>',
        SequencingReadout(
            'submitted_library',
            caption='INFERRED — intestinal plate library with TruSeq Small RNA ends',
            note='Read 1 starts with the eight-base well barcode, then the four-base UMI and poly(T). '
                 'A well can hold a picked doublet or triplet, so the barcode identifies the structure. '
                 'Read 2 identifies the expressed gene.',
            after_html=f'<p><a href="{GEO}">GSE89379</a> · '
                       f'<a href="{PAPER_PDF}">Published article</a> · '
                       f'<a href="{CELSEQ2}">CEL-Seq2 Additional file 4</a> · '
                       f'<a href="{TRUSEQ_REFERENCE}">Illumina TruSeq Small RNA oligos</a></p>'),
        '<p class="research-notes"><a href="01_proximid.html">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check
    check = Check()
    graph = protocol_graph()
    check('Plate route is publishable', graph.publication_problems(), [])
    check('Source first-strand primer precedes second-strand workup',
          graph.steps['second_strand'].inputs[0].material, 'first_strand_product')
    spans = sp.feature_spans(FINAL_LIBRARY, sequencing_primers()[:1], {'Read 1': 75})
    check('Read 1 reads the well barcode then the UMI (GSE89379)',
          [(s.feature.id, s.cycle_start, s.cycle_end) for s in spans],
          [('proximid.well', 1, 8), ('proximid.umi', 9, 12)])
    check.report()
