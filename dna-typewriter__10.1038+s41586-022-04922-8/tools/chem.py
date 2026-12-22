"""DNA Typewriter bulk Illumina recovery of an edited 5xTAPE-1 recorder.

Published Methods (PMC9352581, "Genomic DNA amplicon sequencing") and Supplementary
Tables 4-5 own every printed base. The Table 4 "5xTAPE-1 Amplicon sequence" prints the
complete final library, so the index-PCR primers are derived from it (inferred).
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Segment, feature, oligo, revcomp
from page import head, info
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole as R, MaterialKind as K, MolecularRelation,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, StepKind as S, Terminal)

PAGE_FILE = 'chem.html'
NOTES = '01_typewriter.html'
TITLE = 'DNA Typewriter — bulk amplicon readout of an ordered prime-editing recorder'
SOURCE = ('Choi et al., Nature 607:128–134 (2022), DOI 10.1038/s41586-022-04922-8; published Methods '
          '(PMC9352581, “Genomic DNA amplicon sequencing”) and Supplementary Tables 4–5 (MOESM4); '
          'cell lysis delegated to Anzalone et al., Nature 576:149 (2019), Methods (PMC6907074).')
LYSIS_SOURCE = ('Anzalone et al. 2019 Methods, “General methods for mammalian cell culture”: 150 µl of '
                '10 mM Tris-HCl pH 7.5, 0.05% SDS, 25 µg/ml proteinase K; 37 °C 1–2 h, then 80 °C 30 min.')
TABLE4 = 'Supplementary Table 4, row “5xTAPE-1 Amplicon sequence”'

# Supplementary Table 5, verbatim (lower case in the source marks the locus arm of TAPE_amp_rev).
FWD = 'GCGTCAGATGTGTATAAGAGACAGGGCTTTATATATCTTGTGGAAAGGACGAAACACC'
REV = 'TTCAGACGTGTGCTCTTCCGATCTttgtctcaagatctagttacgccaagc'.upper()
FWD_HANDLE = FWD[:24]                     # Nextera Read 1 3' portion, as printed
REV_HANDLE = REV[:24]                     # TruSeq Read 2 3' portion, as printed
FWD_ARM, REV_ARM = FWD[24:], REV[24:]
if not (nx.READ1_PRIMER.endswith(FWD_HANDLE) and il.TRUSEQ_READ2.endswith(REV_HANDLE)):
    raise AssertionError('printed primer handles must be the 3′ ends of the standard read primers')
# Supplementary Table 4: TAPE-1 monomer, key and the printed 5xTAPE-1 array.
KEY = 'GGA'
MONOMER = 'TGATGGTGAGCACG'
TAPE5 = KEY + MONOMER * 5 + MONOMER[:11]
DOWNSTREAM = 'GCTTTAAGGCCGGTCCTAGCAATTTTTTTAA' + revcomp(REV_ARM).upper()
# Published Results: a pegRNA inserts NN (2-bp symbol) plus the GGA key after the nick
# 17 bases into the active site, which activates the next monomer.
NICK = len(KEY) + 14
assert TAPE5[:NICK] == 'GGATGATGGTGAGCACG'

# Full printed library flanks; the indexes are printed as N10.
I5 = feature('typewriter.i5', 'sample_index', 'unknown', note='Printed as N10 in Table 4')
I7 = feature('typewriter.i7', 'sample_index', 'unknown', note='Printed as N10 in Table 4')
SYMBOL = feature('typewriter.symbol', 'lineage_barcode', 'unknown',
                 note='2-bp pegRNA-specific insertion; one of 16 NN symbols in the pegRNA pool')
I5_PRIMER = il.P5 + 'N' * 10 + nx.READ1_PRIMER          # inferred from Table 4
I7_PRIMER = il.P7 + 'N' * 10 + il.TRUSEQ_READ2          # inferred from Table 4


def locus(edited=True, *, flanks=True):
    """The integrated 5xTAPE-1 locus, top strand as printed in Table 4."""
    if edited:
        tape = (Segment('first TAPE-1 site to the nick', TAPE5[:NICK], 'insert'),
                Segment('inserted symbol', 'NN', 'cbc', placeholder=True, feature=SYMBOL),
                Segment('inserted key', KEY, 'insert'),
                Segment('next TAPE-1 monomers, site 2 now active', TAPE5[NICK:], 'insert'))
    else:
        tape = (Segment('unedited 5xTAPE-1 array', TAPE5, 'insert'),)
    core = (Segment('TAPE_amp_fwd locus arm', FWD_ARM),
            Segment('eight degenerate bases printed as N8', 'N' * 8, placeholder=True),
            *tape,
            Segment('TAPE_amp_rev locus arm, reverse complement', DOWNSTREAM))
    if not flanks:
        return core
    return (Segment('integrated construct upstream', 'X' * 6, placeholder=True), *core,
            Segment('integrated construct downstream', 'X' * 6, placeholder=True))


GENOMIC = Construct(locus(), name='Edited 5xTAPE-1 locus in genomic DNA (one representative edit)')
FIRST_PRODUCT = Construct((Segment('Nextera Read 1 handle from TAPE_amp_fwd', FWD_HANDLE, 'r1'),
                           *locus(flanks=False),
                           Segment('TruSeq Read 2 handle from TAPE_amp_rev, reverse complement',
                                   revcomp(REV_HANDLE), 'r2')),
                          name='First-PCR amplicon: both sequencing handles appended')
FINAL_LIBRARY = Construct((
    Segment('P5', il.P5, 'p5', inferred=True),
    Segment('i5 sample index', 'N' * 10, 'cbc', placeholder=True, feature=I5, inferred=True),
    Segment('rest of the Nextera Read 1 site', nx.READ1_PRIMER[:len(nx.READ1_PRIMER) - len(FWD_HANDLE)],
            'r1', inferred=True),
    Segment('Nextera Read 1 handle from TAPE_amp_fwd', FWD_HANDLE, 'r1'),
    *locus(flanks=False),
    Segment('TruSeq Read 2 handle from TAPE_amp_rev, reverse complement', revcomp(REV_HANDLE), 'r2'),
    Segment('rest of the TruSeq Read 2 site, reverse complement',
            revcomp(il.TRUSEQ_READ2[:len(il.TRUSEQ_READ2) - len(REV_HANDLE)]), 'r2', inferred=True),
    Segment('i7 sample index, reverse complement', 'N' * 10, 'cbc', placeholder=True, feature=I7,
            inferred=True),
    Segment('P7, reverse complement', il.P7_RC, 'p7', inferred=True),
), name='Dual-indexed 5xTAPE-1 library (Table 4 amplicon)')
_top = FINAL_LIBRARY.top()
_edit = _top.index('NN' + KEY + TAPE5[NICK:])
if _top[:_edit] + _top[_edit + 5:] != (
        il.P5 + 'N' * 10 + nx.READ1_PRIMER + FWD_ARM + 'N' * 8 + TAPE5 + DOWNSTREAM
        + revcomp(il.TRUSEQ_READ2) + 'N' * 10 + il.P7_RC):
    raise AssertionError('the drawn library must equal the Table 4 amplicon apart from the edit')

# Explicit families: the Nextera Read 2 primer's 3' mosaic end would also match the Read 1 side.
SEQ_PRIMERS = (sp.NEXTERA['R1'], sp.TRUSEQ['I1'], sp.NEXTERA['I2'], sp.TRUSEQ['R2'])
FINAL_CAPTION = ('Dual-indexed library of one edited 5xTAPE-1 locus. Supplementary Table 4 prints this '
                 'amplicon in full with N10 indexes; the drawn edit (NN symbol + GGA key at site 1) is '
                 'one representative outcome. INFERRED — the index-PCR primers and standard Illumina '
                 'sequencing primers are derived from that printed amplicon.')
LIMIT = ('Published Methods: NextSeq or MiSeq; Figure 1 experiments single-end from one direction, '
         'Figures 2–3 paired-end and merged with PEAR. Reads are demultiplexed with bcl2fastq, so both '
         'index reads are drawn as acquired. Read lengths are not reported. The sequencing primers are '
         'the standard Nextera Read 1 / TruSeq Read 2 primers that land on the printed handles (inferred).')


def oligos():
    return (oligo('TAPE_amp_fwd (Table 5)', [Segment('TAPE_amp_fwd', FWD)]),
            oligo('TAPE_amp_rev (Table 5; lower case in source = locus arm)', [Segment('TAPE_amp_rev', REV)]),
            oligo('INFERRED i5 index primer (from Table 4)', [Segment('i5 primer', I5_PRIMER, inferred=True)]),
            oligo('INFERRED i7 index primer (from Table 4)', [Segment('i7 primer', I7_PRIMER, inferred=True)]))


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cells = g.input('recorded_cells', 'HEK293T cells carrying piggyBac 5xTAPE-1, after prime editing',
                    K.BIOLOGICAL, state=GENOMIC, primary=True)
    buffer = g.input('lysis_buffer', 'Tris-HCl / SDS lysis buffer', K.MOLECULAR, source=LYSIS_SOURCE)
    protease = g.input('proteinase_k', 'Proteinase K in the lysis buffer', K.CATALYST, source=LYSIS_SOURCE)
    lysis_heat = g.input('lysis_incubation', '37 °C 1–2 h, then 80 °C 30 min', K.CONDITION,
                         source=LYSIS_SOURCE)
    lysate = g.product('lysate', 'Crude lysate carrying the genomic TAPE locus', K.MOLECULAR, state=GENOMIC)
    g.react('lyse', 'Lyse cells and digest protein; heat-inactivate the protease', S.DEPROTEINIZATION,
            ((cells, R.TEMPLATE), (buffer, R.STRUCTURAL), (protease, R.CATALYST),
             (lysis_heat, R.CONDITION)), (lysate,), changes_molecule=False, source=LYSIS_SOURCE)
    used = g.product('lysate_aliquot', 'Lysate aliquot used as PCR template', K.MOLECULAR, state=GENOMIC)
    rest = g.product('lysate_remainder', 'Unused lysate', K.MOLECULAR, state=GENOMIC)
    g.react('take_aliquot', 'Take a lysate aliquot for the first PCR', S.SPLIT, ((lysate, R.TEMPLATE),),
            (used, rest), changes_molecule=False)
    g.mark_terminal(Terminal(rest.id, Disposition.STORED, 'Remainder of the lysate; not used in this library.'))

    fwd = g.input('tape_amp_fwd', 'TAPE_amp_fwd: Nextera Read 1 handle + locus arm', K.OLIGO,
                  state=Construct((Segment('Read 1 handle', FWD_HANDLE, 'r1'), Segment('locus arm', FWD_ARM))))
    rev = g.input('tape_amp_rev', 'TAPE_amp_rev: TruSeq Read 2 handle + locus arm', K.OLIGO,
                  state=Construct((Segment('Read 2 handle', REV_HANDLE, 'r2'), Segment('locus arm', REV_ARM))))
    kapa = g.input('kapa_robust', 'KAPA Robust polymerase', K.CATALYST)
    pcr1_program = g.input('pcr1_program', '25 µl; 0.04–0.4 µM primers; 95 °C 3 min; 25–28 × (95 °C 15 s, '
                           '65 °C 10 s, 72 °C 90 s); 72 °C 1 min', K.CONDITION)
    first = g.product('first_pcr', 'First-PCR amplicon with both sequencing handles', K.MOLECULAR,
                      state=FIRST_PRODUCT)
    g.react('target_pcr', 'Amplify the TAPE array and append both sequencing handles', S.PCR,
            ((used, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (kapa, R.CATALYST),
             (pcr1_program, R.CONDITION)), (first,),
            geometry=PCRGeometry.exact(GENOMIC, PCRPrimer('TAPE_amp_fwd', FWD, anneal_nt=len(FWD_ARM)),
                                       PCRPrimer('TAPE_amp_rev', REV, anneal_nt=len(REV_ARM)),
                                       statement='Table 5 primers on the Table 4 locus.'),
            relations=(MolecularRelation.PCR_PRODUCT,))
    gel_sample = g.product('tbe_gel_sample', 'Aliquot run on a 6% TBE gel', K.MOLECULAR, state=FIRST_PRODUCT)
    kept = g.product('first_pcr_rest', 'First-PCR product carried to bead purification', K.MOLECULAR,
                     state=FIRST_PRODUCT)
    g.react('sample_gel', 'Check the first-PCR product on a gel', S.SPLIT, ((first, R.TEMPLATE),),
            (gel_sample, kept), changes_molecule=False)
    gel = g.input('tbe_gel', '6% TBE gel', K.CONDITION)
    gel_result = g.product('tbe_gel_result', 'First-PCR product size on the gel', K.QC)
    g.react('run_gel', 'Assess first-PCR product size', S.GENERIC, ((gel_sample, R.TEMPLATE), (gel, R.CONDITION)),
            (gel_result,), changes_molecule=False)
    g.mark_terminal(Terminal(gel_result.id, Disposition.QC, 'Analytical gel result.'))
    beads1 = g.input('ampure_1x', '1.0× AMPure beads', K.SELECTION)
    clean1 = g.product('first_pcr_clean', 'Purified first-PCR amplicon', K.MOLECULAR, state=FIRST_PRODUCT)
    waste1 = g.product('first_pcr_waste', 'Unbound primers and reaction components', K.WASTE)
    g.react('cleanup_1', 'Bead-purify the first-PCR amplicon', S.CLEANUP,
            ((kept, R.TEMPLATE), (beads1, R.SELECTION)), (clean1, waste1), changes_molecule=False)
    g.discard(waste1, 'Bead supernatant and washes.')

    i5 = g.input('i5_primer', 'INFERRED i5 index primer: P5 + i5 + Nextera Read 1', K.OLIGO, inferred=True,
                 source=TABLE4,
                 state=Construct((Segment('P5', il.P5, 'p5', inferred=True),
                                  Segment('i5', 'N' * 10, 'cbc', placeholder=True, feature=I5, inferred=True),
                                  Segment('Nextera Read 1', nx.READ1_PRIMER, 'r1', inferred=True))))
    i7 = g.input('i7_primer', 'INFERRED i7 index primer: P7 + i7 + TruSeq Read 2', K.OLIGO, inferred=True,
                 source=TABLE4,
                 state=Construct((Segment('P7', il.P7, 'p7', inferred=True),
                                  Segment('i7', 'N' * 10, 'cbc', placeholder=True, feature=I7, inferred=True),
                                  Segment('TruSeq Read 2', il.TRUSEQ_READ2, 'r2', inferred=True))))
    pcr2_program = g.input('pcr2_program', 'First-PCR programme for 5–10 cycles', K.CONDITION)
    indexed = g.product('indexed_library', 'Dual-indexed library', K.MOLECULAR, state=FINAL_LIBRARY,
                        inferred=True)
    g.react('index_pcr', 'Add dual sample indexes and flow-cell arms', S.PCR,
            ((clean1, R.TEMPLATE), (i5, R.STRUCTURAL), (i7, R.STRUCTURAL), (kapa, R.CATALYST),
             (pcr2_program, R.CONDITION)), (indexed,),
            geometry=PCRGeometry.exact(FIRST_PRODUCT, PCRPrimer('i5 index primer', I5_PRIMER,
                                                                anneal_nt=len(FWD_HANDLE), inferred=True),
                                       PCRPrimer('i7 index primer', I7_PRIMER, anneal_nt=len(REV_HANDLE),
                                                 inferred=True),
                                       statement='INFERRED primers derived from the printed Table 4 amplicon; '
                                                 'their 3′ ends land on the printed handles.'),
            relations=(MolecularRelation.PCR_PRODUCT,))
    beads2 = g.input('ampure_2', 'AMPure beads (ratio not stated)', K.SELECTION)
    clean2 = g.product('library_clean', 'Purified dual-indexed library', K.LIBRARY, state=FINAL_LIBRARY,
                       inferred=True)
    waste2 = g.product('library_waste', 'Unbound primers and reaction components', K.WASTE)
    g.react('cleanup_2', 'Bead-purify the indexed library', S.CLEANUP,
            ((indexed, R.TEMPLATE), (beads2, R.SELECTION)), (clean2, waste2), changes_molecule=False)
    g.discard(waste2, 'Bead supernatant and washes.')
    qc = g.product('tapestation_sample', 'Aliquot for TapeStation', K.MOLECULAR, state=FINAL_LIBRARY,
                   inferred=True)
    library = g.product('library', 'Dual-indexed 5xTAPE-1 library for sequencing', K.LIBRARY,
                        state=FINAL_LIBRARY, inferred=True)
    g.react('sample_tapestation', 'Sample the library for size assessment', S.SPLIT, ((clean2, R.TEMPLATE),),
            (qc, library), changes_molecule=False)
    tape_station = g.input('tapestation', 'Agilent TapeStation', K.CONDITION)
    qc_result = g.product('tapestation_result', 'Library size profile', K.QC)
    g.react('run_tapestation', 'Assess library size', S.GENERIC, ((qc, R.TEMPLATE), (tape_station, R.CONDITION)),
            (qc_result,), changes_molecule=False)
    g.mark_terminal(Terminal(qc_result.id, Disposition.QC, 'Analytical TapeStation profile.'))
    g.sequence(library, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
                                       acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)', 'Read 2'),
                                       read_uses={'Read 1': 'include', 'Read 2': 'include',
                                                  'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'},
                                       limitation=LIMIT))

    g.annotate(SourceDiscrepancy(
        'target_pcr', 'Methods place the sequencing adaptors at the 3′ ends of the first-PCR primers',
        (SourceClaim('Published Methods, “Genomic DNA amplicon sequencing”',
                     'Primers included sequencing adaptors at their 3′ ends'),
         SourceClaim('Supplementary Table 5, TAPE_amp_fwd / TAPE_amp_rev',
                     'Nextera Read 1 and TruSeq Read 2 handles at the 5′ ends; locus arms at the 3′ ends')),
        'The schematic follows the printed primer orders, which also agree with the full Table 4 amplicon.',
        'A primer extends from its 3′ end, so it must end in the locus arm; the printed orders and the '
        'full Table 4 amplicon both carry the handles at the 5′ ends.',
        'The text most likely means the 5′ ends; the source prints no correction.',
    ))

    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    g.add_source_item(SourceItem('recorder_creation', 'Recorder construction and prime editing',
                                 'Methods: piggyBac 5xTAPE-1 integration, PE2/pegRNA transfection, epochs.'))
    g.cover_source_item(SourceCoverage('recorder_creation', 'excluded', reason=(
        'Editing happens in living cells before recovery; the page starts from edited cells and shows one '
        'representative NN+GGA insertion. Construct and pegRNA sequences are in the research notes.')))
    for item, title, text, reason in (
        ('bulk_umi_route', 'Bulk UMI route (three PCRs)',
         'Methods: single-primer 10-bp UMI linear amplification, 1.5× AMPure, locus PCR, index PCR.',
         'Separate variant of the bulk readout. The UMI forward primer is not printed in Table 5, so its '
         'library cannot be drawn; the route is described in the research notes.'),
        ('pacbio_route', 'Long-amplicon PacBio route (Extended Data Fig. 7)',
         'Methods: one-step PCR with PacBio sample-indexed TAPE_Long_amp primers, 0.6× AMPure, Sequel CCS.',
         'Separate long-array experiment; the PacBio-indexed primer orders and the facility SMRTbell '
         'preparation are not printed. Described in the research notes.'),
        ('single_cell_route', 'Single-cell lineage route (Fig. 4)',
         'Methods: 10x CG000205 Rev D to step 2.3; TargetBC-5xTAPE-1 recovered from both eluates.',
         'Separate lineage experiment on a different construct. Its Table 4 amplicon places a Nextera '
         'Read 1 sequence beside the cell barcode, which needs the 10x CG000205 Rev D guide (not on disk) '
         'to reconcile; it is described in the research notes.'),
    ):
        g.add_source_item(SourceItem(item, title, text))
        g.cover_source_item(SourceCoverage(item, 'excluded', reason=reason))
    return g


def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, render_annotations
    from protocol_graph import AnnotationSlot

    g = protocol_graph().require_publishable()
    return '\n'.join([
        head(TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{TITLE}</h1>', info(SOURCE),
        '<p>DNA Tape is a tandem array of truncated Cas9 target sites. Only the first site is active. '
        'Each prime-editing event inserts a 2-bp symbol plus a 3-bp key, and the key makes the next '
        'site active. The order of symbols along the array therefore records the order of editing '
        'events. Two PCRs copy the array from crude lysate into a dual-indexed Illumina library. '
        f'<a href="#sequencing-readout">Jump to the sequencing readout</a> · <a href="{NOTES}">Research notes</a></p>',
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>From edited cells to the indexed library</h2>',
        render_annotations(g, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(g, collapse_precursors=True, first_view=(
            ('lysate', 'recorded_cells'), ('first_pcr', 'lysate_aliquot'),
            ('first_pcr_clean', 'first_pcr_rest'), ('indexed_library', 'first_pcr_clean'),
            ('library_clean', 'indexed_library'))),
        SequencingReadout('library', caption=FINAL_CAPTION,
                          note='Read 1 starts in the TAPE_amp_fwd locus arm and reads the array, so the '
                               'symbols appear in editing order. Read 2 reads the array from the other end; '
                               'Figures 2–3 merge the two mates. The sample indexes identify the sample, '
                               'not the cell or the editing event.').render(g),
        '<details><summary>Primer orders</summary><seq>', *oligos(), '</seq></details>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ])


def selftest():
    import re
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    src = Source(sources_root() / HERE.parent.name / 's41586-022-04922-8_supp_41586_2022_4922_MOESM4_ESM.xlsx.txt',
                 'published Supplementary Tables 4–5')
    if have(c, src, label='Supplementary Tables 4–5'):
        text = re.sub(r'\s+', '', src.path.read_text()).upper()
        c('Table 5 TAPE_amp_fwd', FWD in text, True)
        c('Table 5 TAPE_amp_rev', REV in text, True)
        c('Table 4 5xTAPE-1 array', TAPE5 in text, True)
        amplicon = (il.P5 + 'N' * 10 + nx.READ1_PRIMER + FWD_ARM + 'N' * 8 + TAPE5 + DOWNSTREAM
                    + revcomp(il.TRUSEQ_READ2) + 'N' * 10 + il.P7_RC)
        c('Table 4 amplicon equals the unedited drawn library', amplicon in text, True)
    lysis = Source(sources_root() / HERE.parent.name / 'PMC6907074_PMC6907074.xml.txt',
                   'Anzalone et al. 2019 Methods')
    if have(c, lysis, label='delegated lysis method'):
        t = re.sub(r'\s+', ' ', lysis.path.read_text())
        c('Delegated lysis buffer', '10 mM Tris-HCl, pH 7.5; 0.05% SDS; 25 μg/mL Proteinase K' in t, True)
    c('Standard primers land on the printed handles', sp.verify(FINAL_LIBRARY, SEQ_PRIMERS), [])
    g = protocol_graph()
    c('Every source item accounted for', g.publication_problems(), [])
    c('Page carries the completeness marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()
