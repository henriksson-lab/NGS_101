"""epicPCR dsrB–16S branch: emulsion fusion, nested blocking PCR and adapter PCR.

Sources: Spencer et al., ISME J (2016), published article PMC4737934 (Methods) and
Supplementary Information ismej2015124x1 (Supplementary Methods printed pp. 2–3,
Tables S2–S5, rendered p. 19 checked for the underlined Table S5 barcodes).
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, MolecularState, Row, Scene, Segment, feature, revcomp
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SequencingPlan, Terminal, Disposition, SourceItem, SourceCoverage,
                            AnnotationSlot, SourceDiscrepancy, SourceClaim)
from pcr import PCRGeometry, PCRPrimer
from page import head, info
import illumina as il
import seqprimers as sp

PAGE_FILE = 'chem.html'
_PE_F_REASON = ('Table S5 PE-PCR-F: the PDF text layer places the row label "PE-PCR-F" inside the '
                'wrapped sequence cell (…ACACGAC / PE-PCR-F / GCTCTTCCGATCT). The rendered page 19 '
                'was inspected and shows one continuous 58-base sequence; selftest() checks it.')
SOURCE_OLIGO_EXCEPTIONS = {'adapter_pcr_pe_f': _PE_F_REASON, 'adapter_others_pe_f': _PE_F_REASON}
SOURCE = ('Spencer et al., ISME J (2016) doi:10.1038/ismej.2015.124, PMC4737934 Methods; '
          'Supplementary Methods printed pp. 2–3 and Tables S2–S5')
TITLE = 'epicPCR — dsrB–16S fusion library'

# Table S2 (fusion), Table S4 (nested), Table S5 (Illumina adapter PCR), verbatim.
F1 = 'GTGTAGCAGTTACCGCA'
BRIDGE = 'GWATTACCGCGGCKGCTGTGCCTSAAYATGTGYGGYG'
R1_SITE = BRIDGE[18:]            # dsrB-specific 3′ part of the bridge
U519R = BRIDGE[:18]              # universal 519R 5′ part of the bridge
R2_1492 = 'GGTTACCTTGTTACGACTT'
NESTED_TAIL = 'ACACGACGCTCTTCCGATCT'
NESTED_F3_SITE = 'VAGVATSGCGATRTCGGA'
NESTED = NESTED_TAIL + 'YRYR' + NESTED_F3_SITE
E786R_TAIL = 'CGGCATTCCTGCTGAACCGCTCTTCCGATCT'
E786R_SITE = 'GGACTACHVGGGTWTCTAAT'
E786R = E786R_TAIL + E786R_SITE
BLOCK_R = 'TTTTTTTTTTGWATTACCGCGGCKGCTG'
BLOCK_F = 'TTTTTTTTTTCAGCMGCCGCGGTAATWC'
PE_PCR_F = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
BARCODES = {'PE-PCR-001': 'TCCGTGCGC', 'PE-PCR-002': 'TGTTTCCCA', 'PE-PCR-003': 'GGTAATGAA',
            'PE-PCR-004': 'GAAACTGGG', 'PE-PCR-005': 'ACGGGCTGA', 'PE-PCR-006': 'ATGAAGTAT',
            'PE-PCR-007': 'ACTTATTGT', 'PE-PCR-008': 'GGCGGGAAA', 'PE-PCR-009': 'ACACCTCGG',
            'PE-PCR-010': 'CTCATTGGG'}
PE_PCR_REVERSE = {name: il.P7 + code + il.PE_READ2_PRIMER for name, code in BARCODES.items()}
if PE_PCR_F != il.TRUSEQ_P5_FULL or not il.PE_READ2_PRIMER.endswith(E786R_TAIL) \
        or not il.TRUSEQ_READ1.endswith(NESTED_TAIL):
    raise ValueError('Table S5 adapters must extend the Table S4 nested tails')
# INFERRED: the source reports an 8-base index read but not its primer. For the
# PE PCR Primer 2.0 layout the index read must prime on the PE Read 2 site toward P7.
INDEX_READ_PRIMER = revcomp(il.PE_READ2_PRIMER)

SAMPLE = feature('epicpcr.sample_barcode', 'sample_index', 'whitelist',
                 whitelist='Table S5 PE-PCR-001 to PE-PCR-010 underlined 9-base barcodes',
                 note='Per-sample reverse-primer barcode; the sample-to-primer assignment is not reported.')


def _p(name, seq, kind='insert'):
    return Segment(name, seq, kind, placeholder=True)


def fused_strand():
    """dsrB–16S fusion strand from the dsrB-F1 end (insert bases unknown)."""
    return Construct((
        Segment('dsrB-F1 site', F1, 'r1'), _p('dsrB interval', 'N' * 12),
        _p('dsrB F3 site class', NESTED_F3_SITE),
        _p('dsrB interval to bridge', 'N' * 8),
        _p('dsrB-R1 site (copy)', revcomp_iupac(R1_SITE)),
        _p('519F junction (copy of 519R)', revcomp_iupac(U519R), 'r2'),
        _p('16S 519–786 interval', 'N' * 12),
        _p('E786 site (copy)', revcomp_iupac(E786R_SITE)),
        _p('16S 786–1492 interval', 'N' * 12),
        Segment('1492R site (copy)', revcomp(R2_1492), 'r2'),
    ), name='INFERRED dsrB–16S fusion strand')


def nested_amplicon():
    f = fused_strand().segments
    return Construct((
        Segment('i_dsrB-F3 adapter tail', NESTED_TAIL, 'r1'),
        _p('YRYR diversity bases', 'YRYR'), *f[2:8],
        Segment('i_E786R adapter tail (copy)', revcomp(E786R_TAIL), 'r2'),
    ), name='INFERRED nested dsrB–16S amplicon')


def reverse_primer():
    return Construct((Segment('P7', il.P7, 'p7'),
                      Segment('Sample barcode', 'N' * 9, 'cbc', placeholder=True, feature=SAMPLE),
                      Segment('PE Read 2 arm', il.PE_READ2_PRIMER, 'r2')),
                     name='Table S5 PE-PCR-XXX reverse primer family')


def final_library():
    n = nested_amplicon().segments
    return Construct((
        Segment('P5', il.P5, 'p5'), Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1[4:-20], 'r1'),
        *n, Segment('PE Read 2 arm remainder (copy)', revcomp(il.PE_READ2_PRIMER[:6]), 'r2'),
        Segment('Sample barcode (copy)', 'N' * 9, 'cbc', placeholder=True, feature=SAMPLE),
        Segment('P7 (copy)', revcomp(il.P7), 'p7'),
    ), name='INFERRED indexed epicPCR dsrB–16S library')


def revcomp_iupac(seq):
    from chemdraw import iupac_complement
    return iupac_complement(seq)[::-1]


def oligo(*parts, name):
    segs = []
    for label, seq in parts:
        fixed = set(seq) <= set('ACGT')
        segs.append(Segment(label, seq, placeholder=not fixed))
    return Construct(tuple(segs), name=name)


def blockers():
    sc = Scene()
    sc.strand('R', [Segment('poly(T)', 'TTTTTTTTTT'), _p('519R site', BLOCK_R[10:])],
              mod3='C3 spacer', label='U519R-block10 (3′ extension blocked)')
    sc.strand('F', [Segment('poly(T) ', 'TTTTTTTTTT'), _p('519F site', BLOCK_F[10:])],
              mod3='C3 spacer', label='U519F-block10 (3′ extension blocked)')
    return sc


def inventory(label, text):
    return MolecularState(label, (Row(chunks=[(text, None, False)]),))


def protocol_graph():
    FUSED, NESTED_STATE, LIB = fused_strand(), nested_amplicon(), final_library()
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')

    def cleanup(key, x, label, selection, state=None, kind=K.MOLECULAR):
        sel = g.input(key + '_selection', selection, K.SELECTION)
        kept = g.product(key + '_kept', label, kind, state=state if state is not None else x.state)
        waste = g.product(key + '_waste', 'Material separated at ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste))
        g.discard(waste, 'Physical separation only; recovery is not predicted.')
        return kept

    def split(key, x, label, one, rest, rest_fate=None):
        a = g.product(key + '_one', one, K.MOLECULAR, state=x.state)
        b = g.product(key + '_rest', rest, K.MOLECULAR, state=x.state)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (a, b))
        if rest_fate:
            g.mark_terminal(Terminal(b.id, Disposition.UNRESOLVED, rest_fate))
        return a, b

    def pcr(key, template, label, primers, cond, state, geometry, extra=(), kind=K.MOLECULAR):
        ins = [(template, R.TEMPLATE)]
        for pid, plabel, pstate in primers:
            ins.append((g.input(key + '_' + pid, plabel, K.OLIGO, state=pstate), R.STRUCTURAL))
        for item in extra:
            ins.append(item(key))
        ins.append((g.input(key + '_polymerase', 'Phusion Hot Start Flex polymerase', K.CATALYST), R.CATALYST))
        ins.append((g.input(key + '_conditions', cond, K.CONDITION), R.CONDITION))
        out = g.product(key + '_product', label, kind, state=state, inferred=True)
        g.react(key, label, S.PCR, tuple(ins), (out,), geometry=geometry(template.state))
        return out

    def pool(key, a, b, label, state):
        out = g.product(key + '_pooled', label, K.MOLECULAR, state=state, inferred=True)
        g.react(key, 'Pool the replicate reactions', S.POOL, ((a, R.TEMPLATE), (b, R.TEMPLATE)), (out,),
                changes_molecule=False)
        return out

    beads = g.input('beads', 'Lysed environmental cells in polyacrylamide beads', K.BIOLOGICAL,
                    primary=True, state=inventory('Polyacrylamide bead', 'Genomic DNA of one lysed cell retained in the bead'))
    oil = g.input('abil_oil', '900 µL ABIL EM 90 emulsion oil with four 2 mm glass beads; vortex 3000 rpm 1 min',
                  K.CONDITION)
    emulsion = g.product('emulsion', 'Beads in PCR-mix droplets', K.MOLECULAR, state=beads.state)
    g.react('emulsify', 'Disperse the beads into separate PCR droplets', S.GENERIC,
            ((beads, R.TEMPLATE), (oil, R.CONDITION)), (emulsion,), changes_molecule=False)
    tube, tubes = split('emulsion_aliquots', emulsion, 'Aliquot the emulsion into PCR tubes',
                        'One emulsion aliquot', 'Other emulsion aliquots of the same sample')

    fusion_primers = (
        ('f1', 'dsrB-F1 (1 µM)', oligo(('dsrB-F1', F1), name='dsrB-F1')),
        ('bridge', 'dsrB-R1_519R bridge primer (10 nM, limiting)',
         oligo(('519R 5′ base', 'G'), ('519R W', 'W'), ('519R core', 'ATTACCGCGGC'), ('519R K', 'K'), ('519R 3′ end', 'GCTG'),
               ('dsrB-R1 site', R1_SITE), name='dsrB-R1_519R')),
        ('r2', '1492R (1 µM)', oligo(('1492R', R2_1492), name='1492R')),
    )
    fusion_cond = ('1X Phusion HF buffer, 1 mM MgCl2, 250 µM each dNTP, 50 ng/µL BSA, 0.2% Tween 20, '
                   '0.16 U/µL polymerase; 94 °C 30 s; 33 cycles of 94 °C 5 s, 52 °C 30 s, 72 °C 30 s; 72 °C 5 min')
    fusion_geometry = lambda t: PCRGeometry.unavailable(
        Construct((_p('dsrB and 16S genomic templates', 'N' * 30),)),
        reason='The limiting bridge primer adds a 519R tail to the dsrB amplicon, which then primes '
               'on the 16S gene of the same cell; dsrB-F1 and 1492R amplify the fusion. The genomic '
               'templates are unknown, so the landing sites are shown only on the fused product.')
    fused = pcr('fusion', tube, 'INFERRED — fuse dsrB to the 16S gene of the same cell in each droplet',
                fusion_primers, fusion_cond, FUSED, fusion_geometry)
    fused_rest = pcr('fusion_others', tubes, 'Same fusion PCR in the other emulsion aliquots',
                     fusion_primers, fusion_cond, FUSED, fusion_geometry)
    fused = pool('fusion_pool', fused, fused_rest, 'Pooled fusion emulsion aliquots', FUSED)
    edta = g.input('fusion_edta', '1 mM EDTA', K.CONDITION)
    stopped = g.product('fusion_stopped', 'Pooled emulsion with EDTA', K.MOLECULAR, state=fused.state)
    g.react('stop_fusion', 'Stop the pooled fusion reaction', S.QUENCHING,
            ((fused, R.TEMPLATE), (edta, R.CONDITION)), (stopped,), changes_molecule=False)
    x = cleanup('ether', stopped, 'Break the emulsion and recover the aqueous phase',
                'Diethyl ether and ethyl acetate extractions; 100–150 µL lower phase kept')
    x = cleanup('fusion_ampure', x, 'Purify the fusion DNA', 'Modified AMPure XP, 0.9× beads')

    qpcr_in, nested_in = split('qpcr_split', x, 'Take fusion DNA for cycle selection',
                               'Fusion DNA for the qPCR cycle test', 'Fusion DNA for the nested reactions')
    nested_primers = (
        ('f3', 'i_dsrB-F3 nested primer (0.3 µM)',
         oligo(('Adapter tail', NESTED_TAIL), ('YRYR', 'YRYR'), ('dsrB F3 site', NESTED_F3_SITE), name='i_dsrB-F3')),
        ('e786r', 'i_E786R nested primer (0.3 µM)',
         oligo(('Adapter tail', E786R_TAIL), ('E786R site', E786R_SITE), name='i_E786R')),
    )

    def blocking(key):
        return (g.input(key + '_blockers', 'U519F-block10 and U519R-block10 (3.2 µM each, 3′ C3 spacer)',
                        K.OLIGO, state=blockers()), R.STRUCTURAL)

    nested_geometry = lambda t: PCRGeometry.unavailable(
        t, reason='i_dsrB-F3 and i_E786R carry degenerate 3′ sites that land on the unknown dsrB and '
                  '16S intervals of the fused strand. The C3-blocked 519 primers extend unfused '
                  'pieces with poly(A) so they cannot prime; competition is not simulated.')
    qpcr = pcr('qpcr', qpcr_in, 'Measure Ct to choose the nested cycle number',
               nested_primers, 'Nested reaction conditions plus 0.5X SYBR Green I; 40 cycles',
               NESTED_STATE, nested_geometry, (blocking,), kind=K.QC)
    g.mark_terminal(Terminal(qpcr.id, Disposition.QC, 'Analytical qPCR used only to choose the cycle number.'))
    nested_cond = ('25 µL each; 1X Phusion HF buffer, 200 µM each dNTP, 0.02 U/µL polymerase, 2–5 µL fusion '
                   'DNA; 98 °C 30 s; up to 40 cycles (reduced from the qPCR Ct) of 98 °C 5 s, 52 °C 30 s, '
                   '72 °C 30 s; 72 °C 5 min')
    rep, reps = split('nested_split', nested_in, 'Set up four replicate nested reactions',
                      'Template for one replicate', 'Templates for the other three replicates',)
    nested = pcr('nested', rep, 'INFERRED — nested PCR adds adapter tails across the fusion junction',
                 nested_primers, nested_cond, NESTED_STATE, nested_geometry, (blocking,))
    nested_rest = pcr('nested_others', reps, 'Same nested PCR in the other three replicates',
                      nested_primers, nested_cond, NESTED_STATE, nested_geometry, (blocking,))
    x = pool('nested_pool', nested, nested_rest, 'Pooled nested replicates', NESTED_STATE)
    x = cleanup('nested_ampure', x, 'Purify the nested amplicons', 'Modified AMPure XP, 0.9× beads')

    adapter_primers = (
        ('pe_f', 'PE-PCR-F (3.3 µM)', oligo(('P5', il.P5), ('TruSeq Read 1 arm', il.TRUSEQ_READ1[4:]), name='PE-PCR-F')),
        ('pe_r', 'PE-PCR-XXX barcoded reverse primer (3.3 µM; sample assignment not reported)', reverse_primer()),
    )
    adapter_cond = 'Standard Phusion Hot Start Flex reaction; 98 °C 30 s; 7 cycles of 98 °C 30 s, 83 °C 30 s, 72 °C 30 s'
    adapter_geometry = lambda t: PCRGeometry.exact(
        t, PCRPrimer('PE-PCR-F', PE_PCR_F, len(NESTED_TAIL)),
        PCRPrimer('PE-PCR-XXX', il.P7 + 'N' * 9 + il.PE_READ2_PRIMER, len(E786R_TAIL)),
        statement='PE-PCR-F primes on the i_dsrB-F3 tail and PE-PCR-XXX on the i_E786R tail, '
                  'adding P5 and the barcoded P7 end.')
    rep, reps = split('adapter_split', x, 'Set up four replicate adapter reactions',
                      'Template for one replicate', 'Templates for the other three replicates')
    lib = pcr('adapter_pcr', rep, 'Add P5, the sample barcode and P7', adapter_primers, adapter_cond,
              LIB, adapter_geometry)
    lib_rest = pcr('adapter_others', reps, 'Same adapter PCR in the other three replicates',
                   adapter_primers, adapter_cond, LIB, adapter_geometry)
    x = pool('adapter_pool', lib, lib_rest, 'Pooled adapter replicates', LIB)
    x = cleanup('adapter_ampure', x, 'Purify the indexed library', 'Modified AMPure XP, 0.9× beads')
    gel, x = split('gel_split', x, 'Take an aliquot for size confirmation',
                   'Aliquot for the 1% agarose E-Gel', 'Indexed library retained for pooling')
    gel_qc = g.product('gel_result', 'Confirmed amplicon size', K.QC)
    g.react('gel_check', 'Confirm the amplicon size on a 1% E-Gel', S.GENERIC, ((gel, R.TEMPLATE),),
            (gel_qc,), changes_molecule=False)
    g.mark_terminal(Terminal(gel_qc.id, Disposition.QC, 'Analytical gel check.'))
    others = g.input('other_samples', 'Other barcoded epicPCR sample libraries (equal stoichiometry)',
                     K.MOLECULAR)
    pooled = g.product('sample_pool', 'Equimolar pool of barcoded sample libraries', K.MOLECULAR,
                       state=LIB, inferred=True)
    g.react('sample_pool_step', 'Pool barcoded samples', S.POOL, ((x, R.TEMPLATE), (others, R.TEMPLATE)),
            (pooled,), changes_molecule=False)
    phix = g.input('phix', '20% PhiX spike-in for template diversity', K.MOLECULAR)
    loaded = g.product('library', 'epicPCR pool loaded on the MiSeq', K.LIBRARY, state=LIB,
                       inferred=True)
    g.react('load', 'Load the pool with PhiX on the MiSeq', S.GENERIC,
            ((pooled, R.TEMPLATE), (phix, R.SPIKE_IN)), (loaded,), changes_molecule=False)
    g.sequence(loaded, SequencingPlan(
        library=LIB,
        primers=(sp.TRUSEQ['R1'],
                 sp.custom('Index 1 (i7)', 'PE index read primer (inferred)', INDEX_READ_PRIMER,
                           SOURCE + '; primer not reported, inferred from the PE PCR Primer 2.0 layout'),
                 sp.custom('Read 2', 'PE Read 2 sequencing primer', il.PE_READ2_PRIMER,
                           'Illumina Adapter Sequences, Paired End (PE) DNA oligos',
                           min_anneal=len(il.PE_READ2_PRIMER))),
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_lengths={'Read 1': 250, 'Index 1 (i7)': 8, 'Read 2': 250},
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'demultiplex', 'Read 2': 'include'},
        limitation='Supplementary Methods p. 3 report MiSeq paired 250-base reads and an 8-base '
                   'sample barcode read with 20% PhiX. The Table S5 barcodes are 9 bases; the '
                   'index-read primer is not reported. Which barcode each sample used is not reported.'))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    g.add_source_item(SourceItem('unassembled_source', 'Full source primer-pool, intermediate and final-strand assembly',
                                 'Supplementary Methods pp. 2–3 and Tables S2–S5: emulsion aliquots, four nested and '
                                 'four adapter replicate reactions, qPCR cycle selection and the final library.'))
    g.annotate(SourceDiscrepancy(
        'adapter_pcr', 'Sample barcode length: 9 bases printed, 8-base index read reported',
        (SourceClaim('Supplementary Table S5, printed p. 19 (underlined barcodes)',
                     'Each PE-PCR-XXX barcode is 9 bases (e.g. PE-PCR-001 TCCGTGCGC)'),
         SourceClaim('Supplementary Methods, printed p. 3',
                     'Libraries were sequenced with an 8 bp sample barcode read')),
        'The library carries the 9-base printed barcode; the readout declares the reported 8 index cycles.',
        'Both statements are in the same published supplement. An 8-cycle read of a 9-base barcode is '
        'possible, so this may not be an error.',
        'Which 8 of the 9 bases were read, and whether the barcodes remain distinct over those 8 '
        'bases, depends on the unreported index-read primer.'))
    g.cover_source_item(SourceCoverage('unassembled_source', 'modelled', target='adapter_pcr', reason=REVIEW))
    return g


REVIEW = ('Reviewed 2026-12-20: published PMC4737934 Methods and Supplementary Methods printed '
          'pp. 2–3 (fusion emulsion aliquots and pooling, four 25 µL nested replicates with blockers, '
          'qPCR cycle selection, four adapter replicates, E-Gel, equimolar pool, MiSeq 2×250 with an '
          '8-base barcode read), Tables S2–S5 and the rendered Table S5 page. The graph allocates '
          'templates before each replicate array and pools them after cycling; qPCR and gel are '
          'analytical branches.')


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, 'library',
        omit_unchanged={'emulsion_aliquots', 'fusion_pool', 'stop_fusion', 'ether', 'fusion_ampure',
                        'qpcr_split', 'nested_split', 'nested_pool', 'nested_ampure', 'adapter_split',
                        'adapter_pool', 'adapter_ampure', 'gel_split', 'sample_pool_step', 'load'})
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>epicPCR links a functional gene to the 16S rRNA gene of the same cell. Single cells '
        'are trapped in polyacrylamide beads and lysed; in each emulsion droplet a three-primer PCR '
        'fuses the dsrB gene to that cell’s 16S gene. A nested PCR with blocking primers then '
        'amplifies the fusions, and an adapter PCR adds P5, P7 and a sample barcode. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/ismej.2015.124">Spencer et al., ISME J (2016)</a> · '
        '<a href="01_epicpcr.html">Research notes and source evidence</a></p>',
        info('INFERRED — the primer sequences are from Supplementary Tables S2, S4 and S5. The dsrB and '
             '16S intervals between the primer sites are unknown, and their lengths are drawn '
             'arbitrarily. Degenerate primer positions are shown with IUPAC letters.'),
        AnnotationSlot.INTRO,
        '<h2>From a bead-trapped cell to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full preparation with replicate reactions and the qPCR cycle test</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        SequencingReadout(
            'library', caption='INFERRED — indexed dsrB–16S fusion library',
            note=('Read 1 begins with the YRYR diversity bases and continues into dsrB; Read 2 reads the '
                  '16S V4 region from the E786R site. The paired reads are joined so that each fused '
                  'molecule links a dsrB sequence to a 16S sequence from one cell. The 8-base index '
                  'read identifies the sample from the Table S5 reverse-primer barcode.')),
        '</main>',
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check(); g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('Blockers are present in the nested reaction', 'nested_blockers' in [p.material for p in g.steps['nested'].inputs], True)
    c('Blocking oligos have nonextendable ends', tuple(x.mod3 for x in blockers().strands.values()), ('C3 spacer', 'C3 spacer'))
    c('qPCR aliquot is analytical', g.terminals['qpcr_product'].disposition, Disposition.QC)
    c('Nested reactions use the purified fusion DNA', g.steps['nested_split'].inputs[0].material, 'qpcr_split_rest')
    c('Final library carries P5 and P7 ends', (final_library().top().startswith(il.P5),
                                               final_library().top().endswith(revcomp(il.P7))), (True, True))
    original = sources_root() / Path(__file__).resolve().parents[1].name / 'ismej.2015.124_supp_ismej2015124x1.pdf.txt'
    if original.exists():
        text = ''.join(original.read_text().split())
        # The PDF text layer interleaves the PE-PCR-F row label inside its sequence cell.
        text = text.replace('ACACGACPE-PCR-FGCTC', 'ACACGACGCTC')
        for name, seq in (('dsrB-F1', F1), ('bridge', BRIDGE), ('1492R', R2_1492), ('i_dsrB-F3', NESTED),
                          ('i_E786R', E786R), ('U519R-block10', BLOCK_R + '/3SpC3/'),
                          ('U519F-block10', BLOCK_F + '/3SpC3/'), ('PE-PCR-F', PE_PCR_F),
                          *PE_PCR_REVERSE.items()):
            c('Verified original transcription ' + name, seq in text, True)
    else:
        c.skip('Original transcription checks', 'External original unavailable')
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)
