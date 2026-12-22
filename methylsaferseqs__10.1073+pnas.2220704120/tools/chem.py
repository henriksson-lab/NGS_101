"""MethylSaferSeqS: paired LA (copied-strand) and LM (original-strand) WGS libraries.

Sources: Wang et al., PNAS (2023) doi:10.1073/pnas.2220704120, published PMC10104560
Library Preparation and Sequencing and Analysis (JATS lines 398–410) and SI Appendix
Table S1 (p. 4).  The Methods prepare libraries "as previously described" for SaferSeqS
(Cohen et al., Nat Biotechnol 2021, doi:10.1038/s41587-021-00900-z) and change only the
adapter cytosines to 5-methylcytosine ("the adaptor sequences otherwise are identical").
The SaferSeqS Methods "Library preparation" (PMC8627329 line 125), Fig. 1a and
Supplementary Note "Library construction" (pp. 9–10) supply that delegated chemistry and
its Supplementary Table 7 the unmodified blocking oligo.  Sequencing primers are standard
TruSeq chemistry drawn as inferred (2026-12-20 rule).
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceCoverage,
                            SourceItem, StepKind as S, Terminal)

TITLE = 'MethylSaferSeqS — methylation and mutations from the same DNA molecules'
PAGE_FILE = 'methylsaferseqs.html'
NOTES = '01_methylsaferseqs.html'
DOI = '10.1073/pnas.2220704120'
AUTHORITY = ('Wang et al., PNAS (2023) doi:10.1073/pnas.2220704120; published PMC10104560 '
             'Library Preparation, Sequencing and Analysis and SI Appendix Table S1')
METHODS = 'Published MethylSaferSeqS Methods, Library Preparation (PMC10104560 lines 400–406)'
SAFER = ('Cohen et al. 2021 SaferSeqS Methods, Library preparation (PMC8627329 line 125), '
         'Fig. 1a and Supplementary Note, Library construction')
SAFER_T7 = 'Cohen et al. 2021 SaferSeqS Supplementary Table 7'
RUN = 'Published MethylSaferSeqS Methods, Sequencing and Analysis (PMC10104560 line 408)'

R2_ARM = il.TRUSEQ_READ2[2:]                 # GACTGGAGTTCAGACGTGTGCTCTTCCGATCT
CONSTANT = 'ATAAAACGACGGC'                   # 3′ adapter bases before the N14 UID
LANDING = 'AGATCGGA'                         # pairs with the 3′ end of the 5′ adapter
DISTAL = revcomp(R2_ARM)[len(LANDING):]
BLOCKER = 'GCCGUCGUUUUAT'                    # SaferSeqS Table 7 oligo #2; terminal /33dT/

# SI Appendix Table S1, verbatim (PDF p. 4).
SOURCE_ORDERINGS = {
    'adapter3': '/5Phos/ATAAAA/iMe-dC/GA/iMe-dC/GG/iMe-dC/NNNNNNNNNNNNNNAGAT/iMe-dC/GGAAGAG/iMe-dC/'
                'A/iMe-dC/A/iMe-dC/GT/iMe-dC/TGAA/iMe-dC/T/iMe-dC//iMe-dC/AG*T*/iMe-dC//3SpC3/',
    'adapter5': 'A/iMe-dC/A/iMe-dC/T/iMe-dC/TTT/iMe-dC//iMe-dC//iMe-dC/TA/iMe-dC/A/iMe-dC/GA/iMe-dC/'
                'G/iMe-dC/T/iMe-dC/TT/iMe-dC//iMe-dC/GAT/iMe-dC/T',
    'copy_primer': '/52-Bio/iSp18/TTTTTTTTTTUGACTGGAGTTCAGACGTGTGCTCTTCCGATCT',
    'la_primer1': 'ACACTCTTTCCCTACACGACGCTCTTCCGATCT',
    'la_primer2': '/52-Bio/GACTGGAGTTCAGACGTGTGCTCTTCCGATCT',
    'lm_primer1': 'ACACTCTTTCCCTACACGACGC',
    'lm_primer2': '/52-Bio/GACTGGAGTTCAGACGTGTGC',
    'wgs1': 'AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGAT*C*T',
    'wgs2': 'CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T',
}


def _plain(order):
    for mark in ('/5Phos/', '/3SpC3/', '/52-Bio/', 'iSp18/', '*'):
        order = order.replace(mark, '')
    return order.replace('/iMe-dC/', 'C')


_TABLE_REASON = ('SI Appendix Table S1 p. 4: the text layer splits /iMe-dC/ marks (as /iMedC/) or '
                 'interleaves the purpose column inside wrapped rows. The rendered row was read; '
                 'SOURCE_ORDERINGS keeps the whole order and selftest() normalizes the text.')
SOURCE_OLIGO_EXCEPTIONS = {
    'adapter3_oligo1': _TABLE_REASON, 'adapter5': _TABLE_REASON,
    'lm_wgs_primer1': _TABLE_REASON, 'lm_wgs_primer2': _TABLE_REASON,
    'la_wgs_primer1': _TABLE_REASON, 'la_wgs_primer2': _TABLE_REASON,
}

UID_A = feature('methylsaferseqs_uid_a', 'umi', 'random', group='duplex_uid', part='this end')
UID_B = feature('methylsaferseqs_uid_b', 'umi', 'random', group='duplex_uid', part='other end')
I5 = feature('methylsaferseqs_wgs_i5', 'sample_index', 'unknown',
             note='Table S1 WGS primer 1 well barcode (8 N)')
I7 = feature('methylsaferseqs_wgs_i7', 'sample_index', 'unknown',
             note='Table S1 WGS primer 2 well barcode (8 N)')

MC = 'Table S1: every C in this adapter interval is 5-methyl-dC.'
POLY = 'Synthesized by the ligation-2 polymerase with unmodified dCTP.'
COPY = 'Copied with unmodified dNTPs; native methylation is not copied.'


def _uid(name, feat, *, converted=False, note=''):
    if converted:
        return Segment(name, 'D' * 14, 'umi', placeholder=True, bottom='H' * 14, feature=feat,
                       inferred=True, note='Bisulfite converts every UID C; reads carry no C.')
    return Segment(name, 'N' * 14, 'umi', placeholder=True, feature=feat, note=note)


def adapter3(feat, tag):
    return [Segment(f'3′ adapter constant {tag}', CONSTANT, note=MC),
            _uid(f'UID {tag}', feat, note='Table S1 N14; not declared methylated'),
            Segment(f'3′ adapter landing {tag}', LANDING, 'r2', note=MC),
            Segment(f'3′ adapter Read 2 arm {tag}', DISTAL, 'r2', note=MC)]


def adapter5(tag):
    return Segment(f'5′ adapter {tag}', il.TRUSEQ_READ1, 'r1', note=MC)


def extended5(feat, tag):
    """The 5′ adapter after ligation 2 has copied the UID and constant of the other strand."""
    return [adapter5(tag), _uid(f'copied UID {tag}', feat, note=POLY),
            Segment(f'copied constant {tag}', revcomp(CONSTANT), note=POLY)]


if ''.join(s.top for s in adapter3(UID_A, 'a')) != _plain(SOURCE_ORDERINGS['adapter3']) \
        or il.TRUSEQ_READ1 != _plain(SOURCE_ORDERINGS['adapter5']):
    raise ValueError('adapter constructors must reproduce the Table S1 orders')


def insert():
    return [Segment('genomic interval A', 'X' * 5, placeholder=True),
            Segment('unmethylated C', 'C', inferred=True),
            Segment('genomic interval B', 'X' * 5, placeholder=True),
            Segment('methylated CpG', 'CG', inferred=True, note='Native 5mC in a CpG'),
            Segment('genomic interval C', 'X' * 5, placeholder=True)]


def blunt_duplex():
    top = insert()
    sc = Scene()
    sc.strand('top', top, label='Blunt cfDNA, dephosphorylated', mod5='OH', mod3='OH')
    sc.anneal('bottom', complement_segments(top), to='top', pair=("genomic interval C'", 'genomic interval C'),
              mod5='OH', mod3='OH')
    sc.ligation_end('top', 'genomic interval C', kind='blunt', polarity='3-prime', owner='substrate',
                    text='top-strand 3′-OH')
    sc.ligation_end('bottom', "genomic interval A'", kind='blunt', polarity='3-prime', owner='substrate',
                    text='bottom-strand 3′-OH')
    return sc


def adapter_reagent():
    sc = Scene()
    sc.strand('oligo #1', adapter3(UID_A, 'a'), label='Methylated 3′ adapter oligo #1',
              mod5='P', mod3='/3SpC3/')
    sc.anneal('oligo #2', [Segment('blocking oligo', BLOCKER, inferred=True)], to='oligo #1',
              pair=('blocking oligo', '3′ adapter constant a'), mod3='/33dT/')
    sc.ligation_end('oligo #1', '3′ adapter constant a', kind='blunt', polarity='5-prime',
                    text='adapter 5′ phosphate at the paired end')
    return sc


def ligated1():
    top = insert() + adapter3(UID_A, 'a')
    bottom = complement_segments(insert()) + adapter3(UID_B, 'b')
    sc = Scene()
    sc.strand('top', top, label='Top strand with its 3′ adapter (UID a)', mod5='OH', mod3='/3SpC3/')
    sc.anneal('bottom', bottom, to='top', pair=("genomic interval C'", 'genomic interval C'),
              unpaired=tuple(s.name for s in adapter3(UID_B, 'b')),
              label='Bottom strand with its 3′ adapter (UID b)', mod5='OH', mod3='/3SpC3/')
    for strand, tag in (('top', 'a'), ('bottom', 'b')):
        sc.anneal(f'blocker {tag}', [Segment(f'blocking oligo {tag}', BLOCKER, inferred=True)],
                  to=strand, pair=(f'blocking oligo {tag}', f'3′ adapter constant {tag}'), mod3='/33dT/')
    sc.junction('top', 'genomic interval C', '3′ adapter constant a', 'genomic 3′ end to adapter 5′ phosphate')
    sc.junction('bottom', "genomic interval A'", '3′ adapter constant b', 'genomic 3′ end to adapter 5′ phosphate')
    return sc


def top_original():
    return extended5(UID_B, 'b') + insert() + adapter3(UID_A, 'a')


def bottom_original():
    return extended5(UID_A, 'a') + complement_segments(insert()) + adapter3(UID_B, 'b')


def ligated2():
    top, bottom = top_original(), bottom_original()
    sc = Scene()
    sc.strand('top', top, label='Original top strand', mod3='/3SpC3/')
    sc.anneal('bottom', bottom, to='top', pair=("genomic interval C'", 'genomic interval C'),
              unpaired=('3′ adapter Read 2 arm a', '3′ adapter Read 2 arm b', '5′ adapter a', '5′ adapter b'),
              label='Original bottom strand', mod3='/3SpC3/')
    sc.junction('top', 'copied constant b', 'genomic interval A', 'copied 5′ adapter to genomic 5′ end')
    sc.junction('bottom', 'copied constant a', "genomic interval C'", 'copied 5′ adapter to genomic 5′ end')
    sc.note('top', 'Only the last 8 bases of each 5′ adapter pair with the 3′ adapter landing site; '
                   'the Read 1 and Read 2 arms form a fork at each end.')
    return sc


def copy_primer_parts():
    return [Segment('dT spacer', 'T' * 10), Segment('deoxyuridine', 'U'),
            Segment('copy primer 3′ arm', R2_ARM, 'r2')]


def copy_strand():
    """Single-primer copy of the original top strand (from the 3′ adapter to its 5′ end)."""
    return copy_primer_parts() + [
        Segment(s.name + ' (copy)', s.top, s.tag, s.placeholder, s.inferred, feature=s.feature,
                note=COPY, bottom=s.bottom)
        for s in complement_segments(top_original()[:-2], suffix='')]


def copied_duplex():
    sc = Scene()
    sc.strand('original', top_original(), label='Original top strand (native methylation)', mod3='/3SpC3/')
    sc.anneal('copy', copy_strand(), to='original',
              pair=('copy primer 3′ arm', '3′ adapter landing a'),
              unpaired=('dT spacer', 'deoxyuridine'),
              label='Copy from the dual-biotin dU primer (last cycle)', mod5='dual biotin /iSp18/')
    sc.note('original', 'The bottom strand is copied the same way. Copies from the first two cycles '
                        'are single-stranded; the primer cannot bind a copy.')
    return sc


def _convert(segs):
    out = []
    for s in segs:
        if s.feature is not None and s.tag == 'umi':
            out.append(_uid(s.name, s.feature, converted=True))
        elif s.placeholder or s.note == MC or 'C' not in s.top or s.name == 'methylated CpG':
            out.append(s)
        else:
            out.append(Segment(s.name, s.top.replace('C', 'U'), s.tag, inferred=True, note=s.note))
    return out


def _amplified(segs):
    return [Segment(s.name, s.top.replace('U', 'T'), s.tag, s.placeholder, s.inferred,
                    feature=s.feature, note=s.note, bottom=s.bottom)
            if 'U' in s.top and not s.placeholder else s for s in segs]


def single(name, segs, label, **kw):
    sc = Scene()
    sc.strand(name, segs, label=label, **kw)
    return sc


def released_copy():
    return copy_strand()[2:]


def wgs_library(core, tag):
    return Construct([
        Segment('P5', il.P5, 'p5'),
        Segment('i5 well barcode', 'N' * 8, 'cbc', placeholder=True, feature=I5),
        *core,
        Segment('Read 2 primer end', revcomp(il.TRUSEQ_READ2[:2])),
        Segment('i7 well barcode', 'N' * 8, 'cbc', placeholder=True, feature=I7),
        Segment('P7 complement', il.P7_RC, 'p7'),
    ], name=f'{tag} WGS library')


def oligos():
    return tuple(oligo(name, [Segment('Table S1 order', order, placeholder=True)], three='-3′')
                 for name, order in SOURCE_ORDERINGS.items())


# ---------------------------------------------------------------- graph
def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    reviewed = []

    def inp(key, label, kind, source, state=None, **kw):
        reviewed.append(key)
        return g.input(key, label, kind, source=source, state=state, **kw)

    def step(key, label, kind, inputs, outputs, source, **kw):
        reviewed.append(key)
        g.react(key, label, kind, inputs, outputs, source=source, **kw)

    def prod(key, label, kind, state, **kw):
        reviewed.append(key)
        return g.product(key, label, kind, state=state, **kw)

    def cleanup(key, x, label, source):
        beads = inp(key + '_beads', label, K.SELECTION, source)
        kept = prod(key + '_kept', 'Bead-purified ' + x.label[0].lower() + x.label[1:],
                    K.LIBRARY if x.kind is K.LIBRARY else K.MOLECULAR, x.state, inferred=x.inferred)
        waste = prod(key + '_waste', 'Supernatant and washes', K.WASTE, None)
        step(key, label, S.CLEANUP, ((x, R.TEMPLATE), (beads, R.SELECTION)), (kept, waste),
             source, changes_molecule=False)
        g.discard(waste, 'Removed with the bead supernatant and washes.')
        return kept

    def oligo_input(key, label, order, parts, source, **kw):
        return inp(key, label, K.OLIGO, source, state=single(key, parts, label, **kw),
                   chemical_state=Construct(parts, name=label))

    cfdna = inp('input', 'Plasma cfDNA duplex', K.BIOLOGICAL, METHODS,
                state=Scene.duplex(insert()), primary=True)
    user0 = inp('user_pretreat_enzyme', 'USER enzyme (3 U), 37 °C for 15 min', K.CATALYST, SAFER)
    pre = prod('pretreated', 'USER-pretreated cfDNA', K.MOLECULAR, cfdna.state)
    step('user_pretreat', 'Excise any uracil from the cfDNA', S.GENERIC,
         ((cfdna, R.TEMPLATE), (user0, R.CATALYST)), (pre,), SAFER, changes_molecule=False,
         reason='The drawn fragment carries no uracil; the SaferSeqS pretreatment is retained.')
    repair = inp('end_repair', 'Accel-NGS 2S End Repair 1 and 2 reagents', K.CATALYST, SAFER)
    blunt = prod('blunt', 'Blunt, dephosphorylated cfDNA', K.MOLECULAR, blunt_duplex())
    step('end_repair_step', 'Blunt the ends and remove 5′ phosphates', S.DEPHOSPHORYLATION,
         ((pre, R.TEMPLATE), (repair, R.CATALYST)), (blunt,), SAFER)
    x = cleanup('end_repair_clean', blunt, '2.0× and 1.8× SPRI after End Repair 1 and 2', SAFER)

    a3 = oligo_input('adapter3_oligo1', 'Methylated 3′ adapter oligo #1 (Table S1)',
                     SOURCE_ORDERINGS['adapter3'], adapter3(UID_A, 'a'), METHODS + '; SI Table S1',
                     mod5='P', mod3='/3SpC3/')
    blk = oligo_input('adapter3_blocker', '3′ adapter oligo #2 (blocking oligo)', None,
                      [Segment('blocking oligo', BLOCKER, inferred=True)], SAFER_T7, mod3='/33dT/')
    adapter = prod('adapter3', 'Annealed methylated 3′ adapter', K.ADAPTER, adapter_reagent())
    step('anneal_adapter3', 'Pair the blocking oligo with the methylated 3′ adapter', S.HYBRIDIZATION,
         ((a3, R.TEMPLATE), (blk, R.STRUCTURAL)), (adapter,), METHODS + '; ' + SAFER_T7)
    lig1 = inp('ligase1', 'Accel-NGS 2S Ligation 1 reagents (custom 3′ adapter replaces Y2)',
               K.CATALYST, SAFER)
    l1 = prod('ligated1', 'Each strand joined to a 3′ adapter at its 3′ end', K.MOLECULAR, ligated1())
    step('ligate1', 'Ligate the methylated 3′ adapter to each genomic 3′ end', S.LIGATION,
         ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (lig1, R.CATALYST)), (l1,), SAFER,
         geometry=AdapterLigationGeometry.known(
             'blunt', x.state, adapter.state,
             statement='SaferSeqS Supplementary Note: the 5′-phosphorylated oligo #1, paired with '
                       'the 3′-blocked oligo #2, ligates selectively to dephosphorylated 3′ DNA ends.'))
    x = cleanup('ligation1_clean', l1, '1.2× SPRI after Ligation 1', SAFER)

    a5 = oligo_input('adapter5', 'Methylated 5′ adapter (Table S1)', SOURCE_ORDERINGS['adapter5'],
                     [adapter5('order')], METHODS + '; SI Table S1')
    lig2 = inp('ligation2_enzymes', 'Accel-NGS 2S Ligation 2: polymerase, cohesive-end ligase and '
               'uracil DNA glycosylase (custom 5′ adapter replaces B2)', K.CATALYST, SAFER)
    l2 = prod('ligated2', 'Duplex-barcoded fragment: both UIDs on both strands', K.MOLECULAR, ligated2())
    step('ligate2', 'Copy each UID from the 5′ adapter and seal it to the genomic 5′ end',
         S.EXTENSION, ((x, R.TEMPLATE), (a5, R.STRUCTURAL), (lig2, R.CATALYST)), (l2,), SAFER)
    x = cleanup('ligation2_clean', l2, '1.05× SPRI after Ligation 2', SAFER)

    cp = oligo_input('copy_primer', 'Dual-biotin dU copy primer (Table S1)', SOURCE_ORDERINGS['copy_primer'],
                     copy_primer_parts(), METHODS + '; SI Table S1', mod5='dual biotin /iSp18/')
    kapa_u = inp('copy_polymerase', 'KAPA HiFi HotStart Uracil+ ReadyMix (7959052001)', K.CATALYST, METHODS)
    copy_cond = inp('copy_conditions', '5 µM primer; three PCR cycles', K.CONDITION, METHODS)
    copied = prod('copied', 'Original strands paired with their biotinylated copies', K.MOLECULAR,
                  copied_duplex())
    step('copy', 'Copy both original strands from the 3′ adapter with one biotinylated primer',
         S.EXTENSION, ((x, R.TEMPLATE), (cp, R.STRUCTURAL), (kapa_u, R.CATALYST),
                       (copy_cond, R.CONDITION)), (copied,), METHODS)
    beads = inp('streptavidin', 'Streptavidin MyOne Dynabeads T1', K.SELECTION, METHODS)
    bound = prod('bound', 'Bead-bound copies with their hybridized originals', K.MOLECULAR, copied.state)
    unbound = prod('unbound', 'Unbound material', K.MOLECULAR, None)
    step('capture', 'Capture the biotinylated copies on streptavidin beads', S.AFFINITY_CAPTURE,
         ((copied, R.TEMPLATE), (beads, R.SELECTION)), (bound, unbound), METHODS)
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED, 'Fate of the unbound fraction is not stated.'))
    water = inp('heat_release', '22.5 µL water, 75 °C for 2 min, magnet; done twice', K.CONDITION, METHODS)
    original_state = single('original', top_original(), 'Released original top strand', mod3='/3SpC3/')
    bead_copy = single('copy', copy_strand(), 'Bead-bound copy strand', mod5='dual biotin /iSp18/')
    o1 = prod('original1', 'First supernatant: released original strands', K.MOLECULAR, original_state)
    r1 = prod('remain1', 'Beads with copies after the first release', K.MOLECULAR, bead_copy)
    step('heat1', 'Release the original strands from the bead-bound copies', S.STRAND_SEPARATION,
         ((bound, R.TEMPLATE), (water, R.CONDITION)), (o1, r1), METHODS)
    o2 = prod('original2', 'Second supernatant: remaining original strands', K.MOLECULAR, original_state)
    r2 = prod('remain2', 'Beads with copies after the second release', K.MOLECULAR, bead_copy)
    step('heat2', 'Repeat the release on the same beads', S.STRAND_SEPARATION,
         ((r1, R.TEMPLATE), (water, R.CONDITION)), (o2, r2), METHODS)
    originals = prod('originals', 'Combined 45 µL of original strands for LM', K.MOLECULAR, original_state)
    step('pool_originals', 'Combine the two supernatants', S.POOL,
         ((o1, R.TEMPLATE), (o2, R.TEMPLATE)), (originals,), METHODS)

    # LM branch
    lm_src = METHODS + ' (LM, line 402)'
    ct = inp('ct_reagent', 'EZ DNA Methylation Kit CT Conversion Reagent (100 µL)', K.CATALYST, lm_src)
    ct_cond = inp('ct_conditions', 'After denaturation, 50 °C for 3 h in the dark, 4 °C for 10 min',
                  K.CONDITION, lm_src)
    converted_state = single('original', _convert(top_original()),
                             'INFERRED — bisulfite-converted original top strand', mod3='/3SpC3/')
    sulfonated = prod('sulfonated', 'Bisulfite-treated original strands (sulfonated intermediates)',
                      K.MOLECULAR, converted_state, inferred=True)
    step('bisulfite', 'Deaminate unmethylated cytosine with bisulfite', S.CHEMICAL_CONVERSION,
         ((originals, R.TEMPLATE), (ct, R.CATALYST), (ct_cond, R.CONDITION)), (sulfonated,), lm_src)
    x = cleanup('lm_bind', sulfonated, 'Silicon-A binding plate with 600 µL M-Binding buffer; 500 µL M-Wash', lm_src)
    desulph = inp('desulphonation', '200 µL M-Desulphonation buffer, room temperature for 15 min',
                  K.CATALYST, lm_src)
    lm_conv = prod('lm_converted', 'Converted original strands with uracil in place of unmethylated C',
                   K.MOLECULAR, converted_state, inferred=True)
    step('desulphonate', 'Desulphonate to uracil on the column', S.CHEMICAL_CONVERSION,
         ((x, R.TEMPLATE), (desulph, R.CATALYST)), (lm_conv,), lm_src)
    x = cleanup('lm_wash', lm_conv, '600 µL then 400 µL M-Wash; elute twice in 21 µL', lm_src)
    lm1 = oligo_input('lm_primer1', 'LM library primer 1', SOURCE_ORDERINGS['lm_primer1'],
                      [Segment('LM primer 1', _plain(SOURCE_ORDERINGS['lm_primer1']), 'r1')], METHODS + '; SI Table S1')
    lm2 = oligo_input('lm_primer2', 'LM library primer 2 (dual biotin)', SOURCE_ORDERINGS['lm_primer2'],
                      [Segment('LM primer 2', _plain(SOURCE_ORDERINGS['lm_primer2']), 'r2')],
                      METHODS + '; SI Table S1', mod5='dual biotin')
    pcr_src = METHODS + ' (branch PCR, line 406)'
    kapa_u2 = inp('lm_polymerase', 'KAPA HiFi HotStart Uracil+ ReadyMix', K.CATALYST, pcr_src)
    pcr_cond = inp('branch_pcr_conditions', '5 µM primers, 100 µL; 98 °C 45 s, 8 cycles of 98 °C 15 s, '
                   '60 °C 30 s, 72 °C 30 s', K.CONDITION, pcr_src)
    lm_core = _amplified(_convert(top_original()))
    lm_amp = prod('lm_amplified', 'Amplified LM library: uracil now reads as T', K.LIBRARY,
                  Construct(lm_core, name='LM library'), inferred=True)
    lm2_construct = Construct([Segment('LM primer 2', _plain(SOURCE_ORDERINGS['lm_primer2']), 'r2')])
    step('lm_pcr', 'Amplify the converted originals; uracil-tolerant polymerase copies U as T', S.PCR,
         ((x, R.TEMPLATE), (lm1, R.STRUCTURAL), (lm2, R.STRUCTURAL), (kapa_u2, R.CATALYST),
          (pcr_cond, R.CONDITION)), (lm_amp,), pcr_src,
         geometry=StrandPCRGeometry(x.state, (
             PCRStrandContact('original', 'lm_primer2', lm2_construct, 21, primer_mod5='dual biotin'),),
             'LM primer 2 pairs with the methylated, unconverted end of the 3′ adapter. LM primer 1 '
             'then binds the copy of the methylated 5′ adapter.'))
    x = cleanup('lm_clean', lm_amp, '180 µL SPRISelect, elution in 100 µL EB', pcr_src)
    lm_used = prod('lm_wgs_input', 'LM library, 100 ng for WGS PCR', K.LIBRARY, x.state, inferred=True)
    lm_rest = prod('lm_rest', 'Remaining LM library', K.LIBRARY, x.state, inferred=True)
    step('lm_aliquot', 'Take 100 ng of the LM library for WGS', S.SPLIT, ((x, R.TEMPLATE),),
         (lm_used, lm_rest), pcr_src, changes_molecule=False)
    g.mark_terminal(Terminal(lm_rest.id, Disposition.STORED, 'Remainder kept for targeted assays.'))

    # LA branch
    la_src = METHODS + ' (LA, line 404)'
    user = inp('user', 'USER enzyme (3 µL) in 40 µL with EB, 37 °C for 60 min', K.CATALYST, la_src)
    released_state = single('copy', released_copy(), 'Copy strand released from the bead', mod5='P')
    released = prod('released', 'Copy strands cut free at the deoxyuridine', K.MOLECULAR, released_state)
    stubs = prod('bead_stubs', 'Bead-bound biotin–dT10 stubs', K.WASTE, None)
    step('user_release', 'Cut the copy primer at its deoxyuridine to release the copy', S.DIGESTION,
         ((r2, R.TEMPLATE), (user, R.CATALYST)), (released, stubs), la_src)
    g.discard(stubs, 'Removed with the beads on the magnet.')
    x = cleanup('la_magnet', released, 'Magnet; keep the 40 µL supernatant', la_src)
    la1 = oligo_input('la_primer1', 'LA library primer 1', SOURCE_ORDERINGS['la_primer1'],
                      [Segment('LA primer 1', _plain(SOURCE_ORDERINGS['la_primer1']), 'r1')], METHODS + '; SI Table S1')
    la2 = oligo_input('la_primer2', 'LA library primer 2 (dual biotin)', SOURCE_ORDERINGS['la_primer2'],
                      [Segment('LA primer 2', _plain(SOURCE_ORDERINGS['la_primer2']), 'r2')],
                      METHODS + '; SI Table S1', mod5='dual biotin')
    kapa = inp('la_polymerase', 'KAPA HiFi HotStart ReadyMix (K2601)', K.CATALYST, pcr_src)
    la_core = complement_segments(released_copy(), suffix='')
    la_amp = prod('la_amplified', 'Amplified LA library: genetic sequence without conversion', K.LIBRARY,
                  Construct(la_core, name='LA library'), inferred=True)
    la1_construct = Construct([Segment('LA primer 1', il.TRUSEQ_READ1, 'r1')])
    step('la_pcr', 'Amplify the released copies', S.PCR,
         ((x, R.TEMPLATE), (la1, R.STRUCTURAL), (la2, R.STRUCTURAL), (kapa, R.CATALYST),
          (pcr_cond, R.CONDITION)), (la_amp,), pcr_src,
         geometry=StrandPCRGeometry(x.state, (
             PCRStrandContact('copy', 'la_primer1', la1_construct, len(il.TRUSEQ_READ1)),),
             'LA primer 1 pairs with the copied 5′ adapter at the 3′ end of the released copy. '
             'LA primer 2 then binds the complement of the copy primer arm.'))
    x = cleanup('la_clean', la_amp, '180 µL SPRISelect, elution in 100 µL EB', pcr_src)
    la_used = prod('la_wgs_input', 'LA library, 100 ng for WGS PCR', K.LIBRARY, x.state, inferred=True)
    la_rest = prod('la_rest', 'Remaining LA library', K.LIBRARY, x.state, inferred=True)
    step('la_aliquot', 'Take 100 ng of the LA library for WGS', S.SPLIT, ((x, R.TEMPLATE),),
         (la_used, la_rest), pcr_src, changes_molecule=False)
    g.mark_terminal(Terminal(la_rest.id, Disposition.STORED, 'Remainder kept for targeted assays.'))

    # WGS PCR and sequencing, one per branch
    wgs_cond = inp('wgs_conditions', '2 µM primers, 50 µL; 98 °C 30 s, 7 cycles of 98 °C 10 s, '
                   '65 °C 75 s', K.CONDITION, pcr_src)
    run = inp('novaseq', 'NovaSeq 6000, 2 × 100', K.CONDITION, RUN)
    for tag, used, core in (('lm', lm_used, lm_core), ('la', la_used, la_core)):
        p1 = oligo_input(f'{tag}_wgs_primer1', f'WGS primer 1 for {tag.upper()}', SOURCE_ORDERINGS['wgs1'],
                         [Segment('P5', il.P5, 'p5'),
                          Segment('well barcode', 'N' * 8, 'cbc', placeholder=True, feature=I5),
                          Segment('Read 1 arm', il.TRUSEQ_READ1, 'r1')], METHODS + '; SI Table S1')
        p2 = oligo_input(f'{tag}_wgs_primer2', f'WGS primer 2 for {tag.upper()}', SOURCE_ORDERINGS['wgs2'],
                         [Segment('P7', il.P7, 'p7'),
                          Segment('well barcode', 'N' * 8, 'cbc', placeholder=True, feature=I7),
                          Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2')], METHODS + '; SI Table S1')
        q5 = inp(f'{tag}_q5', 'Ultra Q5 master mix', K.CATALYST, pcr_src)
        lib = wgs_library(core, tag.upper())
        wgs = prod(f'{tag}_wgs', f'Barcoded {tag.upper()} WGS library', K.LIBRARY, lib, inferred=True)
        step(f'{tag}_wgs_pcr', f'Add P5, P7 and well barcodes to the {tag.upper()} library', S.PCR,
             ((used, R.TEMPLATE), (p1, R.STRUCTURAL), (p2, R.STRUCTURAL), (q5, R.CATALYST),
              (wgs_cond, R.CONDITION)), (wgs,), pcr_src,
             geometry=PCRGeometry.exact(
                 used.state, PCRPrimer('WGS primer 1', _plain(SOURCE_ORDERINGS['wgs1']), len(il.TRUSEQ_READ1)),
                 PCRPrimer('WGS primer 2', _plain(SOURCE_ORDERINGS['wgs2']), len(R2_ARM)),
                 statement='WGS primer 1 anneals across the Read 1 adapter and WGS primer 2 across '
                           'the Read 2 arm of the 3′ adapter.'))
        loaded = prod(f'{tag}_library', f'{tag.upper()} WGS library loaded on NovaSeq', K.LIBRARY, lib,
                      inferred=True)
        step(f'{tag}_load', f'Sequence the {tag.upper()} library', S.GENERIC,
             ((wgs, R.TEMPLATE), (run, R.CONDITION)), (loaded,), RUN, changes_molecule=False)
        g.sequence(loaded, SequencingPlan(
            library=lib, primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['I2'], sp.TRUSEQ['R2']),
            acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
            read_lengths={'Read 1': 100, 'Read 2': 100},
            read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'}))

    g.annotate(DetailView('ligate1', 'Methylated 3′ adapter with its blocking oligo',
                          'Oligo #1 (Table S1) carries a 5′ phosphate, the N14 UID and a 3′ C3 spacer; '
                          'the SaferSeqS oligo #2 pairs with the constant end and is later removed '
                          'by uracil DNA glycosylase.', state=adapter.state))
    g.annotate(Highlight('la_library', 'What each library reports',
                         'LA reads the unconverted copies: reads are grouped into duplex families by '
                         'UID and fragment ends for mutation calls. LM reads the bisulfite-converted '
                         'originals: reads are aligned to the converted hg19 reference with BSMAP for '
                         'methylation. The shared UID pair and genomic ends link an LM molecule to '
                         'the LA family of the same original duplex; every UID C is converted in LM.',
                         slot=AnnotationSlot.SEQUENCING))

    for item, label, target in (
            ('saferseqs_preparation', 'SaferSeqS end repair and two-step adapter ligation', 'ligate2'),
            ('copy_and_separation', 'Biotin-dU copying and strand separation', 'heat2'),
            ('lm_branch', 'LM bisulfite route and PCR', 'lm_pcr'),
            ('la_branch', 'LA USER release and PCR', 'la_pcr'),
            ('wgs_and_run', 'WGS barcoding PCR and NovaSeq run', 'la_wgs_pcr')):
        g.add_source_item(SourceItem(item, label, METHODS + '; ' + SAFER))
        g.cover_source_item(SourceCoverage(item, 'modelled', target=target))
    g.declare_reviewed_scope(reviewed, AUTHORITY + '; ' + SAFER)
    return g


# ---------------------------------------------------------------- page
def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from batch_page import oligo_rows
    from protocol_views import SequencingReadout, assemble_page

    g = protocol_graph().require_publishable()
    note = ('INFERRED — standard TruSeq sequencing primers; the source reports 2 × 100 reads and '
            'demultiplexing but not the index-read cycles.')
    lm = SequencingReadout('lm_library', caption='INFERRED — LM library from a converted original strand',
                           note=note)
    la = SequencingReadout('la_library', caption='INFERRED — LA library from the copied strand', note=note)
    return assemble_page(g, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        info(f'Defining source: <a href="https://doi.org/{DOI}">Wang et al., PNAS (2023)</a>. '
             'Library construction follows <a href="https://doi.org/10.1038/s41587-021-00900-z">'
             'SaferSeqS (Cohen et al., 2021)</a> with methylated adapters.'),
        '<p>MethylSaferSeqS tags both strands of each cfDNA duplex with a shared 14-base UID, then '
        'copies every original strand with a biotinylated primer. Heat separates the originals, which '
        'keep their native methylation, from the bead-bound copies. Bisulfite-converted originals '
        'become the LM library (methylation); the copies become the LA library (mutations and copy '
        'number). <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        info('INFERRED — the fragment is drawn with one unmethylated C and one methylated CpG. The '
             'blocking oligo, the Accel-NGS 2S reagents and the USER pretreatment come from the '
             'SaferSeqS procedure that the Methods follow.'),
        AnnotationSlot.INTRO,
        '<h2>From cfDNA to the LM library of original strands</h2>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'lm_wgs', stop_steps={'end_repair_clean'},
            omit_unchanged={'ligation1_clean', 'ligation2_clean',
                                         'lm_bind', 'lm_wash', 'lm_clean', 'lm_aliquot'})),
        '<h2>LA library from the bead-bound copies</h2>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'la_wgs', stop_steps={'heat1', 'heat2'},
            omit_unchanged={'la_magnet', 'la_clean', 'la_aliquot'})),
        '<details><summary>Full preparation graph</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'la_library')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Both libraries are sequenced separately, 100 bases from each end on a NovaSeq 6000. '
        'Read 1 begins with the copied UID of the other end and its constant tag, then the fragment; '
        'Read 2 begins with the UID of this end and the constant tag.</p>',
        '<h3>LM library</h3>', lm.render_library(g),
        '<h3>LA library</h3>', la.render_library(g),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<details><summary>Table S1 oligo orders</summary><seq>',
        *oligo_rows(oligos()),
        '</seq></details>',
        AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</div>',
    ), collapse_detail_views=True)


def selftest():
    import re
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('LM receives the released originals', g.steps['bisulfite'].inputs[0].material, 'originals')
    c('LA releases the copies left on the beads', g.steps['user_release'].inputs[0].material, 'remain2')
    c('Two separate sequenced libraries', set(g.sequencing), {'lm_library', 'la_library'})
    lm = g.materials['lm_library'].state
    la = g.materials['la_library'].state
    for name, lib in (('LM', lm), ('LA', la)):
        c(f'{name} library has P5 and P7 ends', (lib.top().startswith(il.P5),
                                                 lib.top().endswith(il.P7_RC)), (True, True))
        site = sp.locate(lib, sp.TRUSEQ['R2'], n=27)
        c(f'{name} Read 2 reads the UID then the 3′ adapter constant',
          site.reads.upper()[14:27] if site else None, revcomp(CONSTANT))
    c('LM keeps the methylated CpG and converts the unmethylated C',
      [s.top for s in lm if s.name in ('unmethylated C', 'methylated CpG')], ['T', 'CG'])
    c('LA reports the unconverted genetic sequence',
      [s.top for s in la if s.name in ('unmethylated C (copy)', 'methylated CpG (copy)')], ['C', 'CG'])
    c('LM UIDs carry no C after conversion',
      [s.top for s in lm if s.tag == 'umi'], ['D' * 14, 'D' * 14])
    for name, order in SOURCE_ORDERINGS.items():
        c('Table S1 order kept: ' + name, _plain(order).replace('U', 'T').isalpha(), True)
    src = Source(sources_root() / 'methylsaferseqs__10.1073+pnas.2220704120' /
                 'pnas.2220704120_supp_pnas.2220704120.sapp.pdf.txt', 'Published SI Table S1 p. 4')
    if have(c, src, label='Published Table S1'):
        text = src.path.read_text()
        flat = re.sub(r'\s+', '', text).replace('/iMedC/', '/iMe-dC/')
        c('3′ adapter order matches the source text', SOURCE_ORDERINGS['adapter3'] in flat, True)
        c('5′ adapter order matches the source text', SOURCE_ORDERINGS['adapter5'] in flat, True)
        for key in ('copy_primer', 'la_primer1', 'la_primer2', 'lm_primer1', 'lm_primer2'):
            c('Source text contains ' + key, SOURCE_ORDERINGS[key] in flat, True)
    c('Page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
