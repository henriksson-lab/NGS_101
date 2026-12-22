"""Methyl-CODEC, selected NA12878 5-hydroxymethyl-dCTP route.

Sources: Liu et al., Nucleic Acids Research (2025) doi:10.1093/nar/gkaf482, published
PMC12135180 Methods (JATS lines 75–99, 111, 141–145), Supplementary Methods (p. 1),
Supplementary Figure S1A (p. 2) and the rendered Supplementary Table S1 (p. 9; the PDF
text layer is garbled, so the rendered table was transcribed).  Kit steps follow the NEB
E7645 v7.0 manual named by the Methods.  The KK2623 primer mix and the TruSeq sequencing
primers are standard Illumina chemistry drawn as inferred (2026-12-20 rule).
"""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from page import head, info
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as S, Terminal)

TITLE = 'Methyl-CODEC — linked methylation and duplex sequencing'
PAGE_FILE = 'methyl-codec.html'
NOTES = '01_methyl-codec.html'
DOI = '10.1093/nar/gkaf482'
AUTHORITY = ('Liu et al., Nucleic Acids Research (2025) doi:10.1093/nar/gkaf482; published '
             'PMC12135180 Methods, Supplementary Methods, Supplementary Figure S1A and '
             'rendered Supplementary Table S1')
METHODS = 'Published PMC12135180 Methods'
SUPP = 'Published Supplementary Methods (PMC12135180 supplement p. 1)'
TABLE_S1 = 'Published Supplementary Table S1 (supplement p. 9, rendered table), index set 1'

# Supplementary Table S1, index set 1, transcribed from the rendered table.  /mC/ is
# 5-methyl-dC, /5Me-dC/ a 5′ 5-methyl-dC, * a phosphorothioate bond and D = A, G or T.
ORDER_ADAP5_1 = ('AATGATA/mC/GG/mC/GA/mC//mC/A/mC//mC/GAGAT/mC/TA/mC/A/mC/'
                 'CTTGAACGGACTGTCCAC*T')
ORDER_ADAP7_1 = '/5Me-dC/AAG/mC/AGAAGA/mC/GG/mC/ATA/mC/GAGATCACCGAGCGTTAGACTAC*T'
ORDER_BRID5_1 = ('/5Phos/GTGGA/mC/AGT/mC//mC/GTT/mC/AAGDDDAGAT/mC/GGAAGAG/mC/GT/mC/'
                 'GTGTAGGGAAAGAGTGTTTACATAGTTATCCGCTAGACTCTGACGTGTTGATCCTCGAAGC')
ORDER_BRID7_1 = ('/5Phos/GTAGT/mC/TAA/mC/G/mC/T/mC/GGTGDDDAGAT/mC/GGAAGAG/mC/A/mC/A/mC/GT/mC/'
                 'TGAA/mC/T/mC//mC/AGT/mC/A/mC/CAATCTATAAGTTGCTTCGAGGATCAACACGTCAGAGTCTAGC')

_TABLE_REASON = ('Supplementary Table S1 has no text layer in the published supplement PDF '
                 '(p. 9 extracts as blank). The rendered table was read at 400 dpi and '
                 'transcribed with its /mC/, /5Me-dC/, /5Phos/ and * marks; each brid 5′ end is '
                 'checked as the reverse complement of its adap inline index at import.')
SOURCE_OLIGO_EXCEPTIONS = {f'oligo_{n}': _TABLE_REASON
                           for n in ('adap5_1', 'adap7_1', 'brid5_1', 'brid7_1')}

SID5 = 'CTTGAACGGACTGTCCAC'           # adap5-1 inline index (unmethylated in Table S1)
SID7 = 'CACCGAGCGTTAGACTAC'           # adap7-1 inline index (unmethylated in Table S1)
SPACER5 = 'TTACATAGTTATCC'            # brid5-1, unmethylated
SPACER7 = 'CAATCTATAAGTT'             # brid7-1, unmethylated
CORE5 = 'GCTAGACTCTGACGTGTTGATCCTCGAAGC'
CORE7 = revcomp(CORE5)

UMI5 = feature('methyl_codec_umi5', 'umi', 'random', note='Table S1 DDD in brid5; D = A, G or T')
UMI7 = feature('methyl_codec_umi7', 'umi', 'random', note='Table S1 DDD in brid7; D = A, G or T')
SID5_F = feature('methyl_codec_sid5', 'sample_index', 'whitelist',
                 whitelist='Supplementary Table S1 index sets 1–3 (adap5)')
SID7_F = feature('methyl_codec_sid7', 'sample_index', 'whitelist',
                 whitelist='Supplementary Table S1 index sets 1–3 (adap7)')

# Roche KK2623 targets P5 and P7 (KR0408 v8.17); the exact orders are not printed.  The
# standard Illumina P5/P7 amplification primers are drawn as inferred vendor chemistry.
KAPA_P5 = Construct((Segment('P5 amplification primer', il.P5[:20], 'p5', inferred=True),),
                    name='Inferred KK2623 P5 primer')
KAPA_P7 = Construct((Segment('P7 amplification primer', il.P7[:21], 'p7', inferred=True),),
                    name='Inferred KK2623 P7 primer')

MC = 'Every C in this Table S1 interval is 5-methyl-dC.'
UNMOD = 'Table S1 prints these C as unmodified dC.'
COPY = 'Phi29 copy made with 5-hydroxymethyl-dCTP; its C resist conversion.'


def _plain(order):
    """Base letters of a Table S1 order: modifications removed, mC read as C."""
    text = order.replace('/5Phos/', '').replace('/5Me-dC/', 'C').replace('/mC/', 'C')
    return text.replace('*', '')


def _s(name, seq, tag=None, note='', feat=None, inferred=False):
    if tag == 'umi':
        return Segment(name, seq, tag, placeholder=True, bottom='HHH', note=note, feature=feat)
    return Segment(name, seq, tag, note=note, feature=feat, inferred=inferred)


def oligos():
    return tuple(oligo(name, [Segment('Table S1 order', order, placeholder=True)],
                       three='-3′')
                 for name, order in (('adap5-1', ORDER_ADAP5_1), ('adap7-1', ORDER_ADAP7_1),
                                     ('brid5-1', ORDER_BRID5_1), ('brid7-1', ORDER_BRID7_1)))


# ---------------------------------------------------------------- adapter oligos
def adap5():
    return [_s('adap5 P5 arm', il.P5, 'p5', MC), _s('adap5 inline index', SID5, 'cbc', UNMOD, SID5_F),
            _s('adap5 terminal T', 'T', note='Phosphorothioate bond before the T')]


def adap7():
    return [_s('adap7 P7 arm', il.P7, 'p7', MC), _s('adap7 inline index', SID7, 'cbc', UNMOD, SID7_F),
            _s('adap7 terminal T', 'T', note='Phosphorothioate bond before the T')]


def brid5():
    return [_s('brid5 index complement', revcomp(SID5), note=MC),
            _s('brid5 UMI', 'DDD', 'umi', feat=UMI5),
            _s('brid5 Read 1 site complement', revcomp(il.TRUSEQ_READ1), 'r1', MC),
            _s('brid5 spacer', SPACER5, note=UNMOD),
            _s('brid5 bridge core', CORE5, note=UNMOD)]


def brid7():
    return [_s('brid7 index complement', revcomp(SID7), note=MC),
            _s('brid7 UMI', 'DDD', 'umi', feat=UMI7),
            _s('brid7 Read 2 site complement', revcomp(il.TRUSEQ_READ2), 'r2', MC),
            _s('brid7 spacer', SPACER7, note=UNMOD),
            _s('brid7 bridge core', CORE7, note=UNMOD)]


for _parts, _order in ((adap5, ORDER_ADAP5_1), (adap7, ORDER_ADAP7_1),
                       (brid5, ORDER_BRID5_1), (brid7, ORDER_BRID7_1)):
    if ''.join(s.top for s in _parts()) != _plain(_order):
        raise ValueError(f'{_parts.__name__} must reproduce its Table S1 order')


def quadruplex():
    """The four set-1 oligos held together by their three printed duplex regions."""
    sc = Scene()
    sc.strand('brid5-1', brid5(), label='brid5-1', mod5='P-')
    sc.anneal('brid7-1', brid7(), to='brid5-1', pair=('brid7 bridge core', 'brid5 bridge core'),
              unpaired=('brid7 index complement', 'brid7 UMI', 'brid7 Read 2 site complement',
                        'brid7 spacer'), label='brid7-1', mod5='P-')
    sc.anneal('adap5-1', adap5(), to='brid5-1', pair=('adap5 inline index', 'brid5 index complement'),
              unpaired=('adap5 P5 arm',), label='adap5-1')
    sc.anneal('adap7-1', adap7(), to='brid7-1', pair=('adap7 inline index', 'brid7 index complement'),
              unpaired=('adap7 P7 arm',), label='adap7-1')
    return sc


# ---------------------------------------------------------------- genomic insert
def insert():
    return Construct([
        Segment('genomic interval A', 'X' * 6, placeholder=True),
        Segment('unmodified C on the original top strand', 'C', inferred=True),
        Segment('genomic interval B', 'X' * 6, placeholder=True),
        Segment('partner of an unmodified C on the original bottom strand', 'G', inferred=True),
        Segment('genomic interval C', 'X' * 6, placeholder=True),
    ])


def _copy(segs, note=COPY):
    return [replace(s, note=note) for s in segs]


def _convert(segs, *, only_unmodified=True):
    """APOBEC: unmodified C becomes U on a single strand; 5mC/5hmC derivatives stay C."""
    out = []
    for s in segs:
        if s.placeholder or 'C' not in s.top or (only_unmodified and s.note not in (UNMOD, '')) \
                or s.note == COPY or s.feature is not None and s.tag == 'umi':
            out.append(s)
        else:
            out.append(replace(s, top=s.top.replace('C', 'U'), inferred=True))
    return out


def _amplified(segs):
    return [replace(s, top=s.top.replace('U', 'T')) if 'U' in s.top and not s.placeholder else s
            for s in segs]


def ligated_scene(tailed):
    """All four seals of Figure S1A: one top chain and one bottom chain, still a closed loop."""
    top_ins = tailed.strands['top'].segs
    bot_ins = tailed.strands['bottom'].segs
    top = [*adap5(), *top_ins, *brid7()]
    bottom = [*adap7(), *bot_ins, *brid5()]
    sc = Scene()
    sc.strand('top chain', top, label='adap5-1 · genomic top strand · brid7-1')
    sc.anneal('bottom chain', bottom, to='top chain',
              pair=('brid5 index complement', 'adap5 inline index'),
              unpaired=('adap7 P7 arm', 'brid5 UMI', 'brid5 Read 1 site complement',
                        'brid5 spacer', 'brid5 bridge core'),
              label='adap7-1 · genomic bottom strand · brid5-1')
    for strand, a, b in (('top chain', 'adap5 terminal T', top_ins[0].name),
                         ('top chain', top_ins[-1].name, 'brid7 index complement'),
                         ('bottom chain', 'adap7 terminal T', bot_ins[0].name),
                         ('bottom chain', bot_ins[-1].name, 'brid5 index complement')):
        sc.junction(strand, a, b, 'sealed ligation bond')
    sc.note('top chain', 'The brid5 and brid7 bridge cores also pair with each other (30 bp), '
                         'closing the loop; that contact is drawn in the adapter view.')
    return sc


def linked_duplex(tailed):
    """Phi29 extends both bridge 3′ ends with 5-hydroxymethyl-dCTP across the opposite chain."""
    top_ins = tailed.strands['top'].segs
    bot_ins = tailed.strands['bottom'].segs
    b5 = brid5()
    b7 = brid7()
    top_original = [*adap5(), *top_ins, *b7]
    bottom_original = [*adap7(), *bot_ins, *b5]
    # each chain copies the other chain upstream of the paired bridge core
    top = top_original + _copy(complement_segments(bottom_original[:-1], suffix=' (copy)'))
    bottom = bottom_original + _copy(complement_segments(top_original[:-1], suffix=' (copy)'))
    sc = Scene()
    sc.strand('product 1', top, label='Product 1: adap5 · original top · bridge · copy of the bottom strand')
    sc.anneal('product 2', bottom, to='product 1', pair=('adap7 P7 arm', top[-1].name),
              label='Product 2: adap7 · original bottom · bridge · copy of the top strand')
    return sc


def _strand(scene, name):
    return list(scene.strands[name].segs)


def separated(duplex):
    sc = Scene()
    for name in ('product 1', 'product 2'):
        sc.strand(name, _strand(duplex, name), label=duplex.strands[name].label)
    return sc


def converted(sep):
    sc = Scene()
    for name in ('product 1', 'product 2'):
        sc.strand(name, _convert(_strand(sep, name)),
                  label='INFERRED — converted ' + sep.strands[name].label[0].lower()
                        + sep.strands[name].label[1:])
    return sc


def library_construct(conv, name):
    return Construct(_amplified(_strand(conv, name)),
                     name=f'Amplified {name} class (P5 left)' if name == 'product 1'
                     else f'Amplified {name} class')


def product2_p5_left(conv):
    return Construct(complement_segments(_amplified(_strand(conv, 'product 2')), suffix=''),
                     name='Amplified product 2 class (P5 left)')


# ---------------------------------------------------------------- graph
def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    reviewed = []

    def inp(key, label, kind, source, state=None, **kw):
        m = g.input(key, label, kind, source=source, state=state, **kw)
        reviewed.append(key)
        return m

    def step(key, label, kind, inputs, outputs, source, **kw):
        g.react(key, label, kind, inputs, outputs, source=source, **kw)
        reviewed.append(key)

    def cleanup(key, x, label, source):
        beads = inp(key + '_beads', label, K.SELECTION, source)
        kept = g.product(key + '_kept', 'Bead-purified ' + x.label[0].lower() + x.label[1:],
                         K.LIBRARY if x.kind is K.LIBRARY else K.MOLECULAR, state=x.state,
                         inferred=x.inferred)
        waste = g.product(key + '_waste', 'Supernatant and washes', K.WASTE)
        step(key, label, S.CLEANUP, ((x, R.TEMPLATE), (beads, R.SELECTION)), (kept, waste),
             source, changes_molecule=False)
        g.discard(waste, 'Removed in the bead supernatant and washes.')
        return kept

    dna = inp('input', 'NA12878 genomic DNA', K.BIOLOGICAL, METHODS + ', line 77',
              state=Scene.duplex(insert().segments), primary=True)
    covaris = inp('covaris', 'Covaris ultrasonication to a mean of 150 bp', K.CONDITION,
                  METHODS + ', line 77')
    sheared = g.product('sheared', 'Sheared genomic DNA (20 ng into library preparation)',
                        K.MOLECULAR, state=dna.state)
    step('shear', 'Shear the genomic DNA', S.FRAGMENTATION,
         ((dna, R.TEMPLATE), (covaris, R.CONDITION)), (sheared,), METHODS + ', line 77')
    x = cleanup('shear_clean', sheared, 'AMPure XP cleanup, elution in low TE', METHODS + ', line 77')

    end_src = SUPP + ', End-repair/dA-tailing and ligation; NEB E7645 v7.0 manual section 1'
    end_buffer = inp('endprep_buffer', 'End Prep Reaction Buffer (7 µL)', K.CONDITION, end_src)
    end_enzyme = inp('endprep_enzyme', 'End Prep Enzyme Mix (3 µL)', K.CATALYST, end_src)
    end_cond = inp('endprep_conditions', '20 °C for 30 min, then 65 °C for 30 min', K.CONDITION, end_src)
    tailed = g.product('tailed', 'End-repaired, 5′-phosphorylated and dA-tailed genomic DNA',
                       K.MOLECULAR, state=dA_tailed_scene(repair_and_dA_tail(insert())))
    step('endprep', 'Repair the ends and add a 3′ dA to each strand', S.END_REPAIR,
         ((x, R.TEMPLATE), (end_buffer, R.CONDITION), (end_enzyme, R.CATALYST),
          (end_cond, R.CONDITION)), (tailed,), end_src)
    tailed_clean = cleanup('end_clean', tailed, '1.8× AMPure XP, elution in 60 µL low TE', end_src)

    # adapter quadruplex
    adapter_src = METHODS + ', line 81 (quadruplex annealing); ' + TABLE_S1
    stocks = []
    for name, parts, mod5 in (('brid5-1', brid5(), 'P-'), ('brid7-1', brid7(), 'P-'),
                              ('adap5-1', adap5(), ''), ('adap7-1', adap7(), '')):
        view = Scene()
        view.strand(name, parts, label=name, mod5=mod5)
        stocks.append(inp('oligo_' + name.replace('-', '_'), name + ' oligo', K.OLIGO,
                          adapter_src, state=view))
    anneal_cond = inp('anneal_conditions', '5 µM each oligo in 40 µL low TE with 100 mM NaCl; '
                      '85 °C 3 min, cool to 20 °C, 12 h at room temperature', K.CONDITION, adapter_src)
    quad = g.product('quadruplex', 'Methyl-CODEC quadruplex adapter, index set 1', K.ADAPTER,
                     state=quadruplex())
    step('anneal_adapter', 'Assemble the four methylated oligos into the quadruplex adapter',
         S.HYBRIDIZATION, ((stocks[0], R.TEMPLATE), *((s, R.STRUCTURAL) for s in stocks[1:]),
                           (anneal_cond, R.CONDITION)), (quad,), adapter_src)
    diluent = inp('adapter_diluent', 'Fresh dilution to 500 nM', K.CONDITION, SUPP)
    adapter = g.product('adapter', 'Quadruplex adapter at 500 nM', K.ADAPTER, state=quad.state)
    step('dilute_adapter', 'Dilute the quadruplex for ligation', S.GENERIC,
         ((quad, R.TEMPLATE), (diluent, R.CONDITION)), (adapter,), SUPP, changes_molecule=False)

    lig_src = SUPP + ', Adaptor ligation; Supplementary Figure S1A'
    ligase = inp('ligase', 'Ultra II Ligation Master Mix and Ligation Enhancer', K.CATALYST, lig_src)
    deadenylase = inp('deadenylase', '5′-deadenylase (NEB M0331S, 3 µL)', K.CATALYST, lig_src)
    lig_cond = inp('ligation_conditions', '2.5 µL adapter; 20 °C for 1 h', K.CONDITION, lig_src)
    ligated = g.product('ligated', 'Insert sealed into the quadruplex at both ends', K.MOLECULAR,
                        state=ligated_scene(tailed_clean.state))
    byproducts = g.product('ligation_byproducts', 'Unligated DNA and other ligation byproducts',
                           K.MOLECULAR, inferred=True)
    p5_view, = reported_adapter_end(
        'adap5-1 arm', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        body_sequence=il.P5 + SID5, statement='Table S1 prints the phosphorothioate-linked 3′ T.').scenes
    p7_view, = reported_adapter_end(
        'adap7-1 arm', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        body_sequence=il.P7 + SID7, statement='Table S1 prints the phosphorothioate-linked 3′ T.').scenes
    p5_end, = p5_view.overhangs
    p7_end, = p7_view.overhangs
    top_dA = next(e for e in tailed_clean.state.overhangs if e.strand == 'top')
    bottom_dA = next(e for e in tailed_clean.state.overhangs if e.strand == 'bottom')
    step('ligate', 'Ligate the quadruplex to both ends of the insert', S.LIGATION,
         ((tailed_clean, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
          (deadenylase, R.CATALYST), (lig_cond, R.CONDITION)), (ligated, byproducts), lig_src,
         geometry=AdapterLigationGeometry.known(
             'cohesive', tailed_clean.state, adapter.state, p5_view, p7_view,
             contact_pairs=((p5_end, bottom_dA), (p7_end, top_dA)),
             statement='Supplementary Figure S1A draws the dT-tailed quadruplex on both insert ends. '
                       'Each adap 3′ T pairs with a genomic 3′ dA; the 5′-phosphorylated brid '
                       'oligos abut the dA ends and are sealed to them.'))
    g.mark_terminal(Terminal(byproducts.id, Disposition.UNRESOLVED,
                             'Supplementary Table S2 counts intermolecular and other byproduct reads; '
                             'their physical removal is not assigned.'))
    x = cleanup('ligation_clean', ligated, '0.9× AMPure XP, elution in 40 µL low TE', lig_src)

    user_src = (SUPP + ', 1.5 µL USER (NEB M5505) after ligation; NEB E7645 v7.0 manual step 2.5 '
                '(USER opens the NEBNext hairpin adaptor)')
    user = inp('user', 'USER enzyme (1.5 µL), 37 °C for 30 min', K.CATALYST, user_src)
    user_treated = g.product('user_treated', 'USER-treated ligation product', K.MOLECULAR,
                             state=x.state)
    step('user_treat', 'Carry the ligation product through the kit USER treatment', S.GENERIC,
         ((x, R.TEMPLATE), (user, R.CATALYST)), (user_treated,), user_src, changes_molecule=False,
         reason='Table S1 prints no deoxyuridine in the four quadruplex oligos, so the drawn '
                'adapter has no designed USER site. The step is the kit step for the uracil-loop '
                'NEBNext adaptor, retained with the quadruplex.')
    x = user_treated

    ext_src = METHODS + ', line 87 and Figure 1A caption (line 145); Supplementary Figure S1A'
    phi29 = inp('phi29', 'Phi29 DNA polymerase (NEB M0269L) in Phi29 buffer', K.CATALYST, ext_src)
    ext_cond = inp('extension_conditions', '30 °C for 20 min', K.CONDITION, ext_src)
    nts = [inp(f'nt_{i}', base, K.MOLECULAR, ext_src)
           for i, base in enumerate(('dATP', 'dTTP', 'dGTP', '5-hydroxymethyl-dCTP'))]
    linked = g.product('linked', 'Linked duplex: each chain joins one original strand to a copy of the other',
                       K.MOLECULAR, state=linked_duplex(tailed_clean.state))
    step('extend', 'Extend both bridge 3′ ends across the opposite chain with conversion-resistant dCTP',
         S.EXTENSION, ((x, R.TEMPLATE), (phi29, R.CATALYST), (ext_cond, R.CONDITION),
                       *((n, R.NUCLEOTIDES) for n in nts)), (linked,), ext_src)
    x = cleanup('extension_clean', linked, '0.75× AMPure XP, elution in 28 µL', ext_src)

    conv_src = SUPP + ', Enzymatic methyl-conversion (NEBNext Methyl-seq Conversion Module)'
    tet2 = inp('tet2', 'TET2 enzyme (4 µL) with oxidation supplement', K.CATALYST, conv_src)
    bgt = inp('bgt', 'Oxidation enhancer (BGT, 1 µL)', K.CATALYST, conv_src)
    ox_cond = inp('oxidation_conditions', 'TET2 buffer, DTT (printed “1 DTT”), diluted Fe(II); '
                  '37 °C for 1 h', K.CONDITION, conv_src)
    protected = g.product('protected', 'Linked duplex with oxidized 5mC and glucosylated 5hmC',
                          K.MOLECULAR, state=x.state)
    step('protect', 'Oxidize 5mC and glucosylate the copied 5hmC', S.CHEMICAL_CONVERSION,
         ((x, R.TEMPLATE), (tet2, R.CATALYST), (bgt, R.CATALYST), (ox_cond, R.CONDITION)),
         (protected,), conv_src)
    stop = inp('stop_reagent', 'Stop Reagent (1 µL), 37 °C for 30 min', K.CONDITION, conv_src)
    stopped = g.product('stopped', 'Stopped oxidation reaction', K.MOLECULAR, state=x.state)
    step('stop', 'Stop the oxidation', S.QUENCHING, ((protected, R.TEMPLATE), (stop, R.CONDITION)),
         (stopped,), conv_src, changes_molecule=False)
    x = cleanup('oxidation_clean', stopped, '0.75× AMPure XP, elution in 16 µL', conv_src)
    formamide = inp('formamide', '4 µL formamide; 85 °C for 10 min, then ice', K.CONDITION, conv_src)
    sep = g.product('separated', 'Two separated single strands, each still linked', K.MOLECULAR,
                    state=separated(x.state))
    step('denature', 'Separate the two linked chains', S.THERMAL_TREATMENT,
         ((x, R.TEMPLATE), (formamide, R.CONDITION)), (sep,), conv_src)
    apobec = inp('apobec', 'APOBEC (1 µL) with APOBEC buffer and BSA', K.CATALYST, conv_src)
    deam_cond = inp('deamination_conditions', '37 °C for 3 h', K.CONDITION, conv_src)
    conv = g.product('converted', 'Converted strands: unprotected C read as U', K.MOLECULAR,
                     state=converted(sep.state), inferred=True)
    step('deaminate', 'Deaminate unprotected cytosine to uracil', S.CHEMICAL_CONVERSION,
         ((sep, R.TEMPLATE), (apobec, R.CATALYST), (deam_cond, R.CONDITION)), (conv,), conv_src)
    x = cleanup('converted_clean', conv, '0.75× AMPure XP, elution in 16 µL', conv_src)

    pcr_src = (METHODS + ', line 95; Supplementary Methods, Library amplification; '
               'Roche KR0408 v8.17 (KK2623 targets P5 and P7)')
    mix = inp('primer_mix', 'KAPA Library Amplification Primer Mix KK2623 (5 µL)', K.MOLECULAR, pcr_src)
    p5 = g.product('primer_p5', 'Inferred P5 primer in KK2623', K.OLIGO, state=KAPA_P5, inferred=True)
    p7 = g.product('primer_p7', 'Inferred P7 primer in KK2623', K.OLIGO, state=KAPA_P7, inferred=True)
    step('primer_inventory', 'Identify the two primers in the supplied mix', S.GENERIC,
         ((mix, R.TEMPLATE),), (p5, p7), pcr_src, changes_molecule=False)
    reviewed.extend(('primer_p5', 'primer_p7'))
    q5u = inp('q5u', 'Q5U Hot Start High-Fidelity DNA Polymerase (reported 25 µL)', K.CATALYST, pcr_src)
    pcr_cond = inp('pcr_conditions', '8–10 cycles of 98 °C 20 s, 60 °C 30 s, 65 °C 2 min; '
                   '65 °C 5 min', K.CONDITION, pcr_src)
    amplified = g.product('amplified', 'Amplified Methyl-CODEC library (product 1 class shown)',
                          K.LIBRARY, state=library_construct(x.state, 'product 1'), inferred=True)
    step('pcr', 'Amplify both converted strand classes; template U is copied as T', S.PCR,
         ((x, R.TEMPLATE), (p5, R.STRUCTURAL), (p7, R.STRUCTURAL), (q5u, R.CATALYST),
          (pcr_cond, R.CONDITION)), (amplified,), pcr_src,
         geometry=StrandPCRGeometry(x.state, (
             PCRStrandContact('product 1', 'primer_p7', KAPA_P7, len(KAPA_P7.top())),
             PCRStrandContact('product 2', 'primer_p5', KAPA_P5, len(KAPA_P5.top()))),
             'Each converted strand ends in a protected copy of the opposite flow-cell arm: '
             'the inferred P7 primer pairs at the 3′ end of product 1 and the P5 primer at '
             'the 3′ end of product 2. The partner primer then binds the copied first arm.'))
    x = amplified
    for i, (label, final) in enumerate((('First 0.65× AMPure XP purification', False),
                                        ('Second 0.65× AMPure XP purification, 20 µL elution', True))):
        x = cleanup(f'pcr_clean_{i + 1}', x, label, SUPP + ', Library amplification')
    qc_src = METHODS + ', line 95'
    qc = g.product('library_qc', 'Analytical library aliquot', K.QC, state=x.state)
    stock = g.product('library_stock', 'Retained Methyl-CODEC library', K.LIBRARY, state=x.state)
    step('allocate_qc', 'Reserve an analytical aliquot', S.SPLIT, ((x, R.TEMPLATE),), (qc, stock),
         qc_src, changes_molecule=False)
    qubit = inp('qubit', 'Qubit and Agilent High Sensitivity DNA assays', K.CONDITION, qc_src)
    measured = g.product('measured_qc', 'Library quantity and size', K.QC, state=qc.state)
    step('measure_qc', 'Quantify and size the analytical aliquot', S.GENERIC,
         ((qc, R.TEMPLATE), (qubit, R.CONDITION)), (measured,), qc_src, changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material only.'))
    run_src = METHODS + ', line 99 (NA12878 samples)'
    run = inp('novaseq', 'NovaSeq S4, 2 × 169, no index cycles', K.CONDITION, run_src)
    loaded = g.product('library', 'NA12878 Methyl-CODEC library loaded for paired reads',
                       K.LIBRARY, state=stock.state, inferred=True)
    step('load', 'Load the retained library', S.GENERIC, ((stock, R.TEMPLATE), (run, R.CONDITION)),
         (loaded,), run_src, changes_molecule=False)
    g.sequence(loaded, SequencingPlan(
        library=loaded.state, primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 169, 'Read 2': 169},
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'}))

    # annotations
    g.annotate(DetailView('ligate', 'Quadruplex adapter, index set 1 (Table S1)',
                          'Three printed duplexes hold the four oligos: each brid 5′ end pairs with '
                          'its adap inline index, and the two brid bridge cores pair with each other. '
                          'All C in the P5/P7 arms, brid index complements and read sites are 5mC; '
                          'the adap inline indexes, spacers and cores are unmodified.',
                          state=quad.state))
    g.annotate(DetailView('pcr', 'INFERRED — amplified product 2 class',
                          'The other linked chain gives the reciprocal library: Read 2 now reads the '
                          'protected copy and Read 1 the converted original bottom strand.',
                          state=product2_p5_left(conv.state)))
    g.annotate(SourceDiscrepancy(
        'pcr', 'Volume of converted DNA entering library PCR',
        (SourceClaim('Published Methods, Library amplification (PMC12135180 line 95)',
                     '20 µL Methyl-CODEC library molecules enter PCR.'),
         SourceClaim('Published Supplementary Methods, APOBEC deamination',
                     'The converted DNA is eluted in 16 µL after the final 0.75× cleanup.')),
        'The model carries the recovered converted DNA into PCR.',
        'Both values describe the handoff from the post-conversion cleanup to PCR.',
        'Any dilution or added volume between the two is not reported.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy(
        'pcr', 'Q5U polymerase volume and catalogue number',
        (SourceClaim('Published Methods, Library amplification (PMC12135180 line 95)',
                     '25 µL Q5U Hot Start High-Fidelity DNA Polymerase (NEB M0515).'),
         SourceClaim('NEB M0515 product instructions, General PCR reaction setup',
                     'M0515 is a polymerase supplied with a separate reaction buffer, to which '
                     'nucleotides are added separately.')),
        'The model shows the Q5U polymerase as the PCR catalyst without a formulation.',
        'A 25 µL volume matches a 2× master-mix format rather than the named M0515 enzyme.',
        'The exact Q5U formulation used is not reported.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy(
        'protect', 'DTT amount printed without a unit',
        (SourceClaim('Published Supplementary Methods, Enzymatic methyl-conversion',
                     'The oxidation recipe lists “1 DTT” with no unit.'),
         SourceClaim('Published Supplementary Methods, same sentence',
                     'Every other component of the recipe is given in µL.')),
        'The model lists DTT as an oxidation component without an amount.',
        'The missing unit affects only the reaction recipe, not the drawn molecules.',
        'The intended DTT amount is not stated.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(Highlight('library', 'Which preparation and adapter set is drawn',
                         'The route is the NA12878 library copied with 5-hydroxymethyl-dCTP. Table S1 '
                         'prints three index sets; set 1 is drawn, and the sample-to-set assignment '
                         'is not reported. Its inline indexes match the read starts observed in the '
                         'separately archived NA12878 5mC library (see the research notes). The '
                         'HCT116 libraries use NovaSeq X with 8 index cycles and 161-base reads.',
                         slot=AnnotationSlot.AFTER_WORKFLOW))

    g.add_source_item(SourceItem(
        'adapter_assembly', 'Quadruplex adapter assembly, seals and Phi29 linkage',
        TABLE_S1 + '; Supplementary Figure S1A; Methods line 87'))
    g.cover_source_item(SourceCoverage('adapter_assembly', 'modelled', target='extend'))
    g.add_source_item(SourceItem(
        'user_step', 'USER treatment after ligation', user_src))
    g.cover_source_item(SourceCoverage('user_step', 'modelled', target='user_treat'))
    g.add_source_item(SourceItem(
        'pcr_handoff', 'Converted DNA handoff and KK2623 amplification', pcr_src))
    g.cover_source_item(SourceCoverage('pcr_handoff', 'modelled', target='pcr'))
    reviewed.append('library')
    g.declare_reviewed_scope(reviewed, AUTHORITY)
    return g


# ---------------------------------------------------------------- page
def render_page():
    from chemdraw import protocol_graph_panels
    from batch_page import oligo_rows
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    readout = SequencingReadout(
        'library',
        caption='INFERRED — amplified product 1 class with outward Read 1 and Read 2 contacts',
        note=('Index set 1 of Supplementary Table S1 is drawn. INFERRED — the KK2623 amplification '
              'primers and TruSeq sequencing primers are standard Illumina chemistry, and the '
              'converted bases outside the representative sites follow from the unmodified C '
              'printed in Table S1.'),
        reads=(
            SourceRead('Read 1', plan.read_lengths['Read 1'],
                       'UMI5, inline index 5, adapter T, then the protected copy of the original '
                       'bottom strand (product 1) or the converted original bottom strand (product 2).',
                       'extract_then_include'),
            SourceRead('Read 2', plan.read_lengths['Read 2'],
                       'UMI7, inline index 7, adapter T, then the converted original top strand '
                       '(product 1) or the protected copy of the original top strand (product 2).',
                       'extract_then_include'),
        ),
        after_html=(
            '<p>The NA12878 libraries were sequenced with no index cycles. Each read pair covers '
            'both strands of one original duplex. Aligning the protected and converted mates calls '
            'cytosine methylation:</p>'
            '<table><caption>Cytosine calls in the aligned overlap</caption><thead><tr>'
            '<th scope="col">Product</th><th scope="col">Protected base</th>'
            '<th scope="col">Unmethylated</th><th scope="col">Methylated</th>'
            '</tr></thead><tbody>'
            '<tr><th scope="row">1</th><td>C</td><td>Converted T</td><td>Converted C</td></tr>'
            '<tr><th scope="row">2</th><td>G</td><td>Converted A</td><td>Converted G</td></tr>'
            '</tbody></table>'
            '<p>5mC and 5hmC both give the methylated call. UMIs contain no C, so conversion '
            'leaves them intact for deduplication.</p>'),
    )
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        info(f'Defining source: <a href="https://doi.org/{DOI}">Liu et al., Nucleic Acids '
             'Research (2025)</a>.'),
        '<p>Methyl-CODEC links each original DNA strand to a copy of its partner made with '
        'conversion-resistant 5-hydroxymethyl-dCTP. Enzymatic conversion then turns unmethylated '
        'C into U only in the original strands, so one read pair reports the genetic sequence '
        'from the protected copy and the methylation state from the converted original. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        info('INFERRED — inserts are drawn with one unmodified C on each original strand. Bases '
             'converted outside those sites follow from the unmodified C printed in Table S1. '
             'The KK2623 primers are drawn as standard P5/P7 amplification primers.'),
        AnnotationSlot.INTRO,
        '<h2>From genomic DNA to the linked, converted library</h2>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ('ligated', 'end_clean_kept'),
            ('linked', 'user_treated'),
            ('separated', 'oxidation_clean_kept'),
            ('converted', 'separated'),
            ('amplified', 'converted_clean_kept'),
        )),
        readout,
        '<details><summary>Quadruplex adapter oligo orders (Table S1, set 1)</summary><seq>',
        *oligo_rows(oligos()),
        '</seq></details>',
        AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</div>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    c = Check()
    g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    lib = g.materials['library'].state
    top = lib.top()
    c('Library has P5 and P7 ends', (top.startswith(il.P5), top.endswith(revcomp(il.P7))), (True, True))
    for role, sid in (('R1', SID5), ('R2', SID7)):
        site = sp.locate(lib, sp.TRUSEQ[role], n=22)
        c(f'{role} reads UMI, inline index and T', site.reads.upper()[3:22] if site else None, sid + 'T')
    linked = g.materials['linked'].state
    p1 = ''.join(s.top for s in linked.strands['product 1'].segs)
    p2 = ''.join(s.top for s in linked.strands['product 2'].segs)
    norm = lambda t: t.upper().replace('D', 'N').replace('H', 'N')
    c('The two linked chains are complementary', norm(p2), norm(revcomp(norm(p1))))
    conv = g.materials['converted'].state.strands['product 1'].segs
    c('Representative original C becomes U; its protected copy stays C',
      [s.top for s in conv if 'C on the original top strand' in s.name],
      ['U', 'C'])
    c('Page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
