"""ProtSeq barcode-cycle sequencing (BCS), DNA-DNA six-cycle chain built on a MiSeq flow cell.

Sources: published iScience 25:103586 (2022) article (PMC8717419), STAR Methods
"DNA BCS methods (1, 6 cycle)", "Barcoded-binder library preparation", "Barcoded-binder library
incubation, binder barcode ligation, and restriction digest", "NGS sequencing", and
Supplementary Tables S1-S4 (mmc1.pdf). Representative molecule: foundation Fd7 and Table S4
Binder 10 with DNA Target 10; the foundation-target and binder-target assignments of the
measured six-cycle run (Tables S6, S7) are not drawn.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SourceCoverage, SequencingPlan, Terminal, Disposition,
                            AnnotationSlot, SourceDiscrepancy, SourceClaim)
from page import head, info
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp

PAGE_FILE = 'chem.html'
TITLE = 'ProtSeq — DNA barcode-cycle sequencing on a flow cell'
SOURCE = ('Published iScience 25:103586 (2022), doi:10.1016/j.isci.2021.103586, PMC8717419 STAR Methods '
          'and Supplementary Tables S1-S4')

P7 = il.P7
# Supplementary Table S2, verbatim.
FC = ('CATCAGCTCGCAGTCGATCTCGTATGCCGTCTTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCAGCCACCGCCAACCATCC')
RC = ('ATTATCCACGTGCATCTAAGATCTCGTATGCCGTCTTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGGATGGTTGGCGGTGGCTGG')
FD7 = 'CGACTGCGAGCTGATGGCCTTGATGATAACG'
UNIVERSAL_BRIDGE_5 = 'CTGCGCCTATAGGAATTCGTTATC'
UNIVERSAL_BRIDGE_3 = 'GGACACGGCCGTTATC'
N_NITIND = 12
RESTRICTION_BRIDGE = 'CTGCGCCTATACGAATTCGTTATC'
# Supplementary Table S4, verbatim (5′ phosphate; lowercase T spacer in the table).
BINDER10 = 'TCTTGGTAGATAACGAATTCGTATAGGCGCAGTTTTTATACATGGAATCCTAT'
TARGET10 = 'CTTAGATGCACGTGGATAATTTTTTTTTTTTTTTTTTTTTTTTTTATAGGATTCC'
NGS_ADAPTER = 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT'
NGS_BRIDGE = 'TTCCGATCTCGTTA'
CONSENSUS = 'GATAACG'
CYCLES = 6
assert len(FC) == len(RC) == 100 and FC[16:36] == RC[20:40] == revcomp(P7[4:])
assert FC[-20:] == revcomp(RC[-20:]) and FC[:16] == revcomp(FD7[:16]) and RC[:20] == revcomp(TARGET10[:20])
assert FD7.endswith(CONSENSUS) and BINDER10[8:32].startswith(CONSENSUS)
assert revcomp(RESTRICTION_BRIDGE) == BINDER10[8:32]
assert BINDER10.endswith(revcomp(TARGET10[-10:])) and NGS_ADAPTER[:29] + il.P5_RC == NGS_ADAPTER

FOUNDATION_ID = feature('protseq.foundation', 'feature_barcode', 'whitelist',
                        whitelist='Supplementary Table S2 foundation barcodes, Fd7 to Fd43',
                        note='Foundation identity that marks one target-foundation pair; not a cell barcode or UMI.')


def _cycle_feature(k):
    return feature('protseq.binder_cycle%d' % k, 'feature_barcode', 'unknown',
                   note='Cycle-%d binder barcode. The barcode of each binder and cycle in the measured six-cycle '
                        'run is not in the tables read (Tables S6 and S7 not inspected).' % k)


def _binder_barcode(k):
    if k == 1:
        return Segment('cycle 1 binder barcode (Binder 10 example)', BINDER10[:8],
                       feature=_cycle_feature(1))
    return Segment('cycle %d binder barcode' % k, 'N' * 8, placeholder=True, feature=_cycle_feature(k))


def _seg(name, seq, tag=None, **kw):
    return Segment(name, seq, tag, **kw)


def foundation_chain_segments(cycles=0, *, p7_split=False):
    """5'→3': chip P7 oligo, foundation, then one barcode + consensus per completed cycle."""
    segs = ([_seg('chip P7 oligo, 5′ end', P7[:4], 'p7'), _seg('chip P7 oligo, 3′ 20 bases', P7[4:], 'p7')]
            if p7_split else [_seg('chip P7 oligo', P7, 'p7')])
    segs += [_seg('foundation base', FD7[:16]),
             Segment('foundation barcode (Fd7 example)', FD7[16:24], feature=FOUNDATION_ID),
             _seg('foundation consensus', CONSENSUS)]
    for k in range(1, cycles + 1):
        segs += [_binder_barcode(k), _seg('cycle %d consensus' % k, CONSENSUS)]
    return segs


def target_chain_segments(*, p7_split=False):
    segs = ([_seg('target chip P7 oligo, 5′ end', P7[:4], 'p7'),
             _seg('target chip P7 oligo, 3′ 20 bases', P7[4:], 'p7')] if p7_split
            else [_seg('target chip P7 oligo', P7, 'p7')])
    segs += [_seg('target cololinker-pairing region', TARGET10[:20]),
             _seg('target T spacer', TARGET10[20:-10]),
             _seg('target binding site (Target 10)', TARGET10[-10:])]
    return segs


def cololinker_segments():
    fc = [_seg('FC foundation arm', FC[:16]), _seg('FC P7 arm', FC[16:36]),
          _seg('FC poly-T spacer', FC[36:80]), _seg('FC RC arm', FC[80:])]
    rc = [_seg('RC target arm', RC[:20]), _seg('RC P7 arm', RC[20:40]),
          _seg('RC poly-T spacer', RC[40:80]), _seg('RC FC arm', RC[80:])]
    return fc, rc


def unit_scene(stage):
    """Sequencing unit: FC and RC link foundation and target; stage adds chip P7 oligos."""
    fc, rc = cololinker_segments()
    sc = Scene()
    sc.strand('forward cololinker', fc, label='Forward cololinker (FC)')
    sc.anneal('reverse cololinker', rc, to='forward cololinker', pair=('RC FC arm', 'FC RC arm'),
              label='Reverse cololinker (RC)')
    if stage == 'hybridized':
        fd = [_seg('foundation base', FD7[:16]),
              Segment('foundation barcode (Fd7 example)', FD7[16:24], feature=FOUNDATION_ID),
              _seg('foundation consensus', CONSENSUS)]
        sc.anneal('foundation', fd, to='forward cololinker', pair=('foundation base', 'FC foundation arm'),
                  mod5='p', label='Foundation Fd7 (example)')
        tg = [_seg('target cololinker-pairing region', TARGET10[:20]),
              _seg('target T spacer', TARGET10[20:-10]),
              _seg('target binding site (Target 10)', TARGET10[-10:])]
        sc.anneal('target', tg, to='reverse cololinker',
                  pair=('target cololinker-pairing region', 'RC target arm'), mod5='p',
                  label='DNA Target 10 (example)')
        return sc
    a = foundation_chain_segments(0, p7_split=True)
    b = target_chain_segments(p7_split=True)
    if stage == 'docked':
        # Free 5′-phosphorylated foundation and target next to chip oligos.
        sc.anneal('foundation', a[2:], to='forward cololinker',
                  pair=('foundation base', 'FC foundation arm'), mod5='p', label='Foundation Fd7 (example)')
        sc.anneal('chip P7 oligo A', a[:2], to='forward cololinker',
                  pair=('chip P7 oligo, 3′ 20 bases', 'FC P7 arm'), unpaired=(a[0].name,),
                  label='Chip P7 oligo A')
        sc.anneal('target', b[2:], to='reverse cololinker',
                  pair=('target cololinker-pairing region', 'RC target arm'), mod5='p',
                  label='DNA Target 10 (example)')
        sc.anneal('chip P7 oligo B', b[:2], to='reverse cololinker',
                  pair=('target chip P7 oligo, 3′ 20 bases', 'RC P7 arm'), unpaired=(b[0].name,),
                  label='Chip P7 oligo B')
        return sc
    if stage == 'ligated':
        sc.anneal('foundation chain', a, to='forward cololinker',
                  pair=('chip P7 oligo, 3′ 20 bases', 'FC P7 arm'), unpaired=(a[0].name,),
                  label='Chip P7 oligo A joined to the foundation')
        sc.junction('foundation chain', 'chip P7 oligo, 3′ 20 bases', 'foundation base', 'ligation')
        sc.anneal('target chain', b, to='reverse cololinker',
                  pair=('target chip P7 oligo, 3′ 20 bases', 'RC P7 arm'), unpaired=(b[0].name,),
                  label='Chip P7 oligo B joined to the target')
        sc.junction('target chain', 'target chip P7 oligo, 3′ 20 bases', 'target cololinker-pairing region',
                    'ligation')
        return sc
    raise ValueError(stage)


def chains_scene(cycles, *, fragment=False):
    sc = Scene()
    sc.strand('foundation chain', foundation_chain_segments(cycles), label='Foundation chain on the chip',
              mod5='chip')
    sc.strand('target chain', target_chain_segments(), label='Target on the chip', mod5='chip')
    if fragment:
        rel = [_seg('released binder spacer tail', BINDER10[8 + 7:32]), _seg('released binder T spacer', 'TTTTT'),
               _seg('released binder arm, unpaired part', BINDER10[-16:-10]),
               _seg('released binder arm', BINDER10[-10:])]
        sc.anneal('released binder body', rel, to='target chain',
                  pair=('released binder arm', 'target binding site (Target 10)'),
                  label='Released binder body still annealed to the target')
    return sc


def binder_segments(k):
    return [_binder_barcode(k),
            _seg('binder spacer, EcoRI half', BINDER10[8:20]),
            _seg('binder spacer, base opposite the bridge mismatch', BINDER10[20]),
            _seg('binder spacer, 3′ part', BINDER10[21:32]),
            _seg('binder T spacer', BINDER10[32:37]),
            _seg('binder arm, unpaired part', BINDER10[37:43]),
            _seg('binder arm, paired part', BINDER10[43:])]


def bridge_segments():
    a = UNIVERSAL_BRIDGE_5
    return [_seg('bridge, 5′ part', a[:11]),
            _seg('bridge mismatch base', a[11]),
            _seg('bridge, restriction-spacer part', a[12:]),
            Segment('bridge 12 × 5-nitroindole', 'X' * N_NITIND, placeholder=True,
                    note='Twelve 5-nitroindole residues, a universal base that pairs any base.'),
            _seg('bridge ligation-spacer part', UNIVERSAL_BRIDGE_3[:9]),
            _seg('bridge consensus-binding overhang', UNIVERSAL_BRIDGE_3[9:])]


def bound_scene(k, *, ligated=False):
    sc = Scene()
    ch = foundation_chain_segments(k - 1)
    bi = binder_segments(k)
    br = bridge_segments()
    unp = ('bridge mismatch base', 'bridge 12 × 5-nitroindole', 'bridge ligation-spacer part')
    if not ligated:
        sc.strand('binder', bi, label='Barcoded binder (Table S4 Binder 10 example)', mod5='p')
        sc.anneal('bridge', br, to='binder', pair=('bridge, restriction-spacer part', 'binder spacer, EcoRI half'),
                  unpaired=unp, label='Universal bridge')
        sc.anneal('foundation chain', ch, to='bridge', pair=(ch[-1].name, 'bridge consensus-binding overhang'),
                  label='Foundation chain on the chip', mod3='OH')
        sc.anneal('target chain', target_chain_segments(), to='binder',
                  pair=('target binding site (Target 10)', 'binder arm, paired part'),
                  label='Target on the chip')
        return sc
    # After ligation the binder continues the chain; the bridge window is shown unpaired.
    sc.strand('chain', ch + bi, label='Foundation chain continued by the binder', mod5='chip')
    sc.junction('chain', ch[-1].name, bi[0].name, 'ligation')
    sc.anneal('bridge', br, to='chain', pair=('bridge, restriction-spacer part', 'binder spacer, EcoRI half'),
              unpaired=unp + ('bridge consensus-binding overhang',), label='Universal bridge')
    sc.anneal('target chain', target_chain_segments(), to='chain',
              pair=('target binding site (Target 10)', 'binder arm, paired part'),
              label='Target on the chip')
    return sc


def adapter_scene():
    sc = Scene()
    ch = foundation_chain_segments(CYCLES)
    ad = [_seg('NGS adapter, 9 bases paired by the bridge', NGS_ADAPTER[:9], 'r1'),
          _seg('NGS adapter, Read 1 site complement', NGS_ADAPTER[9:33], 'r1'),
          _seg('NGS adapter, P5 complement', NGS_ADAPTER[33:], 'p5')]
    sc.strand('chain', ch + ad, label='Chain joined to the NGS adapter', mod5='chip')
    sc.junction('chain', ch[-1].name, ad[0].name, 'ligation')
    return sc


def ngs_contact_scene():
    """Bridge 9/5 pairs the first nine adapter bases and the last five chain bases."""
    sc = Scene()
    tail = Segment('chain 3′ consensus, 5 bases paired by the bridge', CONSENSUS[2:])
    sc.strand('adapter', [Segment('NGS adapter, 9 bases paired by the bridge', NGS_ADAPTER[:9], 'r1'),
                          Segment('NGS adapter, rest', NGS_ADAPTER[9:], 'r1')],
              label='Universal NGS adapter', mod5='p')
    sc.anneal('NGS bridge', [Segment('bridge arm for the adapter', NGS_BRIDGE[:9]),
                             Segment('bridge arm for the chain', NGS_BRIDGE[9:])], to='adapter',
              pair=('bridge arm for the adapter', 'NGS adapter, 9 bases paired by the bridge'),
              label='NGS adapter bridge (9/5)')
    sc.anneal('chain end', [Segment('chain 3′ end, upstream', 'N' * 6, placeholder=True), tail],
              to='NGS bridge', pair=(tail.name, 'bridge arm for the chain'), label='Chain 3′ end',
              mod3='OH')
    return sc


def _splinted(scene, strand, first, statement):
    """Geometry for a bridge-held ligation; the marked end is the 5′-phosphate that is joined."""
    scene.ligation_end(strand, first, kind='splinted', polarity='5-prime', owner='adapter',
                       text='5′ phosphate end joined by ligase')
    return AdapterLigationGeometry.known('splinted', scene, statement=statement)


def final_library():
    segs = foundation_chain_segments(CYCLES)
    return Construct(segs + [Segment('NGS adapter, Read 1 site complement', NGS_ADAPTER[:33], 'r1'),
                             Segment('NGS adapter, P5 complement', NGS_ADAPTER[33:], 'p5')],
                     name='INFERRED chip-bound BCS barcode chain')


def bi_first(k):
    return binder_segments(k)[0].name


def _oligo(name, seq, *, mod5=''):
    sc = Scene()
    sc.strand(name, [Segment(name, seq)], label=name, mod5=mod5)
    return sc


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    s_unit = 'STAR Methods, DNA BCS methods: Foundation hybridization; Supplementary Table S2'
    s_chip = 'STAR Methods, DNA BCS methods: Foundation ligation and blocking'
    s_cycle = ('STAR Methods, Barcoded-binder library preparation, incubation, binder barcode ligation, '
               'and restriction digest; Supplementary Table S4')
    s_ngs = 'STAR Methods, NGS sequencing'

    def cond(key, label, source):
        return g.input(key, label, K.CONDITION, source=source)

    def wash(key, x, label, selection, source, kept_state=None):
        sel = g.input(key + '_selection', selection, K.SELECTION, source=source)
        kept = g.product(key + '_kept', label, K.MOLECULAR, state=kept_state if kept_state is not None else x.state)
        waste = g.product(key + '_waste', 'Material removed in ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste), source=source)
        g.discard(waste, 'Washed from the chip; the source does not quantify what remains.')
        return kept

    def atp(key, source):
        return g.input(key, 'ATP and PEG of the T4 Blunt/TA ligase master mix', K.MOLECULAR, source=source)

    fc_in = g.input('fc', 'Forward cololinker FC (Table S2)', K.OLIGO, state=_oligo('FC', FC), source=s_unit)
    rc_in = g.input('rc', 'Reverse cololinker RC (Table S2)', K.OLIGO, state=_oligo('RC', RC), source=s_unit)
    fd_in = g.input('foundation', 'Foundation Fd7 (Table S2 example; the run\'s foundations are Fd7 to Fd43)',
                    K.OLIGO, state=_oligo('Fd7', FD7, mod5='p'), source=s_unit)
    tg_in = g.input('target', 'DNA Target 10 (Table S4 example)', K.OLIGO, primary=True, state=_oligo('Target 10', TARGET10, mod5='p'), source=s_unit)
    anneal_c = cond('hybridize_program', 'Staged 95 °C to 25 °C hybridization', s_unit)
    unit = g.product('unit', 'Foundation and target linked by FC and RC', K.MOLECULAR,
                     state=unit_scene('hybridized'))
    g.react('hybridize', 'Hybridize the foundation and the target to the cololinkers', S.HYBRIDIZATION,
            ((fc_in, R.TEMPLATE), (rc_in, R.STRUCTURAL), (fd_in, R.STRUCTURAL), (tg_in, R.STRUCTURAL),
             (anneal_c, R.CONDITION)), (unit,), source=s_unit)

    chip = g.input('chip', 'MiSeq v2 flow-cell surface with grafted P7 oligos', K.MOLECULAR,
                   state=_p7_scene(), source=s_chip)
    docked = g.product('docked', 'Unit docked on two neighbouring chip P7 oligos', K.MOLECULAR,
                       state=unit_scene('docked'))
    g.react('dock', 'Dock the cololinkers on two chip P7 oligos', S.BINDING,
            ((unit, R.TEMPLATE), (chip, R.STRUCTURAL)), (docked,), source=s_chip)
    ligase = g.input('foundation_ligase', 'T4 DNA ligase (Blunt/TA master mix)', K.CATALYST, source=s_chip)
    lig_c = cond('foundation_ligation_condition', 'Ligation incubation', s_chip)
    tethered = g.product('tethered', 'Foundation and target ligated to the chip P7 oligos', K.MOLECULAR,
                         state=unit_scene('ligated'))
    g.react('seed', 'Ligate the foundation and the target to the chip oligos', S.LIGATION,
            ((docked, R.TEMPLATE), (atp('foundation_atp', s_chip), R.STRUCTURAL), (ligase, R.CATALYST),
             (lig_c, R.CONDITION)), (tethered,),
            geometry=_splinted(unit_scene('docked'), 'foundation', 'foundation base',
                               'Table S2 foundation and target 5′ phosphates sit next to the 3′ ends of two '
                               'chip P7 oligos that the P7 arms of FC and RC hold; the nick is shown.'),
            source=s_chip)
    x = wash('seed_wash', tethered, 'Chip-tethered foundation and target after the formamide wash',
             '100% formamide wash that removes the cololinkers', s_chip, kept_state=chains_scene(0))
    block = g.input('block_oligos', 'Chip blocking oligos: P5 complement, P7 complement and POC tail '
                    'blocker (Table S1)', K.OLIGO, source=s_chip)
    blocked = g.product('blocked', 'Chip with exposed surface oligos and single-stranded DNA blocked',
                        K.MOLECULAR, state=chains_scene(0))
    g.react('block', 'Block exposed surface oligos and single-stranded DNA', S.BINDING,
            ((x, R.TEMPLATE), (block, R.STRUCTURAL)), (blocked,), source=s_chip)
    x = blocked

    for k in range(1, CYCLES + 1):
        binder = g.input('cycle%d_binder' % k, 'Barcoded DNA binder, cycle %d (Binder 10 drawn as the example)' % k,
                         K.OLIGO, state=_oligo('Binder 10', BINDER10, mod5='p') if k == 1 else None,
                         source=s_cycle)
        bridge = g.input('cycle%d_bridge' % k, 'Universal bridge, 12 × 5-nitroindole (Table S2)', K.OLIGO,
                         source=s_cycle)
        bind_c = cond('cycle%d_bind_condition' % k, 'Binder and bridge annealed, BSA added, chip incubation',
                      s_cycle)
        bound = g.product('cycle%d_bound' % k, 'Binder bridged to the foundation chain and bound to the target',
                          K.MOLECULAR, state=bound_scene(k), inferred=True)
        g.react('cycle%d_bind' % k, 'Bind the barcoded binder to its target and bridge it to the foundation',
                S.BINDING, ((x, R.TEMPLATE), (binder, R.STRUCTURAL), (bridge, R.STRUCTURAL),
                            (bind_c, R.CONDITION)), (bound,), source=s_cycle)
        bound = wash('cycle%d_wash' % k, bound, 'Chip after the unbound binders are washed out',
                     'Aptamer incubation buffer wash', s_cycle)
        lig = g.input('cycle%d_ligase' % k, 'T4 DNA ligase (Blunt/TA master mix)', K.CATALYST, source=s_cycle)
        lig_k = cond('cycle%d_ligation_condition' % k, 'Ligation incubation then CutSmart wash', s_cycle)
        joined = g.product('cycle%d_ligated' % k, 'Binder ligated to the foundation chain', K.MOLECULAR,
                           state=bound_scene(k, ligated=True), inferred=True)
        g.react('cycle%d_ligate' % k, 'Ligate the binder to the 3′ end of the foundation chain', S.LIGATION,
                ((bound, R.TEMPLATE), (atp('cycle%d_atp' % k, s_cycle), R.STRUCTURAL), (lig, R.CATALYST),
                 (lig_k, R.CONDITION)), (joined,),
                geometry=_splinted(bound_scene(k), 'binder', bi_first(k),
                                   'The universal bridge holds the binder against the foundation chain. '
                                   'The binder 5′ phosphate and chain 3′ end are 13 bases apart on the printed '
                                   'bridge (see the discrepancy notice).'),
                source=s_cycle)
        eco = g.input('cycle%d_ecori' % k, 'EcoRI', K.CATALYST, source=s_cycle)
        rbridge = g.input('cycle%d_restriction_bridge' % k, 'Restriction bridge, fully complementary to the '
                          'binder spacer (Methods)', K.OLIGO, source=s_cycle)
        dig_c = cond('cycle%d_digest_condition' % k, 'EcoRI digestion in CutSmart buffer', s_cycle)
        cut = g.product('cycle%d_digested' % k, 'Barcode and consensus kept on the chain; binder body released',
                        K.MOLECULAR, state=chains_scene(k, fragment=True), inferred=True)
        g.react('cycle%d_digest' % k, 'Cut the binder body off with EcoRI', S.DIGESTION,
                ((joined, R.TEMPLATE), (eco, R.CATALYST), (rbridge, R.STRUCTURAL), (dig_c, R.CONDITION)),
                (cut,), source=s_cycle)
        x = wash('cycle%d_release' % k, cut, 'Chain with cycle %d barcode, released fragments washed off' % k,
                 '100% formamide then hybridization buffer wash', s_cycle, kept_state=chains_scene(k))

    ngs_pair = g.input('ngs_adapter', 'Universal NGS adapter (5′-phosphorylated; P5 complement at its 3′ end)',
                       K.OLIGO, state=_oligo('Universal NGS adapter', NGS_ADAPTER, mod5='p'), source=s_ngs)
    ngs_bridge = g.input('ngs_bridge', 'NGS adapter bridge 9/5 (2:1 adapter to bridge)', K.OLIGO,
                         state=_oligo('NGS bridge 9/5', NGS_BRIDGE), source=s_ngs)
    ngs_lig = g.input('ngs_ligase', 'T4 DNA ligase (Blunt/TA master mix)', K.CATALYST, source=s_ngs)
    ngs_c = cond('ngs_condition', 'Two ligation-mix loads and incubation', s_ngs)
    ready = g.product('ready_product', 'Barcode chain joined to the NGS adapter on the chip', K.MOLECULAR,
                      state=adapter_scene(), inferred=True)
    g.react('ngs_ligate', 'Ligate the NGS adapter to the 3′ end of the barcode chain through its bridge',
            S.LIGATION, ((x, R.TEMPLATE), (ngs_pair, R.STRUCTURAL), (ngs_bridge, R.STRUCTURAL),
                         (atp('ngs_atp', s_ngs), R.STRUCTURAL), (ngs_lig, R.CATALYST), (ngs_c, R.CONDITION)), (ready,),
            geometry=_splinted(ngs_contact_scene(), 'adapter', 'NGS adapter, 9 bases paired by the bridge',
                               'Bridge 9/5 pairs the adapter 5′ nine bases and the last five chain bases '
                               'so that the adapter 5′ phosphate meets the chain 3′ end.'),
            source=s_ngs)
    rinsed = wash('ngs_wash', ready, 'Chip after the water washes', 'Two nuclease-free water washes', s_ngs)
    phix = g.input('phix', 'Denatured PhiX control in HT1 buffer, loaded in the cartridge', K.MOLECULAR,
                   source=s_ngs)
    miseq = g.input('miseq', 'MiSeq v2 chemistry, modified instrument run without the wash and library-loading '
                    'steps', K.CONDITION, source=s_ngs)
    loaded = g.product('library', 'Chip-bound barcode chain on the MiSeq', K.LIBRARY, state=final_library(),
                       inferred=True)
    g.react('load', 'Sequence the chain directly on the chip', S.GENERIC,
            ((rinsed, R.TEMPLATE), (phix, R.SPIKE_IN), (miseq, R.CONDITION)), (loaded,),
            changes_molecule=False, source=s_ngs)
    g.sequence(loaded, SequencingPlan(
        library=final_library(), primers=(sp.TRUSEQ['R1'],), acquisition='unspecified',
        limitation='The Methods state a 45 to 600 cycle MiSeq v2 read depending on the experiment. The setting '
                   'of the six-cycle run is not stated, so no read length is assigned. Read 1 is drawn on the '
                   'standard Read 1 site that the adapter carries; the Methods name no sequencing primer.'))

    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    g.add_source_item(SourceItem(
        'assembly', 'On-chip route: cololinkers, foundation, six binder cycles, NGS adapter, MiSeq',
        'PMC8717419 Results and STAR Methods; Supplementary Tables S1 to S4 on disk.'))
    g.cover_source_item(SourceCoverage('assembly', 'modelled', target='ngs_ligate', reason=REVIEW))

    g.annotate(SourceDiscrepancy(
        'cycle1_bind', 'Printed DNA binders lack the 9-base ligation spacer that the Methods describe',
        (SourceClaim('STAR Methods, barcoded binder description (Results, p. 6)',
                     'each barcoded binder is 5′ 9-nt ligation spacer, 8- or 12-nt barcode, 24-nt restriction '
                     'spacer, 5 T, binding region; the bridge ends in a 9-nt ligation-spacer complement and a '
                     '7-nt overhang'),
         SourceClaim('Supplementary Table S4, DNA Binders 10 to 13',
                     '5′ phosphate, then the 8-base barcode and the 24-base restriction spacer directly '
                     '(32 bases before the T spacer); the thrombin binder prints GCCGTGTCC at its 5′ end')),
        'Binder 10 is drawn as printed. Only the bridge contacts that pair in the printed sequences are drawn: '
        'the restriction-spacer part with one mismatch, and the 7-base overhang on the foundation consensus. '
        'The bridge window between them is shown unpaired.',
        'The printed binder 5′ end would sit 13 bases from the foundation 3′ end on this bridge. A missing '
        '5′ GCCGTGTCC in the table, or a different 8-base bridge variant for 8-base barcodes, would close it.',
        'The binder, bridge and ligation junction used for the measured six-cycle run.'))
    g.annotate(SourceDiscrepancy(
        'ngs_ligate', 'NGS ligation bridge: 16 bases with 7 and 9 in the Results, 14 bases (9/5) in the Methods',
        (SourceClaim('Results, p. 6', 'a 16-nt NGS ligation bridge with 7 nt complementary to the binder '
                                      'ligation spacer and 9 nt to the NGS adapter'),
         SourceClaim('STAR Methods, NGS sequencing', 'Universal NGS Adapter Bridge 9/5 TTCCGATCTCGTTA (14 nt)')),
        'The printed 14-base 9/5 bridge is drawn: 9 bases pair the adapter and 5 pair the chain 3′ end.',
        'The two descriptions may refer to different bridge versions.',
        'Which bridge made the measured chains.'))
    g.annotate(SourceDiscrepancy(
        'hybridize', 'Foundations Fd21 and Fd22 have the same printed sequence',
        (SourceClaim('Supplementary Table S2, Fd21', '/5Phos/CGACTGCGAGCTGATGTTGGGCAAGATAACG'),
         SourceClaim('Supplementary Table S2, Fd22', '/5Phos/CGACTGCGAGCTGATGTTGGGCAAGATAACG')),
        'Fd7 is drawn as the example, so the duplicate does not enter the drawing.',
        'One of the two sequences may be a transcription error; the table marks Fd22 with an asterisk.',
        'The true Fd21 or Fd22 sequence.'))
    return g


def _p7_scene():
    sc = Scene()
    sc.strand('chip P7 oligo', [Segment('chip P7 oligo', P7, 'p7')], label='Flow-cell P7 oligo', mod5='chip')
    return sc


REVIEW = ('Reviewed 2026-12-21: PMC8717419 Results and STAR Methods (BCS chip route, binder library, '
          'ligation, restriction digest, NGS adapter, MiSeq) and Supplementary Tables S1 to S4. The graph '
          'follows one foundation and one target through six binder cycles with Binder 10 as the example.')


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    omit = {'ngs_wash'} | {'cycle%d_%s' % (k, s) for k in range(1, CYCLES + 1)
                                          for s in ('wash',)}
    route = workflow_from_protocol_graph(graph, 'library', omit_unchanged=omit)
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>ProtSeq records binding events as a DNA chain that is built, one cycle at a time, on a MiSeq '
        'flow cell. A foundation and its target are tied to two neighbouring P7 oligos. In each cycle a '
        'barcoded binder finds the target, is bridged to the foundation, is ligated to it and is cut with '
        'EcoRI so that only its barcode stays. An NGS adapter then completes the chain for sequencing. The '
        'published runs use DNA binders and targets; amino-acid sequencing is a stated goal, not shown. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1016/j.isci.2021.103586">iScience 25:103586 (2022)</a> · '
        '<a href="01_chem.html">Research notes and source evidence</a></p>',
        info('INFERRED — the drawn chain uses foundation Fd7, Binder 10 and DNA Target 10 as examples from '
             'Supplementary Tables S2 and S4. Barcodes of the other cycles are placeholders. The universal '
             'bridge window is unpaired in the drawing because the printed binder and bridge leave a gap '
             '(see the notice below).'),
        AnnotationSlot.INTRO,
        '<h2>From cololinker-linked DNA to the chip-bound barcode chain</h2>',
        workflow_panel(route),
        SequencingReadout(
            'library', caption='INFERRED — chip-bound foundation, six barcodes and NGS adapter',
            note=('The chain starts at the flow-cell P7 oligo and ends in the complement of P5. The Read 1 '
                  'primer binds the Read 1 site in the adapter and reads back through the six barcode '
                  'positions and the foundation barcode toward P7. The read length of the six-cycle run is '
                  'not stated; the Methods give 45 to 600 cycles across experiments. Reads can miss cycles, '
                  'so a read reports observed binding events, not a protein sequence.')),
        '</main>',
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('Six cycles', sum(1 for s in g.steps if s.endswith('_digest')), 6)
    c('Cycle 2 starts from the washed cycle-1 chain', g.steps['cycle2_bind'].inputs[0].material,
      'cycle1_release_kept')
    c('Foundation consensus is the bridge-binding 7-mer', FD7[-7:], CONSENSUS)
    c('EcoRI keeps the barcode and consensus', BINDER10[8:20].index('GAATTC') + 1, 7)
    c('Final chain starts at P7 and ends at the P5 complement',
      (final_library().top().startswith(P7), final_library().top().endswith(il.P5_RC)), (True, True))
    p = sources_root() / Path(__file__).resolve().parents[1].name / 'j.isci.2021.103586_supp_mmc1.pdf.txt'
    if p.exists():
        text = ''.join(p.read_text().split())
        for name, seq in (('FC', FC), ('RC', RC), ('Fd7', FD7), ('bridge 5′', UNIVERSAL_BRIDGE_5),
                          ('bridge 3′', UNIVERSAL_BRIDGE_3), ('Binder 10', BINDER10), ('Target 10', TARGET10)):
            c('Printed ' + name, seq.upper() in text.upper(), True)
    else:
        c.skip('Supplementary table transcription', 'External original unavailable')
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
