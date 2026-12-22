"""INSPIIRED integration-site library: linker ligation, nested blocked LM-PCR and MiSeq readout.

Sources: Sherman et al., Mol Ther Methods Clin Dev (2017) doi:10.1016/j.omtm.2016.11.002,
published article PMC5363316 (Materials and Methods) and Supplemental Information
(mmc1 Protocol steps 1-10, Tables S1-S13; mmc2 workbook iSL-1 row).  The HIV-vector primer
set (Table S11) and linker iSL-1 (mmc2) are one source-printed worked set: the paper does
not assign them to a particular clinical specimen.
"""
from pathlib import Path
import re
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from dataclasses import dataclass
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SequencingPlan, Terminal, Disposition, SourceItem, SourceCoverage,
                            AnnotationSlot, SourceDiscrepancy, SourceClaim)
from protocol_model import molecule, role
from endprep import dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from page import head, info
import illumina as il
import seqprimers as sp

PAGE_FILE = 'chem.html'
TITLE = 'INSPIIRED — integration-site library'
NOTES = '01_chem.html'
SOURCE = ('Sherman et al., Mol Ther Methods Clin Dev (2017) doi:10.1016/j.omtm.2016.11.002, '
          'PMC5363316 Materials and Methods; Supplemental Information mmc1 Protocol steps 1-10 and '
          'Tables S1-S13; workbook mmc2 row iSL-1')

# --- Table S10 / workbook mmc2 (iSL-1) -----------------------------------------------------
LINKER_FIXED = 'GCCGAACATGAGCTATACGACTTAAACTTCCGCATGGCGT'   # mmc2 iSL-1, 40 bases before N12
COMMON = 'CTCCGCTTAAGGGACT'                                 # Table S10 common 3' region (3' dT overhang)
LINKER_POSITIVE = LINKER_FIXED + 'N' * 12 + COMMON
LINKER_NEGATIVE = 'GTCCCTTAAGCGGAG'                          # Table S10, 5'-Phos ... 3'-AmMO
PCR1_LINKER_PRIMER = 'GCCGAACATGAGCTATACGAC'                # mmc2 iSL-1 PCR1 primer
R1_ARM = 'CAGGACTGACGCTATGGTAATTGT'                         # Table S11 PCR2 L1-L96 after P5
PCR2_LINKER_PRIMER = il.P5 + R1_ARM + LINKER_FIXED[19:]       # mmc2 iSL-1 PCR2 primer
PCR2_LINKER_PRIMER_MMC2 = 'AATGATACGGCGACCACCGAGATCTACACCAGGACTGACGCTATGGTAATTGTACTTAAACTTCCGCATGGCGT'
# --- Table S11 HIV-based vectors ------------------------------------------------------------
HIV_PCR1 = 'CTTAAGCCTCAATAAAGCTTGCCTTGAG'                   # MKL-3
R2_ARM = 'AGTCAGTCAGCC'
HIV_LTR_SITE = 'AGACCCTTTTAGTCAGTGTGGAAAATC'
HIV_PCR2_TAIL = R2_ARM + HIV_LTR_SITE                        # after P7 + 12-base barcode
# --- Table S12 sequencing primers -----------------------------------------------------------
R1_PRIMER = 'ATCTACACCAGGACTGACGCTATGGTAATTGT'
R2_PRIMER = 'AGTCAGTCAGCCAGACCCTTTTAGTCAGTGTG'
INDEX_PRIMER = 'CACACTGACTAAAAGGGTCTGGCTGACTGACT'
# --- Table S9 -------------------------------------------------------------------------------
BLOCK = '(bC)A(bG)(bG)GACTTGAAA(bG)(bC)GAAA(bG)(bG)(bG)AAA(bC)C'
BLOCK_REASON = ('Table S9 HIV-blocking row: ' + BLOCK + '-3′AmMO. The guard does not parse the '
                '(bN) bridged-nucleic-acid notation; the whole string was read from the rendered '
                'original (p. 6) and selftest() checks it in the text layer. Only this blocking input is exempt.')
XXXX_REASON = ('Table S11 PCR2-HIV-XXXX writes the 12-base Golay window as XXXXXXXXXXXX, which the guard does '
               'not read as a variable window; selftest() checks the whole printed string with its X window '
               'in the text layer.')
SOURCE_OLIGO_EXCEPTIONS = {**{k: BLOCK_REASON for k in ('pcr1_block', 'pcr1_others_block',
                                                         'pcr2_block', 'pcr2_others_block')},
                           **{k: XXXX_REASON for k in ('pcr2_ltr', 'pcr2_others_ltr')}}

if (PCR2_LINKER_PRIMER != PCR2_LINKER_PRIMER_MMC2 or PCR1_LINKER_PRIMER != LINKER_FIXED[:21]
        or R1_PRIMER[-len(R1_ARM):] != R1_ARM or INDEX_PRIMER != revcomp(R2_PRIMER)
        or not R2_PRIMER.startswith(R2_ARM) or not HIV_LTR_SITE.startswith(R2_PRIMER[len(R2_ARM):])):
    raise ValueError('source oligo relationships (workbook primers, Table S12 primers) disagree')

SAMPLE = feature('inspiired.linker', 'sample_index', 'whitelist',
                 whitelist='mmc2 workbook: 96 unique linkers (iSL-1 to iSL-96); this view shows iSL-1',
                 note='Linker-specific 21-base region retained between the R1 arm and the random region.')
REPLICATE = feature('inspiired.replicate', 'sample_index', 'whitelist',
                    whitelist='Table S11: 12-base replicate-specific Golay barcode in PCR2-HIV-XXXX',
                    note='Reported by the 12-cycle index read; identifies the PCR replicate.')


def _p(name, n, **kw):
    return Segment(name, 'N' * n, placeholder=True, **kw)


HOST = lambda: _p('human DNA, sonication break to integration site', 12)
LTR_BIT = lambda: _p('vector LTR bit between site and junction', 6)
SITE2 = lambda: Segment('PCR2 LTR site (complement)', revcomp(HIV_LTR_SITE), inferred=True,
                        note='Complement of the Table S11 PCR2 LTR primer 3′ part; its placement inside the '
                             'PCR1 amplicon is inferred from the nested design.')
BETWEEN = lambda: _p('LTR interval to PCR1 site', 8, inferred=True)
SITE1 = lambda: Segment('PCR1 LTR site (complement)', revcomp(HIV_PCR1))


def fragment():
    """Junction-bearing fragment: host DNA from the sonication break, the junction, then the vector LTR."""
    return Construct((HOST(), LTR_BIT(), SITE2(), BETWEEN(), SITE1(), _p('vector DNA beyond the PCR1 site', 6)),
                     name='junction-bearing genomic fragment')


def linker_scene():
    sc = Scene()
    sc.strand('positive', [Segment('linker fixed region (iSL-1)', LINKER_FIXED, feature=SAMPLE),
                           _p('linker random region', 12, length_bp=12,
                              note='Printed N12; the paper does not call it a UMI.'),
                           Segment('linker core', COMMON[:-1]), Segment('linker 3′ dT', COMMON[-1])],
              label='iSL-1 positive oligo, 3′ dT overhang')
    sc.anneal('negative', [Segment('linker core complement', revcomp(COMMON[:-1]))], to='positive',
              pair=('linker core complement', 'linker core'), mod5='P', mod3='AmMO',
              label='Linker Blunt, 5′ phosphate and 3′ amine')
    sc.overhang('positive', 'linker 3′ dT', polarity='3-prime', owner='adapter')
    return sc


def ligated_scene():
    """Linker joined at one end; the second linker copy joins the other dA end identically."""
    body = list(fragment())
    sc = Scene()
    sc.strand('top', [Segment('linker fixed region (iSL-1)', LINKER_FIXED, feature=SAMPLE),
                      _p('linker random region', 12, length_bp=12), Segment('linker core', COMMON[:-1]),
                      Segment('linker 3′ dT', COMMON[-1]), *body, Segment('fragment 3′ dA', 'A')],
              label='fragment strand joined to the positive linker oligo')
    sc.anneal('bottom', [*complement_segments(body), Segment('fragment bottom 3′ dA', 'A', bottom='T'),
                         Segment('linker core complement', revcomp(COMMON[:-1]))],
              to='top', pair=('linker core complement', 'linker core'), mod3='AmMO',
              label='fragment strand joined to the Linker Blunt oligo')
    sc.junction('top', 'linker 3′ dT', body[0].name, 'ligation')
    return sc


def pcr1_product():
    return Construct((Segment('iSL-1 5′ end (PCR1 primer only)', LINKER_FIXED[:19]),
                      Segment('linker fixed region (iSL-1)', LINKER_FIXED[19:], feature=SAMPLE),
                      _p('linker random region', 12, length_bp=12), Segment('linker core', COMMON),
                      HOST(), LTR_BIT(), SITE2(), BETWEEN(), SITE1()),
                     name='INFERRED PCR1 amplicon')


def library():
    return Construct((Segment('P5', il.P5, 'p5'), Segment('R1 arm', R1_ARM, 'r1'),
                      Segment('linker fixed region (iSL-1)', LINKER_FIXED[19:], feature=SAMPLE),
                      _p('linker random region', 12, length_bp=12), Segment('linker core', COMMON),
                      HOST(), LTR_BIT(), SITE2(),
                      Segment('R2 arm (complement)', revcomp(R2_ARM), 'r2'),
                      Segment('replicate Golay barcode (complement)', 'N' * 12, 'cbc', placeholder=True,
                              feature=REPLICATE),
                      Segment('P7 (complement)', revcomp(il.P7), 'p7')),
                     name='INFERRED INSPIIRED HIV-vector library')


@dataclass(frozen=True)
class BlockingOligo:
    as_written: str = BLOCK
    terminal: str = '3AmMO'

    def parts(self):
        tokens = re.findall(r'\(b[ACGT]\)|[ACGT]', self.as_written)
        if ''.join(tokens) != self.as_written:
            raise ValueError('Preserve complete source BNA notation')
        parts, run = [], ''
        for i, x in enumerate(tokens + ['(end)']):
            if x[0] != '(' and x != '(end)':
                run += x
                continue
            if run:
                parts.append(Segment(f'DNA bases {len(parts) + 1}', run))
                run = ''
            if x != '(end)':
                kind = 'iBNA-meC' if x == '(bC)' else 'iBNA-' + x[2]
                parts.append(Segment(f'{kind} {len(parts) + 1}', x[2],
                                     note='Table S9 ' + x + '; bridged nucleic acid, not copied to PCR daughters'))
        return parts

    def scene(self):
        sc = Scene()
        sc.strand('blocker', self.parts(), label='Table S9 HIV-blocking oligo', mod3=self.terminal)
        return sc

    @property
    def modified_count(self):
        return self.as_written.count('(b')


def oligo_state(label, *parts):
    sc = Scene()
    sc.strand('oligo', [Segment(n, s, placeholder=not set(s) <= set('ACGT'), feature=f) for n, s, f in parts],
              label=label)
    return sc


ORDERS = {
    'PCR1 linker primer (iSL-1)': PCR1_LINKER_PRIMER,
    'PCR1 HIV LTR primer MKL-3': HIV_PCR1,
    'PCR2 linker primer (iSL-1), P5 + R1 arm + linker region': PCR2_LINKER_PRIMER,
    'PCR2-HIV-XXXX, P7 + 12-base Golay barcode + R2 arm + LTR site': il.P7 + 'N' * 12 + HIV_PCR2_TAIL,
    'R1-Linker sequencing primer': R1_PRIMER,
    'R2-HIV-LTR sequencing primer': R2_PRIMER,
    'Index1-HIV-LTR sequencing primer': INDEX_PRIMER,
}


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    LIB, FRAG, P1 = library(), fragment(), pcr1_product()

    def cleanup(key, x, label, condition, state=None):
        cond = g.input(key + '_condition', condition, K.CONDITION)
        kept = g.product(key + '_kept', label, K.MOLECULAR, state=state if state is not None else x.state)
        waste = g.product(key + '_waste', 'Material removed by ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (cond, R.CONDITION)), (kept, waste))
        g.discard(waste, 'Physical separation only; recovery and depletion are not predicted.')
        return kept

    def split(key, x, label, one, rest, rest_fate, state=None, rest_state=None):
        a = g.product(key + '_one', one, K.MOLECULAR, state=state if state is not None else x.state)
        b = g.product(key + '_rest', rest, K.MOLECULAR, state=rest_state if rest_state is not None else x.state)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (a, b))
        if rest_fate:
            g.mark_terminal(Terminal(b.id, Disposition.UNRESOLVED, rest_fate))
        return a, b

    def assay(key, x, label, what, condition=None):
        """Analytical aliquot that does not continue into the library."""
        keep, aliquot = split(key + '_split', x, 'Set aside an aliquot for ' + what,
                              'Preparation retained for the library', 'Analytical aliquot', None)
        result = g.product(key + '_result', label, K.QC)
        ins = [(aliquot, R.TEMPLATE)]
        if condition:
            ins.append((g.input(key + '_condition', condition, K.CONDITION), R.CONDITION))
        g.react(key, 'Measure ' + what, S.GENERIC, tuple(ins), (result,), changes_molecule=False)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical measurement only.'))
        return keep

    # --- linker -------------------------------------------------------------------------
    pos = g.input('linker_positive', 'Positive linker oligo iSL-1 with 3′ dT (Table S10)', K.OLIGO,
                  state=oligo_state('iSL-1 positive oligo', ('linker fixed region (iSL-1)', LINKER_FIXED, SAMPLE),
                                    ('linker random region', 'N' * 12, None), ('linker common region', COMMON, None)))
    neg = g.input('linker_negative', 'Linker Blunt oligo, 5′ phosphate and 3′ amine (Table S10)', K.OLIGO,
                  state=oligo_state('Linker Blunt', ('linker core complement', LINKER_NEGATIVE, None)))
    anneal_cond = g.input('linker_anneal_condition', 'Equal volumes of each 40 µM oligo; 95 °C 1 min, then '
                          'cool to 4 °C by 0.5 °C every 90 s', K.CONDITION)
    linker = g.product('linker', 'Annealed iSL-1 linker with a 3′ dT overhang', K.ADAPTER, state=linker_scene())
    g.react('anneal_linker', 'Anneal the positive and blunt linker oligos', S.HYBRIDIZATION,
            ((pos, R.TEMPLATE), (neg, R.STRUCTURAL), (anneal_cond, R.CONDITION)), (linker,))

    # --- genomic DNA to ligation-ready fragments --------------------------------------------
    gdna = g.input('gdna', 'Genomic DNA from cells carrying integrated vector (HIV-vector example)',
                   K.BIOLOGICAL, primary=True,
                   state=molecule('genomic DNA', (role('host DNA with an integrated vector LTR junction'),)))
    shear_cond = g.input('shear_condition', 'Covaris M220, 130 µL in an AFA microtube; 50 W peak power, 5% duty '
                         'factor, 200 cycles per burst, 60 s, 25 °C', K.CONDITION)
    sheared = g.product('sheared', 'Fragmented genomic DNA, 800–900 bp', K.MOLECULAR,
                        state=molecule('sheared DNA', (role('fragment ends unassigned; sonication breakpoints vary'),)))
    g.react('shear', 'Fragment the genomic DNA by sonication', S.FRAGMENTATION,
            ((gdna, R.TEMPLATE), (shear_cond, R.CONDITION)), (sheared,))
    x = cleanup('shear_clean', sheared, 'Purify the sheared DNA', 'AMPure XP at 0.7 beads to sample; elute 18 µL '
                'per µg input, minimum 19 µL')
    ep_enzyme = g.input('endprep_enzyme', 'NEBNext Ultra End Repair/dA-Tailing enzyme mix', K.CATALYST)
    ep_cond = g.input('endprep_condition', '65 µL reaction; 20 °C 30 min, then 65 °C 30 min', K.CONDITION)
    dA_state = dA_tailed_scene(repair_and_dA_tail(FRAG, inferred=True), label='end-prepared fragment')
    prepared = g.product('endprepped', 'End-repaired, 5′-phosphorylated, 3′ dA-tailed fragments', K.MOLECULAR,
                         state=dA_state, inferred=True)
    g.react('endprep', 'INFERRED — repair the ends and add a 3′ dA tail', S.END_REPAIR,
            ((x, R.TEMPLATE), (ep_enzyme, R.CATALYST), (ep_cond, R.CONDITION)), (prepared,))

    # --- linker ligation -------------------------------------------------------------------
    ligase = g.input('ligase', 'NEBNext Ultra Blunt/TA Ligase master mix with ligation enhancer', K.CATALYST)
    lig_cond = g.input('ligation_condition', '85 µL reaction with 4 µL of 20 µM annealed linker; 16 °C overnight',
                       K.CONDITION)
    ligated = g.product('ligated', 'Fragments joined to the iSL-1 linker', K.MOLECULAR, state=ligated_scene(),
                        inferred=True)
    geometry = AdapterLigationGeometry.known(
        'cohesive', dA_state, linker_scene(),
        statement='The linker positive oligo ends in a 3′ dT that pairs with the fragment 3′ dA; the 5′ '
                  'phosphorylated Linker Blunt oligo meets the other fragment strand. The 3′-amine blocks '
                  'its own extension.')
    g.react('ligate', 'INFERRED — ligate the linker to the dA-tailed fragments', S.LIGATION,
            ((prepared, R.TEMPLATE), (linker, R.STRUCTURAL), (ligase, R.CATALYST), (lig_cond, R.CONDITION)),
            (ligated,), geometry=geometry)
    x = cleanup('ligation_clean', ligated, 'Purify the ligated DNA', 'AMPure XP at 0.7 beads to sample; elute 15 µL')

    # --- PCR1 --------------------------------------------------------------------------------
    blocker = BlockingOligo()

    def blocking(key, label):
        return g.input(key, label, K.OLIGO, state=blocker.scene(), chemical_state=blocker)

    def pcr(key, template, label, primers, cond, out_state, reason, blocks):
        ins = [(template, R.TEMPLATE)]
        for pid, plabel, pstate in primers:
            ins.append((g.input(key + '_' + pid, plabel, K.OLIGO, state=pstate), R.STRUCTURAL))
        ins.append((blocks, R.STRUCTURAL))
        ins.append((g.input(key + '_polymerase', 'Clontech Advantage 2 polymerase mix', K.CATALYST), R.CATALYST))
        ins.append((g.input(key + '_conditions', cond, K.CONDITION), R.CONDITION))
        out = g.product(key + '_product', label, K.MOLECULAR, state=out_state, inferred=True)
        g.react(key, label, S.PCR, tuple(ins), (out,), geometry=PCRGeometry.unavailable(template.state, reason=reason))
        return out

    rep1, other = split('replicate_split', x, 'Divide the ligated DNA into PCR replicates',
                        'Template for replicate 1', 'Templates for the remaining replicates', None)
    pcr1_primers = lambda: (
        ('linker', 'PCR1 linker primer, sample specific (300 nM)', oligo_state(
            'PCR1 linker primer', ('linker fixed region (iSL-1) 5′ 21 bases', PCR1_LINKER_PRIMER, SAMPLE))),
        ('ltr', 'PCR1 HIV LTR primer MKL-3 (300 nM)', oligo_state('MKL-3', ('HIV LTR primer', HIV_PCR1, None))))
    pcr1_cond = ('25 µL; 1× Advantage 2 buffer, 0.2 mM dNTPs, 1 µM blocking oligo, 15 µL ligated DNA; 95 °C 1 min; '
                 '5 cycles of 95 °C 30 s, 80 °C 30 s, 72 °C 1.5 min; 20 cycles of 95 °C 30 s, 80 °C 30 s, '
                 '70 °C 1.5 min; 72 °C 4 min. Source note: 70/67 °C for HIV primers')
    pcr1_reason = ('The linker primer matches the 5′ end of the positive linker strand and primes only on the strand '
                   'copied from the LTR primer; the LTR primer lands on the vector end of the fragment. The host '
                   'sequence between them is unknown and the LTR sequence is not printed, so only the primer '
                   'orders are shown.')
    r1 = pcr('pcr1', rep1, 'Replicate 1 PCR1: amplify from the linker to the vector LTR', pcr1_primers(), pcr1_cond,
             P1, pcr1_reason, blocking('pcr1_block', 'HIV blocking oligo, 1 µM (Table S9)'))
    ro = pcr('pcr1_others', other, 'Remaining replicates: the same PCR1', pcr1_primers(), pcr1_cond, P1, pcr1_reason,
             blocking('pcr1_others_block', 'HIV blocking oligo, 1 µM (Table S9)'))
    r1 = assay('pcr1_gel', r1, 'PCR1 smear on the agarose gel', 'a PCR1 gel check', '5 µL on a 1% agarose-TAE gel')
    ro = assay('pcr1_others_gel', ro, 'PCR1 smear on the agarose gel', 'a PCR1 gel check (other replicates)',
               '5 µL on a 1% agarose-TAE gel')
    r1, r1_rest = split('pcr2_template', r1, 'Take PCR1 product as the PCR2 template', 'PCR2 template',
                        'Remaining PCR1 product', 'Remaining PCR1 product is not used further in the source.')
    ro, ro_rest = split('pcr2_others_template', ro, 'Take PCR1 product as the PCR2 template (other replicates)',
                        'PCR2 template', 'Remaining PCR1 product', 'Remaining PCR1 product is not used further in the source.')

    # --- PCR2 --------------------------------------------------------------------------------
    pcr2_primers = lambda: (
        ('linker', 'PCR2 linker primer: P5, R1 arm and linker region (300 nM)', oligo_state(
            'PCR2 linker primer', ('P5', il.P5, None), ('R1 arm', R1_ARM, None),
            ('linker fixed region (iSL-1)', LINKER_FIXED[19:], SAMPLE))),
        ('ltr', 'PCR2-HIV-XXXX: P7, replicate Golay barcode, R2 arm and LTR site (300 nM)', oligo_state(
            'PCR2-HIV-XXXX', ('P7', il.P7, None), ('replicate Golay barcode', 'N' * 12, REPLICATE),
            ('R2 arm', R2_ARM, None), ('HIV LTR site', HIV_LTR_SITE, None))))
    pcr2_cond = ('25 µL; 1× Advantage 2 buffer, 0.2 mM dNTPs, 1 µM blocking oligo, 2 µL PCR1 product; 95 °C 1 min; '
                 '5 cycles of 95 °C 30 s, 80 °C 30 s, 72 °C 1.5 min; 15 cycles of 95 °C 30 s, 80 °C 30 s, '
                 '70 °C 1.5 min; 72 °C 4 min. Source note: 70/67 °C for HIV primers')
    pcr2_reason = ('The nested linker primer overlaps the PCR1 linker primer and adds P5 and the R1 arm; the nested LTR '
                   'primer adds P7, the replicate barcode and the R2 arm at the vector end. The host sequence and the '
                   'LTR bit between the vector primer site and the junction are not printed.')
    l1 = pcr('pcr2', r1, 'Replicate 1 PCR2: add the flow-cell arms and replicate barcode', pcr2_primers(), pcr2_cond,
             LIB, pcr2_reason, blocking('pcr2_block', 'HIV blocking oligo, 1 µM (Table S9)'))
    lo = pcr('pcr2_others', ro, 'Remaining replicates: PCR2 with their own barcodes', pcr2_primers(), pcr2_cond, LIB,
             pcr2_reason, blocking('pcr2_others_block', 'HIV blocking oligo, 1 µM (Table S9)'))
    l1 = assay('pcr2_gel', l1, 'PCR2 smear on the agarose gel', 'a PCR2 gel check', '5 µL on a 1% agarose-TAE gel')
    lo = assay('pcr2_others_gel', lo, 'PCR2 smear on the agarose gel', 'a PCR2 gel check (other replicates)',
               '5 µL on a 1% agarose-TAE gel')
    l1, l1_rest = split('pool_take', l1, 'Take replicate 1 for the sample pool', 'Replicate 1 for pooling',
                        'Remaining replicate 1 PCR2 product', 'Remaining PCR2 product is not used further in the source.')
    lo, lo_rest = split('pool_others_take', lo, 'Take the other replicates for the sample pool',
                        'Other replicates for pooling', 'Remaining PCR2 product',
                        'Remaining PCR2 product is not used further in the source.')
    pooled = g.product('replicate_pool', 'One sample, all PCR2 replicates', K.MOLECULAR, state=LIB, inferred=True)
    g.react('pool_replicates', 'Pool 10 µL of each PCR2 replicate', S.POOL, ((l1, R.TEMPLATE), (lo, R.TEMPLATE)),
            (pooled,), changes_molecule=False)
    x = cleanup('pool_clean', pooled, 'Purify the pooled replicates', 'AMPure XP at 0.7 beads to sample; elute 20 µL',
                state=LIB)
    x = assay('picogreen', x, 'DNA mass of the sample', 'PicoGreen DNA mass quantification')
    others = g.input('other_samples', 'Other linker-barcoded sample preparations pooled by desired coverage, '
                     'typically equal mass', K.MOLECULAR)
    sample_pool = g.product('sample_pool', 'Sequencing pool of all samples', K.MOLECULAR, state=LIB, inferred=True)
    g.react('pool_samples', 'Pool the samples for sequencing', S.POOL, ((x, R.TEMPLATE), (others, R.TEMPLATE)),
            (sample_pool,), changes_molecule=False)
    x = assay('library_qc', sample_pool, 'Average size and molarity of the pool',
              'D1000 ScreenTape size and KAPA SYBR FAST qPCR molarity')
    run = g.input('miseq_kit', 'MiSeq v2 300-cycle kit; nano, micro or standard flow cell', K.CONDITION)
    loaded = g.product('library', 'INSPIIRED pool loaded on the MiSeq', K.LIBRARY, state=LIB, inferred=True)
    g.react('load', 'Load the pool on the MiSeq', S.GENERIC, ((x, R.TEMPLATE), (run, R.CONDITION)), (loaded,),
            changes_molecule=False)
    g.sequence(loaded, SequencingPlan(
        library=LIB,
        primers=(sp.custom('Read 1', 'R1-Linker', R1_PRIMER, 'Sherman et al. 2017, Supplemental Table S12'),
                 sp.custom('Index 1 (i7)', 'Index1-HIV-LTR', INDEX_PRIMER, 'Sherman et al. 2017, Supplemental Table S12'),
                 sp.custom('Read 2', 'R2-HIV-LTR', R2_PRIMER, 'Sherman et al. 2017, Supplemental Table S12')),
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_lengths={'Read 1': 179, 'Index 1 (i7)': 12, 'Read 2': 143},
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'demultiplex', 'Read 2': 'include'},
        limitation='Main Methods: MiSeq 300-cycle V2 kit with read 1 179, index 1 12 and read 2 143 cycles.'))

    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    for item, label, reason in (
            ('optional_extraction', 'Optional DNeasy extraction of genomic DNA from blood or tissue',
             'Protocol step 2: performed "if needed" before the library; the model starts at extracted DNA.'),
            ('optional_repurification', 'Optional AMPure XP re-purification of DNA from different parties',
             'Protocol step 2: used optionally to standardize fragmenting conditions; not part of the main route.'),
            ('no_template_control', 'No-DNA control and uninfected 293T gDNA control',
             'Protocol steps 3 and 7: independent controls run beside the sample; they are not on the sample route.')):
        g.add_source_item(SourceItem(item, label, SOURCE))
        g.cover_source_item(SourceCoverage(item, 'excluded', reason=reason))
    g.annotate(SourceDiscrepancy(
        'replicate_split', 'PCR1 template volume: four 15 µL reactions from a 15 µL ligation eluate',
        (SourceClaim('Supplemental Protocol step 6',
                     'Ligated DNA is bead purified and eluted in 15 µL of PCR water'),
         SourceClaim('Supplemental Protocol step 7 and Table S5',
                     'Four PCR1 reactions are prepared per sample, each with 15 µL of linker-ligated DNA')),
        'The graph divides the purified ligation into replicate templates without assigning volumes.',
        'Four 15 µL templates need 60 µL, four times the stated eluate. The same eluate may be larger in practice '
        '(for example by scaling the ligation), so this may be a loose statement and not an error.',
        'The true elution volume or per-replicate template volume is not printed.'))
    g.annotate(SourceDiscrepancy(
        'load', 'Sequencing cycles: 179 + 12 + 143 = 334 on a 300-cycle kit',
        (SourceClaim('Main Methods, Illumina sequencing', 'MiSeq with 300-cycle V2 reagent kits'),
         SourceClaim('Main Methods, Illumina sequencing', 'Read 1 179 cycles, index 1 12 cycles, read 2 143 cycles')),
        'The graph declares the three printed cycle counts and does not reconcile them with the kit label.',
        'The counts add to 334. The kit name denotes the nominal size, and the 300-cycle V2 kit may allow more '
        'cycles than its label, so the counts may be correct as run.',
        'The loaded kit and the actual run configuration are not reported beyond these two statements.'))
    return g


def render_page():
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, 'library',
        omit_unchanged={'shear_clean', 'ligation_clean', 'replicate_split', 'pcr1_gel_split', 'pcr2_template',
                        'pcr2_gel_split', 'pool_take', 'pool_replicates', 'pool_clean', 'picogreen_split',
                        'pool_samples', 'library_qc_split', 'load'})
    orders = ''.join(f'<li>{name}: <code>{seq}</code></li>' for name, seq in ORDERS.items())
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>INSPIIRED maps where a vector has integrated in genomic DNA. DNA is sonicated, end-prepared and '
        'ligated to a sample-specific linker. Two nested ligation-mediated PCRs, supplemented with a bridged-nucleic-acid '
        'blocking oligo that suppresses internal vector fragments, amplify from the linker to the vector LTR '
        'and add flow-cell arms and a replicate barcode. Paired reads then locate the junction and the '
        'sonication breakpoint. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1016/j.omtm.2016.11.002">Sherman et al. (2017)</a> · '
        f'<a href="{NOTES}">Research notes and source evidence</a></p>',
        info('INFERRED — the HIV-vector primer set (Table S11) and linker iSL-1 (workbook) are one worked set from '
             'the paper, not an assigned specimen. The host sequence, the vector LTR bit and the spacing between '
             'the vector primer sites are not printed and are drawn as placeholders; the PCR2 LTR site '
             'position follows from the nested design. The 12-base random linker region is not called a UMI.'),
        AnnotationSlot.INTRO,
        '<h2>From genomic DNA to the sequencing library</h2>',
        workflow_panel(route),
        '<details><summary>Full preparation with both replicate branches and the analytical aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Oligo orders</summary><ul>' + orders + '</ul></details>',
        SequencingReadout(
            'library', caption='INFERRED — HIV-vector INSPIIRED library (linker iSL-1)',
            note=('Read 1 starts in the linker, reads the linker region and the 12-base random region, and then '
                  'about 130 bases of host DNA from the sonication breakpoint. Read 2 starts in the vector LTR '
                  'primer and reads across the junction into host DNA. The 12-base index read gives the replicate '
                  'Golay barcode. Distinct breakpoints of one junction count as separate cells in the abundance estimate.')),
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check(); g = protocol_graph()
    b = BlockingOligo()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('HIV blocker keeps nine bridged positions', b.modified_count, 9)
    c('Blocker 3′ end is a non-extendable amine', b.terminal, '3AmMO')
    c('PCR2 receives its own replicate PCR1 template', g.steps['pcr2'].inputs[0].material, 'pcr2_template_one')
    c('Replicate pool receives the PCR2 aliquots, not the gel aliquots',
      tuple(p.material for p in g.steps['pool_replicates'].inputs), ('pool_take_one', 'pool_others_take_one'))
    c('Library carries P5 and P7 ends', (library().top().startswith(il.P5), library().top().endswith(revcomp(il.P7))),
      (True, True))
    c('PCR2 product keeps no bridged-nucleic-acid chemistry', g.materials['pcr2_product'].chemical_state, None)
    src = Path(sources_root()) / HERE.parent.name / 'j.omtm.2016.11.002_supp_mmc1.pdf.txt'
    xls = Path(sources_root()) / HERE.parent.name / 'j.omtm.2016.11.002_supp_mmc2.xls.txt'
    s1, s2 = Source(src, 'Published supplement mmc1'), Source(xls, 'Published workbook mmc2')
    if have(c, s1, label='Table S9 to S12 transcription'):
        t = ''.join(src.read_text().split())
        for name, seq in (('HIV blocker', BLOCK), ('MKL-3', HIV_PCR1), ('Linker Blunt', LINKER_NEGATIVE),
                          ('R1-Linker primer', R1_PRIMER), ('R2-HIV-LTR primer', R2_PRIMER),
                          ('Index1-HIV-LTR primer', INDEX_PRIMER), ('PCR2-HIV tail', HIV_PCR2_TAIL),
                          ('R1 arm in PCR2 L1-L96', R1_ARM), ('common linker region', COMMON)):
            c('Original transcription ' + name, seq in t or seq.lower() in t.lower(), True)
        c('PCR2-HIV-XXXX printed with its X window', ('CAAGCAGAAGACGGCATACGAGAT' + 'X' * 12 + HIV_PCR2_TAIL).lower() in t.lower(), True)
        c('Negative linker phosphate and amine ends', '5’Phos-' + LINKER_NEGATIVE + '-3’AmMO' in t, True)
    if have(c, s2, label='Workbook iSL-1 row'):
        t = xls.read_text()
        c('iSL-1 workbook row', all(x in t for x in (LINKER_FIXED + 'N' * 12 + COMMON, PCR1_LINKER_PRIMER,
                                                       PCR2_LINKER_PRIMER)), True)
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)
