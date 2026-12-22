"""NOIR sequencing: restriction-end barcode adapters, linear copying and three library routes.

Sources: Kukita et al., DNA Research 22:269–277 (2015), PMC4535617 (Methods 2.1–2.5,
Results 3.1–3.4) and the published supplement dsv010supp.pdf (Supplementary Methods
pp. 1–2, Tables S1–S4). The paper's main route is the Ion Proton library made with
linear amplification. It also makes Illumina MiSeq libraries and double-strand-labelled
Ion libraries. The three preparations use separate DNA; one digestion specification
(Set1 FastDigest enzymes and incubation program) connects them in the graph.

Genomic bases come from hg19 at the Table S1 coordinates (UCSC Genome Browser API,
retrieved 2026-12-21: chr17:7576941-7577140 and chr17:7577441-7577700). They place the
published coordinates on a sequence; the module checks that each printed region-primer
arm matches them and that each restriction end pairs with its printed adapter end.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, feature, iupac_complement, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SequencingPlan, SourceItem, SourceCoverage, SourceClaim,
                            SourceDiscrepancy, AnnotationSlot)
from page import head, info
import illumina as il
import seqprimers as sp

PAGE_FILE = 'chem.html'
TITLE = 'NOIR sequencing'
NOTES = '01_chem.html'
SOURCE = ('Kukita et al., DNA Research 22:269–277 (2015), doi:10.1093/dnares/dsv010, PMC4535617 '
          'Methods 2.1–2.5; published supplement dsv010supp.pdf, Supplementary Methods pp. 1–2 '
          'and Tables S1–S4')
SUPP = 'Published supplement dsv010supp.pdf'

# ---- Printed oligos (Supplementary Tables S2 and S3), verbatim -------------------------
ION_A = 'CCATCTCATCCCTGCGTGTCTCCGACTCAG'      # 5′ part of every Table S2 sense adapter
T24 = 'TGACT'                                # ionBATad1S00T24 underlined individual index
COMMON = 'GTACATATTGTCGTTAGAACGCG'           # adapter end next to the genomic DNA
ION_AS_FILLER = 'GTAGT'                      # antisense bases opposite the index (Table S2)
S00T24 = ION_A + T24 + 'N' * 12 + COMMON
S01T24 = S00T24 + 'GAA'
A11T01 = 'CCCA' + revcomp(COMMON) + 'N' * 12 + ION_AS_FILLER + revcomp(ION_A)
A00T01 = revcomp(COMMON) + 'N' * 12 + ION_AS_FILLER + revcomp(ION_A)
TRP1 = 'CCTCTCTATGGGCAGTCGGTGAT'               # Table S2 trP1a (universal)
LINKER = 'CCTCAGC'
ARM_102U = 'CCGCTTCTTGTCCTGCTTGC'
ARM_103D = 'GCSCACTGGCCTCATCTTG'
TRP1PE_TK102U = TRP1 + LINKER + ARM_102U       # trP1PE_TK102U.201Up
TRP1PE_TK103D = TRP1 + LINKER + ARM_103D       # trP1PE_TK103D.301Dp
T_PCR_A = 'CCATCTCATCCCTGCGTGTC'
ILM_READ1_ARM = il.TRUSEQ_READ1
ILM_SPACER = 'AGCTA'
ILM_TAG = 'BDHVBDHVBDHVBDH'
ILMADS00 = ILM_READ1_ARM + ILM_SPACER + ILM_TAG + COMMON
ILMADA11 = 'CCCA' + revcomp(COMMON) + iupac_complement(ILM_TAG)[::-1] + revcomp(ILM_SPACER) \
    + revcomp(ILM_READ1_ARM[13:])
ILMGSP_TK102UP = il.TRUSEQ_READ2 + ARM_102U
ILMPCR1 = il.P5 + il.TRUSEQ_READ1[4:25]
IDX1 = 'CGTGAT'
ILMPCRIDX1 = il.P7 + IDX1 + il.TRUSEQ_READ2[:24]
PRINTED = {'ionBATad1S00T24': S00T24, 'ionBATad1S01T24': S01T24, 'ionBATad1A11T01': A11T01,
           'ionBATad1A00T01': A00T01, 'trP1PE_TK102U.201Up': TRP1PE_TK102U,
           'trP1PE_TK103D.301Dp': TRP1PE_TK103D, 'T_PCR_A': T_PCR_A, 'trP1a': TRP1,
           'ILMadS00': ILMADS00, 'ILMadA11': ILMADA11, 'ILMGSP_TK102Up': ILMGSP_TK102UP,
           'ILMPCR1': ILMPCR1, 'ILMPCRidx1': ILMPCRIDX1}

# ---- hg19 at the Table S1 coordinates (plus strand, 5′→3′) -----------------------------
HG19_A_START = 7576941
HG19_A = ('AGGAAAGGTGATAAAAGTGAATCTGAGGCATAACTGCACCCTTGGTCTCCTCCACCGCTTCTTGTCCTGCTTGCTTACCTCGCTTAG'
          'TGCTCCCTGGGGGCAGCTCGTGGTGAGGCTCCCCTTTCTTGCGGAGATTCTCTTCCTCTGTGCGCCGGTCTCTCCCAGGACAGGCA'
          'CAAACACGCACCTCAAAGCTGTTCCGT')
HG19_B_START = 7577441
HG19_B = ('GGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGCTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTG'
          'AGGATGGGCCTCCGGTTCATGCCGCCCATGCAGGAACTGTTACACATGTAGTTGTAGTGGATGGTGGTACAGTCAGAGCCAACC'
          'TAGGAGATAACACAGGCCCAAGATGAGGCCAGTGCGCCTTGGGGAGACCTGTGGCAAGCAGGGGAGGCCTTTTTTTTTTTTTTTTGAGATG')


def hg19(start, end):
    """Inclusive hg19 chr17 interval, plus strand."""
    for origin, seq in ((HG19_A_START, HG19_A), (HG19_B_START, HG19_B)):
        if origin <= start and end < origin + len(seq):
            return seq[start - origin:end - origin + 1]
    raise ValueError('interval outside the stored hg19 windows')


# TK102U (Table S1: BcoDI/Alw26I, Set1; amplified chr17:7577015-7577100; adapter at 7577101).
# Alw26I GTCTC(1/5) sites at 7576985 (plus) and 7577095 (plus) bound the fragment.
TK102U_LEFT_OVERHANG = hg19(7576991, 7576994)        # plus-strand 5′ overhang (TCCA)
TK102U_PLUS = hg19(7576995, 7577100)                 # paired plus-strand interval
TK102U_RIGHT = hg19(7577101, 7577104)                # minus-strand 5′ overhang complement (CCCA)
# TK103D (Table S1: AlwNI, Set1; amplified chr17:7577562-7577627; adapter at 7577561).
# AlwNI CAGNNN^CTG at 7577556 leaves 3′ overhangs; Alw26I (GAGAC at 7577653, minus) cuts right.
TK103D_LEFT = hg19(7577559, 7577561)                 # plus bases of the minus 3′ overhang (GAA)
TK103D_PLUS = hg19(7577562, 7577647)                 # target (plus) strand of the fragment
TK103D_RIGHT = hg19(7577648, 7577651)                # minus-strand 5′ overhang complement


def _consistency():
    if hg19(7576985, 7576989) != 'GTCTC' or hg19(7577095, 7577099) != 'GTCTC':
        raise ValueError('TK102U Alw26I sites moved')
    if hg19(7576995, 7577014) != ARM_102U:
        raise ValueError('Table S2/S3 TK102U arm must match hg19 7576995-7577014')
    if hg19(7577556, 7577558) != 'CAG' or hg19(7577562, 7577564) != 'CTG':
        raise ValueError('TK103D AlwNI site moved')
    if hg19(7577653, 7577657) != 'GAGAC':
        raise ValueError('TK103D right Alw26I site moved')
    site = revcomp(hg19(7577628, 7577646))
    if site[:2] + site[3:] != ARM_103D[:2] + ARM_103D[3:] or ARM_103D[2] != 'S' \
            or site[2] not in 'CG':
        raise ValueError('Table S2 TK103D arm must match hg19 7577628-7577646 (S = C/G)')
    if revcomp(TK102U_RIGHT) != 'TGGG' or A11T01[:4] != revcomp(revcomp(TK102U_RIGHT)):
        raise ValueError('A11 5′-CCCA must pair with the TK102U 5′-TGGG end')
    if S01T24[-3:] != TK103D_LEFT:
        raise ValueError('S01 3′-GAA must pair with the TK103D 3′ overhang')


_consistency()

ION_INDEX = feature('noir.ion.individual_index', 'sample_index', 'fixed',
                    note='Table S2 T24 member as the example; sample-to-member assignment not reported')
ION_TAG = feature('noir.ion.molecule_tag', 'umi', 'random',
                  note='Twelve random bases; reads are grouped per tag and erroneous tags removed')
ILM_TAG_FEATURE = feature('noir.illumina.molecule_tag', 'umi', 'degenerate',
                          note='BDHVBDHVBDHVBDH: each position lacks one base, so that base marks an error')
ILM_INDEX = feature('noir.illumina.sample_index', 'sample_index', 'fixed',
                    note='ILMPCRidx1 as the example of the four printed members')


def seg(name, seq, **kw):
    kw.setdefault('placeholder', not set(seq) <= set('ACGT'))
    return Segment(name, seq, **kw)


# ---- Molecular states -------------------------------------------------------------------
def ion_adapter_parts(tail=''):
    parts = [seg('Ion A adapter', ION_A), seg('T24 individual index', T24, feature=ION_INDEX),
             seg('N12 molecule tag', 'N' * 12, feature=ION_TAG), seg('Adapter common end', COMMON)]
    if tail:
        parts.append(seg('3′ GAA overhang', tail))
    return parts


def ion_antisense_parts(overhang=''):
    parts = []
    if overhang:
        parts.append(seg('5′ CCCA overhang', overhang))
    parts += [seg('Common end complement', revcomp(COMMON)),
              seg('N12 complement', 'N' * 12),
              seg('Filler opposite the index', ION_AS_FILLER),
              seg('A adapter complement', revcomp(ION_A))]
    return parts


def ion_adapter_scene(name, tail, overhang, label):
    sc = Scene()
    sc.strand('sense', ion_adapter_parts(tail), label=label + ' sense strand')
    sc.anneal('antisense', ion_antisense_parts(overhang), to='sense',
              pair=('Common end complement', 'Adapter common end'),
              unpaired=('N12 complement', 'Filler opposite the index'),
              label=label + ' antisense strand (no 5′ phosphate printed)')
    if overhang:
        sc.ligation_end('antisense', '5′ CCCA overhang', kind='cohesive', polarity='5-prime',
                        owner='adapter', text='5′-CCCA')
    else:
        sc.ligation_end('sense', '3′ GAA overhang', kind='cohesive', polarity='3-prime',
                        owner='adapter', text='3′-GAA')
    return sc


def illumina_adapter_scene():
    lead, arm = ILM_READ1_ARM[:13], ILM_READ1_ARM[13:]
    sc = Scene()
    sc.strand('sense', [seg('Sense 5′ leader', lead), seg('Read 1 adapter arm', arm),
                        seg('AGCTA spacer', ILM_SPACER),
                        seg('15-base molecule tag', ILM_TAG, feature=ILM_TAG_FEATURE),
                        seg('Adapter common end', COMMON)], label='ILMadS00 sense strand')
    sc.anneal('antisense', [seg('5′ CCCA overhang', 'CCCA'),
                            seg('Common end complement', revcomp(COMMON)),
                            seg('Tag complement classes', iupac_complement(ILM_TAG)[::-1]),
                            seg('Spacer complement', revcomp(ILM_SPACER)),
                            seg('Read 1 arm complement', revcomp(arm))],
              to='sense', pair=('Common end complement', 'Adapter common end'),
              label='ILMadA11 antisense strand (no 5′ phosphate printed)')
    sc.ligation_end('antisense', '5′ CCCA overhang', kind='cohesive', polarity='5-prime',
                    owner='adapter', text='5′-CCCA')
    return sc


def tk102u_fragment_scene(label='INFERRED — TK102U restriction fragment'):
    """Minus (target) strand on top, read 5′→3′ from the adapter end."""
    sc = Scene()
    sc.strand('target', [seg('5′ TGGG overhang', revcomp(TK102U_RIGHT), inferred=True),
                         seg('TK102U interval (minus strand)', revcomp(TK102U_PLUS[20:]), inferred=True),
                         seg('Region-primer site', revcomp(ARM_102U), inferred=True)],
              label=label + ', minus strand')
    sc.anneal('partner', [seg('5′ TCCA overhang', TK102U_LEFT_OVERHANG, inferred=True),
                   seg('Region-primer arm sequence', ARM_102U, inferred=True),
                   seg('TK102U interval (plus strand)', TK102U_PLUS[20:], inferred=True)],
              to='target', pair=('TK102U interval (plus strand)', 'TK102U interval (minus strand)'),
              label='plus strand')
    sc.ligation_end('target', '5′ TGGG overhang', kind='cohesive', polarity='5-prime',
                    owner='substrate', text='5′-TGGG (Alw26I)')
    return sc


def tk103d_fragment_scene(label='INFERRED — TK103D restriction fragment'):
    """Plus (target) strand on top; the minus strand carries the 3′ AlwNI overhang."""
    sc = Scene()
    sc.strand('target', [seg('TK103D interval (plus strand)', TK103D_PLUS[:-20], inferred=True),
                         seg('Region-primer site', TK103D_PLUS[-20:-1], inferred=True),
                         seg('3′ terminal base', TK103D_PLUS[-1], inferred=True)],
              label=label + ', plus strand')
    sc.anneal('partner', [seg('5′ overhang (Alw26I)', revcomp(TK103D_RIGHT), inferred=True),
                          seg('Terminal base complement', revcomp(TK103D_PLUS[-1]), inferred=True),
                          seg('Region-primer site complement', revcomp(TK103D_PLUS[-20:-1]), inferred=True),
                          seg('TK103D interval (minus strand)', revcomp(TK103D_PLUS[:-20]), inferred=True),
                          seg('3′ TTC overhang', revcomp(TK103D_LEFT), inferred=True)],
              to='target', pair=('TK103D interval (minus strand)', 'TK103D interval (plus strand)'),
              label='minus strand')
    sc.ligation_end('partner', '3′ TTC overhang', kind='cohesive', polarity='3-prime',
                    owner='substrate', text='3′-TTC (AlwNI)')
    return sc


def tk102u_ligated(adapter_parts, antisense_parts, label):
    """Sense adapter sealed to the target strand; the antisense nick stays open."""
    sc = Scene()
    sc.strand('target', [*adapter_parts,
                         seg('TGGG (joined)', revcomp(TK102U_RIGHT), inferred=True),
                         seg('TK102U interval (minus strand)', revcomp(TK102U_PLUS[20:]), inferred=True),
                         seg('Region-primer site', revcomp(ARM_102U), inferred=True)],
              label=label)
    sc.junction('target', adapter_parts[-1].name, 'TGGG (joined)', 'sealed')
    sc.anneal('partner', [seg('5′ TCCA overhang', TK102U_LEFT_OVERHANG, inferred=True),
                          seg('Region-primer arm sequence', ARM_102U, inferred=True),
                          seg('TK102U interval (plus strand)', TK102U_PLUS[20:], inferred=True)],
              to='target', pair=('TK102U interval (plus strand)', 'TK102U interval (minus strand)'),
              label='plus strand, 3′ end at the open nick')
    unpaired = tuple(p.name for p in antisense_parts if p.name in
                     ('N12 complement', 'Filler opposite the index'))
    sc.anneal('antisense', antisense_parts, to='target',
              pair=('Common end complement', adapter_parts[-1].name), unpaired=unpaired,
              label='antisense adapter strand, not sealed')
    sc.same_line('partner', 'antisense', inner_ends=False)
    return sc


def ion_ligated_102u():
    return tk102u_ligated(ion_adapter_parts(), ion_antisense_parts('CCCA'),
                          'INFERRED — T24 adapter sealed to the TK102U minus strand')


def illumina_ligated_102u():
    sense = illumina_adapter_scene().strands['sense'].segs
    anti = illumina_adapter_scene().strands['antisense'].segs
    return tk102u_ligated(list(sense), list(anti),
                          'INFERRED — ILMadS00 sealed to the TK102U minus strand')


def ds_ligated_103d(extended=False):
    sc = Scene()
    sense = ion_adapter_parts('GAA')
    sc.strand('target', [*sense,
                         seg('TK103D interval (plus strand)', TK103D_PLUS[:-20], inferred=True),
                         seg('Region-primer site', TK103D_PLUS[-20:-1], inferred=True),
                         seg('3′ terminal base', TK103D_PLUS[-1], inferred=True),
                         *([seg('Filled-in 3′ end', TK103D_RIGHT, inferred=True)] if extended else [])],
              label='INFERRED — S01 T24 adapter sealed to the TK103D plus strand')
    sc.junction('target', '3′ GAA overhang', 'TK103D interval (plus strand)', 'sealed')
    minus = [seg('5′ overhang (Alw26I)', revcomp(TK103D_RIGHT), inferred=True),
             seg('Terminal base complement', revcomp(TK103D_PLUS[-1]), inferred=True),
             seg('Region-primer site complement', revcomp(TK103D_PLUS[-20:-1]), inferred=True),
             seg('TK103D interval (minus strand)', revcomp(TK103D_PLUS[:-20]), inferred=True),
             seg('TTC (paired with GAA)', revcomp(TK103D_LEFT), inferred=True)]
    if extended:
        minus += [seg('Copied common end', revcomp(COMMON), inferred=True),
                  seg('Copied N12 tag', 'N' * 12, inferred=True, feature=ION_TAG),
                  seg('Copied T24 index', revcomp(T24), inferred=True, feature=ION_INDEX),
                  seg('Copied A adapter', revcomp(ION_A), inferred=True)]
        sc.anneal('partner', minus, to='target',
                  pair=('TK103D interval (minus strand)', 'TK103D interval (plus strand)'),
                  label='minus strand extended through the adapter (same N12 tag)')
        sc.mark('partner', 'Copied common end', 'replacement synthesis', through='Copied A adapter')
        return sc
    sc.anneal('partner', minus, to='target',
              pair=('TK103D interval (minus strand)', 'TK103D interval (plus strand)'),
              label='minus strand, 3′ end at the open nick')
    sc.anneal('antisense', ion_antisense_parts(), to='target',
              pair=('Common end complement', 'Adapter common end'),
              unpaired=('N12 complement', 'Filler opposite the index'),
              label='A00T01 antisense strand, not sealed')
    sc.same_line('antisense', 'partner', inner_ends=False)
    return sc


# Library constructs in sequencing orientation (A adapter or P5 first).
def ion_library_102u():
    return Construct([
        seg('Ion A adapter', ION_A[:-4]), seg('TCAG key', ION_A[-4:]),
        seg('T24 individual index', T24, feature=ION_INDEX),
        seg('N12 molecule tag', 'N' * 12, feature=ION_TAG), seg('Adapter common end', COMMON),
        seg('TGGG junction', revcomp(TK102U_RIGHT), inferred=True),
        seg('TK102U interval', revcomp(TK102U_PLUS[20:]), inferred=True),
        seg('Region-primer arm (copy)', revcomp(ARM_102U)),
        seg('Linker (copy)', revcomp(LINKER)), seg('trP1 (copy)', revcomp(TRP1)),
    ], name='INFERRED — Ion TK102U library')


def ion_linear_copy_102u():
    return Construct([
        seg('trP1PE_TK102U primer', TRP1 + LINKER + ARM_102U),
        seg('Copied TK102U interval', TK102U_PLUS[20:], inferred=True),
        seg('Copied junction', TK102U_RIGHT, inferred=True),
        seg('Copied common end', revcomp(COMMON)), seg('Copied N12 tag', 'N' * 12, feature=ION_TAG),
        seg('Copied T24 index', revcomp(T24), feature=ION_INDEX),
        seg('Copied A adapter', revcomp(ION_A)),
    ], name='INFERRED — linear copy of the barcoded TK102U strand')


def illumina_library_102u():
    return Construct([
        seg('P5', il.P5), seg('Read 1 site', il.TRUSEQ_READ1[4:]),
        seg('AGCTA spacer', ILM_SPACER), seg('15-base molecule tag', ILM_TAG, feature=ILM_TAG_FEATURE),
        seg('Adapter common end', COMMON),
        seg('TGGG junction', revcomp(TK102U_RIGHT), inferred=True),
        seg('TK102U interval', revcomp(TK102U_PLUS[20:]), inferred=True),
        seg('Region-primer arm (copy)', revcomp(ARM_102U)),
        seg('Read 2 site (copy)', revcomp(il.TRUSEQ_READ2)),
        seg('Index 1 (copy)', revcomp(IDX1), feature=ILM_INDEX),
        seg('P7 (copy)', il.P7_RC),
    ], name='INFERRED — Illumina TK102U library (ILMPCRidx1 example)')


def illumina_linear_copy_102u():
    return Construct([
        seg('ILMGSP_TK102Up primer', ILMGSP_TK102UP),
        seg('Copied TK102U interval', TK102U_PLUS[20:], inferred=True),
        seg('Copied junction', TK102U_RIGHT, inferred=True),
        seg('Copied common end', revcomp(COMMON)),
        seg('Copied tag classes', iupac_complement(ILM_TAG)[::-1], feature=ILM_TAG_FEATURE),
        seg('Copied spacer', revcomp(ILM_SPACER)),
        seg('Copied Read 1 arm', revcomp(ILM_READ1_ARM)),
    ], name='INFERRED — linear copy of the barcoded TK102U strand')


def ds_library_103d():
    return Construct([
        seg('Ion A adapter', ION_A[:-4]), seg('TCAG key', ION_A[-4:]),
        seg('T24 individual index', T24, feature=ION_INDEX),
        seg('N12 molecule tag', 'N' * 12, feature=ION_TAG), seg('Adapter common end', COMMON),
        seg('GAA junction', TK103D_LEFT, inferred=True),
        seg('TK103D interval', TK103D_PLUS[:-20], inferred=True),
        seg('Region-primer arm (copy)', revcomp(ARM_103D.replace('S', 'G'))),
        seg('Linker (copy)', revcomp(LINKER)), seg('trP1 (copy)', revcomp(TRP1)),
    ], name='INFERRED — double-strand-labelled Ion TK103D library')


def linear_product_scene(ligated, copy, primer_name):
    """The barcoded target strand and its new linear copy."""
    sc = Scene()
    target = ligated.strands['target']
    sc.strand('target', target.segs, label=target.label)
    sc.anneal('copy', list(copy.segments), to='target',
              pair=(copy.segments[1].name, target.segs[-2].name),
              unpaired=tuple(p.name for p in copy.segments
                             if 'N12' in p.name or 'tag' in p.name),
              label='INFERRED — linear copy; the plus strand is not copied')
    return sc


def fixed_end(seq):
    """Length of the 3′ run without degenerate letters (the whole primer if none)."""
    n = 0
    for base in reversed(seq):
        if base not in 'ACGT':
            break
        n += 1
    return n


def oligo(name, seq, mod5=''):
    sc = Scene()
    sc.strand('oligo', [seg(name, seq)], label=name, mod5=mod5)
    return sc


def primer(name, seq):
    return Construct([seg(name, seq)], name=name)


# ---- Graph ------------------------------------------------------------------------------
def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    methods = SUPP + ', Supplementary Methods p. 1'
    set1 = g.input('set1_digestion', 'Set1 FastDigest digestion: AlwNI and Alw26I in 12 µL 1× FastDigest '
                   'buffer; 10 min 30 °C, 20 min 37 °C, 10 min 45 °C, 20 min 65 °C', K.CONDITION,
                   source=methods + '; Table S1 (TK102U and TK103D are Set1 regions)')

    def cleanup(key, x, label, selection, state=None, kind=K.MOLECULAR, source=methods):
        sel = g.input(key + '_beads', selection, K.SELECTION, source=source)
        kept = g.product(key + '_kept', label, kind, state=state if state is not None else x.state,
                         inferred=True, source=source)
        waste = g.product(key + '_waste', 'Supernatant and wash fractions', K.WASTE, source=source)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste),
                source=source)
        g.discard(waste, 'Bead purification; recovery is not quantified.')
        return kept

    def digest_and_ligate(k, dna, fragment, adapter_scene, adapter_label, ligated, statement, contact):
        enzymes = g.input(k + '_enzymes', 'FastDigest AlwNI and Alw26I (Set1)', K.CATALYST,
                          source=methods)
        cut = g.product(k + '_cut', 'Restriction fragments with cohesive ends', K.MOLECULAR,
                        state=fragment, inferred=True, source=methods)
        g.react(k + '_digest', 'Cut the DNA to give the region’s cohesive end', S.DIGESTION,
                ((dna, R.TEMPLATE), (enzymes, R.CATALYST), (set1, R.CONDITION)), (cut,),
                source=methods)
        adapter = g.input(k + '_adapter', adapter_label, K.ADAPTER, state=adapter_scene,
                          source=SUPP + ', Table S2/S3 (adapter pair printed for this region)')
        ligase = g.input(k + '_ligase', 'E. coli DNA ligase (60 U)', K.CATALYST, source=methods)
        conditions = g.input(k + '_ligation_conditions', '24 µL with the digest, 12 nmol NAD and 12 pmol '
                             'adapters; four cycles of 1 h each at 16 °C, 13 °C and 10 °C',
                             K.CONDITION, source=methods)
        out = g.product(k + '_ligated', 'Barcode adapter sealed to the target strand', K.MOLECULAR,
                        state=ligated, inferred=True, source=methods)
        geometry = AdapterLigationGeometry.known(
            'cohesive', fragment, adapter_scene, statement=statement,
            contact_pairs=((adapter_scene.ligation_ends[0], fragment.ligation_ends[0]),))
        g.react(k + '_ligate', 'Seal the barcode adapter to the matching restriction end', S.LIGATION,
                ((cut, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
                 (conditions, R.CONDITION)), (out,), geometry=geometry, source=methods)
        return cleanup(k + '_ligation_cleanup', out, 'Purify the ligation products on beads',
                       '1.2× AMPure XP, twice')

    def linear_copy(k, x, primer_label, primer_seq, copy, primer_name):
        src = methods + ', linear amplification'
        p = g.input(k + '_region_primer', primer_label, K.OLIGO, state=primer(primer_name, primer_seq),
                    source=SUPP + ', Tables S2/S3 and Supplementary Methods p. 1')
        q5 = g.input(k + '_q5', 'Q5 Hot Start High-Fidelity DNA polymerase (0.4 U)', K.CATALYST, source=src)
        nts = g.input(k + '_linear_dntps', 'dNTPs (0.2 mM)', K.MOLECULAR, source=src)
        program = g.input(k + '_linear_program', 'Beads resuspended in 20 µL 1× Q5 buffer with 2 µM '
                          'region-primer mix, then removed; 98 °C 30 s; 10 cycles of 98 °C 10 s, '
                          '68 °C 10 s, 72 °C 30 s', K.CONDITION, source=src)
        out = g.product(k + '_linear', 'Linear copies of the barcoded strand', K.MOLECULAR,
                        state=linear_product_scene(x.state, copy, primer_name), inferred=True, source=src)
        g.react(k + '_linear_copy', 'Copy the barcoded strand linearly from the region primer',
                S.EXTENSION, ((x, R.TEMPLATE), (p, R.STRUCTURAL), (q5, R.CATALYST),
                              (nts, R.NUCLEOTIDES), (program, R.CONDITION)), (out,), source=src)
        return cleanup(k + '_linear_cleanup', out, 'Purify the linear products on beads',
                       '1.2× AMPure XP, once')

    def pcr(k, x, forward, reverse, enzyme, program, library, template, statement, src, kind=K.MOLECULAR):
        f = g.input(k + '_pcr_forward', forward[0], K.OLIGO, state=primer(forward[0], forward[1]), source=src)
        r = g.input(k + '_pcr_reverse', reverse[0], K.OLIGO, state=primer(reverse[0], reverse[1]), source=src)
        pol = g.input(k + '_pcr_polymerase', enzyme, K.CATALYST, source=src)
        nts = g.input(k + '_pcr_dntps', 'dNTPs (0.2 mM)', K.MOLECULAR, source=src)
        cond = g.input(k + '_pcr_program', program, K.CONDITION, source=src)
        out = g.product(k + '_amplified', library.name, kind,
                        state=Scene.duplex(list(library), label=library.name), inferred=True, source=src)
        g.react(k + '_pcr', 'Amplify the tagged strands into the library', S.PCR,
                ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (pol, R.CATALYST),
                 (nts, R.NUCLEOTIDES), (cond, R.CONDITION)), (out,),
                geometry=PCRGeometry.exact(template, PCRPrimer(forward[0], forward[1], fixed_end(forward[1])),
                                           PCRPrimer(reverse[0], reverse[1], fixed_end(reverse[1])),
                                           statement=statement), source=src)
        return out

    def ion_sequencing(k, x, library, label):
        run = SOURCE.split(';')[0] + ', Methods 2.4'
        kit = g.input(k + '_templating', 'Ion PI Template OT2 200 Kit v2 or v3 on the Ion OneTouch '
                      'Instrument and Ion OneTouch ES (manufacturer protocol)', K.CONDITION, source=run)
        prepared = g.product(k + '_particles', 'Template-positive Ion Sphere particles', K.MOLECULAR,
                             state=x.state, inferred=True, source=run)
        g.react(k + '_template_particles', 'Clone the library onto particles and enrich them',
                S.GENERIC, ((x, R.TEMPLATE), (kit, R.CONDITION)), (prepared,),
                changes_molecule=False, source=run)
        chem = g.input(k + '_proton', 'Ion PI Sequencing 200 Kit v2 or v3 on the Ion Proton; '
                       'Torrent Suite 4.0 or 4.2', K.CONDITION, source=run)
        loaded = g.product(k + '_loaded', label, K.LIBRARY, state=x.state, inferred=True, source=run)
        g.react(k + '_load', 'Sequence the particles on the Ion Proton', S.GENERIC,
                ((prepared, R.TEMPLATE), (chem, R.CONDITION)), (loaded,), changes_molecule=False,
                source=run)
        g.sequence(loaded, SequencingPlan(
            library=library, primers=(ION_SEQ,), acquired_roles=('Read 1',),
            read_uses={'Read 1': 'extract_then_include'},
            limitation='Methods 2.4–2.5: Ion Proton single reads; reads are split by the 5-base '
                       'individual index, the bases up to the common end are taken as the molecule '
                       'tag, and the rest is aligned to the target. The read length, the index member '
                       'per sample and the sequencing primer are not reported; the primer shown is '
                       'the standard Ion A-adapter primer (inferred).'))
        return loaded

    # Ion Proton, linear amplification (main route; Fig. 2, TK102U).
    ion_dna = g.input('ion_dna', 'Genomic DNA (Megapool reference DNA in Fig. 2) or plasma cfDNA',
                      K.MOLECULAR, primary=True, source=SOURCE.split(';')[0] + ', Methods 2.1 and 2.3')
    ion_adapter = ion_adapter_scene('ion', '', 'CCCA', 'ionBATad1S00T24 / A11T01')
    x = digest_and_ligate('ion', ion_dna, tk102u_fragment_scene(), ion_adapter,
                          'Ion barcode adapter for TK102U (S00T24 + A11T01)', ion_ligated_102u(),
                          'Alw26I leaves a 5′-TGGG overhang on the TK102U minus strand; the printed '
                          'A11T01 strand begins with the complementary 5′-CCCA. The digest supplies the '
                          'genomic 5′ phosphate, so the sense adapter is sealed to the minus strand; '
                          'no 5′ phosphate is printed on A11T01, so its nick stays open.',
                          None)
    x = linear_copy('ion', x, 'trP1PE_TK102U.201Up region primer (2 µM region-primer mix)',
                    TRP1PE_TK102U, ion_linear_copy_102u(), 'trP1PE_TK102U primer')
    pcr_src = methods + '; Table S2 universal T_PCR_A and trP1a'
    x = pcr('ion', x, ('T_PCR_A', T_PCR_A), ('trP1a', TRP1), 'Platinum Taq High Fidelity (0.4 U)',
            'Beads resuspended in 20 µL 1× High Fidelity PCR buffer, 2 mM MgSO4, 0.5 µM each primer, '
            'then removed; 95 °C 2 min; 30 cycles of 95 °C 15 s and 60 °C 1 min (TP53)',
            ion_library_102u(), Construct(list(ion_library_102u()), name='Linear copy, sequencing orientation'),
            'T_PCR_A primes on the copied A adapter at the 3′ end of the linear copy; trP1a primes on '
            'the trP1 tail that the region primer added. The Methods name the “PGM/Proton primers '
            '(Table S2)”; these two are the universal Table S2 oligos for the TP53 regions.', pcr_src)
    x = cleanup('ion_library_cleanup', x, 'Recover the library',
                'AMPure XP beads or agarose gel with MinElute extraction (route per sample not reported)')
    ion_sequencing('ion', x, ion_library_102u(), 'Ion TK102U library on the Ion Proton')

    # Double-strand labelling (Ion; Fig. 4 DS, TK103D).
    ds_methods = SUPP + ', Supplementary Methods p. 2 (double strand labeling)'
    ds_dna = g.input('ds_dna', 'Megapool genomic DNA (Fig. 4 and Fig. S6)', K.MOLECULAR,
                     primary=True, source=SOURCE.split(';')[0] + ', Fig. 4 legend; ' + ds_methods)
    ds_adapter = ion_adapter_scene('ds', 'GAA', '', 'ionBATad1S01T24 / A00T01')
    x = digest_and_ligate('ds', ds_dna, tk103d_fragment_scene(), ds_adapter,
                          'Ion barcode adapter for TK103D (S01T24 + A00T01)', ds_ligated_103d(),
                          'AlwNI leaves a 3′-TTC overhang on the TK103D minus strand; the printed S01T24 '
                          'sense strand ends in the complementary 3′-GAA and is sealed to the plus-strand '
                          '5′ phosphate. A00T01 has no printed 5′ phosphate, so its nick stays open.',
                          None)
    pt = g.input('ds_platinum', 'Platinum Taq DNA Polymerase High Fidelity kit (Taq and Pyrococcus GB-D '
                 'polymerases)', K.CATALYST, source=ds_methods)
    ds_nts = g.input('ds_dntps', 'dNTPs from the Platinum Taq High Fidelity PCR solution', K.MOLECULAR,
                     source=ds_methods)
    ds_hold = g.input('ds_replacement_program', 'Purified ligation products in 20 µL Platinum Taq High '
                      'Fidelity PCR solution (primers already present); 72 °C for 20 or 30 min',
                      K.CONDITION, source=ds_methods)
    replaced = g.product('ds_replaced', 'Both strands carry the same tag', K.MOLECULAR,
                         state=ds_ligated_103d(extended=True), inferred=True, source=ds_methods)
    g.react('ds_replacement', 'Copy the adapter onto the partner strand by strand displacement',
            S.EXTENSION, ((x, R.TEMPLATE), (pt, R.CATALYST), (ds_nts, R.NUCLEOTIDES),
                          (ds_hold, R.CONDITION)), (replaced,), source=ds_methods)
    x = pcr('ds', replaced, ('T_PCR_A', T_PCR_A), ('trP1PE_TK103D.301Dp region primer', TRP1PE_TK103D),
            'Same Platinum Taq High Fidelity enzymes in the tube',
            '0.5 µM T_PCR_A and 0.5 µM region-primer mix; 30 cycles of 95 °C 15 s and 60 °C 1 min '
            '(no linear amplification)', ds_library_103d(),
            Construct(list(ds_library_103d()), name='Double-strand-labelled TK103D template'),
            'T_PCR_A primes on the copied A adapter at the 3′ end of the extended minus strand; the '
            'region primer primes on the plus strand and copies through the sealed adapter. Both '
            'original strands therefore give products with the same N12 tag.', ds_methods)
    x = cleanup('ds_library_cleanup', x, 'Recover the library',
                'AMPure XP beads or agarose gel with MinElute extraction (Methods 2.3; route not reported)',
                source=SOURCE.split(';')[0] + ', Methods 2.3')
    ion_sequencing('ds', x, ds_library_103d(), 'Double-strand-labelled TK103D library on the Ion Proton')

    # Illumina MiSeq (Fig. 3, Fig. S5; TK102U).
    ilm_src = methods + ' and p. 2; Table S3'
    ilm_dna = g.input('illumina_dna', 'Genomic DNA (Fig. 3 and Fig. S5, TK102U)', K.MOLECULAR,
                      primary=True, source=SOURCE.split(';')[0] + ', Results 3.3')
    x = digest_and_ligate('illumina', ilm_dna, tk102u_fragment_scene(), illumina_adapter_scene(),
                          'Illumina barcode adapter for TK102U (ILMadS00 + ILMadA11)',
                          illumina_ligated_102u(),
                          'Alw26I leaves a 5′-TGGG overhang on the TK102U minus strand; the printed '
                          'ILMadA11 begins with the complementary 5′-CCCA. ILMadS00 is sealed to the '
                          'minus strand; no 5′ phosphate is printed on ILMadA11.', None)
    x = linear_copy('illumina', x, 'ILMGSP_TK102Up region primer', ILMGSP_TK102UP,
                    illumina_linear_copy_102u(), 'ILMGSP_TK102Up primer')
    x = pcr('illumina', x, ('ILMPCR1', ILMPCR1), ('ILMPCRidx1 (one of four indexed primers)', ILMPCRIDX1),
            'Platinum Taq High Fidelity',
            'Same PCR as the Ion route, with ILMPCR1 and one indexed primer per sample',
            illumina_library_102u(),
            Construct(list(illumina_library_102u()), name='Linear copy, sequencing orientation'),
            'ILMPCR1 primes on the copied Read 1 arm of ILMadS00 and adds P5; ILMPCRidx1 primes on '
            'the Read 2 tail that the region primer added and adds the six-base index and P7.', ilm_src)
    x = cleanup('illumina_library_cleanup', x, 'Purify the indexed library on beads',
                '1.0× AMPure XP, twice; eluted in 20 µL nuclease-free water', source=ilm_src)
    miseq = g.input('miseq', 'Illumina MiSeq (manufacturer protocol); single-end FASTQ', K.CONDITION,
                    source=SOURCE.split(';')[0] + ', Methods 2.4')
    loaded = g.product('illumina_loaded', 'Illumina TK102U library on the MiSeq', K.LIBRARY,
                       state=x.state, inferred=True, source=SOURCE.split(';')[0] + ', Methods 2.4')
    g.react('illumina_load', 'Sequence the library on the MiSeq', S.GENERIC,
            ((x, R.TEMPLATE), (miseq, R.CONDITION)), (loaded,), changes_molecule=False,
            source=SOURCE.split(';')[0] + ', Methods 2.4')
    g.sequence(loaded, SequencingPlan(
        library=illumina_library_102u(), primers=(sp.TRUSEQ['R1'],), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'extract_then_include'},
        limitation='Methods 2.4: MiSeq single-end reads. Read 1 starts with AGCTA, then the 15-base '
                   'molecule tag and the common end before the TK102U minus strand. DDBJ run DRR027510 '
                   'stores variable-length reads, mean 138.98 bases. An index read and the '
                   'index member per sample are not reported; TruSeq Read 1 is inferred from the '
                   'printed Read 1 arm.'))

    g.declare_reviewed_scope(tuple(k for k in (*g.materials, *g.steps)
                                   if not k.startswith('ds_') or k == 'ds_dna'), SOURCE)
    g.declare_reviewed_scope(tuple(k for k in (*g.materials, *g.steps)
                                   if k.startswith('ds_') and k != 'ds_dna'), ds_methods)
    g.add_source_item(SourceItem(
        'platform_routes', 'Ion, double-strand-labelling and Illumina preparations',
        'Supplementary Methods pp. 1–2 and Tables S1–S3 define the three routes; Methods 2.4 the '
        'two instruments. Reviewed 2026-12-21 for every printed oligo, the restriction ends at the '
        'Table S1 coordinates and the PCR primer pairs.'))
    g.cover_source_item(SourceCoverage('platform_routes', 'modelled', target='ion_loaded'))
    g.add_source_item(SourceItem(
        'heteroduplex_validation', 'Heteroduplex model experiment for double-strand labelling',
        'Supplementary Methods p. 2, Fig. S1 and Table S4: mixed and re-annealed PCR fragments '
        'from Megapool and MIA PaCa-2 go through the same digestion, ligation and replacement '
        'synthesis. The input differs; the library chemistry is the DS route shown.'))
    g.cover_source_item(SourceCoverage('heteroduplex_validation', 'modelled', target='ds_replacement'))
    g.annotate(SourceDiscrepancy(
        'ds_dna', 'MIA PaCa-2 TP53 mutation named R280W and R248W',
        (SourceClaim('Article Methods 2.1 and Supplementary Fig. S1 legend',
                     'MIA PaCa-2 has an R280W mutation; the heteroduplex mix uses the R280W mutant'),
         SourceClaim('Supplementary Fig. S3 legend and Table S4',
                     'MIA PaCa-2 carries TP53 R248W; Table S4 counts the R248W position')),
        'The page does not draw the heteroduplex input; the DS library chemistry is unaffected.',
        'Both statements are in the published article and its supplement.',
        'Which codon the heteroduplex validation scored cannot be settled from these sources; '
        'Table S4 reports R248W counts. The mixing ratio is also printed as 100:1 (Supplementary '
        'Methods p. 2, Fig. S1) and 99:1 (Table S4 note).'))
    return g


ION_SEQ = sp.custom('Read 1', 'Ion A-adapter sequencing primer (standard, inferred)',
                    ION_A[:-4], 'Standard Ion Torrent A-adapter sequencing primer; '
                    'drawn under the 2026-12-20 vendor-chemistry rule', min_anneal=len(ION_A) - 4)


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel, panel
    from protocol_views import SequencingReadout, assemble_page

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    return assemble_page(g, [
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + TITLE + '</h1>',
        '<p>NOIR sequencing labels each target DNA molecule with a random tag. Restriction enzymes '
        'cut next to the target region, and an adapter carrying the tag is joined to the cohesive '
        'end. A region-specific primer then copies the tagged strand ten times before PCR, so an '
        'early PCR error is not copied into a whole read family. Reads with the same tag are '
        'combined into a consensus. The paper’s main route sequences these libraries on the Ion '
        'Proton; it also makes double-strand-labelled Ion libraries and Illumina MiSeq libraries. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p>In the double-strand-labelled route the linear copying is skipped. A strand-displacing '
        'polymerase extends the partner strand from the open nick through the adapter, so both '
        'strands of the molecule carry the same tag before PCR; the paper validated this with a '
        'heteroduplex model experiment, and the regions it reports for this route exclude TK102U. '
        'The Illumina adapter carries a 15-base tag in which each position lacks one base, so a '
        'read error that produces the missing base is detected.</p>',
        '<p><a href="https://doi.org/10.1093/dnares/dsv010">Kukita et al., DNA Research (2015)</a> · '
        '<a href="' + NOTES + '">Research notes and source evidence</a></p>',
        info('INFERRED — every adapter and primer is printed in Supplementary Tables S2 and S3. The '
             'genomic bases are hg19 at the Table S1 coordinates; the restriction ends are computed '
             'from them and checked against the printed adapter ends. The Ion and Illumina sequencing '
             'primers are standard vendor primers, and the T24, ILMPCRidx1 and region choices are '
             'examples: the paper does not say which index each sample used.'),
        AnnotationSlot.INTRO,
        '<h2>Ion Proton library with linear copying (TK102U)</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'ion_loaded')),
        '<h2>Double-strand-labelled Ion library (TK103D)</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'ds_loaded')),
        '<h2>Illumina MiSeq library (TK102U)</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'illumina_loaded')),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Each read starts in the adapter, passes the sample index (Ion) and the molecule tag, '
        'crosses the restriction junction and continues into the target strand. Reads are grouped '
        'by tag; tags with too few reads are removed as errors, and each remaining family gives one '
        'consensus molecule.</p>',
        '<h3>Ion Proton (linear-copy route)</h3>',
        SequencingReadout('ion_loaded', caption='INFERRED — Ion TK102U library').render_library(g),
        '<h3>Ion Proton (double-strand labelling)</h3>',
        SequencingReadout('ds_loaded', caption='INFERRED — Ion TK103D library').render_library(g),
        '<h3>Illumina MiSeq</h3>',
        SequencingReadout('illumina_loaded',
                          caption='INFERRED — Illumina TK102U library').render_library(g),
        '</section>',
        '<details><summary>Printed adapter and primer orders</summary>',
        panel(ion_adapter_scene('ion', '', 'CCCA', 'ionBATad1S00T24 / A11T01').rows(),
              caption='Ion TK102U adapter pair (Table S2); the antisense strand has filler '
                      'bases instead of the index'),
        panel(illumina_adapter_scene().rows(), caption='Illumina TK102U adapter pair (Table S3)'),
        info('Region primers: trP1PE_TK102U.201Up ' + TRP1PE_TK102U + '; trP1PE_TK103D.301Dp '
             + TRP1PE_TK103D + '; ILMGSP_TK102Up ' + ILMGSP_TK102UP + '. PCR primers: T_PCR_A '
             + T_PCR_A + '; trP1a ' + TRP1 + '; ILMPCR1 ' + ILMPCR1 + '; ILMPCRidx1 ' + ILMPCRIDX1
             + ' (idx2–4 differ only in the six-base index). Several Table S2 sense adapters carry a '
               '5′ biotin “for other experiments”; T24 has none.'),
        '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('Three sequencing endpoints', sorted(g.sequencing), ['ds_loaded', 'illumina_loaded', 'ion_loaded'])
    c('DS route skips linear copying', 'ds_linear_copy' in g.steps, False)
    c('Ion PCR uses the bead-purified linear products',
      g.steps['ion_pcr'].inputs[0].material, 'ion_linear_cleanup_kept')
    c('Molecule tags keep their platform widths',
      tuple(len(p.top) for c in (ion_library_102u(), illumina_library_102u())
            for p in c.segments if p.feature in (ION_TAG, ILM_TAG_FEATURE)), (12, 15))
    lib = illumina_library_102u()
    tag, = [s for s in sp.feature_spans(lib, (sp.TRUSEQ['R1'],), {'Read 1': 40})
            if s.feature.role == 'umi']
    c('Illumina Read 1 reaches the tag after AGCTA', (tag.cycle_start, tag.cycle_end), (6, 20))
    ion = ion_library_102u()
    spans = sp.feature_spans(ion, (ION_SEQ,), {'Read 1': 40})
    c('Ion read: key TCAG, then index (5–9) and N12 tag (10–21)',
      [(s.feature.role, s.cycle_start, s.cycle_end) for s in spans],
      [('sample_index', 5, 9), ('umi', 10, 21)])
    src = Source(sources_root() / HERE.parent.name / 'dnares_dsv010_supp_supp_dsv010_dsv010supp.pdf.txt',
                 'Published supplement Tables S2/S3')
    if have(c, src, label='Printed oligo transcription'):
        text = ''.join(src.path.read_text().split())
        for name, seq in PRINTED.items():
            c('Table S2/S3 prints ' + name, seq in text, True)
        c('Table S3 calls BDHVBDHVBDHVBDH the molecular barcode',
          '"BDHVBDHVBDHVBDH"sequenceismolecularbarcode' in text, True)
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
