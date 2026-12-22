"""DM-Seq (optimized GBM route): 5pyC Y adapters, methylated copy strand, protection,
A3A deamination and dual-index PCR.

Sources: Zhang et al., Nat. Chem. Biol. (2023), doi:10.1038/s41589-023-01318-1, published
version of record (dm-seq.pdf) Methods ("General gDNA processing", "Optimized DM-Seq workflow",
"Spike-in controls", "GBM bioinformatics") and Supplementary Note + Supplementary Table 1
(MOESM1). The A3A snap-cooling and ramp are taken from the delegated ACE-seq method (ref. 42,
Wang et al., Methods Mol. Biol. 2021) as printed in Schutsky et al., Nat. Biotechnol. 2018
Supplementary Protocol 2 (local copy ace-seq__10.1038+nbt.4204); the 2021 chapter itself is not
on disk.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from page import head, info
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SourceCoverage, SequencingPlan, Terminal, Disposition,
                            AnnotationSlot, SourceDiscrepancy, SourceClaim)
from adapter_ligation import AdapterLigationGeometry
from endprep import ThreePrimeOverhangAdapter, dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer
import illumina as il
import seqprimers as sp

PAGE_FILE = 'dm-seq.html'
_STD = ('Standard vendor chemistry drawn as INFERRED under the 2026-12-20 rule: the study names IDT xGen '
        'Y-shaped adapters (analogous to 10005974) and NEBNext E7600S dual-index primers but prints no '
        'sequence. The drawn strand is the standard TruSeq-compatible orders from lib/illumina.py.')
SOURCE_OLIGO_EXCEPTIONS = {'adapter_bottom_oligo': _STD, 'index_f': _STD, 'index_r': _STD}
TITLE = 'DM-Seq — 5mC and 5hmC at base resolution with a methylated copy strand'
SOURCE = ('Zhang et al., Nat. Chem. Biol. (2023) doi:10.1038/s41589-023-01318-1, version of record '
          'Methods, Supplementary Note and Supplementary Table 1')
DEAM_SOURCE = ('Delegated A3A snap-cooling and ramp: ref. 42 (Wang et al. 2021) as printed in '
               'Schutsky et al. 2018 Supplementary Protocol 2 (ace-seq__10.1038+nbt.4204)')

# Supplementary Table 1, methylated copy primer (v2), every printed C is /5mC/.
COPY_WRITTEN = 'GA/5mC/TGGAGTT/5mC/AGA/5mC/GTGTG/5mC/T/5mC/TT/5mC/GAT/5mC/'
COPY_BODY = COPY_WRITTEN.replace('/5mC/', 'C')
COPY_PAIRED = 25         # 5' bases that pair with the adapter without a gap

# INFERRED standard vendor chemistry: the stubby TruSeq-compatible Y adapter (IDT xGen stubby
# adapter format, supplement: "analogous to 10005974") with every C replaced by 5pyC.
ADAPTER_TOP = il.TRUSEQ_READ1            # 5'-...GATCT-3' (3' dT overhang)
ADAPTER_BOTTOM = il.INDEX1_PRIMER        # 5'-phosphate strand
ARM_TOP, STEM_TOP = ADAPTER_TOP[:20], ADAPTER_TOP[20:32]
STEM_BOTTOM, ARM_BOTTOM = ADAPTER_BOTTOM[:12], ADAPTER_BOTTOM[12:]
Y_ADAPTER = ThreePrimeOverhangAdapter('Y-adapter ligating stem', STEM_TOP + 'T', STEM_BOTTOM)
assert ADAPTER_TOP == ARM_TOP + STEM_TOP + 'T' and revcomp(STEM_TOP) == STEM_BOTTOM

INSERT_N = 18
I5 = feature('dmseq.i5', 'sample_index', 'unknown',
             note='NEBNext i5 index; the member used for each library is not reported.')
I7 = feature('dmseq.i7', 'sample_index', 'unknown',
             note='NEBNext i7 index; the member used for each library is not reported.')


def insert_segment(name='Host genomic insert'):
    return Segment(name, 'N' * INSERT_N, placeholder=True,
                   note='Unknown human genomic sequence; length drawn arbitrarily.')


def genomic_duplex():
    return Construct([insert_segment('Genomic DNA')], name='sheared genomic DNA')


def tailed():
    return repair_and_dA_tail(Construct([insert_segment()]), inferred=True)


def top_arm():
    return Segment('Y-adapter P5-side arm', ARM_TOP, 'r1', note='Every C is 5pyC.')


def adapter_scene():
    sc = Scene()
    stem = Segment('Y-adapter stem (P5-side strand)', STEM_TOP, note='Every C is 5pyC.')
    tip = Segment('Y-adapter 3′ dT', 'T')
    bstem = Segment('Y-adapter stem (5′-phosphate strand)', STEM_BOTTOM)
    barm = Segment('Y-adapter P7-side arm', ARM_BOTTOM, 'r2', note='Every C is 5pyC.')
    sc.strand('adapter top', [top_arm(), stem, tip], label='Annealed Y adapter')
    sc.anneal('adapter bottom', [bstem, barm], to='adapter top', pair=(bstem.name, stem.name),
              unpaired=(barm.name, top_arm().name), mod5='p', label='Annealed Y adapter')
    sc.overhang('adapter top', tip.name, polarity='3-prime')
    return sc


def adapter_top_scene():
    sc = Scene()
    sc.strand('adapter top strand', [top_arm(), Segment('Y-adapter stem (P5-side strand)', STEM_TOP),
                                     Segment('Y-adapter 3′ dT', 'T')], label='Adapter strand with 3′ dT')
    return sc


def adapter_bottom_scene():
    sc = Scene()
    sc.strand('adapter bottom strand', [Segment('Y-adapter stem (5′-phosphate strand)', STEM_BOTTOM),
                                        Segment('Y-adapter P7-side arm', ARM_BOTTOM, 'r2')],
              mod5='p', label='Adapter 5′-phosphate strand')
    return sc


def original_segments(*, deaminated=False):
    """The adapter-bearing original strand, 5'→3', with the 3' stem split for the copy primer."""
    ins = insert_segment('Deaminated host insert' if deaminated else 'Host genomic insert')
    if deaminated:
        ins = Segment(ins.name, ins.top, placeholder=True,
                      note='Unprotected C may now be dU and 5mC may now be dT; protected C stays.')
    return [top_arm(), Segment('Y-adapter stem (P5-side strand)', STEM_TOP),
            Segment('Y-adapter 3′ dT', 'T'), ins, Segment('insert 3′ dA', 'A'),
            Segment('stem, bases paired by the copy primer tail', STEM_BOTTOM[:5]),
            Segment('stem base left as a bulge', STEM_BOTTOM[5]),
            Segment('stem, bases paired by the copy primer body', STEM_BOTTOM[6:]),
            Segment('P7-side arm, paired by the copy primer', ARM_BOTTOM[:19], 'r2'),
            Segment('P7-side arm, 3′ end', ARM_BOTTOM[19:], 'r2')]


def ligated_scene():
    sc = Scene()
    sc.strand('original', original_segments(), label='Adapter-bearing original strand')
    return sc


def copy_segments(*, synthesized=True):
    body = Segment('v2 copy primer, paired part', COPY_BODY[:COPY_PAIRED],
                   note='5′ part; every C is 5mC.')
    gap = Segment('bulge in the printed primer', '-', placeholder=True,
                  note='The printed v2 body lacks one C relative to the adapter stem complement.')
    tail = Segment('v2 copy primer, 3′ tail', COPY_BODY[COPY_PAIRED:], note='3′ tail; every C is 5mC.')
    parts = [body, gap, tail]
    if synthesized:
        orig = original_segments()
        template = orig[:5]
        syn = complement_segments(template, suffix=' (copy)')
        parts += syn
    return parts


def copy_scene(*, extended):
    sc = Scene()
    sc.strand('original', original_segments(), label='Original adapter-bearing strand')
    segs = copy_segments(synthesized=extended)
    sc.anneal('copy', segs, to='original',
              pair=(segs[0].name, 'stem, bases paired by the copy primer body'),
              unpaired=(segs[1].name, segs[2].name, 'stem base left as a bulge'),
              label='Methylated copy primer annealed' if not extended
              else 'Bst copy strand with 5mC at every incorporated C')
    return sc


def _single_scene(name, segs, label):
    sc = Scene()
    sc.strand(name, segs, label=label)
    return sc


def _copy_strand_segments():
    return [Segment('v2 copy primer', COPY_BODY, note='Every C is 5mC.'),
            Segment('copy strand (placeholder)', 'n' * INSERT_N, placeholder=True,
                    note='All C of the copy strand are 5mC.')]


def _copy_deaminated_segments():
    cp = ''.join('T' if b == 'C' else b for b in COPY_BODY)
    return [Segment('copy primer after deamination', cp,
                    note='Every 5mC of the copy primer is deaminated to T.'),
            Segment('copy strand after deamination (placeholder)', 'n' * INSERT_N, placeholder=True,
                    note='All C of the copy strand were 5mC and are now T.')]


def pcr_template():
    ins = insert_segment('Deaminated host insert')
    return Construct([top_arm(), Segment('Y-adapter stem (P5-side strand)', STEM_TOP),
                      Segment('Y-adapter 3′ dT', 'T'), ins, Segment('insert 3′ dA', 'A'),
                      Segment('Y-adapter stem (5′-phosphate strand)', STEM_BOTTOM),
                      Segment('Y-adapter P7-side arm', ARM_BOTTOM, 'r2')],
                     name='deaminated original strand')


def i5_primer():
    return Construct([Segment('P5', il.P5, 'p5'),
                      Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, feature=I5),
                      Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1, 'r1')], name='NEBNext i5 primer')


def i7_primer():
    return Construct([Segment('P7', il.P7, 'p7'),
                      Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, feature=I7),
                      Segment('TruSeq Read 2 arm', il.TRUSEQ_READ2, 'r2')], name='NEBNext i7 primer')


def final_library():
    return Construct([Segment('P5', il.P5, 'p5'),
                      Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, feature=I5),
                      Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1, 'r1'),
                      insert_segment('Deaminated host insert'),
                      Segment('TruSeq Read 2 arm (copy)', revcomp(il.TRUSEQ_READ2), 'r2'),
                      Segment('i7 index (copy)', 'N' * 8, 'cbc', placeholder=True, feature=I7),
                      Segment('P7 (copy)', revcomp(il.P7), 'p7')],
                     name='INFERRED indexed DM-Seq library')


def copy_primer_state():
    sc = Scene()
    sc.strand('copy_primer', [Segment('v2', COPY_BODY,
                                      note='Every C printed as /5mC/ in Supplementary Table 1; '
                                           'synthetic DNA methylation, not native methylation.')])
    return sc


@dataclass(frozen=True)
class ModifiedDNA:
    sequence: str
    marks: tuple = ()

    def __post_init__(self):
        if not self.sequence or set(self.sequence) - set('ACGTU'):
            raise ValueError('explicit DNA nucleobases required')
        if (len(dict(self.marks)) != len(self.marks)
                or any(type(i) is not int or not 0 <= i < len(self.sequence)
                       or self.sequence[i] != 'C'
                       or m not in {'5mC', '5hmC', '5gmC', '5cxmC', '5pyC'} for i, m in self.marks)):
            raise ValueError('named modified cytosine positions required')

    def glucosylate_selected(self):
        return replace(self, marks=tuple((i, '5gmC' if m == '5hmC' else m) for i, m in self.marks))

    def carboxymethylate_selected(self, positions):
        marks = dict(self.marks)
        for i in positions:
            if type(i) is not int or i < 0 or self.sequence[i:i + 2] != 'CG' or i in marks:
                raise ValueError('selected native unmodified CpG required')
            marks[i] = '5cxmC'
        return replace(self, marks=tuple(sorted(marks.items())))

    def deaminate_selected(self):
        marks, seq, kept = dict(self.marks), list(self.sequence), []
        for i, b in enumerate(seq):
            if b != 'C':
                continue
            m = marks.get(i)
            if m == '5hmC':
                raise ValueError('unprotected 5hmC fate not assigned here')
            if m == '5mC':
                seq[i] = 'T'
            elif m is None:
                seq[i] = 'U'
            else:
                kept.append((i, m))
        return ModifiedDNA(''.join(seq), tuple(kept))


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    s_in = 'Methods, General gDNA processing and Spike-in controls; Supplementary Note, Shear DNA'
    s_end = 'Supplementary Note, End-Repair DNA'
    s_lig = 'Methods, General gDNA processing; Supplementary Note, Ligate Illumina Y-Shaped Adapters'
    s_copy = 'Methods, Optimized DM-Seq workflow; Supplementary Note, Anneal copy primer and extend 5mC copy strand'
    s_prot = 'Methods, Optimized DM-Seq workflow; Supplementary Note, Protect 5hmC, Degrade uncopied strands, DNA carboxymethylation'
    s_deam = 'Methods, Optimized DM-Seq workflow; ' + DEAM_SOURCE
    s_idx = 'Methods, Optimized DM-Seq workflow; Supplementary Note, qPCR and Indexing PCR'

    def cond(key, label, source):
        return g.input(key, label, K.CONDITION, source=source)

    def cleanup(key, x, label, selection, source):
        sel = g.input(key + '_selection', selection, K.SELECTION, source=source)
        kept = g.product(key + '_kept', label, K.MOLECULAR, state=x.state)
        waste = g.product(key + '_waste', 'Material removed at ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste), source=source)
        g.discard(waste, 'Physical separation only; recovery is not predicted.')
        return kept

    def qc(key, x, label, source):
        keep = g.product(key + '_retained', 'DNA retained for the library', K.MOLECULAR, state=x.state)
        test = g.product(key + '_assay', label, K.QC)
        g.react(key, 'Take an analytical aliquot', S.SPLIT, ((x, R.TEMPLATE),), (keep, test),
                changes_molecule=False, source=source)
        g.mark_terminal(Terminal(test.id, Disposition.QC, 'Analytical aliquot only.'))
        return keep

    # ---- input, shearing
    gdna = g.input('genomic', 'Extracted human glioblastoma genomic DNA', K.MOLECULAR, primary=True,
                   state=genomic_duplex(), source=s_in)
    spikes = g.input('spikes', 'Spike-in mix: unmethylated pUC19, CpG-methylated lambda and T4-hmC DNA',
                     K.MOLECULAR, source=s_in)
    spiked = g.product('spiked', 'Genomic DNA with the three control DNAs', K.MOLECULAR,
                       state=genomic_duplex())
    g.react('spike', 'Add the control DNAs', S.GENERIC, ((gdna, R.TEMPLATE), (spikes, R.SPIKE_IN)),
            (spiked,), changes_molecule=False, source=s_in)
    covaris = cond('shear_condition', 'Covaris focused-ultrasonication program', s_in)
    sheared = g.product('sheared', 'Sheared DNA fragments', K.MOLECULAR, state=genomic_duplex())
    g.react('shear', 'Shear the DNA', S.FRAGMENTATION, ((spiked, R.TEMPLATE), (covaris, R.CONDITION)),
            (sheared,), source=s_in)
    x = cleanup('shear_clean', sheared, 'Sheared DNA recovered from beads',
                'SPRI beads, left-sided 1.2×', s_in)
    x = qc('input_qubit', x, 'Qubit HS aliquot', s_in)

    # ---- end prep and adapter ligation
    prepped = g.product('endprep_product', 'End-repaired, 5′-phosphorylated, 3′ dA-tailed DNA',
                        K.MOLECULAR, state=dA_tailed_scene(tailed(), label='End-prepared DNA'))
    enzyme = g.input('endprep_enzyme', 'NEBNext Ultra II End Prep enzyme mix (E7546S)', K.CATALYST,
                     source=s_end)
    buf = cond('endprep_buffer', 'NEBNext Ultra II End Prep reaction buffer and thermal program', s_end)
    g.react('endprep', 'Repair the ends and add a 3′ dA', S.END_REPAIR,
            ((x, R.TEMPLATE), (enzyme, R.CATALYST), (buf, R.CONDITION)), (prepped,), source=s_end)

    top_o = g.input('adapter_top_oligo', 'Adapter strand with 3′ dT, every C synthesized as 5pyC '
                    '(INFERRED stubby TruSeq-type sequence)', K.OLIGO, state=adapter_top_scene(), source=s_lig)
    bot_o = g.input('adapter_bottom_oligo', '5′-phosphorylated adapter strand, every C synthesized as 5pyC '
                    '(INFERRED stubby TruSeq-type sequence)', K.OLIGO, state=adapter_bottom_scene(), source=s_lig)
    anneal_prog = cond('adapter_anneal_program', 'Adapter annealing program', s_lig)
    adapter = g.product('adapter', 'Annealed 5pyC Y adapter', K.ADAPTER, state=adapter_scene(), inferred=True)
    g.react('anneal_adapters', 'Anneal the two adapter strands', S.HYBRIDIZATION,
            ((top_o, R.TEMPLATE), (bot_o, R.STRUCTURAL), (anneal_prog, R.CONDITION)), (adapter,), source=s_lig)

    ligase = g.input('ligase', 'NEBNext Ultra II Ligation Master Mix', K.CATALYST, source=s_lig)
    enhancer = g.input('ligation_enhancer', 'NEBNext Ligation Enhancer', K.CONDITION, source=s_lig)
    ligation_prog = cond('ligation_program', 'Ligation incubation', s_lig)
    ligated = g.product('ligated', 'Adapter-ligated DNA (representative original strand shown)',
                        K.MOLECULAR, state=ligated_scene(), inferred=True)
    adapter_view = adapter_scene()
    donor = next(e for e in adapter_view.overhangs if e.strand == 'adapter top')
    recipient = next(e for e in prepped.state.overhangs if e.strand == 'top')
    g.react('ligate', 'Ligate the Y adapter to each end', S.LIGATION,
            ((prepped, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (enhancer, R.CONDITION), (ligation_prog, R.CONDITION)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', prepped.state, adapter_view, contact_pairs=((donor, recipient),),
                statement='INFERRED standard stubby Y adapter: its 3′ dT pairs the end-prep 3′ dA. '
                          'The drawn strand carries the P5-side arm at the 5′ end of the insert and '
                          'the P7-side arm after the 3′ dA.'),
            source=s_lig)
    x = cleanup('adapter_clean', ligated, 'Ligated DNA recovered from beads',
                'SPRI beads, left-sided 1.2×', s_lig)
    x = qc('ligated_qubit', x, 'Qubit HS aliquot of the ligated DNA', s_lig)
    used = g.product('copy_input', 'Ligated DNA allocated to the copy reaction', K.MOLECULAR, state=x.state)
    rest = g.product('copy_remainder', 'Unallocated ligated DNA', K.MOLECULAR, state=x.state)
    g.react('copy_allocate', 'Allocate DNA to the copy reaction', S.SPLIT, ((x, R.TEMPLATE),),
            (used, rest), changes_molecule=False, source=s_copy)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'The source does not assign the remainder.'))

    # ---- copy strand
    primer = g.input('copy_primer', 'Methylated copy primer v2 (Supplementary Table 1; every C is 5mC)',
                     K.OLIGO, state=copy_primer_state(), source=s_copy,
                     chemical_state=ModifiedDNA(COPY_BODY, tuple((i, '5mC') for i, b in enumerate(COPY_BODY)
                                                                 if b == 'C')))
    nts = tuple(g.input('copy_' + n.lower(), n + ', 1 mM final in the copy reaction', K.MOLECULAR, source=s_copy)
                for n in ('dATP', 'dGTP', 'dTTP', 'dmCTP'))
    anneal_c = cond('copy_anneal_program', 'Copy-primer annealing program in CutSmart buffer', s_copy)
    annealed = g.product('copy_annealed', 'Methylated copy primer annealed to the adapter-bearing strand',
                         K.MOLECULAR, state=copy_scene(extended=False), inferred=True)
    g.react('copy_anneal', 'Anneal the methylated copy primer to the P7-side adapter arm', S.HYBRIDIZATION,
            ((used, R.TEMPLATE), (primer, R.STRUCTURAL), (anneal_c, R.CONDITION)), (annealed,),
            source=s_copy)
    bst = g.input('bst', 'Bst DNA polymerase, large fragment', K.CATALYST, source=s_copy)
    bst_c = cond('bst_condition', 'Bst extension incubation', s_copy)
    copied = g.product('copied', 'Original strand with a 5mC copy strand synthesized from the primer',
                       K.MOLECULAR, state=copy_scene(extended=True), inferred=True)
    g.react('copy', 'Extend the copy primer through the insert and the P5-side adapter', S.EXTENSION,
            ((annealed, R.TEMPLATE), (bst, R.CATALYST), (bst_c, R.CONDITION))
            + tuple((n, R.NUCLEOTIDES) for n in nts), (copied,), source=s_copy)

    # ---- protection
    ugt = g.input('glucosylate_sugar', 'UDP-glucose', K.MOLECULAR, source=s_prot)
    bgt = g.input('glucosylate_gt', 'T4 phage β-glucosyltransferase', K.CATALYST, source=s_prot)
    bgt_c = cond('glucosylate_condition', 'βGT incubation in CutSmart buffer', s_prot)
    glc = g.product('glucosylated', 'DNA with native 5hmC protected as glucosyl-5hmC', K.MOLECULAR,
                    state=copied.state)
    g.react('glucosylate', 'Glucosylate native 5hmC', S.CHEMICAL_CONVERSION,
            ((copied, R.TEMPLATE), (ugt, R.STRUCTURAL), (bgt, R.CATALYST), (bgt_c, R.CONDITION)), (glc,),
            source=s_prot)
    mbn = g.input('mungbean_enzyme', 'Mung Bean Nuclease', K.CATALYST, source=s_prot)
    mbn_c = cond('mungbean_condition', 'Mung Bean Nuclease incubation', s_prot)
    mbd = g.product('mungbean_product', 'Copied duplexes; uncopied or partly copied strands digested',
                    K.MOLECULAR, state=copied.state)
    g.react('mungbean', 'Degrade uncopied and partly copied strands', S.DIGESTION,
            ((glc, R.TEMPLATE), (mbn, R.CATALYST), (mbn_c, R.CONDITION)), (mbd,), source=s_prot)
    x = cleanup('mung_clean', mbd, 'Copied DNA recovered from beads', 'SPRI beads, 1.2×', s_prot)
    mtase = g.input('cx_mtase', 'MBP-M.MpeI-N374K carboxymethyltransferase', K.CATALYST, source=s_prot)
    cxsam = g.input('cx_donor', 'CxSAM, the carboxy-SAM analog', K.MOLECULAR, source=s_prot)
    cx_c = cond('cx_condition', 'Carboxymethylation buffer, overnight incubation then heat denaturation', s_prot)
    cx = g.product('cx_product', 'DNA with native unmodified CpG protected as 5cxmC', K.MOLECULAR,
                   state=copied.state)
    g.react('cx', 'Carboxymethylate native unmodified CpG cytosines', S.CHEMICAL_CONVERSION,
            ((x, R.TEMPLATE), (mtase, R.CATALYST), (cxsam, R.STRUCTURAL), (cx_c, R.CONDITION)), (cx,),
            source=s_prot)
    pk = g.input('pk_enzyme', 'Proteinase K', K.CATALYST, source=s_prot)
    pk_c = cond('pk_condition', 'Proteinase K incubation', s_prot)
    digested = g.product('pk_product', 'DNA after protein digestion', K.MOLECULAR, state=copied.state)
    g.react('pk', 'Digest the methyltransferase', S.DEPROTEINIZATION,
            ((cx, R.TEMPLATE), (pk, R.CATALYST), (pk_c, R.CONDITION)), (digested,), source=s_prot)
    x = cleanup('pk_clean', digested, 'Protected DNA recovered from beads', 'SPRI beads, 1.2×', s_prot)

    # ---- A3A deamination
    denature_c = cond('denature_condition', 'Denature then snap-cool (ACE-seq Supplementary Protocol 2: '
                      'DMSO, heat, freeze)', s_deam)
    orig_ss = g.product('original_ss', 'Single-stranded original adapter-bearing strand', K.MOLECULAR,
                        state=_single_scene('original', original_segments(), 'Original adapter-bearing strand'))
    copy_ss = g.product('copy_ss', 'Single-stranded methylated copy strand', K.MOLECULAR,
                        state=_single_scene('copy', _copy_strand_segments(), 'Copy strand, separated from the original'))
    g.react('denature', 'Separate the strands', S.STRAND_SEPARATION,
            ((x, R.TEMPLATE), (denature_c, R.CONDITION)), (orig_ss, copy_ss), source=s_deam)
    a3a = g.input('deaminase', 'MBP-A3A-His (APOBEC3A), 6 µM in the 50 µL reaction', K.CATALYST,
                  source='Methods, Oligonucleotide assay for A3A deamination and Optimized DM-Seq workflow')
    a3a_c = cond('deaminate_condition', 'A3A reaction buffer and slow 4 °C to 50 °C ramp', s_deam)
    orig_d = g.product('original_deaminated', 'Original strand: unprotected C now dU, 5mC now dT, protected C kept',
                       K.MOLECULAR, inferred=True,
                       state=_single_scene('original', original_segments(deaminated=True),
                                           'Original strand: protected C persists, unprotected C is now dU'))
    copy_d = g.product('copy_deaminated', 'Copy strand: every 5mC deaminated to T', K.MOLECULAR, inferred=True,
                       state=_single_scene('copy', _copy_deaminated_segments(),
                                           'Copy strand: no C left to prime from'))
    g.react('deaminate', 'Deaminate the single-stranded DNA', S.CHEMICAL_CONVERSION,
            ((orig_ss, R.TEMPLATE), (copy_ss, R.TEMPLATE), (a3a, R.CATALYST), (a3a_c, R.CONDITION)),
            (orig_d, copy_d), source='Methods, Optimized DM-Seq workflow; ' + DEAM_SOURCE)
    sel = g.input('deamination_clean_selection', 'SPRI beads, 1.2×', K.SELECTION, source=s_deam)
    x = g.product('deamination_clean_kept', 'Original strands recovered from beads', K.MOLECULAR, state=orig_d.state)
    copy_kept = g.product('deamination_clean_copy', 'Deaminated copy strands recovered with them', K.MOLECULAR,
                          state=copy_d.state)
    waste = g.product('deamination_clean_waste', 'Material removed at the bead cleanup', K.WASTE)
    g.react('deamination_clean', 'Recover the deaminated DNA from beads', S.CLEANUP,
            ((orig_d, R.TEMPLATE), (copy_d, R.TEMPLATE), (sel, R.SELECTION)), (x, copy_kept, waste),
            source=s_deam)
    g.discard(waste, 'Physical separation only; recovery is not predicted.')
    g.mark_terminal(Terminal(copy_kept.id, Disposition.UNRESOLVED,
                             'The copy strand stays in the preparation; it is not primed because it has no C left, '
                             'not because it was removed.'))

    # ---- qPCR cycle test, indexing PCR
    analytical = g.product('qpcr_assay', 'Aliquot for the analytical qPCR', K.QC, state=x.state)
    production = g.product('qpcr_retained', 'Deaminated DNA kept for indexing', K.MOLECULAR, state=x.state)
    g.react('qpcr', 'Take an analytical aliquot for qPCR', S.SPLIT, ((x, R.TEMPLATE),),
            (production, analytical), changes_molecule=False, source=s_idx)
    g.mark_terminal(Terminal(analytical.id, Disposition.QC,
                             'Analytical qPCR only: it fixes the indexing cycle number.'))
    cycles = g.input('index_cycles', 'Indexing cycle number chosen from the half-maximum qPCR cycle',
                     K.CONDITION, source=s_idx)
    f = g.input('index_f', 'NEBNext i5 primer: P5, i5 index, TruSeq Read 1 arm', K.OLIGO,
                state=i5_primer(), source=s_idx)
    r = g.input('index_r', 'NEBNext i7 primer: P7, i7 index, TruSeq Read 2 arm', K.OLIGO,
                state=i7_primer(), source=s_idx)
    mix = g.input('index_master', 'KAPA HiFi HotStart Uracil+ ReadyMix', K.CATALYST, source=s_idx)
    lib = g.product('index_pcr_product', 'Indexed DM-Seq PCR product', K.MOLECULAR,
                    state=final_library(), inferred=True)
    template = pcr_template()
    g.react('index_pcr', 'Add P5, P7 and the sample indexes by PCR', S.PCR,
            ((production, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (mix, R.CATALYST),
             (cycles, R.CONDITION)), (lib,),
            geometry=PCRGeometry.exact(
                template, PCRPrimer('NEBNext i5', il.P5 + 'N' * 8 + il.TRUSEQ_READ1, len(il.TRUSEQ_READ1),
                                    inferred=True),
                PCRPrimer('NEBNext i7', il.P7 + 'N' * 8 + il.TRUSEQ_READ2, len(il.TRUSEQ_READ2),
                          inferred=True),
                statement='INFERRED: the i5 primer 3′ arm matches the adapter P5-side strand and the i7 primer '
                          '3′ arm pairs the P7-side arm after the dA; the copy strand carries T where the '
                          'primer had 5mC and is not primed.'),
            source=s_idx)
    x = cleanup('pcr_clean', lib, 'Indexed library recovered from beads', 'SPRI beads, 0.8×', s_idx)
    x = qc('final_qc', x, 'Qubit and Bioanalyzer aliquots', 'Supplementary Note, BioAnalyzer Quality Control')

    run_source = 'Methods, GBM bioinformatics (NextSeq High Output kit v2.5, 75-bp single-end)'
    nextseq = g.input('nextseq', 'Illumina NextSeq 500/550 High Output kit v2.5', K.CONDITION, source=run_source)
    loaded = g.product('submitted_gbm_library', 'GBM DM-Seq library loaded for sequencing', K.LIBRARY,
                       state=final_library(), inferred=True)
    g.react('load', 'Load the library on the NextSeq', S.GENERIC,
            ((x, R.TEMPLATE), (nextseq, R.CONDITION)), (loaded,), changes_molecule=False, source=run_source)
    g.sequence(loaded, SequencingPlan(
        library=final_library(),
        primers=(sp.TRUSEQ['R1'],),
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 75},
        read_uses={'Read 1': 'include'},
        limitation='GBM libraries were sequenced single-end, 75 bases on a NextSeq High Output v2.5 '
                   '(Methods, GBM bioinformatics). The Methods report no index read, the NEBNext '
                   'i5 and i7 members are not given, and the SI MiSeq Nano v2 runs (spike-in tests) '
                   'are not drawn.'))

    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    g.add_source_item(SourceItem(
        'assembly', 'Full DM-Seq route: adapter, copy strand, protection, deamination, indexing',
        'Methods and Supplementary Note on disk (version of record); A3A snap-cool and ramp from the '
        'ACE-seq protocol that ref. 42 reprints.'))
    g.cover_source_item(SourceCoverage('assembly', 'modelled', target='index_pcr', reason=REVIEW))

    g.annotate(SourceDiscrepancy(
        'copy_anneal', 'Copy primer v2 prints one C fewer than the adapter stem complement',
        (SourceClaim('Supplementary Table 1, methylated copy primer (v2)',
                     'GA/5mC/TGGAGTT/5mC/AGA/5mC/GTGTG/5mC/T/5mC/TT/5mC/GAT/5mC/ (…CTTCGATC)'),
         SourceClaim('Supplementary Table 1, OTR2_TruSeq, same table',
                     'GACTGGAGTTCAGACGTGTGCTCTTCCGATC… (…CTTCCGATC), the TruSeq adapter complement')),
        'The primer is drawn exactly as printed: its 5′ 25 bases pair the adapter arm and stem, and its 3′ '
        '5 bases pair after a one-base bulge in the adapter strand.',
        'The missing C may be a typesetting omission, or the primer may have been ordered that way. '
        'The 3′ end still pairs, so extension is not ruled out either way.',
        'The ordered primer sequence and its 3′ pairing are unconfirmed.'))
    g.annotate(SourceDiscrepancy(
        'index_pcr', 'Indexing primer source: IDT in the Methods, NEBNext E7600S in the Supplementary Note',
        (SourceClaim('Methods, Optimized DM-Seq workflow', 'libraries were amplified using indexing primers (IDT)'),
         SourceClaim('Supplementary Note, Materials', 'NEBNext Multiplex Oligos for Illumina - Dual Indices (E7600S)')),
        'Both are TruSeq-compatible dual-index primers with P5, i5, Read 1 arm and P7, i7, Read 2 arm; '
        'the drawing uses that shared structure.',
        'The two statements may describe different kits used for different experiments.',
        'Which index sequences were used for the GBM libraries is not reported.'))
    g.annotate(SourceDiscrepancy(
        'deamination_clean', 'Eluate volume 10 µL, indexing table asks for 19 µL of deaminated DNA',
        (SourceClaim('Supplementary Note, Conversion with A3A step 11', 'elute in 10 µL nuclease-free water'),
         SourceClaim('Supplementary Note, Indexing PCR table', '19 µL purified, deaminated DNA')),
        'The model draws the molecular route only and states no volumes.',
        'The qPCR also consumes 1 µL of the same eluate.',
        'How the indexing template volume was reached is not stated.'))
    return g


REVIEW = ('Reviewed 2026-12-21: published version of record (dm-seq.pdf) Methods, Supplementary Note '
          'protocol and Supplementary Table 1; delegated A3A snap-cooling and ramp read in the ACE-seq '
          'Supplementary Protocol 2. The graph follows one representative adapter-bearing strand and '
          'its methylated copy strand through protection, deamination and indexing.')


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, 'submitted_gbm_library', stop_steps={'endprep'},
        omit_unchanged={'copy_allocate', 'adapter_clean',
                        'ligated_qubit', 'mung_clean', 'pk_clean', 'deamination_clean', 'qpcr',
                        'pcr_clean', 'final_qc'})
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>DM-Seq reads 5mC and 5hmC without destroying unmodified cytosine information. Adapter-ligated '
        'DNA receives a synthetic fully methylated copy strand. Native unmodified CpGs are protected as '
        '5cxmC and native 5hmC as glucosyl-5hmC, then APOBEC3A deaminates the rest: 5mC and unprotected '
        'C are converted, while 5pyC adapters resist. The copy strand loses its methylated Cs and does '
        'not prime. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/s41589-023-01318-1">Zhang et al., Nat. Chem. Biol. (2023)</a> · '
        '<a href="01_dm_seq.html">Research notes and source evidence</a></p>',
        info('INFERRED — the adapter is the standard stubby TruSeq-type Y adapter with all C as 5pyC '
             '(the supplement names it as analogous to IDT 10005974) and the indexing primers are '
             'NEBNext dual-index primers. The human insert is a placeholder of arbitrary length. '
             'The A3A snap-cooling and ramp come from the ACE-seq protocol that the Methods cite.'),
        AnnotationSlot.INTRO,
        '<h2>From end-prepared DNA to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Input DNA: control spike-in, shearing and end preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'endprep_product', omit_unchanged={'shear_clean', 'input_qubit'})),
        '</details>',
        SequencingReadout(
            'submitted_gbm_library', caption='INFERRED — indexed DM-Seq library',
            note=('Read 1 reads the insert from the P5 side. A T at a CpG reports 5mC; C reports an '
                  'unmodified CpG protected as 5cxmC or a 5hmC protected as glucosyl-5hmC. The GBM run '
                  'was one 75-base read; no index read is reported.')),
        '</main>',
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    original = ModifiedDNA('ACGCCGC', ((4, '5mC'), (6, '5hmC')))
    protected = original.glucosylate_selected().carboxymethylate_selected((1,))
    product = protected.deaminate_selected()
    c('5mC reads T, unprotected C becomes U', (product.sequence[4], product.sequence[3]), ('T', 'U'))
    c('Protected cytosines keep their adducts', dict(product.marks), {1: '5cxmC', 6: '5gmC'})
    g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('Indexing uses the qPCR-retained DNA, not the analytical aliquot',
      g.steps['index_pcr'].inputs[0].material, 'qpcr_retained')
    c('Copy primer body is the printed one with every 5mC as C', COPY_BODY,
      'GACTGGAGTTCAGACGTGTGCTCTTCGATC')
    c('Copy primer is paired 25 bases plus a 5-base tail', (COPY_PAIRED, len(COPY_BODY) - COPY_PAIRED), (25, 5))
    c('Spike addition is noncovalent', g.steps['spike'].changes_molecule, False)
    c('Final library has P5 and P7 ends', (final_library().top().startswith(il.P5),
                                           final_library().top().endswith(revcomp(il.P7))), (True, True))
    p = sources_root() / Path(__file__).resolve().parents[1].name / \
        's41589-023-01318-1_41589_2023_1318_MOESM1_ESM.pdf.txt'
    if p.exists():
        text = ''.join(p.read_text().split())
        c('Printed v2 copy primer', COPY_WRITTEN in text, True)
        c('Printed OTR2_TruSeq carries the intact adapter stem complement',
          'GACTGGAGTTCAGACGTGTGCTCTTCCGATC' in text, True)
    else:
        c.skip('Supplementary Table 1 transcription', 'External original unavailable')
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
