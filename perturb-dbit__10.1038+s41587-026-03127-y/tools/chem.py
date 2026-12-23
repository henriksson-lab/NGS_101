"""Perturb-DBiT polyadenylated-capture (PAC) route: host RNA and sgRNA libraries.

Every oligo is a Supplementary Table 3 ordering of the published article
(MOESM4). The earlier DBiT-seq module in this repository draws the 2021 STAR
Protocols design, where barcode A itself carries the oligo(dT) primer and a
single B ligation follows. Perturb-DBiT PAC instead uses a separate
biotinylated RT primer and two splinted ligations (linker 1 and linker 2), so
no constructor is imported from that module; the shared linker-2, PCR Primer 1
and PCR Primer 2 sequences are declared here from this study's own table.
"""
from pathlib import Path
import html
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

import illumina as il
import nextera as nx
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind as S, Terminal)

TITLE = 'Perturb-DBiT: polyadenylated capture of host RNA and sgRNA'
NOTES = '01_perturb-dbit.html'
PAGE_FILE = 'perturb-dbit.html'
DOI = 'https://doi.org/10.1038/s41587-026-03127-y'
METHODS = ('Published Nature Biotechnology article, Methods: DNA barcode annealing; '
           'Perturb-DBiT PAC workflow; Tissue lysis and extraction of cDNA; Purification of '
           'cDNA and template switching; Perturb-DBiT PAC PCR amplification, rRNA removal and '
           'library preparation')
TABLE_S3 = 'Published Supplementary Table 3 (MOESM4), Primers and Barcode A/B sets'
TABLE_S6 = 'Published Supplementary Table 6 (MOESM4), PolyA enrichment cutadapt parameters'
SI_COMPUTATIONAL = 'Published Supplementary Information (MOESM1), Computational Methods'
AUTHORITY = f'{METHODS}; {TABLE_S3}; {TABLE_S6}; {SI_COMPUTATIONAL}.'
NEXTERA_SOURCE = ('Illumina Adapter Sequences (document 1000000002694), Nextera read and '
                  'index sequencing primers; standard vendor chemistry, inferred.')

# Supplementary Table 3, verbatim.
RT_HANDLE = 'CATCGGCGTACGACT'
RT_ORDER = '/5Phos/' + RT_HANDLE + 'N' * 10 + '/iBiodT/' + 'T' * 15 + 'VN'
TSO_PREFIX = 'AAGCAGTGGTATCAACGCAGAGTGAAT'
TSO_ORDER = TSO_PREFIX + 'rGrG+G'
PCR1 = 'CAAGCGTTGGCTTCTCGCATCT'
PCR2 = 'AAGCAGTGGTATCAACGCAGAGT'
A_HEAD = 'AGGCCAGAGCATTCG'
A_TAIL = 'GTGGCCGATGTTTCG'
B_TAIL = 'ATCCACGTGCTTGAG'
A1 = '/5Phos/' + A_HEAD + 'AACGTGAT' + A_TAIL
B1 = PCR1 + 'AACGTGAT' + B_TAIL
LINK1 = 'AGTCGTACGCCGATGCGAAACATCGGCCAC'
LINK2 = 'CGAATGCTCTGGCCTCTCAAGCACGTGGAT'
I5 = 'TAGATCGC'
I7 = 'TCGCCTTA'
N501 = il.P5 + I5 + nx.ADAPTOR_S5
N501_DIRECT = N501 + PCR2
N701 = il.P7 + I7 + nx.ADAPTOR_S7 + PCR1
N701_CRISPR = il.P7 + I7 + nx.ADAPTOR_S7 + 'GTCAGATGTGTATAAGAGACAG'
# Table S6 PolyA enrichment trims Read 1 at the 3' end of the sgRNA spacer with
# this scaffold start (the SpCas9 sgRNA scaffold's first 20 bases).
SCAFFOLD_START = 'GTTTTAGAGCTAGAAATAGC'

SOURCE_ORDERINGS = {
    'Transcriptome RT Primer': RT_ORDER, 'TSO Primer': TSO_ORDER,
    'PCR Primer 1': PCR1, 'PCR Primer 2': PCR2, 'Ligation linker 1': LINK1,
    'Ligation linker 2': LINK2, 'Barcode A-1': A1, 'Barcode B-1': B1, 'N501': N501,
    'N701': N701, 'N501 CRISPR_direct': N501_DIRECT, 'N701 CRISPR': N701_CRISPR,
}
# Direct-capture (DC) branch orderings, shown in a closed reference only.
DC_ORDERINGS = {
    'Ligation linker 3': 'CCGAGCCCACGAGACCGATATCTTATCCAA',
    'Ligation linker 4': 'CAAGTATGCAGCGCGTCGGACGATCATGGG',
    'Sp.DC RT Primer (CRISPR Primer)': '/5Phos/GTCTCGTGGGCTCGGNNNNNNNNNN/iBiodT/TTGCTAGGACCGGCCTTAAAGC',
    'Lu.Liv.DC RT Primer (CRISPR Primer)': '/5Phos/GTCTCGTGGGCTCGGNNNNNNNNNN/iBiodT/GCACCGACTCGGTGCCAC',
    'PCR Primer 3': 'GTCAGATGTGTATAAGAGACAG',
    'Barcode C-1': '/5Phos/CGCGCTGCATACTTGAACGTGATTTGGATAAGATATCG',
    'Barcode D-1': 'GTCAGATGTGTATAAGAGACAGAACGTGATCCCATGATCGTCCGA',
}
TABLE_S6_FLANKS = ('ATCCACGTGCTTGAGAGGCCAGAGCATTCG', 'CAAGCGTTGGCTTCTCGCATCT',
                   'GGCCGATGTTTCGCATCGGCGTACGACT', 'GGTATCAACGCAGAGTGAATGGGG',
                   SCAFFOLD_START)

if LINK1 != revcomp(RT_HANDLE) + revcomp(A_TAIL):
    raise ValueError('Linker 1 must bridge the RT handle and the barcode A 3′ arm')
if LINK2 != revcomp(A_HEAD) + revcomp(B_TAIL):
    raise ValueError('Linker 2 must bridge the barcode A 5′ arm and the barcode B 3′ arm')
if not TSO_PREFIX.startswith(PCR2):
    raise ValueError('PCR Primer 2 must be the 5′ part of the TSO')

BC_A = feature('perturb_dbit.barcode_a', 'spatial_barcode', 'whitelist', group='perturb_dbit.spot',
               part='A', whitelist='Supplementary Table 3 Barcode A Set (A-1 to A-100)')
BC_B = feature('perturb_dbit.barcode_b', 'spatial_barcode', 'whitelist', group='perturb_dbit.spot',
               part='B', whitelist='Supplementary Table 3 Barcode B Set (B-1 to B-100)')
UMI = feature('perturb_dbit.umi', 'umi', 'random')
SPACER = feature('perturb_dbit.spacer', 'guide_barcode', 'whitelist',
                 whitelist='spacer list of the sgRNA library used in each screen')
I5_FEATURE = feature('perturb_dbit.i5', 'sample_index', 'fixed',
                     note='Table S3 prints one i5 (N501); per-sample use not reported')
I7_FEATURE = feature('perturb_dbit.i7', 'sample_index', 'fixed',
                     note='Table S3 prints one i7 (N701); per-sample use not reported')

KINDS = (('mrna', 'mRNA'), ('sgrna', 'sgRNA'))


def b_parts():
    return [Segment('PCR Primer 1 site', PCR1, 'r2'),
            Segment('barcode B', 'N' * 8, 'cbc', placeholder=True, feature=BC_B),
            Segment('B ligation arm', B_TAIL, 'me')]


def a_parts():
    return [Segment('A ligation arm', A_HEAD, 'me'),
            Segment('barcode A', 'N' * 8, 'cbc', placeholder=True, feature=BC_A),
            Segment('A–RT ligation arm', A_TAIL, 'me')]


def rt_parts():
    return [Segment('RT handle', RT_HANDLE, 'me'),
            Segment('UMI', 'N' * 10, 'umi', placeholder=True, feature=UMI),
            Segment('biotin-dT', 'T', note='/iBiodT/: one thymidine carrying internal biotin'),
            Segment('oligo(dT)15', 'T' * 15),
            Segment('VN anchor', 'VN', placeholder=True, bottom='BN')]


def body_parts(kind):
    """First-strand cDNA copied from the representative RNA, 5′→3′."""
    if kind == 'mrna':
        return [Segment('transcript-derived cDNA', 'X' * 24, placeholder=True)]
    return [Segment('sgRNA scaffold 3′ part', 'X' * 16, placeholder=True),
            Segment('sgRNA scaffold start', revcomp(SCAFFOLD_START)),
            Segment('sgRNA spacer', 'N' * 20, 'cbc', placeholder=True, feature=SPACER)]


def tso_copy():
    return [Segment('template-switch junction', 'CCC'), Segment('TSO-derived end', revcomp(TSO_PREFIX), 'tso')]


def rna_parts(kind, tailed=True):
    if kind == 'mrna':
        parts = [Segment('RNA', 'X' * 24, placeholder=True)]
    else:
        parts = [Segment('sgRNA spacer', 'N' * 20, 'cbc', placeholder=True, feature=SPACER),
                 Segment('scaffold start', SCAFFOLD_START.replace('T', 'U')),
                 Segment('scaffold 3′ part', 'X' * 16, placeholder=True)]
    parts.append(Segment('tail-adjacent bases', 'NB', placeholder=True,
                         note='The VN anchor pairs here; B is any base but A'))
    if tailed:
        parts.append(Segment('added poly(A)', 'A' * 16,
                             note='Poly(A) polymerase tail; length not reported'))
    return parts


def cdna_strand(kind, stage):
    parts = rt_parts() + body_parts(kind)
    if stage in ('a', 'b', 'ts', 'ss'):
        parts = a_parts() + parts
    if stage in ('b', 'ts', 'ss'):
        parts = b_parts() + parts
    if stage in ('ts', 'ss'):
        parts = parts + tso_copy()
    return parts


def linker1():
    return [Segment('linker 1 RT arm', revcomp(RT_HANDLE), 'me'),
            Segment('linker 1 A arm', revcomp(A_TAIL), 'me')]


def linker2():
    return [Segment('linker 2 A arm', revcomp(A_HEAD), 'me'),
            Segment('linker 2 B arm', revcomp(B_TAIL), 'me')]


def tso_parts():
    return [Segment('TSO DNA', TSO_PREFIX, 'tso'),
            Segment('TSO rG rG +G', 'GGG', note='rG, rG and a 3′ LNA +G')]


def add_group(sc, kind, stage):
    """Draw one representative molecule (mRNA- or sgRNA-derived) at a stage."""
    name = dict(KINDS)[kind]
    rna = f'{name} RNA'
    if stage in ('rna', 'tailed'):
        sc.strand(rna, rna_parts(kind, stage == 'tailed'),
                  label=f'{name}: tissue RNA' if stage == 'rna' else f'{name}: tailed RNA')
        return
    root = f'{name} cDNA'
    sc.strand(root, cdna_strand(kind, stage), label=f'{name}: barcoded cDNA strand', mod5='P')
    if stage == 'ss':
        return
    sc.anneal(rna, rna_parts(kind), to=root, pair=('added poly(A)', 'biotin-dT'),
              label=f'{name} RNA template')
    if stage in ('a', 'b', 'ts'):
        sc.anneal(f'{name} linker 1', linker1(), to=root,
                  pair=('linker 1 A arm', 'A–RT ligation arm'), label='Ligation linker 1')
        sc.junction(root, 'A–RT ligation arm', 'RT handle', 'A ligation')
    if stage in ('b', 'ts'):
        sc.anneal(f'{name} linker 2', linker2(), to=root,
                  pair=('linker 2 B arm', 'B ligation arm'), label='Ligation linker 2')
        sc.junction(root, 'B ligation arm', 'A ligation arm', 'B ligation')
    if stage == 'ts':
        sc.anneal(f'{name} TSO', tso_parts(), to=root, pair=('TSO rG rG +G', 'template-switch junction'),
                  label='TSO')


def state(stage, kinds=('mrna', 'sgrna')):
    sc = Scene()
    for kind in kinds:
        add_group(sc, kind, stage)
    return sc


def rt_primer_scene():
    sc = Scene()
    sc.strand('Transcriptome RT Primer', rt_parts(), mod5='P')
    return sc


def tso_scene():
    sc = Scene()
    sc.strand('TSO Primer', tso_parts())
    return sc


def primer_scene(name, seq):
    sc = Scene()
    sc.strand(name, [Segment(name, seq)])
    return sc


def barcode_oligo(which):
    return a_parts() if which == 'A' else b_parts()


def barcode_scene(which):
    sc = Scene()
    sc.strand(f'Barcode {which}', barcode_oligo(which), mod5='P' if which == 'A' else '')
    return sc


def adapter_scene(which):
    """Barcode oligo preannealed to its ligation linker; one linker arm stays single-stranded."""
    sc = Scene()
    oligo_name = f'Barcode {which}'
    sc.strand(oligo_name, barcode_oligo(which), mod5='P' if which == 'A' else '')
    if which == 'A':
        sc.anneal('Ligation linker 1', linker1(), to=oligo_name,
                  pair=('linker 1 A arm', 'A–RT ligation arm'), unpaired=('linker 1 RT arm',))
    else:
        sc.anneal('Ligation linker 2', linker2(), to=oligo_name,
                  pair=('linker 2 B arm', 'B ligation arm'), unpaired=('linker 2 A arm',))
    return sc


def ready_scene(which):
    """The linker overhang meets the cDNA 5′ end; barcode 3′-OH and cDNA 5′-P abut."""
    sc = Scene()
    root = 'mRNA cDNA'
    sc.strand(root, cdna_strand('mrna', 'rt' if which == 'A' else 'a'),
              label='mRNA: barcoded cDNA strand', mod5='P')
    sc.anneal('mRNA RNA', rna_parts('mrna'), to=root, pair=('added poly(A)', 'biotin-dT'),
              label='mRNA RNA template')
    if which == 'A':
        sc.anneal('Ligation linker 1', linker1(), to=root, pair=('linker 1 RT arm', 'RT handle'),
                  unpaired=('linker 1 A arm',))
        sc.anneal('Barcode A', a_parts(), to='Ligation linker 1',
                  pair=('A–RT ligation arm', 'linker 1 A arm'), above=True, mod5='P')
        sc.ligation_end('Barcode A', 'A–RT ligation arm', kind='splinted', polarity='3-prime',
                        owner='adapter', text='barcode A 3′-OH')
        sc.ligation_end(root, 'RT handle', kind='splinted', polarity='5-prime',
                        owner='substrate', text='RT primer 5′-phosphate')
    else:
        sc.anneal('Ligation linker 1', linker1(), to=root,
                  pair=('linker 1 A arm', 'A–RT ligation arm'))
        sc.anneal('Ligation linker 2', linker2(), to=root, pair=('linker 2 A arm', 'A ligation arm'),
                  unpaired=('linker 2 B arm',))
        sc.anneal('Barcode B', b_parts(), to='Ligation linker 2',
                  pair=('B ligation arm', 'linker 2 B arm'), above=True)
        sc.ligation_end('Barcode B', 'B ligation arm', kind='splinted', polarity='3-prime',
                        owner='adapter', text='barcode B 3′-OH')
        sc.ligation_end(root, 'A ligation arm', kind='splinted', polarity='5-prime',
                        owner='substrate', text='barcode A 5′-phosphate')
    return sc


def ligation_geometry(which):
    linker = 'linker 1' if which == 'A' else 'linker 2'
    return AdapterLigationGeometry.known(
        'splinted', ready_scene(which),
        statement=f'Table S3 {linker} pairs 15 bases with each side of the nick; T4 DNA ligase '
                  f'joins the barcode {which} 3′-OH to the 5′-phosphate it abuts. The sgRNA-derived '
                  'cDNA presents the same end.')


def amplicon_parts(kind):
    return cdna_strand(kind, 'ss')


def amplicon_state(kinds=('mrna', 'sgrna')):
    sc = Scene()
    for kind in kinds:
        name = dict(KINDS)[kind]
        parts = amplicon_parts(kind)
        sc.strand(f'{name} amplicon', parts, label=f'{name}: amplified cDNA')
        from chemdraw import complement_segments
        sc.anneal(f'{name} amplicon copy', complement_segments(parts), to=f'{name} amplicon',
                  pair=(parts[0].name + "'", parts[0].name), label='')
    return sc


def p7_arm():
    return [Segment('P7', il.P7, 'p7', inferred=True),
            Segment('i7 index', I7, 'cbc', inferred=True, feature=I7_FEATURE),
            Segment('Nextera Read 2 arm', nx.ADAPTOR_S7, 's7', inferred=True)]


def p5_arm_complement():
    return [Segment('Nextera Read 1 arm complement', revcomp(nx.ADAPTOR_S5), 's5', inferred=True),
            Segment('i5 index complement', revcomp(I5), 'cbc', inferred=True, feature=I5_FEATURE),
            Segment('P5 complement', il.P5_RC, 'p5', inferred=True)]


def library_parts(kind):
    return p7_arm() + amplicon_parts(kind) + p5_arm_complement()


def library(kind):
    name = dict(KINDS)[kind]
    return Construct(library_parts(kind),
                     name=f'INFERRED arms — {name} library')


def library_state(kind):
    from chemdraw import complement_segments
    parts = library_parts(kind)
    sc = Scene()
    name = dict(KINDS)[kind]
    sc.strand(f'{name} library', parts,
              label=f'INFERRED arms — {name} library')
    sc.anneal(f'{name} library copy', complement_segments(parts), to=f'{name} library',
              pair=(parts[0].name + "'", parts[0].name), label='')
    return sc


SEQ_PRIMERS = (sp.NEXTERA['R1'], sp.NEXTERA['I1'], sp.NEXTERA['I2'], sp.NEXTERA['R2'])
for _kind, _ in KINDS:
    _errors = sp.verify(library(_kind), SEQ_PRIMERS, required_roles=('Read 1', 'Read 2'))
    if _errors:
        raise ValueError('Perturb-DBiT readout: ' + '; '.join(_errors))


def first_copy(kind='mrna'):
    """PCR Primer 2 copies the template-switched cDNA; PCR Primer 1 then lands on that copy."""
    strand = Construct(cdna_strand(kind, 'ss'), name=f'{dict(KINDS)[kind]} template-switched cDNA')
    first = PrimerExtension(strand, Construct([Segment('PCR Primer 2', PCR2)]), len(PCR2),
                            'PCR Primer 2 pairs with the copied TSO at the cDNA 3′ end.')
    second = PrimerExtension(first.product('PCR Primer 2 copy'),
                             Construct([Segment('PCR Primer 1', PCR1)]), len(PCR1),
                             'PCR Primer 1 pairs with the barcode B handle complement on that copy.')
    return first, second


# ---------------------------------------------------------------------------- graph
def cond(g, key, text, source=METHODS):
    return (g.input(key, text, K.CONDITION, source=source), R.CONDITION)


def reagent(g, key, label, kind=K.CATALYST, role=R.CATALYST, source=METHODS, **kw):
    return (g.input(key, label, kind, source=source, **kw), role)


def cleanup(g, key, x, label, condition, *, step_label='Purify with SPRI beads'):
    kept = g.product(key + '_kept', label, K.MOLECULAR, state=x.state)
    waste = g.product(key + '_waste', 'Supernatant, washes and unbound material', K.WASTE)
    g.react(key, step_label, S.CLEANUP,
            ((x, R.TEMPLATE), reagent(g, key + '_beads', 'SPRIselect beads', K.SELECTION, R.SELECTION),
             cond(g, key + '_conditions', condition)), (kept, waste), changes_molecule=False)
    g.discard(waste, 'Physical SPRI workup fraction.')
    return kept


def finish(g, kind, x, scope):
    """Fraction-specific QC, rRNA depletion, P5/P7 PCR, cleanup and loading."""
    name = dict(KINDS)[kind]
    sample = g.product(f'{kind}_cdna_qc_sample', 'TapeStation D5000 analytical aliquot', K.QC,
                       state=x.state)
    chosen = g.product(f'{kind}_depletion_input', f'{name} cDNA input for rRNA depletion',
                       K.MOLECULAR, state=x.state)
    rest = g.product(f'{kind}_cdna_remainder', f'{name} cDNA not taken for depletion', K.MOLECULAR,
                     state=x.state)
    g.react(f'{kind}_depletion_aliquot', 'Take a size-check aliquot and the depletion input', S.SPLIT,
            ((x, R.TEMPLATE), cond(g, f'{kind}_depletion_amount', 'TapeStation D5000 aliquot; 20 ng '
                                   'input for rRNA depletion chosen from the TapeStation readout')),
            (sample, chosen, rest), changes_molecule=False)
    g.mark_terminal(Terminal(sample.id, Disposition.QC, 'Analytical aliquot, not returned.'))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Later fate not reported.'))
    kept = g.product(f'{kind}_depleted', f'{name} cDNA after rRNA depletion', K.MOLECULAR,
                     state=x.state)
    removed = g.product(f'{kind}_rrna_removed', 'rRNA- and mitochondrial rRNA-derived cDNA removed by the kit',
                        K.WASTE)
    g.react(f'{kind}_rrna_depletion', 'Deplete rRNA-derived amplicons', S.SELECTION,
            ((chosen, R.TEMPLATE),
             reagent(g, f'{kind}_sequoia', 'SEQuoia Ribodepletion Kit (vendor formulation, not disclosed)',
                     K.SELECTION, R.SELECTION),
             cond(g, f'{kind}_depletion_conditions', 'Two rounds of SEQuoia Ribodepletion following the manufacturer’s guidelines')),
            (kept, removed), changes_molecule=False)
    g.discard(removed, 'Depleted rRNA-derived cDNA; the vendor mechanism is not modelled.')
    lib_state = library_state(kind)
    p5 = g.input(f'{kind}_p5_primer', 'P5 Primer: Table S3 N501 CRISPR_direct (assignment inferred)',
                 K.OLIGO, state=primer_scene('N501 CRISPR_direct', N501_DIRECT), source=TABLE_S3,
                 inferred=True)
    p7 = g.input(f'{kind}_p7_primer', 'P7 Primer: Table S3 N701 (assignment inferred)', K.OLIGO,
                 state=primer_scene('N701', N701), source=TABLE_S3, inferred=True)
    amplified = g.product(f'{kind}_indexed', f'INFERRED arms — indexed {name} library', K.MOLECULAR,
                          state=lib_state, inferred=True)
    template = Construct(amplicon_parts(kind), name=f'{name} amplified cDNA')
    g.react(f'{kind}_index_pcr', 'Add P5 and P7 by PCR', S.PCR,
            ((kept, R.TEMPLATE), (p7, R.STRUCTURAL), (p5, R.STRUCTURAL),
             reagent(g, f'{kind}_index_kapa', 'KAPA HiFi HotStart ReadyMix'),
             cond(g, f'{kind}_index_conditions', '100 µl: 50 µl 2× KAPA HiFi HotStart ReadyMix, ~42 µl '
                  'depleted cDNA, 4 µl 10 µM P5 Primer, 4 µl 10 µM P7 Primer; 95 °C 3 min, 7 cycles '
                  'of 98 °C 20 s, 63 °C 45 s, 72 °C 3 min; 72 °C 3 min')),
            (amplified,),
            geometry=PCRGeometry.exact(
                template, PCRPrimer('N701', N701, len(PCR1), inferred=True),
                PCRPrimer('N501 CRISPR_direct', N501_DIRECT, len(PCR2), inferred=True),
                statement='N701 ends in PCR Primer 1 and N501 CRISPR_direct ends in PCR Primer 2, '
                          'the two ends of the amplified cDNA. Plain N501 ends in the Nextera '
                          'mosaic end, which the PAC cDNA lacks.'))
    condition = ('0.7× SPRI' if kind == 'mrna'
                 else '0.6× SPRI, then 1.2× SPRI of the retained fraction')
    x = cleanup(g, f'{kind}_library_cleanup', amplified, f'Purified {name} library', condition,
                step_label='Purify the library' if kind == 'mrna' else 'Size-select the library')
    sample = g.product(f'{kind}_library_qc_sample', 'TapeStation library QC aliquot', K.QC,
                       state=x.state)
    lib = g.product(f'{kind}_library', f'Perturb-DBiT PAC {name} library', K.LIBRARY, state=x.state)
    g.react(f'{kind}_load', f'Check size and sequence the {name} library', S.SPLIT,
            ((x, R.TEMPLATE), cond(g, f'{kind}_run', 'TapeStation QC; Illumina NovaSeq 6000, '
                                   'paired-end 150 bases; pooling ratios not reported')),
            (sample, lib), changes_molecule=False)
    g.mark_terminal(Terminal(sample.id, Disposition.QC, 'Analytical aliquot, not returned.'))
    read1 = ('Transcript sequence from the template-switched RNA 5′ end' if kind == 'mrna'
             else 'sgRNA spacer after the TSO and before the scaffold')
    g.sequence(lib, SequencingPlan(
        library=library(kind), primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'extract'},
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        limitation=f'Published NovaSeq 6000 PE150. Read 1: {read1}. Read 2: barcode B, barcode A '
                   'and UMI (Table S6). Nextera read primers and the N701/N501 CRISPR_direct pair '
                   'are inferred; index reads and per-sample index values are not reported.'))
    scope.extend([f'{kind}_depletion_aliquot',
                  f'{kind}_depletion_amount', f'{kind}_rrna_depletion', f'{kind}_sequoia',
                  f'{kind}_depletion_conditions', f'{kind}_p5_primer', f'{kind}_p7_primer',
                  f'{kind}_index_pcr', f'{kind}_index_kapa', f'{kind}_index_conditions',
                  f'{kind}_library_cleanup', f'{kind}_library_cleanup_beads',
                  f'{kind}_library_cleanup_conditions', f'{kind}_load',
                  f'{kind}_run', f'{kind}_library'])


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    tissue = g.input('tissue_section',
                     'Tissue section with host RNA and expressed sgRNA (fresh-frozen, or FFPE after '
                     'deparaffinization and decross-linking)', K.BIOLOGICAL, state=state('rna'),
                     primary=True)
    permeabilized = g.product('permeabilized', 'Permeabilized tissue RNA', K.MOLECULAR, state=tissue.state)
    g.react('permeabilize', 'Permeabilize the tissue', S.PERMEABILIZATION,
            ((tissue, R.TEMPLATE), cond(g, 'perm_conditions', '1% Triton X-100 in DPBS, 20 min at room '
                                        'temperature; 0.5× DPBS-RI wash; air dry; PDMS reservoir')),
            (permeabilized,), changes_molecule=False)
    tailed = g.product('tailed_rna', 'Polyadenylated RNA in the tissue', K.MOLECULAR, state=state('tailed'))
    g.react('polyadenylate', 'Add poly(A) tails to RNA 3′ ends', S.TAILING,
            ((permeabilized, R.TEMPLATE),
             reagent(g, 'pap', 'E. coli Poly(A) Polymerase'),
             reagent(g, 'atp', 'ATP', K.MOLECULAR, R.NUCLEOTIDES),
             cond(g, 'pap_conditions', 'Equilibrate 5 min in 100 µl poly(A) wash buffer and remove it; '
                  '60 µl mix with 6 µl 10× Poly(A) Reaction Buffer, 6 µl 5 U/µl Poly(A) Polymerase, '
                  '6 µl 10 mM ATP and RNase inhibitors, 37 °C 25 min; DPBS shake wash')),
            (tailed,))
    rt_primer = g.input('rt_primer', 'Transcriptome RT Primer', K.OLIGO, state=rt_primer_scene(),
                        source=TABLE_S3)
    cdna = g.product('first_strand', 'RNA:cDNA hybrids primed at the poly(A) tail', K.MOLECULAR,
                     state=state('rt'))
    g.react('reverse_transcribe', 'Prime at the poly(A) tail and reverse-transcribe', S.REVERSE_TRANSCRIPTION,
            ((tailed, R.TEMPLATE), (rt_primer, R.STRUCTURAL),
             reagent(g, 'maxima', 'Maxima H Minus Reverse Transcriptase'),
             reagent(g, 'rt_dntp', 'dNTPs', K.MOLECULAR, R.NUCLEOTIDES),
             cond(g, 'rt_conditions', '60.2 µl: 10 µl 25 µM Transcriptome RT Primer, 12 µl 5× RT '
                  'Buffer, 6 µl 200 U/µl Maxima H Minus, 3 µl 10 mM dNTPs, 0.5× DPBS-RI, RNase '
                  'inhibitors; 30 min room temperature, 90 min 42 °C; DPBS shake wash')),
            (cdna,))
    x = cdna
    for which, stage, linker_seq in (('A', 'a', LINK1), ('B', 'b', LINK2)):
        q = which.lower()
        bc = g.input(f'barcode_{q}', f'Barcode {which} oligo set (Table S3; one oligo per channel)',
                     K.OLIGO, state=barcode_scene(which), source=TABLE_S3)
        link = g.input(f'linker_{q}', f'Ligation linker {1 if which == "A" else 2}', K.OLIGO,
                       state=primer_scene(f'Ligation linker {1 if which == "A" else 2}', linker_seq),
                       source=TABLE_S3)
        adapter = g.product(f'adapter_{q}', f'Barcode {which} annealed to its ligation linker',
                            K.ADAPTER, state=adapter_scene(which))
        g.react(f'anneal_{q}', f'Anneal barcode {which} to its linker', S.HYBRIDIZATION,
                ((bc, R.TEMPLATE), (link, R.STRUCTURAL),
                 cond(g, f'anneal_{q}_conditions', '100 µM barcode and 100 µM linker 1:1 in 2× annealing '
                      'buffer (20 mM Tris-HCl pH 8.0, 100 mM NaCl, 2 mM EDTA); 95 °C 5 min, cool to '
                      '20 °C at −0.1 °C/s, 12 °C 3 min')),
                (adapter,))
        sealed = g.product(f'sealed_{q}', f'cDNA carrying barcode {which}', K.MOLECULAR, state=state(stage))
        volume = '4 µl ligation mix + 1 µl barcode' if which == 'A' else 'ligation repeated as for barcode A'
        g.react(f'ligate_{q}', f'Ligate barcode {which} in one set of channels', S.LIGATION,
                ((x, R.TEMPLATE), (adapter, R.STRUCTURAL),
                 reagent(g, f'ligase_{q}', 'T4 DNA ligase'),
                 cond(g, f'ligation_{q}_conditions',
                      f'PDMS device with 50 or 100 parallel channels{" perpendicular to the A channels" if which == "B" else ""}; '
                      f'5 µl per channel ({volume}); ligation mix of NEBuffer 3.1, T4 ligase buffer, '
                      'T4 DNA ligase, Triton X-100 and RNase inhibitors; 37 °C 35 min; wash')),
                (sealed,), geometry=ligation_geometry(which))
        x = sealed
    lysate = g.product('lysate', 'Spatially barcoded cDNA released in lysate', K.MOLECULAR, state=x.state)
    g.react('lyse', 'Lyse the tissue and collect the barcoded cDNA', S.EXTRACTION,
            ((x, R.TEMPLATE), reagent(g, 'proteinase_k', 'Proteinase K'),
             cond(g, 'lysis_conditions', 'Five 500 µl water flow washes and final scan first; 110 µl '
                  'lysis mix (50 µl DPBS, 50 µl 2× lysis buffer with 4.4% SDS, 10 µl 20 µg/µl '
                  'Proteinase K), 55 °C 2 h; collect 110 µl; store at −80 °C')),
            (lysate,), changes_molecule=False)
    chosen = g.product('lysate_100', 'Lysate portion for streptavidin capture', K.MOLECULAR, state=x.state)
    rest = g.product('lysate_10', 'Lysate not taken for capture', K.MOLECULAR, state=x.state)
    g.react('lysate_aliquot', 'Take most of the lysate for capture', S.SPLIT, ((lysate, R.TEMPLATE),),
            (chosen, rest), changes_molecule=False)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Later fate not reported.'))
    bound = g.product('bead_cdna', 'Biotinylated cDNA on streptavidin beads', K.MOLECULAR, state=x.state)
    flow = g.product('capture_unbound', 'Unbound lysate and wash material', K.WASTE)
    g.react('capture', 'Capture biotinylated cDNA on streptavidin beads', S.AFFINITY_CAPTURE,
            ((chosen, R.TEMPLATE), reagent(g, 'c1_beads', 'Dynabeads MyOne Streptavidin C1', K.SELECTION, R.SELECTION),
             cond(g, 'capture_conditions', '40 µl C1 beads in 100 µl 2× B&W buffer, 60 min rotation at room '
                  'temperature; two 1× B&W/0.05% Tween-20 and two 10 mM Tris/0.1% Tween-20 washes')),
            (bound, flow), changes_molecule=False)
    g.discard(flow, 'Removed supernatant and washes.')
    tso = g.input('tso', 'TSO Primer', K.OLIGO, state=tso_scene(), source=TABLE_S3)
    switched = g.product('switched', 'Template-switched cDNA on beads', K.MOLECULAR, state=state('ts'))
    g.react('template_switch', 'Copy the TSO onto the cDNA 3′ end', S.TEMPLATE_SWITCHING,
            ((bound, R.TEMPLATE), (tso, R.STRUCTURAL),
             reagent(g, 'maxima_ts', 'Maxima H Minus Reverse Transcriptase'),
             reagent(g, 'ts_dntp', 'dNTPs', K.MOLECULAR, R.NUCLEOTIDES),
             cond(g, 'ts_conditions', '200 µl: 10 µl 100 µM TSO, 10 µl 200 U/µl Maxima H Minus, 20 µl '
                  '10 mM dNTPs, 40 µl 5× RT buffer, 40 µl 20% Ficoll PM-400, RNase inhibitor; 30 min '
                  'room temperature, 90 min 42 °C; Tris/Tween and water washes')),
            (switched,))
    single = g.product('denatured', 'Single-stranded barcoded cDNA on beads', K.MOLECULAR,
                       state=state('ss'))
    released = g.product('released_strands', 'Released RNA, linker and TSO strands', K.WASTE)
    g.react('denature', 'Release the RNA, linkers and TSO from the cDNA', S.STRAND_SEPARATION,
            ((switched, R.TEMPLATE), cond(g, 'denature_conditions', 'Initial 95 °C 3 min step of the PCR program')),
            (single, released))
    g.discard(released, 'No PCR Primer 1 site; not amplified.')
    p2_construct = Construct([Segment('PCR Primer 2', PCR2)])
    p1 = g.input('pcr1', 'PCR Primer 1', K.OLIGO, state=primer_scene('PCR Primer 1', PCR1),
                 chemical_state=Construct([Segment('PCR Primer 1', PCR1)]), source=TABLE_S3)
    p2 = g.input('pcr2', 'PCR Primer 2', K.OLIGO, state=primer_scene('PCR Primer 2', PCR2),
                 chemical_state=p2_construct, source=TABLE_S3)
    amplified = g.product('amplified', 'Amplified mRNA- and sgRNA-derived cDNA', K.MOLECULAR,
                          state=amplicon_state())
    g.react('cdna_pcr', 'Amplify the cDNA with PCR Primers 1 and 2', S.PCR,
            ((single, R.TEMPLATE), (p1, R.STRUCTURAL), (p2, R.STRUCTURAL),
             reagent(g, 'cdna_kapa', 'KAPA HiFi HotStart ReadyMix'),
             cond(g, 'cdna_pcr_conditions', '200 µl: 100 µl 2× KAPA HiFi HotStart ReadyMix, 84 µl water, '
                  '8 µl 10 µM PCR Primer 1, 8 µl 10 µM PCR Primer 2, split into four strip tubes; 13 '
                  'cycles of 98 °C 20 s, 63 °C 45 s, 72 °C 3 min; 72 °C 3 min')),
            (amplified,),
            geometry=StrandPCRGeometry(single.state, (
                PCRStrandContact('mRNA cDNA', p2.id, p2_construct, len(PCR2)),
                PCRStrandContact('sgRNA cDNA', p2.id, p2_construct, len(PCR2))),
                'PCR Primer 2 pairs with the copied TSO on both cDNA classes. PCR Primer 1 then pairs '
                'with the barcode B handle complement on the first copy.'))
    first, second = first_copy()
    g.annotate(DetailView('cdna_pcr', 'PCR Primer 2 and PCR Primer 1 contacts',
                          'PCR Primer 2 copies the template-switched cDNA; PCR Primer 1 then lands on '
                          'that copy, giving the two-primer amplicon.',
                          state=[*first.rows(), *second.rows()]))
    pellet = g.product('mrna_fraction', 'Long mRNA-derived cDNA in the bead pellet', K.MOLECULAR,
                       state=amplicon_state(('mrna',)))
    supernatant = g.product('sgrna_fraction', 'Short sgRNA-derived cDNA in the supernatant',
                            K.MOLECULAR, state=amplicon_state(('sgrna',)))
    g.react('size_split', 'Separate long cDNA from short sgRNA cDNA', S.SELECTION,
            ((amplified, R.TEMPLATE), reagent(g, 'split_beads', 'SPRIselect beads', K.SELECTION, R.SELECTION),
             cond(g, 'split_conditions', 'Full PCR product, 0.7× SPRIselect; keep the pellet and save the supernatant')),
            (pellet, supernatant), changes_molecule=False)
    mrna = cleanup(g, 'mrna_cleanup', pellet, 'Purified mRNA-derived cDNA',
                   'Pellet purified by the manufacturer’s instructions; eluted in 20 µl water')
    sgrna = cleanup(g, 'sgrna_cleanup', supernatant, 'Purified sgRNA-derived cDNA',
                    'Transferred supernatant, second 1.2× SPRI; eluted in 20 µl water',
                    step_label='Recover the short cDNA with more beads')
    scope = []
    finish(g, 'mrna', mrna, scope)
    finish(g, 'sgrna', sgrna, scope)
    g.annotate(SourceDiscrepancy(
        'ligate_b', 'Table S6 100×100 trimming implies a UMI beside barcode B',
        (SourceClaim('Supplementary Table 3, Barcode B Set',
                     'Every B oligo is PCR Primer 1 + 8-base barcode + ATCCACGTGCTTGAG, with no '
                     'random bases; the UMI is in the Transcriptome RT Primer.'),
         SourceClaim('Supplementary Table 6, 100×100 pixel',
                     'Barcode B is trimmed with -O 13 -g CAAGCGTTGGCTTCTCGCATCTN(10), and the UMI '
                     'with -g CAAGCGTTGGCTTCTCGCATCT, i.e. 10 random bases directly after PCR Primer 1.')),
        model_choice='The page draws the Table S3 oligos, which match the Table S6 PolyA-enrichment '
                     'parameters (UMI after the RT handle).',
        evidence='Methods use the same barcode A/B ligation for 50 and 100 channels, and Table S3 '
                 'prints 100 B oligos without random bases.',
        uncertainty='The 100×100 experiments may have used a B oligo set that is not printed.'))
    g.declare_reviewed_scope((
        'tissue_section', 'permeabilize', 'perm_conditions', 'polyadenylate', 'pap', 'atp',
        'pap_conditions', 'reverse_transcribe', 'maxima', 'rt_dntp', 'rt_conditions',
        'anneal_a', 'anneal_a_conditions', 'ligate_a', 'ligase_a', 'ligation_a_conditions',
        'anneal_b', 'anneal_b_conditions', 'ligate_b', 'ligase_b', 'ligation_b_conditions',
        'lyse', 'proteinase_k', 'lysis_conditions', 'lysate_aliquot', 'capture', 'c1_beads',
        'capture_conditions', 'template_switch', 'maxima_ts', 'ts_dntp', 'ts_conditions',
        'denature', 'denature_conditions', 'cdna_pcr', 'cdna_kapa', 'cdna_pcr_conditions',
        'size_split', 'split_beads', 'split_conditions', 'mrna_cleanup', 'mrna_cleanup_beads',
        'mrna_cleanup_conditions', 'sgrna_cleanup', 'sgrna_cleanup_beads',
        'sgrna_cleanup_conditions', *scope), METHODS)
    g.declare_reviewed_scope(('rt_primer', 'barcode_a', 'linker_a', 'barcode_b', 'linker_b', 'tso',
                              'pcr1', 'pcr2'), TABLE_S3)
    return g


# ---------------------------------------------------------------------------- page
def oligos():
    rows = [f'<p>{html.escape(name)}: 5′- {html.escape(seq)} -3′</p>'
            for name, seq in SOURCE_ORDERINGS.items()]
    return rows


INTRO = ('Perturb-DBiT reads which CRISPR guide is present at each spot of a tissue section '
         'together with the host transcriptome. In the polyadenylated-capture (PAC) branch, '
         'poly(A) polymerase tails all RNAs in the section, including the sgRNAs, so one '
         'biotinylated oligo(dT) primer reverse-transcribes both. Two perpendicular sets of '
         'microfluidic channels then ligate barcode A and barcode B onto the cDNA 5′ end, giving '
         'each spot an A×B address. After lysis, streptavidin capture, template switching and '
         'PCR, a bead size cut separates long host cDNA from short sgRNA cDNA, and each becomes '
         'its own library.')
CAVEAT = ('INFERRED: the Methods name only a “P5 Primer” and a “P7 Primer” for the final PCR. '
          'Of the Table S3 primers, only N501 CRISPR_direct (ending in PCR Primer 2) and N701 '
          '(ending in PCR Primer 1) pair with the PAC cDNA ends, so the page uses that pair; plain '
          'N501 ends in the Nextera mosaic end, which this cDNA lacks. The Nextera read and index '
          'primers are standard Illumina chemistry, not printed by the study. Barcodes, UMI and '
          'sgRNA spacer are shown as placeholders; the RNA bodies are representative.')


def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    readouts = (
        ('Host transcriptome library', 'mrna_library',
         'Read 1 starts in the TSO and continues into the 5′ end of the RNA. Read 2 reads PCR '
         'Primer 1, barcode B, linker sequence, barcode A and the UMI (Table S6). The A×B pair '
         'assigns the spot; the UMI counts molecules.',
         'INFERRED arms — host transcriptome library'),
        ('sgRNA library', 'sgrna_library',
         'Read 1 reads the TSO, then the sgRNA spacer up to the scaffold start GTTTTAGAGCTAGAAATAGC '
         '(Table S6), which identifies the perturbation. Read 2 gives the same spot address and UMI '
         'as the host library.',
         'INFERRED arms — sgRNA library'),
    )
    parts = [head(TITLE), f'<main class="wrap"{complete}>', f'<h1>{TITLE}</h1>',
             f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
             '<a href="#sequencing-readout">Sequencing readout</a></p>',
             info(f'Defining source: <a href="{DOI}">Baysoy, Bao et al., Nature Biotechnology (2026)</a>, '
                  'Methods and Supplementary Tables 3 and 6.'),
             f'<p>{INTRO}</p>', info(CAVEAT),
             render_annotations(graph, AnnotationSlot.INTRO),
             '<h2>From tissue RNA to the two libraries</h2>',
             '<p>Each diagram follows one host mRNA and one sgRNA through the shared reactions. '
             'The bead cut sends them to separate libraries.</p>',
             protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                 ('sealed_b', 'tissue_section'),
                 ('mrna_fraction', 'lysate'),
                 ('mrna_indexed', 'mrna_cleanup_kept'),
                 ('mrna_library', 'mrna_library_cleanup_kept'),
                 ('sgrna_indexed', 'sgrna_fraction'),
                 ('sgrna_library', 'sgrna_library_cleanup_kept'))),
             render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
             '<section id="sequencing-readout" class="sequencing-run">',
             '<h2>Sequencing readout</h2>',
             '<p>Both libraries were sequenced paired-end 150 bases on a NovaSeq 6000. Read 2 carries '
             'the spatial address and UMI in both; Read 1 carries the transcript or the guide.</p>']
    for name, terminal, note, caption in readouts:
        parts.append(f'<h3>{name}</h3>')
        parts.append(SequencingReadout(terminal, note=note, caption=caption).render_library(graph))
    parts.extend(('</section>',
                  '<details><summary>Table S3 oligo orders</summary>', *oligos(),
                  '<p>Barcode A-1 and B-1 are the first members of the 100-oligo A and B sets; '
                  'each channel receives one member.</p></details>',
                  '<details><summary>Direct-capture (DC) branch, not drawn</summary>',
                  '<p>The study’s second strategy skips polyadenylation. A CRISPR RT primer '
                  'complementary to the sgRNA scaffold is mixed 1:1 with the Transcriptome RT '
                  'Primer, and two further barcode sets (C and D, with linkers 3 and 4) are '
                  'delivered together with A and B in the same channels. PCR Primer 3 joins PCR '
                  'Primers 1 and 2 in the cDNA PCR, and final PCRs with the P5 Primer and either the '
                  'P7 Primer (transcriptome) or the CRISPR P7 Primer (sgRNA) build the two '
                  'libraries. This page models only the PAC route; the DC orders are listed for '
                  'reference.</p>',
                  *[f'<p>{html.escape(name)}: 5′- {html.escape(seq)} -3′</p>'
                    for name, seq in DC_ORDERINGS.items()],
                  '</details>',
                  '</main>'))
    return '\n'.join(parts)


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    import re

    c = Check()
    g = protocol_graph()
    order = list(g.steps)
    c('Polyadenylation precedes reverse transcription',
      order.index('polyadenylate') < order.index('reverse_transcribe'), True)
    c('Barcode A ligation precedes barcode B ligation', order.index('ligate_a') < order.index('ligate_b'), True)
    c('RT primer with biotin-dT is 43 nucleotides', sum(len(p.top) for p in rt_parts()), 43)
    c('Both fraction libraries are sequenced', set(g.sequencing), {'mrna_library', 'sgrna_library'})
    c('Retained 10 µl lysate is not silently consumed', 'lysate_10' in g.terminals, True)
    p = sources_root() / Path(__file__).resolve().parents[1].name / \
        's41587-026-03127-y_41587_2026_3127_MOESM4_ESM.xlsx.txt'
    if have(c, Source(p, DOI)):
        text = re.sub(r'\s+', '', p.read_text())
        for name, seq in SOURCE_ORDERINGS.items():
            c('Table S3 ordering ' + name, (re.sub(r'\s+', '', name) + seq) in text, True)
        for name, seq in DC_ORDERINGS.items():
            c('Table S3 DC ordering ' + name, (re.sub(r'\s+', '', name) + seq) in text, True)
        for flank in TABLE_S6_FLANKS:
            c('Table S6 flank ' + flank, flank in text, True)
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()


if __name__ == '__main__':
    selftest()
