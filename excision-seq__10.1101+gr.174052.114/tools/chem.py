"""Excision-seq (Bryan et al. 2014): uracil pre/post-digestion and UV-dimer libraries.

Library chemistry follows the published Supplemental Methods (Table 2 oligonucleotides and
the yeast library recipes); the main article supplies the route order and read interpretation.
"""
from copy import deepcopy
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, oligo, revcomp)
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tail_only, dA_tailed_scene
from illumina import INDEX1_PRIMER, P7, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
from protocol_model import role
from protocol_graph import (AnnotationSlot, DepositedReadLayout, ProtocolGraph, InputRole as R,
                            MaterialKind as K, StepKind as S, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem)
from page import head, info

PAGE_FILE = 'excision-seq.html'
TITLE = 'Excision-seq'
NOTES = '01_excision-seq.html'
ARTICLE = 'https://doi.org/10.1101/gr.174052.114'
SUPPLEMENT = 'https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1'
SUPP = 'Bryan et al. 2014 Supplemental Methods'
PRE_SOURCE = SUPP + ', Generation of Excision-seq libraries to map uracil: Pre-digestion libraries; Table 2'
POST_SOURCE = SUPP + ', Generation of Excision-seq libraries to map uracil: Post-digestion libraries; Table 2'
UV_SOURCE = SUPP + ', Generation of Excision-seq libraries to map pyrimidine dimers; Table 2'
ARTICLE_SOURCE = 'Bryan et al. 2014 Genome Research, Results (Development of Excision-seq; pyrimidine dimers) and Figures 1 and 4'
VENDOR_SOURCE = ('INFERRED — Illumina Read 1 and index read sequencing primers, standard vendor chemistry '
                 '(2026-12-20 rule); the Supplemental Methods state only Illumina sequencing')

# Supplemental Methods Table 2, verbatim ("*" = phosphorothioate bond).
OLIGOS = (
    ('JH0801', 'CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT'),
    ('JH1140', 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'),
    ('JH1141', 'CAAGCAGAAGACGGCATACGAGATCGGTATCACGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'),
    ('JH1147', 'CAAGCAGAAGACGGCATACGAGATCGGTCGATGTGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'),
    ('JH1151', 'CAAGCAGAAGACGGCATACGAGATCGGTGCCAATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'),
    ('JH0805', 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTGATC*'),
    ('JH0806', '/5Phos/GATCAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'),
    ('JH0807', 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTACTG*T'),
    ('JH0808', '/5Phos/CAGTAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'),
    ('JH0813', 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTGTCA*T'),
    ('JH0814', '/5Phos/TGACAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'),
    ('JH0815', 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTATCG*T'),
    ('JH0816', '/5Phos/CGATAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'),
    ('JH0804', 'ACACTCTTTCCCTACACGACGCTCTTCCGATC*T'),
    ('JH1139', '/5Phos/GATCGGAAGAGCACACGTCT'),
)
ORDERS = dict(OLIGOS)


def bases(name):
    return ORDERS[name].replace('/5Phos/', '').replace('*', '')


P5_ARM = TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)]
INDEX_TAIL = TRUSEQ_READ2[:-1]


def index_window(name):
    """Bases between P7 and the index-read site in a Table 2 indexing primer."""
    seq = bases(name)
    if not (seq.startswith(P7) and seq.endswith(INDEX_TAIL)):
        raise ValueError(name + ' is not a P7 / index-read-site primer')
    return seq[len(P7):-len(INDEX_TAIL)]


if bases('JH1140') != TRUSEQ_P5_FULL or bases('JH0804') != TRUSEQ_READ1:
    raise ValueError('JH1140 and JH0804 must carry the full Illumina Read 1 sequence')
if not bases('JH0807').startswith(TRUSEQ_READ1):
    raise ValueError('JH0807 must extend the Read 1 sequence')

READ1 = sp.custom('Read 1', 'Illumina Read 1 sequencing primer', TRUSEQ_READ1, VENDOR_SOURCE)
INDEX1 = sp.custom('Index 1 (i7)', 'Illumina index read primer', INDEX1_PRIMER, VENDOR_SOURCE)

RUNS = {
    'pre': ('SRR1015389', 31, 'Genome Analyzer II'),
    'post': ('SRR1015390', 51, 'MiSeq'),
}


# ----- adapters -------------------------------------------------------------------------

def pre_adapter():
    """JH0807/JH0808: 18-nt stem including a 4-nt adapter tag, 3′ T overhang."""
    tag = bases('JH0807')[len(TRUSEQ_READ1):-1]
    long_arm = [Segment('JH0807 Read 1 arm', TRUSEQ_READ1[:-14]),
                Segment('JH0807 Read 1 stem', TRUSEQ_READ1[-14:]),
                Segment('JH0807 adapter tag', tag,
                        feature=feature('jh0807-tag', 'sample_index', 'fixed',
                                        note='4-nt tag that differs between the Table 2 adapter '
                                             'pairs; its use is not stated')),
                Segment('JH0807 3′ dT', 'T')]
    short = bases('JH0808')
    short_arm = [Segment('JH0808 tag complement', short[:4]),
                 Segment('JH0808 stem', short[4:18]),
                 Segment('JH0808 unpaired arm', short[18:])]
    return forked_adapter(long_arm, short_arm, 'JH0807', 'JH0808')


def post_adapter():
    """JH0804/JH1139: 12-nt stem, 3′ T overhang, shared by the post-digestion and UV libraries."""
    short = bases('JH1139')
    long_arm = [Segment('JH0804 Read 1 arm', TRUSEQ_READ1[:-13]),
                Segment('JH0804 stem', TRUSEQ_READ1[-13:-1]),
                Segment('JH0804 3′ dT', 'T')]
    short_arm = [Segment('JH1139 stem', short[:12]), Segment('JH1139 unpaired arm', short[12:])]
    return forked_adapter(long_arm, short_arm, 'JH0804', 'JH1139')


def forked_adapter(long_arm, short_arm, long_name, short_name):
    stem = long_arm[-2]
    scene = Scene()
    scene.strand('dT strand', long_arm, label=long_name + ' (phosphorothioate before the 3′ T)')
    scene.anneal('phosphorylated strand', short_arm, to='dT strand',
                 pair=(short_arm[0].name, stem.name), mod5='p',
                 unpaired=(short_arm[-1].name,), label=short_name)
    scene.ligation_end('dT strand', long_arm[-1].name, kind='cohesive', polarity='3-prime',
                       owner='adapter')
    return scene


def adapted(recipient, donor, label):
    """Both strands of a dA-tailed fragment carrying the forked adapter at their ends."""
    *insert, tail = recipient.strands['top'].segs
    *insert_b, tail_b = recipient.strands['bottom'].segs
    long_arm = donor.strands['dT strand'].segs
    short_arm = donor.strands['phosphorylated strand'].segs

    def rename(seg):
        return Segment(seg.name + ' (bottom)', seg.top, seg.tag, seg.placeholder,
                       seg.inferred, seg.bottom, seg.note, seg.feature, seg.length_bp)
    long_b, short_b = [rename(x) for x in long_arm], [rename(x) for x in short_arm]
    scene = Scene()
    scene.strand('top', [*long_arm, *insert, tail, *short_arm], label=label)
    scene.anneal('bottom', [*long_b, *insert_b, tail_b, *short_b], to='top',
                 pair=(insert_b[-1].name, insert[0].name),
                 unpaired=(long_b[0].name, short_b[-1].name), label='')
    scene.junction('top', long_arm[-1].name, insert[0].name)
    scene.junction('top', tail.name, short_arm[0].name)
    scene.junction('bottom', long_b[-1].name, insert_b[0].name)
    scene.junction('bottom', tail_b.name, short_b[0].name)
    return scene


# ----- shared graph operations ------------------------------------------------------------

def end_prep(g, p, x, insert, source, *, label):
    """T4 DNA polymerase/T4 PNK blunting, then Klenow dA tailing (Supplemental Methods)."""
    repair = g.input(p + '_blunt_enzymes', 'T4 DNA polymerase, T4 PNK and dNTPs', K.CATALYST,
                     source=source)
    repair_c = g.input(p + '_blunt_condition', '150 U T4 DNA polymerase, 50 U T4 PNK, 1 mM dNTPs; '
                       '30 min at 20 °C', K.CONDITION, source=source)
    blunt_view = Scene()
    blunt_view.strand('top', list(insert), label=label, mod5='p')
    bottom = complement_segments(list(insert))
    blunt_view.anneal('bottom', bottom, to='top', pair=(bottom[-1].name, insert[0].name), mod5='p')
    blunt = g.product(p + '_blunt', 'Blunt, 5′-phosphorylated fragments', K.MOLECULAR,
                      state=blunt_view, source=source)
    g.react(p + '_end_repair', 'Blunt the fragment ends and phosphorylate the 5′ ends',
            S.END_REPAIR, ((x, R.TEMPLATE), (repair, R.CATALYST), (repair_c, R.CONDITION)),
            (blunt,), source=source)
    klenow = g.input(p + '_klenow', 'Klenow fragment (Enzymatics) and dATP', K.CATALYST, source=source)
    klenow_c = g.input(p + '_tail_condition', '15 U Klenow fragment with dATP; 30 min at 37 °C',
                       K.CONDITION, source=source)
    tailed = g.product(p + '_tailed', '3′ dA-tailed fragments', K.MOLECULAR, source=source,
                       state=dA_tailed_scene(dA_tail_only(Construct(list(insert)),
                                                          top_five_prime_phosphate=True,
                                                          bottom_five_prime_phosphate=True),
                                             label=label))
    g.react(p + '_a_tail', 'Add a single 3′ dA to each strand', S.TAILING,
            ((blunt, R.TEMPLATE), (klenow, R.CATALYST), (klenow_c, R.CONDITION)), (tailed,),
            source=source)
    return tailed


def ligate(g, p, tailed, adapter_view, adapter_label, source, *, label):
    contact = deepcopy(tailed.state)
    tip = adapter_view.strands['dT strand'].segs[-1]
    contact.anneal('adapter dT', [tip], to='top', pair=(tip.name, 'top 3-prime dA'),
                   label='Adapter 3′ dT paired to the fragment 3′ dA')
    geometry = AdapterLigationGeometry.known(
        'cohesive', adapter_view, tailed.state, contact,
        statement='Table 2 prints the adapter strands: the long strand ends in a 3′ T after a '
                  'phosphorothioate bond, and the partner strand carries a 5′ phosphate. The 3′ T '
                  'pairs with the fragment 3′ dA.')
    adapter = (adapter_label if not isinstance(adapter_label, str) else
               g.input(p + '_adapter', adapter_label, K.ADAPTER, state=adapter_view, source=source))
    ligase = g.input(p + '_ligase', 'T4 Rapid DNA ligase (Enzymatics)', K.CATALYST, source=source)
    lig_c = g.input(p + '_ligation_condition', '3000 U T4 Rapid DNA ligase; 15 min at 15 °C',
                    K.CONDITION, source=source)
    ligated = g.product(p + '_ligated', 'Adapter-ligated fragments', K.MOLECULAR,
                        state=adapted(tailed.state, adapter_view, label), source=source)
    g.react(p + '_ligate', 'Ligate the forked adapter to both dA-tailed ends', S.LIGATION,
            ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST), (lig_c, R.CONDITION)),
            (ligated,), geometry=geometry, source=source)
    return ligated


def size_select(g, p, x, window, source):
    gel = g.input(p + '_size_gel', f'2% agarose Size-select E-gel; {window} fragments collected',
                  K.SELECTION, source=source)
    kept = g.product(p + '_selected', f'Adapter-ligated fragments of {window}', K.MOLECULAR,
                     state=x.state, source=source)
    rest = g.product(p + '_size_rest', 'Fragments outside the collected size window', K.WASTE)
    g.react(p + '_size_select', 'Keep adapter-ligated fragments in the collected size window',
            S.SELECTION, ((x, R.TEMPLATE), (gel, R.SELECTION)), (kept, rest),
            changes_molecule=False, source=source)
    g.discard(rest, 'Gel fractions outside the collected window are not carried forward.')
    return kept


def primer_input(g, ident, name, source):
    return g.input(ident, name, K.OLIGO, source=source,
                   state=Construct([Segment(name, bases(name))], name=name))


def pcr(g, p, template, strand, forward, reverse, polymerase, product_state, contact_nt, statement,
        source, *, label):
    prims = [forward, primer_input(g, f'{p}_{reverse.lower()}', reverse, source)]
    forward = forward.label
    poly = g.input(p + '_polymerase', polymerase, K.CATALYST, source=source)
    library = g.product(p + '_library', label, K.LIBRARY, state=product_state, source=source)
    rev_c = prims[1].state
    g.react(p + '_pcr', f'Amplify with {forward} and {reverse}', S.PCR,
            ((template, R.TEMPLATE), (prims[0], R.STRUCTURAL), (prims[1], R.STRUCTURAL),
             (poly, R.CATALYST)), (library,),
            geometry=StrandPCRGeometry(template.state, (
                PCRStrandContact(strand, prims[1].id, rev_c, contact_nt),), statement=statement),
            source=source)
    return library


def cleanup_and_load(g, p, library, instrument, source, name):
    beads = g.input(p + '_ampure', 'AMPure XP bead purification', K.CONDITION, source=source)
    kept = g.product(p + '_purified', 'Purified library', K.LIBRARY, state=library.state, source=source)
    waste = g.product(p + '_bead_waste', 'Bead supernatant and washes', K.WASTE)
    g.react(p + '_cleanup', 'Purify the amplified library on beads', S.CLEANUP,
            ((library, R.TEMPLATE), (beads, R.CONDITION)), (kept, waste), source=source)
    g.discard(waste, 'Bead cleanup fractions; no perfect partition implied.')
    platform = g.input(p + '_instrument', instrument, K.CONDITION, source=source)
    loaded = g.product(p + '_loaded', name, K.LIBRARY,
                       state=library.state, source=source)
    g.react(p + '_submit', 'Pool the library for Illumina sequencing', S.GENERIC,
            ((kept, R.TEMPLATE), (platform, R.CONDITION)), (loaded,),
            changes_molecule=False, source=source)
    return loaded


def genomic(name, note):
    return Segment(name, 'XXXXXXXX', placeholder=True, note=note)


# ----- molecular states ------------------------------------------------------------------

def uracil_genome(*, two_strands):
    """Genomic duplex with deoxyuridine; the predigestion view places one on each strand."""
    left = genomic('genomic DNA, left', 'Uracil-containing yeast genomic DNA (dut1-1 ung1Δ).')
    du = Segment('dU', 'U', note='Deoxyuridine in DNA, opposite A.')
    middle = genomic('genomic interval between the uracils', 'Spacing between uracils varies.')
    partner = Segment('A opposite the second dU', 'A')
    right = genomic('genomic DNA, right', 'Flanking genomic DNA.')
    if not two_strands:
        return Scene.duplex([left, du, middle, right], label='Uracil-containing genomic DNA')
    top = [left, du, middle, partner, right]
    bottom = complement_segments(top)
    bottom = [Segment('second dU', 'U', note='Deoxyuridine on the bottom strand.')
              if seg.name == partner.name + "'" else seg for seg in bottom]
    return Scene.duplex(top, bottom=bottom, label='Uracil-containing genomic DNA')


def pre_released():
    sc = Scene()
    core = genomic('released genomic fragment',
                   'Strand 5′ ends begin one base 3′ of an excised uracil; the overhangs depend on '
                   'the spacing of the uracils on the two strands.')
    sc.strand('top', [core], label='Duplex fragment released between excised uracils')
    core_b, = complement_segments([core])
    sc.anneal('bottom', [core_b], to='top', pair=(core_b.name, core.name))
    sc.strand('other', (role('Flanking genomic DNA and free uracil'),), label='Co-present products')
    return sc


def post_digested(ligated):
    """Adapter-ligated strands after UDG and T4 Endonuclease IV: the dU strand is broken."""
    top = ligated.strands['top'].segs
    at = next(i for i, seg in enumerate(top) if seg.name == 'dU')
    sc = Scene()
    sc.strand('intact', list(ligated.strands['bottom'].segs), rev=True,
              label='Intact strand without uracil, adapters at both ends')
    sc.strand('left piece', list(top[:at]), label='dU strand, 5′ piece after cleavage')
    sc.strand('right piece', list(top[at + 1:]), label='dU strand, 3′ piece after cleavage')
    sc.strand('uracil', (role('Free uracil'),), label='Released base')
    return sc


def uv_genome():
    sc = Scene()
    left = genomic('genomic DNA, left', 'UV-irradiated yeast genomic DNA.')
    dimer = Segment('pyrimidine dimer', 'TT', note='Representative CPD; any adjacent pyrimidines.')
    right = genomic('genomic DNA, right', 'Flanking genomic DNA; a second lesion on the other '
                    'strand bounds the released fragment.')
    return Scene.duplex([left, dimer, right], label='UV-damaged genomic DNA (cyclobutane dimer)')


def uv_released(*, repaired):
    dimer = Segment('5′ dipyrimidine' if repaired else '5′ pyrimidine dimer', 'TT',
                    note=('Photolyase restores the two pyrimidines.' if repaired else
                          'UVDE cleaves 5′ of the dimer, which stays at the fragment 5′ end.'))
    core = genomic('released genomic fragment', 'Bounded by lesions on the two strands; overhang '
                   'lengths depend on their spacing.')
    sc = Scene()
    sc.strand('top', [dimer, core], label=('Fragment with a repaired 5′ dipyrimidine end' if repaired
                                           else 'Fragment released 5′ of the dimer'), mod5='p')
    b = complement_segments([dimer, core])
    sc.anneal('bottom', b, to='top', pair=(b[-1].name, dimer.name))
    if not repaired:
        sc.strand('other', (role('Flanking genomic DNA'),), label='Co-present products')
    return sc


# ----- final libraries ---------------------------------------------------------------------

def pre_library_construct():
    tag = bases('JH0807')[len(TRUSEQ_READ1):-1]
    return Construct([
        Segment('P5', P5_ARM), Segment('Read 1 site', TRUSEQ_READ1),
        Segment('adapter tag', tag, feature=feature('jh0807-tag', 'sample_index', 'fixed')),
        Segment('adapter dT', 'T'),
        genomic('genomic insert', 'Its first base lies one position 3′ of an excised uracil.'),
        Segment('insert dA', 'A'), Segment('JH0808 tag complement', bases('JH0808')[:4]),
        Segment('JH0801 site and P7', revcomp(bases('JH0801'))),
    ], name='Predigestion library')


def indexed_construct(primer, name, insert_note):
    window = index_window(primer)
    tail = revcomp(bases(primer))
    if tail != INDEX1_PRIMER + revcomp(window) + P7_RC:
        raise ValueError('index primer must place the window between the index-read site and P7')
    return Construct([
        Segment('P5', P5_ARM), Segment('Read 1 site', TRUSEQ_READ1),
        genomic('genomic insert', insert_note), Segment('insert dA', 'A'),
        Segment('index-read site', INDEX1_PRIMER),
        Segment(primer + ' index window', revcomp(window),
                feature=feature(primer.lower() + '-index', 'sample_index', 'fixed')),
        Segment('P7', P7_RC),
    ], name=name)


def library_scene(construct, label):
    return Scene.duplex(list(construct), label=label)


# ----- graph -------------------------------------------------------------------------------

def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SUPP + ' and published article', representation='published_instance')
    udg = g.input('udg', 'Uracil DNA glycosylase (UDG, NEB)', K.CATALYST, source=PRE_SOURCE)
    endo = g.input('endo_iv', '“T4 Endonuclease IV” (NEB), as printed', K.CATALYST, source=PRE_SOURCE)
    jh1140 = primer_input(g, 'jh1140', 'JH1140', SUPP + ', Table 2 and all three library PCRs')
    shared_adapter = g.input('jh0804_adapter', 'JH0804/JH1139 preannealed adapter', K.ADAPTER,
                             state=post_adapter(), source=POST_SOURCE + '; ' + UV_SOURCE)

    # Predigestion: excise uracil in genomic DNA, then build the library on the released fragments.
    pre_dna = g.input('pre_dna', 'High-molecular-weight genomic DNA, S. cerevisiae YJH516 or YJH532',
                      K.MOLECULAR, state=uracil_genome(two_strands=True), primary=True, source=PRE_SOURCE)
    pre_dig_c = g.input('pre_digest_condition', '5 U UDG and 10 U T4 Endonuclease IV; 2 h at 37 °C',
                        K.CONDITION, source=PRE_SOURCE)
    released = g.product('pre_released', 'Released duplex fragments and flanking DNA', K.MOLECULAR,
                         state=pre_released(), source=PRE_SOURCE)
    g.react('pre_digest', 'Excise uracils and cut the abasic sites to release duplex fragments',
            S.DIGESTION, ((pre_dna, R.TEMPLATE), (udg, R.CATALYST), (endo, R.CATALYST),
                          (pre_dig_c, R.CONDITION)), (released,), source=PRE_SOURCE)
    pre_insert = [genomic('genomic fragment', 'Strand 5′ ends begin one base 3′ of an excised uracil.')]
    pre_tailed = end_prep(g, 'pre', released, pre_insert, PRE_SOURCE,
                          label='Released fragment')
    pre_ligated = ligate(g, 'pre', pre_tailed, pre_adapter(), 'JH0807/JH0808 preannealed adapter',
                         PRE_SOURCE, label='Adapter-ligated released fragment')
    pre_sel = size_select(g, 'pre', pre_ligated, '200–400 bp', PRE_SOURCE)
    pre_cons = pre_library_construct()
    pre_lib = pcr(g, 'pre', pre_sel, 'top', jh1140, 'JH0801', 'Platinum Taq DNA polymerase (Invitrogen)',
                  library_scene(pre_cons, 'Predigestion library'), 13,
                  'JH0801 pairs through its 3′ 13 nt with the JH0808 strand next to the adapter tag; '
                  'its 5′ P7 tail replaces the unpaired JH0808 arm in the copies. JH1140 carries P5 '
                  'and the full Read 1 sequence and primes on the first copies.',
                  PRE_SOURCE, label='Amplified predigestion library')
    pre_loaded = cleanup_and_load(g, 'pre', pre_lib, 'Illumina Genome Analyzer II (archive SRR1015389)',
                                  PRE_SOURCE, 'Predigestion uracil library')

    # Post-digestion: shear, build the library, then destroy uracil-containing strands before PCR.
    post_dna = g.input('post_dna', 'High-molecular-weight genomic DNA, S. cerevisiae YJH516 or YJH532',
                       K.MOLECULAR, state=uracil_genome(two_strands=False), primary=True, source=POST_SOURCE)
    shear_c = g.input('post_shear_condition', 'Diagenode Bioruptor, 20 min, 30 s on/off at maximum',
                      K.CONDITION, source=POST_SOURCE)
    post_insert = [genomic('sheared genomic DNA, 5′ part', 'Fragment end from shearing.'),
                   Segment('dU', 'U', note='Deoxyuridine in DNA, opposite A.'),
                   genomic('sheared genomic DNA, 3′ part', 'Fragment end from shearing.')]
    sheared = g.product('post_sheared', 'Sheared genomic DNA', K.MOLECULAR, source=POST_SOURCE,
                        state=Scene.duplex(post_insert, label='Sheared fragment containing a dU'))
    g.react('post_shear', 'Shear the genomic DNA mechanically', S.FRAGMENTATION,
            ((post_dna, R.TEMPLATE), (shear_c, R.CONDITION)), (sheared,), source=POST_SOURCE)
    post_tailed = end_prep(g, 'post', sheared, post_insert, POST_SOURCE,
                           label='Sheared fragment containing a dU')
    post_ligated = ligate(g, 'post', post_tailed, post_adapter(), shared_adapter,
                          POST_SOURCE, label='Adapter-ligated fragment with a dU')
    post_sel = size_select(g, 'post', post_ligated, '200–400 bp', POST_SOURCE)
    post_dig_c = g.input('post_digest_condition', '5 U UDG and 10 U T4 Endonuclease IV; 2 h at 37 °C',
                         K.CONDITION, source=POST_SOURCE)
    digested = g.product('post_digested', 'Intact strands and broken dU strands', K.MOLECULAR,
                         state=post_digested(post_ligated.state), source=POST_SOURCE)
    g.react('post_digest', 'Excise uracil and break the strands that carried it', S.DIGESTION,
            ((post_sel, R.TEMPLATE), (udg, R.CATALYST), (endo, R.CATALYST), (post_dig_c, R.CONDITION)),
            (digested,), source=POST_SOURCE)
    post_cons = indexed_construct('JH1147', 'Post-digestion library',
                                  'Copied from a strand that carried no uracil; ends come from shearing.')
    post_lib = pcr(g, 'post', digested, 'intact', jh1140, 'JH1147',
                   'Platinum Taq DNA polymerase (Invitrogen)',
                   library_scene(post_cons, 'Post-digestion library'), 20,
                   'JH1147 pairs across all 20 nt of the JH1139 strand at the 3′ end of an intact '
                   'strand and adds the index window and P7. A broken strand no longer links the two '
                   'adapters and cannot give a full-length product. JH1140 primes on the first copies.',
                   POST_SOURCE, label='Amplified post-digestion library')
    post_loaded = cleanup_and_load(g, 'post', post_lib, 'Illumina MiSeq (archive SRR1015390)', POST_SOURCE,
                                   'Post-digestion uracil library')

    # Pyrimidine dimers: UVDE cleavage and photolyase reversal, then the JH0804/JH1139 library.
    uv_dna = g.input('uv_dna', 'Genomic DNA from UV-irradiated, alpha-factor-arrested yeast',
                     K.MOLECULAR, state=uv_genome(), primary=True, source=UV_SOURCE)
    uvde = g.input('uvde', 'UVDEΔ288 (S. pombe Uve1)', K.CATALYST, source=UV_SOURCE)
    uvde_c = g.input('uv_digest_condition', '10 µg UVDEΔ288; 2 h at 30 °C', K.CONDITION, source=UV_SOURCE)
    uv_cut = g.product('uv_cut', 'Fragments with a dimer at the 5′ end', K.MOLECULAR,
                       state=uv_released(repaired=False), source=UV_SOURCE)
    g.react('uv_digest', 'Cut on the 5′ side of each pyrimidine dimer', S.DIGESTION,
            ((uv_dna, R.TEMPLATE), (uvde, R.CATALYST), (uvde_c, R.CONDITION)), (uv_cut,),
            source=UV_SOURCE + '; article Results, pyrimidine dimers')
    phr = g.input('cpd_photolyase', 'E. coli CPD photolyase', K.CATALYST, source=UV_SOURCE)
    phr_c = g.input('uv_photolyase_condition', '2 h at room temperature under UVA (~280 kJ/m²)',
                    K.CONDITION, source=UV_SOURCE)
    uv_rep = g.product('uv_repaired', 'Fragments with repaired 5′ dipyrimidines', K.MOLECULAR,
                       state=uv_released(repaired=True), source=UV_SOURCE)
    g.react('uv_photolyase', 'Photoreverse the 5′ dimer to two pyrimidines', S.CHEMICAL_CONVERSION,
            ((uv_cut, R.TEMPLATE), (phr, R.CATALYST), (phr_c, R.CONDITION)), (uv_rep,),
            source=UV_SOURCE + '; article Results, pyrimidine dimers')
    uv_insert = list(uv_rep.state.strands['top'].segs)
    uv_tailed = end_prep(g, 'uv', uv_rep, uv_insert, UV_SOURCE, label='Repaired UVDE fragment')
    uv_ligated = ligate(g, 'uv', uv_tailed, post_adapter(), shared_adapter,
                        UV_SOURCE, label='Adapter-ligated UVDE fragment')
    uv_sel = size_select(g, 'uv', uv_ligated, 'about 400 bp', UV_SOURCE)
    uv_cons = indexed_construct('JH1141', 'CPD library',
                                'Its first two bases are the repaired dipyrimidine.')
    uv_cons = Construct([*uv_cons.segments[:2],
                         Segment('repaired dipyrimidine', 'TT', note='Representative CPD site.'),
                         *uv_cons.segments[2:]], name='CPD library')
    uv_lib = pcr(g, 'uv', uv_sel, 'top', jh1140, 'JH1141', 'Phusion DNA polymerase (NEB)',
                 library_scene(uv_cons, 'CPD library'), 20,
                 'JH1141 pairs across all 20 nt of the JH1139 strand and adds the index window and P7. '
                 'JH1140 primes on the first copies.', UV_SOURCE, label='Amplified CPD library')
    uv_loaded = cleanup_and_load(g, 'uv', uv_lib, 'Illumina HiSeq', UV_SOURCE,
                                 'Pyrimidine-dimer (CPD) library')

    g.sequence(pre_loaded, SequencingPlan(
        library=pre_cons, primers=(READ1,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        deposited_reads=(DepositedReadLayout('SRR1015389', (('Read 1', 31),),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRR1015389'),),
        limitation='Single-end Genome Analyzer II in archive run SRR1015389. Read 1 begins with the '
                   'adapter tag and dT; whether the 31 deposited bases still contain them was not checked. '
                   'Instrument cycles are not reported.'))
    g.sequence(post_loaded, SequencingPlan(
        library=post_cons, primers=(READ1, INDEX1), acquired_roles=('Read 1',),
        unassigned_roles=('Index 1 (i7)',), read_uses={'Read 1': 'include'},
        deposited_reads=(DepositedReadLayout('SRR1015390', (('Read 1', 51),),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRR1015390'),),
        limitation='Single-end MiSeq in archive run SRR1015390. The index read used to separate the '
                   'pooled libraries is not reported. Instrument cycles are not reported.'))
    g.sequence(uv_loaded, SequencingPlan(
        library=uv_cons, primers=(READ1, INDEX1), acquired_roles=('Read 1',),
        unassigned_roles=('Index 1 (i7)',), read_uses={'Read 1': 'include'},
        limitation='Indexed libraries were pooled and sequenced on an Illumina HiSeq. Read lengths, '
                   'the index read and the archive runs for this library were not reviewed.'))

    g.annotate(SourceDiscrepancy(
        'pre_instrument', 'The article and the predigestion archive record name different instruments',
        (SourceClaim('Published Methods, Excision-seq library methods', 'Illumina MiSeq or HiSeq 2000'),
         SourceClaim('SRA SRR1015389 (GSM1243342), yeast predigestion', 'Illumina Genome Analyzer II')),
        'Show the archive instrument for the predigestion library.',
        'The archive record identifies this specific library.',
        'Whether other predigestion libraries used the instruments named in the Methods is open.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy(
        'pre_jh0801', 'The predigestion primers differ between the Supplement and the archive protocol',
        (SourceClaim('Supplemental Methods, Pre-digestion libraries and Table 2',
                     'Adapters JH0807/JH0808 carry a 4-nt tag; PCR with JH0801 and JH1140, neither indexed'),
         SourceClaim('SRA SRX366878 (GSM1243342) library protocol',
                     '“Illumina Truseq adapters”, PCR with “barcoded Illumina Truseq primers”')),
        'Draw the oligos printed in the Supplement.',
        'The Supplement prints the sequences and names them for the yeast predigestion libraries; the '
        'archive text is a shared summary repeated across the study’s samples.',
        'Whether the deposited predigestion run was amplified with an indexed primer is open.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    sources = {'pre': PRE_SOURCE, 'post': POST_SOURCE, 'uv': UV_SOURCE}
    for ids in (g.materials, g.steps):
        for ident in ids:
            g.declare_reviewed_scope((ident,), sources.get(ident.split('_')[0], SUPP + ' and article'))
    g.add_source_item(SourceItem(
        'supplemental_methods', 'Detailed published Supplemental Methods and oligonucleotides',
        'Main Methods assign strains, oligonucleotides and library recipes to the Supplemental '
        'Methods at ' + SUPPLEMENT + '.'))
    g.cover_source_item(SourceCoverage(
        'supplemental_methods', 'modelled', target='pre_ligate',
        reason='Read 2026-12-22 (user-supplied publisher PDF): Table 1 strains, Table 2 oligos, '
               'pre-digestion, post-digestion and pyrimidine-dimer library recipes modelled.'))
    return g.require_publishable()


# ----- page --------------------------------------------------------------------------------

def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    readouts = (
        ('Predigestion uracil library', SequencingReadout(
            'pre_loaded', caption='Predigestion library with the JH0807/JH0808 adapter',
            note='Read 1 reads the 4-nt adapter tag and the adapter dT, then the genomic insert. '
                 'The insert begins one base 3′ of an excised uracil, so the reference base just '
                 'upstream of the aligned 5′ end (a T) marks the former uracil. Read counts at a '
                 'position measure its relative uracil content.')),
        ('Post-digestion uracil library', SequencingReadout(
            'post_loaded', caption='Post-digestion library with the JH0804/JH1139 adapter and JH1147',
            note='Read 1 starts in the insert, at a sheared end. Only strands that carried no uracil '
                 'reach sequencing, so coverage is inversely related to uracil content at the scale '
                 'of the fragment length. The JH1147 index identifies the pooled library.')),
        ('Pyrimidine-dimer (CPD) library', SequencingReadout(
            'uv_loaded', caption='CPD library with the JH0804/JH1139 adapter and JH1141',
            note='Read 1 starts at the repaired dipyrimidine; the two bases at the aligned 5′ end '
                 'are the former dimer. The 6-4 photoproduct library uses 6-4 photolyase and JH1147 '
                 'instead of CPD photolyase and JH1141.')),
    )
    parts = [
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info(f'<a href="{ARTICLE}">Bryan et al. (2014)</a>. Excision repair enzymes cut DNA at '
             'modified bases. In <b>predigestion</b> Excision-seq, UDG and an AP endonuclease cut '
             'genomic DNA at uracils, and the released fragments become the library, so read ends '
             'mark the uracils. In <b>post-digestion</b> Excision-seq, a sheared-DNA library is '
             'digested before PCR, so only uracil-free strands are amplified. The same predigestion '
             'logic maps UV pyrimidine dimers with UVDE and photolyase.'),
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('The genomic inserts are placeholders; the uracil and dimer positions are representative. '
             'Adapters, PCR primers, enzymes and conditions are from the published Supplemental '
             'Methods. The Illumina sequencing primers are inferred standard chemistry. The '
             'predigestion and post-digestion examples are the budding yeast libraries; the E. coli '
             'and 5-fluorouracil libraries use other Table 2 adapter or primer pairs.'),
        AnnotationSlot.INTRO,
        '<h2>Uracil and pyrimidine-dimer libraries</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
    ]
    for name, readout in readouts:
        parts.extend([f'<h3>{name}</h3>', readout.render_library(graph)])
    parts.extend([
        AnnotationSlot.SEQUENCING, '</section>',
        '<details><summary>Published discrepancies</summary>', AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Supplemental Table 2 oligonucleotides</summary>',
        info('“*” marks a phosphorothioate bond. JH0805/JH0806 are not assigned to a library in the '
             'Supplemental Methods.'),
        *[oligo(name if seq == bases(name) else f'{name} (printed {seq})',
                (Segment(name, bases(name)),)) for name, seq in OLIGOS],
        '</details>',
        f'<details><summary>Sources</summary><p><a href="{ARTICLE}">Published article</a> · '
        f'<a href="{SUPPLEMENT}">Supplemental Methods</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51361">GEO GSE51361</a></p>'
        '</details>',
        '</main>',
    ])
    return assemble_page(graph, parts, collapse_detail_views=True)


def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    c('Predigestion and post-digestion keep their archive read lengths',
      tuple(g.sequencing[t].deposited_reads[0].reads for t in ('pre_loaded', 'post_loaded')),
      ((('Read 1', 31),), (('Read 1', 51),)))
    c('Post-digestion PCR copies the intact strand, not the broken dU pieces',
      g.steps['post_pcr'].geometry.contacts[0].strand, 'intact')
    c('Excision acts after ligation and size selection in the post-digestion route',
      g.steps['post_digest'].inputs[0].material, 'post_selected')
    c('Index windows as printed in Table 2',
      tuple(index_window(n) for n in ('JH1141', 'JH1147', 'JH1151')),
      ('CGGTATCACG', 'CGGTCGATGT', 'CGGTGCCAAT'))
    c.report()


if __name__ == '__main__':
    selftest()
