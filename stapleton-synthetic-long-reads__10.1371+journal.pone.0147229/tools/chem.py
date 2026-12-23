"""Stapleton synthetic long reads: genomic two-tube route with its barcode-pairing library.

Every strand from the barcode adapter to the two sequenced libraries is derived from the
printed S13 oligos and the published Methods. The USER-cut Oligo 2 ends, the staged
biotin-dCTP treatment, the circle junctions, the SapI cut and both PCR products are
computed here; raw reads from the HCT 116 deposit are cited only as observation.
"""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      duplex_rows, feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import closed_circle, role
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            Terminal, Disposition, SourceItem, SourceCoverage, SequencingPlan,
                            SourceDiscrepancy, SourceClaim, AnnotationSlot)
from protocol_views import SequencingReadout, assemble_page
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from circular import CircularizationGeometry
from page import head, info

PAGE_FILE = 'chem.html'
TITLE = 'Stapleton synthetic long reads'
SOURCE = ('Stapleton et al. 2016 PLOS ONE DOI 10.1371/journal.pone.0147229; published PMC4720449 '
          'Methods (library preparation, two-tube barcode pairing), S1 Fig, S2 Fig, S3 Fig, '
          'S13 Table and S1 Note')
RNA_SOURCE = ('Stapleton et al., published mRNA Methods, PMC4720449; S12 Fig; Picelli et al. 2014 '
              'Nature Protocols pp. 174–175, steps 7–11, with Oligos 12 and 13 replacing both '
              'reference primers')
TABLE = 'journal.pone.0147229_supp_pone.0147229.s030.docx.txt'
READ_CHECK = ('Bounded read check 2026-12-23: SRR1929996 (HCT 116 main library) and SRR1930246 '
              '(HCT 116 pairing library), BioProject PRJNA279401, first 20,000 spots each')


@dataclass(frozen=True)
class PhysicalOligo:
    name: str
    sequence: str
    source_notation: str
    phosphate5: bool = False
    deoxy_u: tuple[int, ...] = ()
    ribo: tuple[int, ...] = ()
    lna: tuple[int, ...] = ()
    ps_after: tuple[int, ...] = ()

    def __post_init__(self):
        for i in self.deoxy_u:
            if not 0 <= i < len(self.sequence) or self.sequence[i] != 'U':
                raise ValueError('deoxyU needs its physical uracil base')
        if any(not 0 <= i < len(self.sequence) for i in self.ribo + self.lna):
            raise ValueError('Sugar annotation outside physical primer')
        if any(not 0 <= i < len(self.sequence) - 1 for i in self.ps_after):
            raise ValueError('PS linkage must join two existing bases')

    def as_scene(self):
        if self.name.startswith('Oligo12') or self.name.startswith('Oligo13'):
            a = self.sequence.index('N' * 16)
            tail = self.sequence[a + 16:]
            anchored = tail.endswith('VN')
            parts = [Segment(self.name + ' 5primebody', self.sequence[:a]),
                     Segment(self.name + ' molecule barcode', self.sequence[a:a + 16], placeholder=True,
                             feature=feature('stapleton.rt_barcode' if self.name.startswith('Oligo12')
                                             else 'stapleton.tso_barcode', 'linked_read_barcode', 'random')),
                     Segment(self.name + ' 3primebody', tail[:-2] if anchored else tail)]
            if anchored:
                parts.append(Segment('source anchoredVN', 'VN', placeholder=True))
        else:
            parts = [Segment(self.name, self.sequence)]
        sc = Scene()
        sc.strand('oligo', parts, mod5='phosphate' if self.phosphate5 else '')
        sc.note('oligo', 'Physical ordering: ' + self.source_notation +
                '; modifications belong to this reagent, not to polymerase copies.')
        sc.source_physical_oligo = self
        return sc

    def rows(self):
        return self.as_scene().rows()


# ---------------------------------------------------------------------------
# Printed S13 oligos.
# ---------------------------------------------------------------------------
R1_SITE = il.TRUSEQ_READ1[10:]                    # Oligo 1 sequencing region, CCTAC...GATCT
PRIME = 'AGGAATAGTTATGTGCATTAATGAATGG'           # Oligo 1 PCR priming region
PRIMER2_SEQ = 'CCATTCATUAATGCACAUAACTATTCCUG'
PRIMER2 = PhysicalOligo('Oligo2 selected unambiguous internal-dU variant', PRIMER2_SEQ,
                        'CCATTCAT/ideoxyU/AATGCACA/ideoxyU/AACTATTCC/ideoxyU/G',
                        deoxy_u=tuple(i for i, b in enumerate(PRIMER2_SEQ) if b == 'U'))
O2_DNA = PRIMER2_SEQ.replace('U', 'T')
if revcomp(O2_DNA) != 'C' + PRIME:
    raise ValueError('Oligo 2 must pair with the last spacer base and the Oligo 1 priming region')
OL1_SEQ = 'NNN' + R1_SITE + 'N' * 16 + 'CC' + PRIME + 'CGCC'
OL1 = PhysicalOligo('Oligo1 TruSeq-region variant with CC spacer and CGCC end', OL1_SEQ,
                    '/5Phos/' + OL1_SEQ, phosphate5=True)
OL1_ALT_SEQ = 'NNN' + il.TRUSEQ_SMALL_RNA_RA5 + 'N' * 16 + 'CC' + PRIME + 'CCGC'
OL1_ALT = PhysicalOligo('Oligo1 small-RNA-region variant', OL1_ALT_SEQ, '/5Phos/' + OL1_ALT_SEQ,
                        phosphate5=True)
OL1_AC_SEQ = 'NNN' + R1_SITE + 'N' * 16 + 'AC' + PRIME + 'CCGC'
OL1_AC = PhysicalOligo('Oligo1 TruSeq-region variant with AC spacer', OL1_AC_SEQ,
                       '/5Phos/' + OL1_AC_SEQ, phosphate5=True)
OL3 = PhysicalOligo('Oligo3', 'CCGAGAATTCCAT', 'CCGAGAATTCCA*T', ps_after=(11,))
OL4 = PhysicalOligo('Oligo4', il.TRUSEQ_SMALL_RNA_RA3, '/5Phos/TGGAATTCTCGGGTGCCAAGG', True)
OL5_SEQ = il.P7 + 'N' * 6 + il.TRUSEQ_SMALL_RNA_PCR_ARM
OL6_SEQ = il.P5 + il.TRUSEQ_READ1[4:]
OL6 = PhysicalOligo('Oligo6', OL6_SEQ, OL6_SEQ[:-1] + '*' + OL6_SEQ[-1], ps_after=(len(OL6_SEQ) - 2,))
OL7 = PhysicalOligo('Oligo7', il.TRUSEQ_READ1[:-5], il.TRUSEQ_READ1[:-5])
OL8 = PhysicalOligo('Oligo8', 'ATCGGAAGAGCACACGTCT', '/5Phos/A*TCGGAAGAGCACACGTCT', True, ps_after=(0,))
OL9_SEQ = il.P7 + 'N' * 6 + il.TRUSEQ_READ2
OL10 = PhysicalOligo('Oligo10', il.P5 + il.TRUSEQ_SMALL_RNA_RA5[:21], il.P5 + il.TRUSEQ_SMALL_RNA_RA5[:21])
RT12_SEQ = O2_DNA + 'G' + 'N' * 16 + revcomp(il.TRUSEQ_SMALL_RNA_RA5) + 'T' * 30 + 'VN'
RT12 = PhysicalOligo('Oligo12 barcoded oligo-dT', RT12_SEQ,
                     O2_DNA + 'G' + 'N' * 16 + revcomp(il.TRUSEQ_SMALL_RNA_RA5) + 'T30VN')
TSO13_SEQ = 'GCGG' + revcomp(PRIME) + 'GT' + 'N' * 16 + revcomp(R1_SITE) + 'TGGG'
TSO13 = PhysicalOligo('Oligo13 mixedDNA/rG/rG/LNAG', TSO13_SEQ, TSO13_SEQ[:-3] + 'rGrG+G',
                      ribo=(len(TSO13_SEQ) - 3, len(TSO13_SEQ) - 2), lna=(len(TSO13_SEQ) - 1,))
SMALL_RNA_INDEX_PRIMER = revcomp(il.TRUSEQ_SMALL_RNA_PCR_ARM)   # Oligo 4 + AACTCCAGTCAC
MAIN_READ2_PRIMER = il.TRUSEQ_SMALL_RNA_PCR_ARM


def oligo_order(oligo):
    view = oligo.as_scene()
    return view, Construct(view.strands['oligo'].segs, name=oligo.name)


# ---------------------------------------------------------------------------
# Segments of the two adapter ends.  End a is ligated to one end of a genomic fragment
# and end b to the other; both use the same Oligo 1 variant but carry different barcodes.
# ---------------------------------------------------------------------------
def _end(e):
    return dict(
        dT=Segment(f'3′ dT tail ({e})', 'T', inferred=True),
        nnn=Segment(f'N3 window ({e})', 'NNN', placeholder=True, note='Source N3; function not stated'),
        r1=Segment(f'Read 1 region ({e})', R1_SITE),
        bc=Segment(f'barcode {e}', 'N' * 16, placeholder=True,
                   feature=feature(f'stapleton.barcode_{e}', 'linked_read_barcode', 'random')),
        sp=Segment(f'spacer C ({e})', 'C'),
        site=Segment(f'Oligo 2 contact C ({e})', 'C'),
        prime=Segment(f'Oligo 2 priming region ({e})', PRIME),
        tail=Segment(f'Oligo 1 3′ CGCC ({e})', 'CGCC'),
        o2=Segment(f'Oligo 2 ({e}; U = dU)', PRIMER2_SEQ),
        o2g=Segment(f'Oligo 2 3′ G ({e})', 'G'),
        fillg=Segment(f'copied spacer G ({e})', 'G'),
        fillA=Segment(f'non-templated 3′ A ({e})', 'A', inferred=True),
        bio=Segment(f'biotin-dC ({e})', 'C', inferred=True,
                    note='T4 DNA polymerase exchange with biotin-dCTP alone (inferred position)'),
    )


E = {e: _end(e) for e in ('adapter', 'a', 'b')}
GENOME = Segment('genomic insert', 'X' * 10, placeholder=True)
BROKEN = Segment('genomic DNA from the break to end b', 'X' * 10, placeholder=True)
G1 = Segment('genomic DNA beside end b', 'X' * 6, placeholder=True)
G2 = Segment('genomic DNA from the break', 'X' * 6, placeholder=True)
G3 = Segment('genomic DNA beside end a', 'X' * 6, placeholder=True)


def comp(*parts):
    return complement_segments(list(parts))


def oligo1_strand(e, *, tail=True, prime=True, cut=False):
    x = E[e]
    if cut:
        return [x['dT'], x['nnn'], x['r1'], x['bc'], x['sp'], x['bio']]
    return [x['dT'], x['nnn'], x['r1'], x['bc'], x['sp'], x['site'],
            *([x['prime']] if prime else []), *([x['tail']] if tail else [])]


def fill_strand(e, *, user=False):
    x = E[e]
    return [x['o2g'] if user else x['o2'], x['fillg'], *comp(x['bc']), *comp(x['r1']),
            *comp(x['nnn']), x['fillA']]


def duplex(top, bottom, pair, label, *, mod5=('', ''), unpaired=()):
    sc = Scene()
    sc.strand('top', top, label=label, mod5=mod5[0])
    sc.anneal('bottom', bottom, to='top', pair=pair, label=label, mod5=mod5[1], unpaired=unpaired)
    return sc


# ---------------------------------------------------------------------------
# Molecular states of the genomic two-tube route.
# ---------------------------------------------------------------------------
def dt_tailed():
    sc = duplex([GENOME, E['b']['dT']], [*comp(GENOME), E['a']['dT']],
                ("genomic insert'", GENOME.name), 'dT-tailed genomic fragment', mod5=('p', 'p'))
    sc.overhang('top', E['b']['dT'].name, polarity='3-prime', owner='substrate', text='3′ dT')
    sc.overhang('bottom', E['a']['dT'].name, polarity='3-prime', owner='substrate', text='3′ dT')
    return sc


def blunt_genomic():
    return blunt_duplex_scene(Construct([GENOME]), label='End-repaired genomic fragment')


def barcode_adapter(*, filled):
    x = E['adapter']
    sc = Scene()
    sc.strand('Oligo 1', oligo1_strand('adapter')[1:], label='Oligo 1', mod5='p')
    bottom = fill_strand('adapter') if filled else [x['o2']]
    sc.anneal('Oligo 2', bottom, to='Oligo 1', pair=(x['o2'].name, x['site'].name),
              label='Oligo 2 extended by Klenow exo−' if filled else 'Oligo 2 annealed')
    if filled:
        sc.overhang('Oligo 2', x['fillA'].name, polarity='3-prime', owner='adapter',
                    text='INFERRED non-templated 3′ A')
    return sc


def ligated_genomic(*, tails=True):
    top = [*fill_strand('a'), GENOME, *oligo1_strand('b', tail=tails)]
    bottom = [*fill_strand('b'), *comp(GENOME), *oligo1_strand('a', tail=tails)]
    sc = duplex(top, bottom, ("genomic insert'", GENOME.name),
                'Doubly adapter-ligated fragment' if tails else 'LongAmp product')
    if tails:
        for strand, e, f in (('top', 'a', 'b'), ('bottom', 'b', 'a')):
            sc.junction(strand, E[e]['fillA'].name, GENOME.name if strand == 'top' else "genomic insert'",
                        'ligation')
            sc.junction(strand, E[f]['dT'].name, E[f]['nnn'].name, 'ligation')
    return sc


def user_cut():
    top = [*fill_strand('a', user=True), GENOME, *oligo1_strand('b', tail=False)]
    bottom = [*fill_strand('b', user=True), *comp(GENOME), *oligo1_strand('a', tail=False)]
    sc = duplex(top, bottom, ("genomic insert'", GENOME.name), 'USER-cut product', mod5=('p', 'p'))
    for strand, e in (('top', 'b'), ('bottom', 'a')):
        sc.overhang(strand, E[e]['prime'].name, polarity='3-prime', owner='substrate',
                    text='single-stranded priming region')
    return sc


def broken_piece():
    b = E['b']
    top = [BROKEN, *oligo1_strand('b', tail=False)]
    bottom = fill_strand('b', user=True) + comp(BROKEN)
    sc = duplex(top, bottom, (BROKEN.name + "'", BROKEN.name), 'Fragment carrying end b',
                mod5=('', 'p'))
    sc.overhang('top', b['prime'].name, polarity='3-prime', owner='substrate',
                text='single-stranded priming region')
    sc.note('top', 'The fragmentase break end is drawn without its unassigned overhangs.')
    return sc


def biotin_broken(*, filled):
    top = [BROKEN, *oligo1_strand('b', cut=True)]
    bottom = fill_strand('b', user=True) + comp(BROKEN)
    sc = duplex(top, bottom, (BROKEN.name + "'", BROKEN.name),
                'Fragment with a blunt biotinylated barcode end', mod5=('p' if filled else '', 'p'))
    sc.mark('top', E['b']['bio'].name, 'biotin-dC (INFERRED position)')
    sc.note('top', 'Break end filled to a blunt, 5′-phosphorylated end (INFERRED).' if filled else
            'The break end is filled only after dGTP, dTTP and dATP are added.')
    return sc


def biotin_unbroken():
    top = [*fill_strand('a', user=True), GENOME, *oligo1_strand('b', cut=True)]
    bottom = [*fill_strand('b', user=True), *comp(GENOME), *oligo1_strand('a', cut=True)]
    sc = duplex(top, bottom, ("genomic insert'", GENOME.name),
                'Full-length copy with two blunt biotinylated ends', mod5=('p', 'p'))
    sc.mark('top', E['b']['bio'].name, 'biotin-dC (INFERRED)')
    sc.mark('bottom', E['a']['bio'].name, 'biotin-dC (INFERRED)')
    return sc


def broken_circle():
    return closed_circle('INFERRED — circle joining the break to barcode end b',
                         (BROKEN, *oligo1_strand('b', cut=True)),
                         closure_label='blunt barcode end b joined to the break end')


def unbroken_circle():
    return closed_circle('INFERRED — circle joining barcode end b to barcode end a',
                         (*fill_strand('a', user=True), GENOME, *oligo1_strand('b', cut=True)),
                         closure_label='barcode end b joined to barcode end a')


def main_fragment_parts():
    return [G1, *oligo1_strand('b', cut=True), G2]


def junction_fragment_parts():
    return [G1, *oligo1_strand('b', cut=True), *fill_strand('a', user=True), G3]


def sheared(parts, label, junction_right):
    sc = Scene.duplex(parts, label=label)
    sc.junction('top', E['b']['bio'].name, junction_right, 'circle junction')
    sc.mark('top', E['b']['bio'].name, 'biotin-dC')
    sc.note('top', 'Covaris end structures are unassigned until bead-bound end repair.')
    return sc


O3_CORE = OL3.sequence[:-1]


def o3(e):
    return (Segment(f'Oligo 3 ({e})', O3_CORE), Segment(f'Oligo 3 3′ T ({e})', 'T',
                                                        note='Source phosphorothioate before this T'))


def o4(e):
    return Segment(f'Oligo 4 ({e})', OL4.sequence)


def adapter34():
    c, t = o3('adapter')
    sc = Scene()
    sc.strand('Oligo 3', [c, t], label='Oligo 3')
    sc.anneal('Oligo 4', [o4('adapter')], to='Oligo 3', pair=(o4('adapter').name, c.name),
              shift=-(len(OL4.sequence) - len(O3_CORE)), mod5='p', label='Oligo 4')
    sc.overhang('Oligo 3', t.name, polarity='3-prime', owner='adapter', text='3′ T')
    return sc


def main_ligated():
    cl, tl = o3('left'); cr, tr = o3('right')
    a_top = Segment('dA tail (right)', 'A'); a_bot = Segment('dA tail (left)', 'A')
    body = main_fragment_parts()
    top = [cl, tl, *body, a_top, o4('right')]
    bottom = [cr, tr, *comp(*body), a_bot, o4('left')]
    sc = duplex(top, bottom, (G2.name + "'", G2.name), 'Fragment with Oligo 3/4 adapters at both ends')
    sc.junction('top', tl.name, G1.name, 'ligation')
    sc.junction('top', a_top.name, o4('right').name, 'ligation')
    return sc


def main_ligated_top():
    return Construct(list(main_ligated().strands['top'].segs), name='Oligo 3/4-ligated fragment')


def index_segment(which):
    return Segment(f'{which} sample index', 'N' * 6, 'idx', placeholder=True,
                   feature=feature(f'stapleton.{which}_index', 'sample_index', 'unknown',
                                   note='Oligo 5 and Oligo 9 carry different indexes.'))


def main_library():
    return Construct([
        Segment('P5', il.P5, 'p5'), Segment('Oligo 6 Read 1 arm', il.TRUSEQ_READ1[4:10]),
        E['b']['r1'], E['b']['bc'], E['b']['sp'], Segment('spacer C at the circle junction', 'C'),
        G2, Segment('dA', 'A'), Segment('Oligo 4 sequence', OL4.sequence),
        Segment('Oligo 5 arm', revcomp(il.TRUSEQ_SMALL_RNA_PCR_ARM[:12])),
        index_segment('main'), Segment('P7', il.P7_RC, 'p7')], name='Main library')


SAP_TOP_CUT = R1_SITE.index('GCTCTTC') + 7 + 1      # GCTCTTC(1/4)
GAT = R1_SITE[SAP_TOP_CUT:SAP_TOP_CUT + 3]
CT = R1_SITE[SAP_TOP_CUT + 3:]
AG = revcomp(CT)


def sapi_parts():
    a = E['a']
    return [Segment('SapI end, top', GAT), Segment('Read 1 remnant CT', CT), E['b']['bc'], E['b']['sp'],
            E['b']['bio'], a['o2g'], a['fillg'], *comp(a['bc']), Segment('Read 1 remnant AG', AG)]


def sapi_cut():
    parts = sapi_parts()
    gat_bottom = Segment('SapI end, bottom', GAT)
    sc = duplex(parts, [gat_bottom, *comp(*parts[1:])], ("Read 1 remnant CT'", 'Read 1 remnant CT'),
                'SapI-cut junction fragment', mod5=('p', 'p'))
    sc.overhang('top', parts[0].name, polarity='5-prime', owner='substrate', text='5′ GAT')
    sc.overhang('bottom', gat_bottom.name, polarity='5-prime', owner='substrate', text='5′ GAT')
    return sc


def o7(e):
    return Segment(f'Oligo 7 arm ({e})', OL7.sequence[:-8]), Segment(f'Oligo 7 core ({e})', OL7.sequence[-8:])


def o8(e):
    return (Segment(f'Oligo 8 ATC tip ({e})', OL8.sequence[:3], note='Phosphorothioate after the first base'),
            Segment(f'Oligo 8 core ({e})', OL8.sequence[3:11]), Segment(f'Oligo 8 arm ({e})', OL8.sequence[11:]))


def adapter78():
    arm, core = o7('adapter'); tip, core8, arm8 = o8('adapter')
    sc = Scene()
    sc.strand('Oligo 7', [arm, core], label='Oligo 7')
    sc.anneal('Oligo 8', [tip, core8, arm8], to='Oligo 7', pair=(core8.name, core.name),
              unpaired=(tip.name, arm8.name), mod5='p', label='Oligo 8')
    sc.overhang('Oligo 8', tip.name, polarity='5-prime', owner='adapter', text='5′ ATC')
    return sc


def pair_ligated():
    parts = sapi_parts()
    al, cl = o7('left'); ar, cr = o7('right')
    tl, kl, xl = o8('left'); tr, kr, xr = o8('right')
    top = [al, cl, *parts, tr, kr, xr]
    bottom = [ar, cr, Segment('SapI end, bottom', GAT), *comp(*parts[1:]), tl, kl, xl]
    sc = duplex(top, bottom, ("Read 1 remnant CT'", 'Read 1 remnant CT'),
                'Junction fragment with forked adapters', unpaired=(ar.name, xl.name))
    sc.junction('top', cl.name, parts[0].name, 'ligation')
    sc.junction('top', parts[-1].name, tr.name, 'ligation')
    return sc


def pair_ligated_top():
    return Construct(list(pair_ligated().strands['top'].segs), name='Forked-adapter junction fragment')


def pair_library():
    a = E['a']
    return Construct([
        Segment('P5', il.P5, 'p5'), Segment('Oligo 6 / Oligo 7 Read 1 arm', il.TRUSEQ_READ1[4:-5]),
        Segment('SapI end GAT', GAT), Segment('Read 1 remnant CT', CT), E['b']['bc'], E['b']['sp'],
        Segment('end b spacer C at the junction', 'C'), Segment('end a Oligo 2 G', 'G'), a['fillg'],
        *comp(a['bc']), Segment('Read 1 remnant AG', AG), Segment('Oligo 8 sequence', OL8.sequence),
        Segment('Oligo 9 arm', revcomp(il.TRUSEQ_READ2[:13])), index_segment('pairing'),
        Segment('P7', il.P7_RC, 'p7')], name='Barcode-pairing library')


MAIN_PRIMERS = (
    sp.TRUSEQ['R1'],
    sp.custom('Index 1 (i7)', 'Small RNA index-read contact (INFERRED)', SMALL_RNA_INDEX_PRIMER, SOURCE,
              'Reads the Oligo 5 index through the Oligo 4 arm. Not printed by the source.'),
    sp.custom('Read 2', 'Oligo 5 arm contact (read-supported 3′ end)', MAIN_READ2_PRIMER, SOURCE,
              'HCT 116 reads begin at the base after CCGAGAATTCCA; the physical primer is not printed.'),
)
PAIR_PRIMERS = sp.standard_primers(pair_library(), ('Read 1', 'Index 1 (i7)', 'Read 2'))
MAIN_LIMIT = (
    'The paper reports MiSeq, NextSeq or HiSeq runs with standard Illumina primer mixtures and does '
    'not give read lengths for the two-tube genomic libraries. Read 1 uses the TruSeq Read 1 site '
    'carried by Oligo 1 (standard primer, INFERRED). The Read 2 and index-read contacts are on the '
    'Oligo 4 arm that Oligo 5 copies; their 3′ ends are supported by the HCT 116 read check '
    '(Read 2 starts with the T opposite the dA tail in 98% of reads; reads through the index show '
    'Oligo 4, AACTCCAGTCAC and the index). The physical primers are not printed. '
    'The pairing library shares the run at 1–5% of molecules and is separated by its different index.')
PAIR_LIMIT = (
    'Standard TruSeq Read 1, index and Read 2 primers (INFERRED; the source prints Oligos 6–9). '
    'The pairing library is mixed with the main library at 1–5% of molecules and identified by its '
    'index read. Read lengths for the genomic two-tube runs are not reported.')


def protocol_graph():
    return genomic_graph()


def genomic_graph():
    g = ProtocolGraph(TITLE + ' — genomic DNA, two-tube barcode pairing', authority=SOURCE)
    scope = []

    def inp(key, label, kind=K.CATALYST, **kw):
        scope.append(key)
        return g.input(key, label, kind, **kw)

    def step(key, label, kind, inputs, outputs, **kw):
        scope.append(key)
        scope.extend(o.id for o in outputs)
        g.react(key, label, kind, inputs, outputs, **kw)
        return outputs

    def one(key, label, kind, x, reagents, state, outlabel, *, out_kind=K.MOLECULAR, **kw):
        y = g.product(key + '_product', outlabel, out_kind, state=state)
        step(key, label, kind, ((x, R.TEMPLATE), *reagents), (y,), **kw)
        return y

    def clean(key, xs, procedure, *, labels=None):
        xs = xs if isinstance(xs, tuple) else (xs,)
        sel = inp(key + '_selection', procedure, K.SELECTION)
        kept = tuple(g.product(f'{key}_kept{i or ""}', (labels or ('Retained DNA',) * len(xs))[i],
                               K.MOLECULAR, state=x.state) for i, x in enumerate(xs))
        waste = g.product(key + '_waste', 'Supernatant, washes and removed fractions', K.WASTE)
        step(key, 'Recover DNA: ' + procedure, S.CLEANUP,
             (*((x, R.TEMPLATE) for x in xs), (sel, R.SELECTION)), (*kept, waste))
        g.discard(waste, 'Physical separation only; no perfect recovery or specificity assumed.')
        return kept if len(kept) > 1 else kept[0]

    def both(key, label, kind, xs, reagents, states, labels, **kw):
        outs = tuple(g.product(f'{key}_{n}', lab, K.MOLECULAR, state=st)
                     for n, st, lab in zip(('broken', 'full'), states, labels))
        step(key, label, kind, (*((x, R.TEMPLATE) for x in xs), *reagents), outs, **kw)
        return outs

    # -- genomic front end -------------------------------------------------
    dna = inp('dna', 'Genomic DNA', K.MOLECULAR, primary=True,
              state=Scene.duplex([GENOME], label='Genomic DNA'))
    shear = inp('gtube', 'g-TUBE centrifugation to about 10 kb', K.CONDITION)
    x = one('input_shear', 'Fragment genomic DNA', S.FRAGMENTATION, dna, ((shear, R.CONDITION),),
            Scene.duplex([GENOME], label='Fragment of about 10 kb, ends unassigned'),
            'Genomic fragments')
    repair = inp('input_end_repair', 'NEBNext End Repair Module')
    x = one('input_repair', 'Blunt the fragment ends', S.END_REPAIR, x, ((repair, R.CATALYST),),
            blunt_genomic(), 'End-repaired fragments')
    x = clean('input_column', x, 'Zymo column')
    klenow = inp('dt_tail_klenow', 'Klenow exo−')
    pnk = inp('dt_tail_pnk', 'T4 polynucleotide kinase')
    dttp = inp('dt_tail_dttp', 'dTTP', K.MOLECULAR)
    dt_cond = inp('dt_tail_condition', 'NEB buffer 2, 37 °C for 1 h', K.CONDITION)
    x = one('dt_tail', 'INFERRED — add one 3′ dT and 5′ phosphates', S.TAILING, x,
            ((klenow, R.CATALYST), (pnk, R.CATALYST), (dttp, R.NUCLEOTIDES), (dt_cond, R.CONDITION)),
            dt_tailed(), 'dT-tailed 5′-phosphorylated fragments')
    ol1_view = OL1.as_scene()
    oligo1 = inp('oligo1', 'Oligo 1 barcode adapter strand (TruSeq-region variant)', K.OLIGO,
                 state=ol1_view)
    ol2_view, ol2_order = oligo_order(PRIMER2)
    oligo2 = inp('oligo2', 'Oligo 2 with three deoxyuridines', K.OLIGO, state=ol2_view,
                 chemical_state=ol2_order)
    anneal_cond = inp('barcode_anneal_conditions', 'NEB buffer 2; 95 °C for 10 min, slow cooling to 37 °C',
                      K.CONDITION)
    annealed = g.product('barcode_annealed', 'Oligo 2 annealed to Oligo 1', K.ADAPTER,
                         state=barcode_adapter(filled=False))
    step('anneal_barcode_adapter', 'Anneal Oligo 2 to the Oligo 1 priming region', S.HYBRIDIZATION,
         ((oligo1, R.TEMPLATE), (oligo2, R.STRUCTURAL), (anneal_cond, R.CONDITION)), (annealed,))
    klenow2 = inp('adapter_extension', 'Klenow exo−')
    dntps = inp('adapter_dntps', 'dNTPs, 0.3 mM each', K.MOLECULAR)
    made = g.product('assembled_adapter', 'Extended barcode adapter', K.ADAPTER,
                     state=barcode_adapter(filled=True))
    step('make_adapter', 'Extend Oligo 2 across the barcode to the adapter end', S.EXTENSION,
         ((annealed, R.TEMPLATE), (klenow2, R.CATALYST), (dntps, R.NUCLEOTIDES)), (made,))
    ligase = inp('barcode_ligation_ligase', 'NEB TA/Blunt ligase master mix')
    a_end = made.state.overhangs[0]
    t_top, t_bottom = x.state.overhangs
    lig_geom = AdapterLigationGeometry.known(
        'cohesive', made.state, x.state,
        statement='The 3′ A added by Klenow exo− to the extended Oligo 2 strand pairs with the 3′ dT '
                  'of the fragment; the phosphorylated Oligo 1 joins the dT and the fragment 5′ '
                  'phosphate joins the adapter A (INFERRED from the reported dT tailing).',
        contact_pairs=((a_end, t_top), (a_end, t_bottom)))
    ligated = g.product('barcode_ligation_product', 'Fragment with a barcode adapter at each end',
                        K.MOLECULAR, state=ligated_genomic())
    step('barcode_ligation', 'Ligate a barcode adapter to each end', S.LIGATION,
         ((x, R.TEMPLATE), (made, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,), geometry=lig_geom)
    x = clean('barcoded_recovery', ligated, 'Qiagen gel extraction with size selection if necessary')

    # -- quantification and bottleneck -------------------------------------
    sample = g.product('complexity_sample', 'Analytical sample of doubly ligated DNA', K.QC, state=x.state)
    kept = g.product('complexity_retained', 'Doubly ligated stock', K.MOLECULAR, state=x.state)
    step('reserve_complexity_sample', 'Reserve a sample for counting doubly ligated molecules', S.SPLIT,
         ((x, R.TEMPLATE),), (sample, kept), changes_molecule=False)
    assay = inp('complexity_assay', 'qPCR and/or dilution-series PCR', K.CONDITION)
    measured = g.product('complexity_result', 'Analysed sample', K.QC)
    estimate = g.product('complexity_estimate', 'Concentration of doubly ligated molecules', K.CONDITION)
    step('estimate_complexity', 'Count doubly ligated molecules', S.GENERIC,
         ((sample, R.TEMPLATE), (assay, R.CONDITION)), (measured, estimate), changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical sample.'))
    chosen = g.product('chosen', 'About 100,000 doubly ligated molecules', K.MOLECULAR, state=x.state)
    unused = g.product('untransferred', 'Untransferred ligation stock', K.MOLECULAR)
    step('molecule_bottleneck', 'Dilute and take about 100,000 molecules', S.SAMPLING,
         ((kept, R.TEMPLATE), (estimate, R.CONDITION)), (chosen, unused))
    g.mark_terminal(Terminal(unused.id, Disposition.UNRESOLVED, 'Remaining stock; fate not reported.'))

    # -- single-primer LongAmp PCR in eight tubes --------------------------
    aliquots = tuple(g.product(f'long_pcr_input_{i}', f'LongAmp tube {i + 1} input', K.MOLECULAR,
                               state=chosen.state) for i in range(8))
    step('long_pcr_split', 'Divide the molecules among eight PCR tubes', S.SPLIT,
         ((chosen, R.TEMPLATE),), aliquots)
    longamp = inp('long_pcr_polymerase', 'LongAmp Taq DNA polymerase')
    program = inp('long_pcr_program', '92 °C 2 min; 40 cycles of 92 °C 10 s, 55 °C 30 s, 65 °C 3 min/kb; '
                  '65 °C 10 min; Oligo 2 printed as 0.5 mM', K.CONDITION)
    lig_state = chosen.state
    contacts = tuple(PCRStrandContact(strand, oligo2.id, ol2_order, len(PRIMER2_SEQ),
                                      primer_deoxyuridines=PRIMER2.deoxy_u)
                     for strand in ('top', 'bottom'))
    geometry = StrandPCRGeometry(
        lig_state, contacts,
        'Oligo 2 pairs over its full length with the last spacer base and the priming region of '
        'Oligo 1 at both ends, so one primer species amplifies the fragment with both barcodes. '
        'Each product strand starts with an Oligo 2 copy carrying three deoxyuridines.',
        symmetric_species=True)
    products = []
    for i, material in enumerate(aliquots):
        key = 'long_pcr' if i == 0 else f'long_pcr_{i}'
        products.append(one(key, 'Amplify from Oligo 2 at both ends', S.PCR, material,
                            ((oligo2, R.STRUCTURAL), (longamp, R.CATALYST), (program, R.CONDITION)),
                            ligated_genomic(tails=False), 'LongAmp products', geometry=geometry))
    pooled = g.product('long_pcr_pool_product', 'Collected LongAmp products', K.MOLECULAR,
                       state=products[0].state)
    step('long_pcr_pool', 'Collect the eight PCR products', S.POOL,
         tuple((p, R.TEMPLATE) for p in products), (pooled,))
    x = clean('long_pcr_gel', pooled, 'Qiagen gel extraction')

    # -- USER, fragmentase and the staged biotin fill ----------------------
    user = inp('user', 'USER enzyme')
    user_cond = inp('user_condition', '45 µL, 37 °C for 30 min', K.CONDITION)
    cut = g.product('user_digest_product', 'Copies with single-stranded priming regions', K.MOLECULAR,
                    state=user_cut())
    released = g.product('user_released', 'Oligo 2 pieces between the excised deoxyuridines', K.WASTE)
    step('user_digest', 'Excise the deoxyuridines and release the Oligo 2 pieces', S.DIGESTION,
         ((x, R.TEMPLATE), (user, R.CATALYST), (user_cond, R.CONDITION)), (cut, released))
    g.discard(released, 'The 8- and 9-base pieces melt away and are removed by the later bead cleanup.')
    frag = inp('fragmentase', 'dsDNA Fragmentase')
    bsa = inp('fragmentase_bsa', 'Bovine serum albumin, 100 µg/mL', K.CONDITION)
    frag_cond = inp('fragmentase_condition', 'Fragmentase buffer; ice 5 min, then 37 °C for 15 min',
                    K.CONDITION)
    broken = g.product('random_break_broken', 'Fragment carrying barcode end b', K.MOLECULAR,
                       state=broken_piece())
    full = g.product('random_break_full', 'Copies left unbroken', K.MOLECULAR, state=cut.state)
    step('random_break', 'Break each copy about once', S.FRAGMENTATION,
         ((cut, R.TEMPLATE), (frag, R.CATALYST), (bsa, R.CONDITION), (frag_cond, R.CONDITION)),
         (broken, full))
    edta = inp('edta', '0.5 M EDTA', K.CONDITION)
    xs = both('stop_fragmentase', 'Stop the fragmentase', S.QUENCHING, (broken, full),
              ((edta, R.CONDITION),), (broken.state, full.state),
              ('Fragment carrying barcode end b', 'Unbroken copies'), changes_molecule=False)
    xs = clean('fragment_cleanup', xs, 'AMPure XP (0.8×)',
               labels=('Fragment carrying barcode end b', 'Unbroken copies'))
    ecoli = inp('ecoli_ligase', 'E. coli DNA ligase')
    nick_cond = inp('nick_repair_condition', 'NEB buffer 2, 20 °C for 20 min', K.CONDITION)
    xs = both('nick_repair', 'Seal nicks with E. coli DNA ligase', S.NICK_SEALING, xs,
              ((ecoli, R.CATALYST), (nick_cond, R.CONDITION)), (xs[0].state, xs[1].state),
              ('Fragment carrying barcode end b', 'Unbroken copies'),
              reason='No nick position is assigned in the drawn molecules.')
    t4 = inp('biotin_fill_polymerases', 'T4 DNA polymerase and Klenow fragment')
    bio = inp('biotin_dctp', 'Biotin-dCTP, 50 µM', K.MOLECULAR)
    bio_cond = inp('biotin_fill_condition', '20 °C for 10 min', K.CONDITION)
    xs = both('biotin_fill', 'INFERRED — trim the priming regions and add biotin-dC', S.END_REPAIR, xs,
              ((t4, R.CATALYST), (bio, R.NUCLEOTIDES), (bio_cond, R.CONDITION)),
              (biotin_broken(filled=False), biotin_unbroken()),
              ('Fragment with a biotinylated barcode end', 'Unbroken copies with two biotinylated ends'))
    rest = inp('remaining_dntps', 'dGTP, dTTP and dATP, 50 µM each', K.MOLECULAR)
    rest_cond = inp('complete_fill_condition', 'Further 15 min in the same mixture', K.CONDITION)
    xs = both('complete_fill', 'INFERRED — fill the break ends with all four nucleotides', S.END_REPAIR, xs,
              ((rest, R.NUCLEOTIDES), (t4, R.CATALYST), (rest_cond, R.CONDITION)),
              (biotin_broken(filled=True), xs[1].state),
              ('Blunt fragment with a biotinylated barcode end', 'Unbroken copies with two biotinylated ends'))
    xs = clean('fill_cleanup', xs, 'AMPure XP (1×)',
               labels=('Blunt fragment with a biotinylated barcode end', 'Unbroken biotinylated copies'))

    # -- circularization, T5, shearing and capture -------------------------
    circ_ligase = inp('circle_ligase', 'T4 DNA ligase, 3000 U')
    circ_cond = inp('circle_condition', '1 ng/µL DNA, room temperature for 16–48 h', K.CONDITION)
    closure = CircularizationGeometry.known(
        'double-strand intramolecular ligation',
        statement='Dilute T4 DNA ligase closes each blunt molecule on itself. A broken fragment joins '
                  'the break end to barcode end b; an unbroken copy joins barcode end b to barcode '
                  'end a (S1 and S3 Figs).')
    xs = both('circularize', 'Close each molecule into a circle', S.CIRCULARIZATION, xs,
              ((circ_ligase, R.CATALYST), (circ_cond, R.CONDITION)), (broken_circle(), unbroken_circle()),
              ('Circle with the break next to barcode end b', 'Circle joining the two barcode ends'),
              geometry=closure)
    t5 = inp('t5', 'T5 exonuclease')
    t5_cond = inp('t5_condition', '37 °C for 60 min', K.CONDITION)
    c_broken = g.product('t5_digest_broken', 'Circle with the break next to barcode end b', K.MOLECULAR,
                         state=xs[0].state)
    c_full = g.product('t5_digest_full', 'Circle joining the two barcode ends', K.MOLECULAR, state=xs[1].state)
    linear = g.product('t5_digest_linear', 'Digested linear DNA', K.WASTE)
    step('t5_digest', 'Digest DNA that did not circularize', S.DIGESTION,
         ((xs[0], R.TEMPLATE), (xs[1], R.TEMPLATE), (t5, R.CATALYST), (t5_cond, R.CONDITION)),
         (c_broken, c_full, linear))
    g.discard(linear, 'T5 exonuclease degrades linear molecules; no complete purity is asserted.')
    xs = clean('circle_column', (c_broken, c_full), 'Zymo column',
               labels=('Circle with the break next to barcode end b', 'Circle joining the two barcode ends'))
    covaris = inp('covaris', 'Covaris S2 to about 500 bp', K.CONDITION)
    xs = both('circle_shear', 'Shear the circles', S.FRAGMENTATION, xs, ((covaris, R.CONDITION),),
              (sheared(main_fragment_parts(), 'Sheared fragment across the circle junction', G2.name),
               sheared(junction_fragment_parts(), 'Sheared fragment across the barcode-barcode junction',
                       E['a']['o2g'].name)),
              ('Fragment with barcode end b next to the break', 'Fragment joining the two barcodes'))
    stock = inp('streptavidin_stock', 'Dynabeads M-280 Streptavidin', K.SELECTION)
    wash = inp('streptavidin_wash', 'Two washes and resuspension in 2× B&W buffer', K.CONDITION)
    beads = g.product('streptavidin_prepared', 'Washed streptavidin beads', K.SELECTION)
    bead_waste = g.product('streptavidin_wash_waste', 'Bead wash buffer', K.WASTE)
    step('streptavidin_prepare', 'Wash the streptavidin beads', S.GENERIC,
         ((stock, R.SELECTION), (wash, R.CONDITION)), (beads, bead_waste), changes_molecule=False)
    g.discard(bead_waste, 'Removed on the magnet.')
    bw = inp('capture_condition', '15 min at 20 °C; washes in 1× B&W buffer and buffer EB', K.CONDITION)
    bound = (g.product('bound_broken', 'Bead-bound fragment with barcode end b next to the break',
                       K.MOLECULAR, state=xs[0].state),
             g.product('bound_full', 'Bead-bound fragment joining the two barcodes', K.MOLECULAR,
                       state=xs[1].state))
    unbound = g.product('unbound', 'Fragments without biotin and washes', K.WASTE)
    step('capture', 'Capture biotinylated fragments on streptavidin beads', S.AFFINITY_CAPTURE,
         ((xs[0], R.TEMPLATE), (xs[1], R.TEMPLATE), (beads, R.SELECTION), (bw, R.CONDITION)),
         (*bound, unbound))
    g.discard(unbound, 'Fragments without a circle junction carry no biotin and are washed away.')
    main_b = g.product('main_beads', 'Bead-bound junction fragments in the main tube (85%)',
                       K.MOLECULAR, state=bound[0].state)
    pair_b = g.product('pair_beads_broken', 'Break-junction fragments moved to the pairing tube',
                       K.MOLECULAR, state=bound[0].state)
    step('pair_split', 'Move 15% of the beads to a separate pairing tube', S.SPLIT,
         ((bound[0], R.TEMPLATE),), (main_b, pair_b))
    main_f = g.product('main_beads_full', 'Barcode-barcode fragments left in the main tube',
                       K.MOLECULAR, state=bound[1].state)
    pair_f = g.product('pair_beads', 'Barcode-barcode fragments in the pairing tube (15%)',
                       K.MOLECULAR, state=bound[1].state)
    step('pair_split_full', 'The same 15% bead transfer for barcode-barcode fragments', S.SPLIT,
         ((bound[1], R.TEMPLATE),), (main_f, pair_f))
    g.mark_terminal(Terminal(main_f.id, Disposition.UNRESOLVED,
                             'S1 Note: with the same adapter at both ends, these fragments fold into a '
                             'hairpin during lcPCR and give no paired-barcode reads in the main library.'))
    g.mark_terminal(Terminal(pair_b.id, Disposition.UNRESOLVED,
                             'SapI cuts these fragments only beside barcode end b, so a forked adapter '
                             'is added at one end only and the Oligo 6/9 PCR cannot amplify them '
                             'exponentially.'))

    # -- main library -------------------------------------------------------
    er = inp('bead_repair_reagents', 'NEBNext End Repair Module')
    er_cond = inp('bead_repair_condition', '20 °C for 30 min', K.CONDITION)
    main = one('bead_repair', 'Blunt and phosphorylate the sheared ends', S.END_REPAIR, main_b,
               ((er, R.CATALYST), (er_cond, R.CONDITION)),
               blunt_duplex_scene(Construct(main_fragment_parts()), label='Bead-bound blunt fragment',
                                  five_prime_phosphates=(True, True)), 'Blunt bead-bound fragments')
    main = clean('bead_repair_wash', main, 'magnet; two B&W and two EB washes')
    at = inp('a_tail_reagents', 'Klenow exo−')
    datp = inp('a_tail_datp', 'dATP', K.MOLECULAR)
    at_cond = inp('a_tail_condition', 'NEB buffer 2, 37 °C for 30 min', K.CONDITION)
    tailed = dA_tailed_scene(repair_and_dA_tail(Construct(main_fragment_parts())),
                             label='dA-tailed bead-bound fragment')
    main = one('a_tail', 'Add one 3′ dA to each end', S.TAILING, main,
               ((at, R.CATALYST), (datp, R.NUCLEOTIDES), (at_cond, R.CONDITION)), tailed,
               'dA-tailed fragments')
    main = clean('a_tail_wash', main, 'magnet; two B&W and two EB washes')
    o3_in = inp('oligo3_stock', 'Oligo 3', K.OLIGO, state=OL3.as_scene())
    o4_in = inp('oligo4_stock', 'Oligo 4 (5′ phosphate)', K.OLIGO, state=OL4.as_scene())
    a34_cond = inp('adapter34_conditions', 'Equimolar 15 µM in T4 ligase buffer; 95 °C 2 min, cool over 30 min',
                   K.CONDITION)
    a34 = g.product('adapter34', 'Asymmetric Oligo 3/4 adapter', K.ADAPTER, state=adapter34())
    step('anneal_adapter34', 'Anneal Oligo 3 and Oligo 4', S.HYBRIDIZATION,
         ((o3_in, R.TEMPLATE), (o4_in, R.STRUCTURAL), (a34_cond, R.CONDITION)), (a34,))
    t_end = a34.state.overhangs[0]
    d_top, d_bottom = tailed.overhangs
    lig34 = AdapterLigationGeometry.known(
        'cohesive', a34.state, tailed,
        statement='The 3′ T of Oligo 3 pairs with each dA tail; Oligo 4 is joined to the dA and the '
                  'Oligo 3 T to the phosphorylated 5′ end.',
        contact_pairs=((t_end, d_top), (t_end, d_bottom)))
    lig34_enz = inp('main_ligation_ligase', 'NEB Blunt/TA ligase master mix')
    lig34_cond = inp('main_ligation_condition', 'Room temperature for 15 min', K.CONDITION)
    main = one('main_ligation', 'Ligate the Oligo 3/4 adapter to both ends', S.LIGATION, main,
               ((a34, R.STRUCTURAL), (lig34_enz, R.CATALYST), (lig34_cond, R.CONDITION)), main_ligated(),
               'Adapter-ligated bead-bound fragments', geometry=lig34)
    main = clean('main_ligation_wash', main, 'magnet; two B&W and two EB washes')
    o5_in = inp('oligo5', 'Oligo 5 index primer (Illumina Index primer)', K.OLIGO,
                state=Construct([Segment('P7', il.P7), index_segment('main'),
                                 Segment('Small RNA PCR arm', il.TRUSEQ_SMALL_RNA_PCR_ARM)], name='Oligo 5'))
    o6_view, o6_order = oligo_order(OL6)
    o6_in = inp('oligo6', 'Oligo 6 universal primer', K.OLIGO, state=o6_view, chemical_state=o6_order)
    phusion = inp('main_pcr_polymerase', 'Phusion DNA polymerase')
    pcr_cond = inp('main_pcr_program', 'Phusion HF buffer; 98 °C 30 s; 18 cycles of 98 °C 10 s, 60 °C 30 s, '
                   '72 °C 30 s; 72 °C 5 min', K.CONDITION)
    main_geom = PCRGeometry.exact(
        main_ligated_top(), PCRPrimer('Oligo 6', OL6_SEQ, anneal_nt=len(R1_SITE)),
        PCRPrimer('Oligo 5', OL5_SEQ, anneal_nt=len(OL4.sequence)),
        statement='Oligo 6 pairs with the internal Read 1 region of Oligo 1 and copies across barcode '
                  'b and the circle junction into the sequence from the break; Oligo 5 pairs with the '
                  'Oligo 4 arm (S2 Fig). Fragments lacking the internal region are not amplified '
                  'exponentially.')
    main = one('main_pcr', 'Copy from the internal Read 1 region to the Oligo 3/4 adapter', S.PCR, main,
               ((o6_in, R.STRUCTURAL), (o5_in, R.STRUCTURAL), (phusion, R.CATALYST), (pcr_cond, R.CONDITION)),
               Scene.duplex(list(main_library()), label='Main library'), 'Main library on and off the beads',
               geometry=main_geom)
    main = clean('main_release', main, 'retain the supernatant; discard the beads')
    main = clean('main_size', main, '0.7× AMPure XP or 500–900 bp agarose gel recovery')

    def allocate(key, stock, size_method):
        size = g.product(key + '_size_sample', 'Sizing sample', K.QC, state=stock.state)
        quant = g.product(key + '_quant_sample', 'qPCR sample', K.QC, state=stock.state)
        loading = g.product(key + '_loading', 'Contribution to the sequencing run', K.LIBRARY, state=stock.state)
        rest_ = g.product(key + '_stock', 'Untransferred library', K.LIBRARY, state=stock.state)
        step(key + '_allocate', 'Take samples for sizing, qPCR and sequencing', S.SPLIT,
             ((stock, R.TEMPLATE),), (size, quant, loading, rest_))
        for sample_, method, label in ((size, size_method, 'Fragment sizes'),
                                       (quant, 'qPCR of cluster-forming DNA', 'Cluster-forming DNA concentration')):
            instrument = inp(sample_.id + '_method', method, K.CONDITION)
            result = g.product(sample_.id + '_result', label, K.QC)
            step(sample_.id + '_assay', 'Measure: ' + label.lower(), S.GENERIC,
                 ((sample_, R.TEMPLATE), (instrument, R.CONDITION)), (result,), changes_molecule=False)
            g.mark_terminal(Terminal(result.id, Disposition.QC, 'Separate analytical sample.'))
        g.mark_terminal(Terminal(rest_.id, Disposition.UNRESOLVED, 'Untransferred library stock.'))
        return loading

    main_loading = allocate('main', main, 'Agilent Bioanalyzer')

    # -- barcode-pairing library -------------------------------------------
    sapi = inp('sapi', 'SapI')
    sapi_cond = inp('sapi_condition', 'CutSmart buffer, 20 µL, 37 °C for 1 h', K.CONDITION)
    pair = g.product('pair_sapi_product', 'SapI-cut junction fragment on the beads', K.MOLECULAR,
                     state=sapi_cut())
    outer = g.product('pair_sapi_released', 'Outer pieces released by SapI', K.WASTE)
    step('pair_sapi', 'Cut both Read 1 regions with SapI', S.DIGESTION,
         ((pair_f, R.TEMPLATE), (sapi, R.CATALYST), (sapi_cond, R.CONDITION)), (pair, outer))
    g.discard(outer, 'The pieces outside the two SapI sites carry no biotin and are washed away.')
    pair = clean('pair_sapi_wash', pair, 'magnet; three B&W and two EB washes')
    o7_in = inp('oligo7_stock', 'Oligo 7', K.OLIGO, state=OL7.as_scene())
    o8_in = inp('oligo8_stock', 'Oligo 8 (5′ phosphate)', K.OLIGO, state=OL8.as_scene())
    a78_cond = inp('adapter78_conditions', 'Equimolar 15 µM in T4 ligase buffer; 95 °C 2 min, cool over 30 min',
                   K.CONDITION)
    a78 = g.product('adapter78', 'Forked Oligo 7/8 adapter', K.ADAPTER, state=adapter78())
    step('anneal_adapter78', 'Anneal Oligo 7 and Oligo 8', S.HYBRIDIZATION,
         ((o7_in, R.TEMPLATE), (o8_in, R.STRUCTURAL), (a78_cond, R.CONDITION)), (a78,))
    tip = a78.state.overhangs[0]
    gat_top, gat_bottom = pair.state.overhangs
    lig78 = AdapterLigationGeometry.known(
        'cohesive', a78.state, pair.state,
        statement='The 5′ ATC of Oligo 8 pairs with each SapI GAT end; Oligo 7 then rebuilds the '
                  'TruSeq Read 1 region and Oligo 8 the Read 2 adapter sequence (S3 Fig, S1 Note).',
        contact_pairs=((tip, gat_top), (tip, gat_bottom)))
    lig78_enz = inp('pair_ligation_ligase', 'NEB Blunt/TA ligase master mix')
    lig78_cond = inp('pair_ligation_condition', '4 °C for 15 min, then 20 °C for 15 min', K.CONDITION)
    pair = one('pair_ligation', 'Ligate the forked adapter to both SapI ends', S.LIGATION, pair,
               ((a78, R.STRUCTURAL), (lig78_enz, R.CATALYST), (lig78_cond, R.CONDITION)), pair_ligated(),
               'Forked-adapter junction fragments', geometry=lig78)
    pair = clean('pair_ligation_wash', pair, 'magnet; two B&W and two EB washes')
    o9_in = inp('oligo9', 'Oligo 9 index primer with a different index from Oligo 5', K.OLIGO,
                state=Construct([Segment('P7', il.P7), index_segment('pairing'),
                                 Segment('TruSeq Read 2 arm', il.TRUSEQ_READ2)], name='Oligo 9'))
    phusion2 = inp('pair_pcr_polymerase', 'Phusion DNA polymerase')
    pcr2_cond = inp('pair_pcr_program', 'Phusion HF buffer; 98 °C 30 s; 18 cycles of 98 °C 10 s, 60 °C 30 s, '
                    '72 °C 30 s; 72 °C 5 min', K.CONDITION)
    pair_geom = PCRGeometry.exact(
        pair_ligated_top(), PCRPrimer('Oligo 6', OL6_SEQ, anneal_nt=len(il.TRUSEQ_READ1)),
        PCRPrimer('Oligo 9', OL9_SEQ, anneal_nt=len(AG + OL8.sequence)),
        statement='Oligo 9 pairs with the Oligo 8 sequence plus the AG left by SapI; Oligo 6 pairs '
                  'with the copy of Oligo 7 and the rebuilt GATCT. The amplicon carries both barcodes.')
    pair = one('pair_pcr', 'Add flow-cell ends to the paired barcodes', S.PCR, pair,
               ((o6_in, R.STRUCTURAL), (o9_in, R.STRUCTURAL), (phusion2, R.CATALYST), (pcr2_cond, R.CONDITION)),
               Scene.duplex(list(pair_library()), label='Barcode-pairing library'),
               'Pairing library on and off the beads', geometry=pair_geom)
    pair = clean('pair_release', pair, 'retain the supernatant; discard the beads')
    pair = clean('pair_size', pair, '1.8× AMPure XP')
    pair_loading = allocate('pair', pair, 'agarose gel and Agilent Bioanalyzer (about 170 bp)')

    g.sequence(main_loading, SequencingPlan(
        library=main_library(), primers=MAIN_PRIMERS,
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_uses={'Read 1': 'extract_then_include', 'Index 1 (i7)': 'demultiplex', 'Read 2': 'include'},
        limitation=MAIN_LIMIT))
    g.sequence(pair_loading, SequencingPlan(
        library=pair_library(), primers=PAIR_PRIMERS,
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_uses={'Read 1': 'extract', 'Index 1 (i7)': 'demultiplex', 'Read 2': 'extract'},
        limitation=PAIR_LIMIT))

    g.declare_reviewed_scope(scope, SOURCE)
    g.add_source_item(SourceItem('unassembled_source',
                                 'Remaining source/variant and exact polymer/read assembly',
                                 'USER cut, biotin fill, circle, ligation and read geometry'))
    g.cover_source_item(SourceCoverage(
        'unassembled_source', 'modelled', 'main_loading',
        'Rebuilt 2026-12-23 from the published Methods, S13 Table, S1 Note and S1–S3 Figs. The USER-cut '
        'Oligo 2 ends, the staged biotin-dCTP treatment, both circle junctions, the bead-bound end repair, '
        'dA tailing, Oligo 3/4 ligation and Oligo 5/6 PCR, and the SapI, Oligo 7/8 and Oligo 6/9 pairing '
        'route are derived from the printed oligos. The S3 Fig SapI product (GATCT–barcode–CC–GG–barcode–AG) '
        'and the S1 Fig read agree with the derived junctions. Sequencing-primer contacts are standard or '
        'read-supported and marked INFERRED. The mRNA front end and the single-tube variant are shown '
        'separately on the page.'))
    return g


# ---------------------------------------------------------------------------
# HCT 116 mRNA front end (separate graph, stored at the LongAmp product).
# ---------------------------------------------------------------------------
def mrna_graph():
    g = ProtocolGraph(TITLE + ' — HCT 116 mRNA front end', authority=RNA_SOURCE,
                      required_output=Disposition.STORED)
    scope = []

    def inp(key, label, kind=K.CATALYST, **kw):
        scope.append(key)
        return g.input(key, label, kind, **kw)

    starting = Scene()
    starting.strand('mRNA', (role('Human transcript'), Segment('Poly(A) tail', 'AAAAAA', placeholder=True)),
                    label='Polyadenylated mRNA')
    rna = inp('rna', 'HCT 116 mRNA', K.MOLECULAR, primary=True, state=starting)
    rt_view = RT12.as_scene()
    rt = inp('rt12', 'Oligo 12 barcoded oligo-dT primer', K.OLIGO, state=rt_view)
    tso = inp('tso13', 'Oligo 13 template-switching oligo', K.OLIGO, state=TSO13.as_scene())
    enzyme = inp('rt_reagents', 'SuperScript II as in the cited full-length RT procedure')
    o12 = rt_view.strands['oligo'].segs
    first = Scene()
    first.strand('first cDNA', [*o12, role('Antisense copy of the transcript')],
                 label='INFERRED — first-strand cDNA primed by Oligo 12')
    first_copy = g.product('rna_first_copy', 'Oligo 12-primed first-strand cDNA', K.MOLECULAR,
                           state=first, inferred=True)
    carried_tso = g.product('rna_carried_tso', 'Oligo 13 in the same reaction', K.OLIGO, state=tso.state)
    carried_rt = g.product('rna_carried_rt', 'Reverse transcriptase in the same reaction', K.CATALYST)
    g.react('rna_prime_and_copy', 'INFERRED — prime on the poly(A) tail and copy the transcript',
            S.REVERSE_TRANSCRIPTION, ((rna, R.TEMPLATE), (rt, R.STRUCTURAL), (tso, R.STRUCTURAL),
                                      (enzyme, R.CATALYST)), (first_copy, carried_tso, carried_rt))
    scope += ['rna_prime_and_copy', 'rna_first_copy', 'rna_carried_tso', 'rna_carried_rt']
    tso_end = [Segment('copied rGrG+G', 'CCC'), Segment('TSO T copy', 'A'),
               Segment('Read 1 region (TSO end)', R1_SITE),
               Segment('barcode (TSO end)', 'N' * 16, placeholder=True,
                       feature=feature('stapleton.tso_barcode', 'linked_read_barcode', 'random')),
               Segment('spacer A (TSO end)', 'A'), Segment('Oligo 2 contact C (TSO end)', 'C'),
               Segment('Oligo 2 priming region (TSO end)', PRIME), Segment('TSO 5′ GCGG copy', 'CCGC')]
    switched = Scene()
    switched.strand('selected barcoded cDNA', [*o12, role('Antisense copy of the transcript'), *tso_end],
                    label='INFERRED — first strand extended across Oligo 13')
    cdna = g.product('rna_front_product', 'First strand carrying both barcodes', K.MOLECULAR,
                     state=switched, inferred=True)
    g.react('rna_front', 'INFERRED — copy Oligo 13 at the cDNA 3′ end', S.TEMPLATE_SWITCHING,
            ((first_copy, R.TEMPLATE), (carried_tso, R.STRUCTURAL), (carried_rt, R.CATALYST)), (cdna,),
            reason='The copied Oligo 13 equals the Oligo 1 TruSeq-region adapter with an AC spacer.')
    scope += ['rna_front', 'rna_front_product']
    ol2_view, ol2_order = oligo_order(PRIMER2)
    ol2 = inp('oligo2', 'Oligo 2 with three deoxyuridines', K.OLIGO, state=ol2_view, chemical_state=ol2_order)
    longamp = inp('long_pcr_polymerase', 'LongAmp Taq DNA polymerase')
    program = inp('long_pcr_program', 'As for genomic DNA: 40 cycles in eight tubes', K.CONDITION)
    geometry = StrandPCRGeometry(
        switched, (PCRStrandContact('selected barcoded cDNA', ol2.id, ol2_order, len(PRIMER2_SEQ),
                                    primer_deoxyuridines=PRIMER2.deoxy_u),),
        'Oligo 2 pairs with the copied Oligo 13 end; its copy then carries the first 29 bases of Oligo 12, '
        'where Oligo 2 primes the reciprocal strand.', symmetric_species=True)
    founder, = geometry.bindings()
    product = Scene()
    product.strand('Oligo 2-primed copy', founder.product().segments,
                   label='INFERRED — copy carrying both barcodes from an Oligo 2 5′ end')
    amplified = g.product('long_pcr_product', 'LongAmp products of the barcoded cDNA', K.MOLECULAR,
                          state=product, inferred=True)
    g.react('long_pcr', 'INFERRED — amplify the cDNA from Oligo 2 at both ends', S.PCR,
            ((cdna, R.TEMPLATE), (ol2, R.STRUCTURAL), (longamp, R.CATALYST), (program, R.CONDITION)),
            (amplified,), geometry=geometry)
    scope += ['long_pcr', 'long_pcr_product']
    g.mark_terminal(Terminal(amplified.id, Disposition.STORED,
                             'Continues through the same steps as the genomic route from library '
                             'quantification onward (published mRNA Methods).'))
    g.declare_reviewed_scope(scope, RNA_SOURCE)
    g.add_source_item(SourceItem('rna_front', 'Modified full-length RT front end', 'Oligos 12 and 13'))
    g.cover_source_item(SourceCoverage('rna_front', 'modelled', 'long_pcr_product',
                                       'Oligo 12 and 13 replace the Smart-seq2 primers (published mRNA Methods, S12 Fig).'))
    return g


# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------
def _rows(state):
    return state.rows() if hasattr(state, 'rows') and not isinstance(state, Construct) \
        else duplex_rows(state, label=state.name)


def retained_route(g, start, start_label, steps):
    workflow = Workflow(MolecularState(start_label, tuple(_rows(g.materials[start].state))),
                        track_graph=False)
    for key, title, caption in steps:
        workflow.react(title, _rows(g.materials[key].state), name=title, note=caption)
    return workflow_panel(workflow)


MAIN_ROUTE = (
    ('barcode_ligation_product', 'Attach a barcode adapter at each end',
     'The extended Oligo 1/2 adapter carries a 16-base random barcode; its 3′ A pairs with the dT tail. '
     'The two ends get different barcodes.'),
    ('long_pcr_product', 'Amplify the fragment from Oligo 2',
     'One primer copies the whole fragment with both barcodes. Each new strand starts with three deoxyuridines.'),
    ('user_digest_product', 'Cut out the Oligo 2 copies',
     'USER excises the deoxyuridines, leaving a 5′-phosphorylated G and a single-stranded priming region.'),
    ('random_break_broken', 'Break the copy',
     'Fragmentase breaks most copies about once. This piece keeps barcode end b.'),
    ('biotin_fill_broken', 'INFERRED — Trim the priming region and add biotin',
     'With biotin-dCTP alone, T4 DNA polymerase removes the single-stranded region and exchanges the '
     'terminal C. The barcode end becomes blunt.'),
    ('circularize_broken', 'INFERRED — Join the break to the barcode end',
     'Dilute ligation closes the fragment, placing sequence from the break next to barcode b.'),
    ('circle_shear_broken', 'Shear the circle',
     'Fragments spanning the junction carry the biotin and are captured on streptavidin beads.'),
    ('a_tail_product', 'Repair and dA-tail the bead-bound ends', ''),
    ('main_ligation_product', 'Attach the asymmetric adapter',
     'Oligo 3 and Oligo 4 are ligated at both ends.'),
    ('main_pcr_product', 'Copy from the Read 1 region inside the fragment',
     'Oligo 6 primes on the Oligo 1 Read 1 region and Oligo 5 on the Oligo 4 arm.'),
)
PAIR_ROUTE = (
    ('random_break_full', 'A copy left unbroken',
     'Some copies escape fragmentation. They keep both barcode ends and are carried through the same tube.'),
    ('biotin_fill_full', 'INFERRED — Blunt and biotinylate both barcode ends', ''),
    ('circularize_full', 'INFERRED — Join barcode end b to barcode end a',
     'The circle brings the two barcodes of one original fragment together. In the separate tube, '
     'SapI cuts the Read 1 region on both sides of that junction.'),
    ('circle_shear_full', 'Shear the circle', 'The barcode-barcode fragment is captured on the beads.'),
    ('pair_sapi_product', 'Cut both Read 1 regions with SapI',
     'SapI leaves a 5′ GAT on each side of the paired barcodes.'),
    ('pair_ligation_product', 'Attach forked adapters',
     'Oligo 7 restores the TruSeq Read 1 region and Oligo 8 the Read 2 adapter sequence.'),
    ('pair_pcr_product', 'Amplify the paired barcodes',
     'Oligo 6 and Oligo 9 add the flow-cell ends and a different sample index.'),
)


def single_tube_panel():
    sc = Scene()
    a = Segment('Read 1 region (TruSeq-variant end)', R1_SITE)
    b1 = Segment('barcode (TruSeq-variant end)', 'N' * 16, placeholder=True)
    s1 = Segment('spacer AC', 'AC')
    s2 = Segment('Oligo 2 3′ G and copied G', 'GG')
    b2 = Segment('barcode (small-RNA-variant end)', 'N' * 16, placeholder=True)
    r = Segment('small-RNA region (small-RNA-variant end)', revcomp(il.TRUSEQ_SMALL_RNA_RA5))
    sc.strand('junction', [a, b1, s1, s2, b2, r], label='INFERRED — circle junction joining unlike ends')
    sc.anneal('Oligo 10', [Segment('Oligo 10 P5 tail', il.P5), Segment('Oligo 10 contact', il.TRUSEQ_SMALL_RNA_RA5[:21])],
              to='junction', pair=('Oligo 10 contact', r.name), shift=len(r.top) - 21,
              unpaired=('Oligo 10 P5 tail',), label='Oligo 10')
    return sc


def render_page():
    g = protocol_graph().require_publishable()
    rna = mrna_graph()
    return assemble_page(g, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>Each genomic fragment gets a random 16-base barcode at both ends. Copies are broken, '
        'circularized and sheared so that sequence from far inside the fragment ends up next to a '
        'barcode. Reads that share a barcode are assembled into a synthetic long read. A separate '
        'pairing library links the two barcodes of each original fragment. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1371/journal.pone.0147229">Stapleton et al., PLOS ONE (2016)</a> · '
        '<a href="01_stapleton.html">Research notes</a></p>',
        info('The drawing follows genomic DNA through the two-tube barcode-pairing protocol with the '
             'S13 Oligo 1 variant shown in S1 and S3 Figs (CC spacer). Every oligo is printed in S13 Table. '
             'Ends marked INFERRED come from enzyme behaviour: the Klenow exo− 3′ A on the adapter, the '
             'biotin-dC position after T4 DNA polymerase treatment and the filled break ends. '
             'The Read 2 and index-read primers are not printed; their 3′ ends are supported by reads '
             'from the HCT 116 deposit.'),
        AnnotationSlot.INTRO,
        info('Published discrepancies: the Methods print the LongAmp Oligo 2 concentration as 0.5 mM, '
             'about a thousand times the usual primer concentration; the model uses no concentration and '
             'keeps the printed value. For the single-tube variant, the Methods cite S15 Fig, whose caption '
             'and file show plasmid data; the S16 Fig caption describes the one-tube adapter, but the '
             'deposited S16 file shows env count plots (details in the single-tube section below).'),
        '<h2>Main library: from genomic DNA to barcode-linked fragments</h2>',
        retained_route(g, 'dt_tail_product', 'INFERRED — dT-tailed genomic fragment', MAIN_ROUTE),
        '<h2>Barcode-pairing library from the 15% bead fraction</h2>',
        retained_route(g, 'user_digest_product', 'USER-cut full-length copy', PAIR_ROUTE),
        '<details><summary>Barcode adapter assembly</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'assembled_adapter'), reference=True),
        '</details>',
        '<details><summary>Full main-library preparation with cleanups and inputs</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'main_loading')),
        '</details>',
        '<details><summary>Full pairing-library preparation from the bead split</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'pair_loading', stop_steps={'pair_split_full'})),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both libraries share one run. The index read separates them: Oligo 5 and Oligo 9 carry '
        'different indexes.</p>',
        '<h3>Main library</h3>',
        SequencingReadout('main_loading', caption='Main library: Read 1 reads barcode b, the CC spacer and '
                          'sequence from the break; Read 2 reads from the other adapter (INFERRED primer '
                          'contacts)').render_library(g),
        info('Observation, not used to draw the junction: in HCT 116 main-library reads (SRR1929996), '
             'bases 17–21 of Read 1 read ACAGG in 69% of reads, followed most often by AACTATTCC or '
             'AATAGTTCC. The HCT 116 TSO end has an AC spacer. The remaining bases match the Oligo 2 '
             'priming region, so many molecules keep part of it at the circle junction. The derived '
             'USER and T4 DNA polymerase end, and the S1 Fig read, place the junction directly after '
             'the spacer. The physical origin of the retained bases is unresolved.'),
        '<h3>Barcode-pairing library</h3>',
        SequencingReadout('pair_loading', caption='Pairing library: Read 1 reads barcode b and the CC–GG '
                          'junction into barcode a; Read 2 reads barcode a').render_library(g),
        info('Observation: HCT 116 pairing reads (SRR1930246) run from the first barcode through '
             'ACAGG–CCTGT into a second barcode and then the TruSeq Read 2 adapter sequence, with '
             'index TAGCTT. That junction joins two copied Oligo 13 ends, so it also keeps priming-region '
             'bases. Read 2 starts with a barcode followed by ACAG.'),
        '</section>',
        '<details><summary>Human mRNA front end (HCT 116 and C3A)</summary>',
        '<p>The mRNA preparation replaces the Smart-seq2 oligo-dT and template-switching oligos with '
        'Oligos 12 and 13 and then follows the genomic route from library quantification. The copied '
        'Oligo 13 end has the same Read 1 region, barcode and Oligo 2 site as the Oligo 1 TruSeq-region '
        'adapter, with an AC spacer. The Oligo 12 end carries the small-RNA region and lacks the Read 1 '
        'region and the SapI site, so only the Oligo 13 barcode is read in the main library.</p>',
        workflow_panel(workflow_from_protocol_graph(rna, 'long_pcr_product'), reference=True),
        '</details>',
        '<details><summary>Single-tube variant (E. coli MG1655)</summary>',
        '<p>A mixture of the TruSeq-region and small-RNA-region Oligo 1 variants is ligated, there is no '
        'bead split and Oligo 10 is added to the Oligo 5/6 PCR. A circle joining unlike ends places '
        'the small-RNA region after the paired barcodes, where Oligo 10 primes. Circles with the same '
        'region at both ends fold into a hairpin and are not amplified (S1 Note).</p>',
        workflow_panel(Workflow(MolecularState('INFERRED — Oligo 10 contact on a paired-barcode junction',
                                               tuple(single_tube_panel().rows())), track_graph=False),
                       reference=True),
        info('Published discrepancies: the Methods cite S15 Fig for the single-tube protocol, but the '
             'published S15 Fig caption describes a plasmid barcode scatter plot and S16 Fig is captioned '
             'as the one-tube adapter detail. The deposited S16 Fig file (pone.0147229.s016.pdf) shows '
             'env barcode count scatter plots instead. The preprint Figure S15 shows the one-tube '
             'junction as AC–GG between the two barcodes, which the derived junction reproduces. '
             'Its read layout is not modelled further here.'),
        '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Every authoritative source item is accounted for', g.publication_problems(), [])
    c('Publishable page carries the graph-complete marker', 'data-protocol-complete="true"' in render_page(), True)
    c('Single-primer LongAmp PCR has one primer input',
      len([x for x in g.steps['long_pcr'].inputs if x.role == R.STRUCTURAL]), 1)
    c('LongAmp pool receives eight independently produced PCR products',
      len({g.producer_of(p.material).id for p in g.steps['long_pcr_pool'].inputs}), 8)
    c('USER precedes fragmentation', g.steps['random_break'].inputs[0].material, 'user_digest_product')
    c('Other dNTPs follow the biotin-dCTP-only step', g.steps['complete_fill'].inputs[0].material,
      'biotin_fill_broken')
    c('Pairing aliquot is taken before main end repair', g.steps['bead_repair'].inputs[0].material, 'main_beads')
    c('S3 Fig SapI product: GATCT, barcode, CC, GG, barcode, AG',
      ''.join(s.top for s in sapi_parts()).upper(), GAT + CT + 'N' * 16 + 'CC' + 'GG' + 'N' * 16 + AG)
    c('S3 Fig printed SapI product start and end', (GAT + CT, AG), ('GATCT', 'AG'))
    c('Main Read 1 begins with barcode b', sp.locate(main_library(), MAIN_PRIMERS[0]).reads_from, 'barcode b')
    c('Main Read 2 begins at the dA-tail T', sp.locate(main_library(), MAIN_PRIMERS[2]).reads[:1], 'T')
    c('Pairing Read 1 begins with barcode b', sp.locate(pair_library(), PAIR_PRIMERS[0]).reads_from, 'barcode b')
    c('Pairing library is about 170 bp', 150 <= len(pair_library().top()) <= 180, True)
    c('Copied Oligo 13 end equals the Oligo 1 AC-spacer adapter',
      revcomp(TSO13_SEQ)[4:], OL1_AC_SEQ[3:])
    c('Oligo 12 begins with the Oligo 2 sequence', RT12_SEQ[:len(O2_DNA)], O2_DNA)
    tso_state = mrna_graph().materials['tso13'].state.source_physical_oligo
    c('Oligo 13 retains two RNA and one LNA residues', (len(tso_state.ribo), len(tso_state.lna)), (2, 1))
    c('mRNA front-end graph is complete', mrna_graph().publication_problems(), [])
    p = sources_root() / HERE.parent.name / TABLE
    if p.exists():
        source = ''.join(p.read_text().split()).upper()
        for o in (PRIMER2, OL1, OL1_ALT, OL1_AC, OL3, OL4, OL6, OL7, OL8, OL10, RT12, TSO13):
            c('Published S13 physical oligo ' + o.name, o.source_notation.upper() in source, True)
        for name, seq in (('Oligo5', OL5_SEQ), ('Oligo9', OL9_SEQ)):
            c('Published S13 index primer ' + name,
              seq.replace('N' * 6, '(INDEX)')[:-1] + '*' + seq[-1] in source or
              seq.replace('N' * 6, '(INDEX)') in source, True)
    else:
        c.skip('S13 transcriptions', 'External original unavailable')
    c.report()
