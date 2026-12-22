"""Paired-Damage-seq: published Methods and Supplementary Table 1, HeLa joint preparation.

One explicit R01 tube plus a source-qualified parallel remainder; both final libraries.
The library molecules are assembled from the printed oligos: R01 tagmentation or RT,
splinted R02 and R03 ligation, TdT tailing and Anchor extension, preamplification,
the DNA FokI/P5 route and the RNA Tn5-N5 route, then P5XX/N5XX and P7XX indexing.
"""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
from nextera import ME,ME_RC,S5
from illumina import TRUSEQ_READ1,TRUSEQ_READ2,P5,P7,P7_RC
import seqprimers as sp
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                            InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
                            StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer,PCRStrandContact,PrimerExtension,StrandPCRGeometry
from protocol_model import role
TITLE='Paired-Damage-seq — joint DNA damage and transcriptome libraries'
AUTHORITY=('Published Nature Methods article (version of record PDF), Methods; associated author '
           'manuscript PMC12182908; published Supplementary Table 1 (MOESM3 workbook, sheets 1–6).')
NOTES='01_paired-damage-seq.html'
PREFIX='AGGCCAGAGCATTCG'
R01_CODES=('CATC','ATGA','AGCT','ACAG','GAAT','TACG','TTAC','GTTG','CCGT','CGAA','TCTA','GGGC')
NOTI='GCGGCCGC';SBFI='CCTGCAGG'
DNA1=PREFIX+'A'+R01_CODES[0]+NOTI+ME
RT_T=PREFIX+'T'+R01_CODES[0]+SBFI+'T'*16+'VN'
RT_N=PREFIX+'T'+R01_CODES[0]+SBFI+'N'*6
TSO='AAGCAGTGGTATCAACGCAGAGTGAATrGrG+G'
LINK2='CGAATGCTCTGGCCTCTCAAGCACGTGGAT'
BLOCK2=revcomp(LINK2)
LINK3='GGTCTGAGTTCGCACCGAAACATCGGCCAC'
QUENCH3=revcomp(LINK3)
PA_F='CAGACGTGTGCTCTTCCGATCT';PA_R='AAGCAGTGGTATCAACGCAGAGT'
FOKI_HANDLE='GAAGGATGT'
ANCHOR=PA_R+FOKI_HANDLE+'G'*9+'*H'
R02_OUT='GTGCGAACTCAGACC'   # R02 5' arm: Linker-R03 contact
R02_IN='ATCCACGTGCTTGAG'    # R02 3' arm: Linker-R02 contact
R03_IN='GTGGCCGATGTTTCG'    # R03 3' arm: Linker-R03 contact
R02='/5Phos/'+R02_OUT+'AAACAAAC'+R02_IN
R03=PA_F+'N'*10+'AAACAAAC'+R03_IN
ADAPTER_A=S5+ME
P5_TOP=TRUSEQ_READ1;P5_BOTTOM='NNDC'+revcomp(TRUSEQ_READ1[1:])
P5H_TOP=TRUSEQ_READ1+'H';P5H_BOTTOM='NNDCD'+revcomp(TRUSEQ_READ1[1:])
P5_INDEX=P5+'NNNNNNNN'+TRUSEQ_READ1[:-1]+'*'+TRUSEQ_READ1[-1]
N5_INDEX=P5+'NNNNNNNN'+S5
P7_ARM='GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'
P7_INDEX=P7+'NNNNNN'+P7_ARM
if LINK2!=revcomp(PREFIX)+revcomp(R02_IN) or LINK3!=revcomp(R02_OUT)+revcomp(R03_IN):
    raise ValueError('Printed linkers must splint the printed barcode-oligo arms')
if P7_ARM!=TRUSEQ_READ2[:-1] or not TRUSEQ_READ2.endswith(PA_F):
    raise ValueError('P7XX must carry the Read 2 primer site that extends the PA-F handle')
HELA_DEPOSITS = {
    'dna': (('SRR29214116', 100), ('SRR31361633', 150)),
    'rna': (('SRR29214100', 100), ('SRR31361617', 150)),
}
TABLE1='Published Supplementary Table 1 (MOESM3)'
BC1=feature('pds_bc1','cell_barcode','whitelist',group='pds_cell_barcode',part='round1',
            whitelist=TABLE1+', sheet 2, 12 R01 codes')
BC2=feature('pds_bc2','cell_barcode','whitelist',group='pds_cell_barcode',part='round2',
            whitelist=TABLE1+', sheets 3–4, 192 R02 members')
BC3=feature('pds_bc3','cell_barcode','whitelist',group='pds_cell_barcode',part='round3',
            whitelist=TABLE1+', sheets 5–6, 192 R03 members')
I5=feature('pds_i5','sample_index','unknown')
I7=feature('pds_i7','sample_index','unknown')
PUBLISHED_READ2_WINDOWS=((10,13),(47,50),(84,87))   # BC3, BC2, BC1 first bases
R03_PHASE=(0,3)                                       # printed 0–3 N block after BC3


# --------------------------------------------------------------- molecular parts
def r01_parts(modality):
    """Printed R01 oligo body as carried on the barcoded strand (DNA adapter or RT primer)."""
    dna = modality == 'DNA'
    parts = [Segment('R01 common arm', PREFIX), Segment('modality base', 'A' if dna else 'T'),
             Segment('BC1', 'NNNN', 'cbc', placeholder=True, feature=BC1),
             Segment('NotI site', NOTI) if dna else Segment('SbfI site', SBFI)]
    if dna:
        parts.append(Segment('mosaic end', ME, 'me'))
    else:
        parts += [Segment('oligo(dT)16', 'T' * 16),
                  Segment('VN anchor', 'VN', placeholder=True, bottom='BN', length_bp=2)]
    return parts


def r02_parts():
    return [Segment('R02 outgoing arm', R02_OUT),
            Segment('BC2', 'N' * 8, 'cbc', placeholder=True, feature=BC2),
            Segment('R02 ligating arm', R02_IN)]


def r03_parts():
    return [Segment('PA-F handle', PA_F, 'r2'),
            Segment('R03 random window', 'N' * 10, placeholder=True, length_bp=10,
                    note='Ten random bases; the source does not say that this window is the UMI'),
            Segment('BC3', 'N' * 8, 'cbc', placeholder=True, feature=BC3),
            Segment('R03 ligating arm', R03_IN)]


def insert_parts(modality, *, tail=False):
    if modality == 'DNA':
        parts = [Segment('genomic DNA', 'X' * 20, placeholder=True),
                 Segment('genomic 3′ end', 'NN', placeholder=True, length_bp=2),
                 Segment('base opposite anchor H', 'N', placeholder=True, length_bp=1)]
    else:
        parts = [Segment('transcript cDNA', 'X' * 20, placeholder=True),
                 Segment('non-templated C', 'CCC', inferred=True),
                 Segment('TSO 3′ complement', revcomp('GAAT'), inferred=True),
                 Segment('PA-R site complement', revcomp(PA_R), inferred=True)]
    if tail:
        parts.append(Segment('poly(C) tail', 'C' * 9, note='Variable TdT tail length; nine are drawn'))
    return parts


def barcoded(modality, rounds, *, tail=False):
    """The R01-bearing strand after `rounds` barcoding rounds, 5'→3'."""
    head = (r03_parts() if rounds >= 3 else []) + (r02_parts() if rounds >= 2 else [])
    return head + r01_parts(modality) + insert_parts(modality, tail=tail)


COPY_NAMES = {'oligo(dT)16': 'poly(A) copy', 'VN anchor': 'VN complement',
              'transcript cDNA': 'transcript', 'PA-F handle': 'PA-F site',
              'R01 common arm': 'R01 arm', 'non-templated C': 'TSO rGrG+G copy',
              'TSO 3′ complement': 'TSO GAAT', 'PA-R site complement': 'PA-R handle'}


def copy_of(parts):
    """The complementary strand, 5'→3', with placeholders written in capitals."""
    out = []
    for part in complement_segments(parts, suffix=''):
        if part.placeholder and not part.is_role_token():
            part = replace(part, top=part.top.upper())
        out.append(replace(part, name=COPY_NAMES.get(part.name, part.name)))
    return out


ANCHOR_PARTS = [Segment('PA-R handle', PA_R), Segment('FokI site handle', FOKI_HANDLE),
                Segment('anchor poly(G)', 'G' * 8), Segment('anchor terminal G', 'G'),
                Segment('anchor H', 'H', placeholder=True, bottom='D', length_bp=1,
                        note='Source prints * before the terminal H')]
if ''.join(p.top for p in ANCHOR_PARTS[:-1]) + '*H' != ANCHOR:
    raise ValueError('Anchor parts must reproduce the printed Anchor-FokI-GSH oligo')


def dna_copy():
    """Anchor-primed copy of a three-round DNA strand: its H pairs the last genomic base."""
    return ANCHOR_PARTS + copy_of(barcoded('DNA', 3)[:-1])


def cdna_copy():
    """Copy of a template-switched cDNA, drawn from its TSO-derived PA-R handle."""
    return [role('Anchor extension before the TSO copy, register open')] + copy_of(barcoded('RNA', 3))


def foki_cut():
    """Top and bottom FokI cut offsets on the DNA amplicon, from the printed recognition site."""
    top = ''.join(p.top for p in dna_copy())
    if top.count('GGATG') != 1 or 'CATCC' in top:
        raise ValueError('The concrete DNA amplicon must carry only the Anchor FokI site')
    end = top.index('GGATG') + 5
    cut_top, cut_bottom = end + 9, end + 13
    lengths = [len(p) for p in dna_copy()]
    if cut_top != sum(lengths[:3]) or cut_bottom != sum(lengths[:6]):
        raise ValueError('FokI 9/13 cuts must leave the anchor G, H and two genomic bases as overhang')
    return cut_top, cut_bottom


def add_duplex(scene, name, parts, label, *, anchor=None):
    scene.strand(name, parts, label=label)
    pair = anchor or next(p.name for p in parts if not p.is_role_token())
    unpaired = tuple(p.name + "'" for p in parts if p.is_role_token())
    scene.anneal(name + ' partner', complement_segments(parts), to=name,
                 pair=(pair + "'", pair), unpaired=unpaired)
    return scene


def library(modality):
    """INFERRED final library, P5 end first, assembled from the printed oligos."""
    if modality == 'DNA':
        left = [Segment('P5', P5, 'p5'),
                Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, feature=I5),
                Segment('TruSeq Read 1 site', TRUSEQ_READ1, 'r1'),
                *foki_fragment_top()]
    else:
        left = [Segment('P5', P5, 'p5'),
                Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, feature=I5),
                *n5_tagged_top()]
    right = [Segment('Read 2 primer site remainder', revcomp(TRUSEQ_READ2)[len(PA_F):], 'r2'),
             Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, feature=I7),
             Segment('P7', P7_RC, 'p7')]
    return Construct([replace(p, inferred=True) for p in left + right],
                     name=f'Paired-Damage-seq {modality} library')


def foki_fragment_top():
    return dna_copy()[3:]


def n5_tagged_top():
    rest = cdna_copy()
    transcript = next(i for i, p in enumerate(rest) if p.name == 'transcript')
    return [Segment('S5 handle', S5, 's5'), Segment('mosaic end', ME, 'me'),
            Segment('target-site duplication', 'X' * 9, placeholder=True, length_bp=9),
            Segment('transcript interval', 'X' * 16, placeholder=True),
            *rest[transcript + 1:]]


def read2_barcode_starts(lib, phase=0):
    """One-based Read 2 cycles of BC3, BC2 and BC1 for a given R03 phase length."""
    hit = sp.locate(lib, sp.TRUSEQ['R2'])
    if hit is None or hit.strand != 'top':
        raise ValueError('Read 2 must extend leftward from the PA-F site')
    names = ('BC3', 'BC2', 'BC1')
    starts = tuple(hit.start - lib.span(name)[1] + 1 for name in names)
    return (starts[0], starts[1] + phase, starts[2] + phase)


DNA_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['I2'], sp.TRUSEQ['R2'])
RNA_PRIMERS = (sp.NEXTERA['R1'], sp.TRUSEQ['I1'], sp.NEXTERA['I2'], sp.TRUSEQ['R2'])


# --------------------------------------------------------------- reaction views
def p5_stock_scene():
    scene = Scene()
    for label, extra in (('P5', False), ('P5H', True)):
        region = Segment('Verified shared body', TRUSEQ_READ1[1:])
        sense = [Segment('Source terminal A', TRUSEQ_READ1[:1]), region]
        guide = Segment('Verified reverse body', revcomp(region.top))
        reverse = [Segment('Degenerate 5′ tail', 'NNDC', placeholder=True)]
        if extra:
            sense.append(Segment('Degenerate terminal H', 'H', placeholder=True, bottom='D'))
            reverse.append(Segment('Degenerate D opposite H', 'D', placeholder=True, bottom='H'))
        reverse.append(guide)
        scene.strand(label, sense, label=f'{label}-FokI')
        scene.anneal(label + ' reverse', reverse, to=label,
                     pair=(guide.name, region.name), unpaired=('Degenerate 5′ tail',),
                     mod5='P', label=f'{label}c-NNDC-FokI')
    return scene


def oligo_scene(seq,*,index=None,mod5='',mod3=''):
    s=Scene()
    if index:
        prefix,n,tail=index
        parts=[Segment('fixedprefix',prefix),Segment('identifier','N'*n,placeholder=True,feature=I5 if prefix==P5 else I7),Segment('fixedtail',tail)]
    else:parts=[Segment('source oligo',seq,placeholder=bool(set(seq)-set('ACGTU')))]
    s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s
def dna_scene():
    s=Scene();s.strand('adapter',r01_parts('DNA'),mod5='P');return s
def pments_scene():
    s=Scene();s.strand('oligo',[Segment('sourceMEcomplement',ME_RC),Segment('additionalterminalddC','C',note='Source appended ddC is an additional nucleotide, not a replacement/modification of the preceding T')],mod5='P',mod3='ddC');return s
def tn5_duplex():
    s=dna_scene()
    s.anneal('pments',[Segment('sourceMEcomplement',ME_RC),Segment('additionalterminalddC','C',note='Source twentieth nucleotide; kept outside assertedME pairing, no dropped/mismatch-repaired base')],to='adapter',pair=('sourceMEcomplement','mosaic end'),unpaired=('additionalterminalddC',),mod5='P',mod3='ddC');return s
def n5_adapter_scene():
    s=Scene();s.strand('Adaptor A',[Segment('S5 handle',S5,'s5'),Segment('mosaic end',ME,'me')],label='Adaptor A (N5)')
    s.anneal('pMENTs',[Segment('ME complement',ME_RC,'me'),Segment('terminal ddC','C')],to='Adaptor A',pair=('ME complement','mosaic end'),unpaired=('terminal ddC',),mod5='P',mod3='ddC',label='pMENTs');return s


def nuclear_start():
    sc = Scene()
    sc.strand('genomic DNA', [role('genomic DNA with biotin-dU at repaired damage')],
              label='Nuclear DNA bound by the anti-biotin–protein A-Tn5 complex')
    sc.strand('Native RNA', [role('nuclear RNA'), Segment('poly(A) tail', 'A' * 16)],
              label='Native nuclear RNA')
    return sc


def round_state(rounds, *, tail=False, rna=True):
    sc = Scene()
    sc.strand('Damage-derived DNA', barcoded('DNA', rounds, tail=tail),
              label='Barcoded DNA strand', mod5='P' if rounds < 3 else '')
    sc.strand('Transcript-derived cDNA', barcoded('RNA', rounds, tail=tail),
              label='Barcoded first-strand cDNA', mod5='P' if rounds < 3 else '')
    for strand in ('Damage-derived DNA', 'Transcript-derived cDNA'):
        if rounds >= 2:
            sc.junction(strand, 'R02 ligating arm', 'R01 common arm', 'R02 ligation')
        if rounds >= 3:
            sc.junction(strand, 'R03 ligating arm', 'R02 outgoing arm', 'R03 ligation')
    if rna:
        sc.strand('Original RNA', (role('template RNA, still paired with its cDNA'),),
                  label='Original RNA')
    return sc


def splint_geometry(number, substrate_state):
    """Ligation-ready splint: the retained DNA strand, the linker and one printed member."""
    dna = substrate_state.strands['Damage-derived DNA'].segs
    sc = Scene()
    if number == 2:
        sc.strand('Linker-R02', [Segment('R01-arm splint', revcomp(PREFIX)),
                                 Segment('R02-arm splint', revcomp(R02_IN))], label='Linker-R02')
        sc.anneal('Damage-derived DNA', dna, to='Linker-R02', pair=('R01 common arm', 'R01-arm splint'),
                  mod5='P', label='Retained R01-tagged DNA strand')
        sc.anneal('R02 member', r02_parts(), to='Linker-R02', pair=('R02 ligating arm', 'R02-arm splint'),
                  mod5='P', label='R02 barcode oligo (plate member)')
        sub, donor = ('Damage-derived DNA', 'R01 common arm'), ('R02 member', 'R02 ligating arm')
    else:
        sc.strand('Linker-R03', [Segment('R02-arm splint', revcomp(R02_OUT)),
                                 Segment('R03-arm splint', revcomp(R03_IN))], label='Linker-R03')
        sc.anneal('Damage-derived DNA', dna, to='Linker-R03', pair=('R02 outgoing arm', 'R02-arm splint'),
                  mod5='P', label='Retained R02-tagged DNA strand')
        sc.anneal('R03 member', r03_parts(), to='Linker-R03', pair=('R03 ligating arm', 'R03-arm splint'),
                  label='R03 barcode oligo, zero-phase member')
        sub, donor = ('Damage-derived DNA', 'R02 outgoing arm'), ('R03 member', 'R03 ligating arm')
    sc.ligation_end(*sub, kind='splinted', polarity='5-prime', owner='substrate', text='5′-phosphate')
    sc.ligation_end(*donor, kind='splinted', polarity='3-prime', owner='adapter', text='3′-OH')
    linker = 'Linker-R02' if number == 2 else 'Linker-R03'
    return AdapterLigationGeometry.known(
        'splinted', sc,
        statement=f'{linker} pairs 15 bases of the retained strand’s 5′ arm and 15 bases of the '
                  f'printed R0{number} member, so the two ends meet at one nick. The transcript-derived '
                  'cDNA carries the same 5′ arm and receives the same contact.')


def anchor_state():
    sc = Scene()
    sc.strand('DNA', barcoded('DNA', 3, tail=True), label='Tailed barcoded DNA strand')
    sc.anneal('DNA copy', dna_copy(), to='DNA', pair=('genomic DNA', 'genomic DNA'),
              label='Anchor-primed DNA copy')
    sc.strand('cDNA', barcoded('RNA', 3, tail=True), label='Tailed barcoded cDNA')
    sc.anneal('cDNA copy', cdna_copy(), to='cDNA', pair=('transcript', 'transcript cDNA'),
              unpaired=('Anchor extension before the TSO copy, register open',),
              label='Anchor-primed cDNA copy')
    return sc


def amplicons(*, dna=True, cdna=True, cut=None):
    sc = Scene()
    if dna:
        add_duplex(sc, 'DNA amplicon', dna_copy(), 'Damage-derived DNA amplicon')
    if cdna:
        add_duplex(sc, 'cDNA amplicon', cdna_copy(), 'Transcript-derived cDNA amplicon')
    if cut:
        sc.strand('cut amplicons', [role(cut)], label='Cut amplicons of the other modality')
    return sc


def foki_products():
    cut_top, cut_bottom = foki_cut()
    parts = dna_copy()
    sc = Scene()
    top = parts[3:]
    sc.strand('top', top, label='Genomic-end fragment with a FokI 5′ overhang')
    sc.anneal('bottom', complement_segments(top[3:]), to='top', pair=("genomic DNA'", 'genomic DNA'))
    released = Scene()
    released.strand('released end', parts[:3], label='Released Anchor end')
    released.anneal('released partner', complement_segments(parts[:6]), to='released end',
                    pair=("PA-R handle'", 'PA-R handle'))
    return sc, released


def foki_view():
    fragment, released = foki_products()
    sc = deepcopy(fragment)
    sc.strand('released end', released.strands['released end'].segs, label='Released Anchor end')
    sc.anneal('released partner', released.strands['released partner'].segs, to='released end',
              pair=("PA-R handle'", 'PA-R handle'))
    return sc


def p5_ligation_geometry(substrate):
    sub = deepcopy(substrate)
    sub_end = sub.overhang('top', 'anchor terminal G', through='genomic 3′ end', polarity='5-prime',
                           owner='substrate', text='FokI 5′ overhang GHNN')
    ad = p5_stock_scene()
    ends = tuple(ad.ligation_end(name, 'Degenerate 5′ tail', kind='cohesive', polarity='5-prime',
                                 owner='adapter', text='NNDC 5′ overhang')
                 for name in ('P5 reverse', 'P5H reverse'))
    return AdapterLigationGeometry.known(
        'cohesive', sub, ad,
        contact_pairs=tuple((end, sub_end) for end in ends),
        statement='FokI leaves the Anchor G, the Anchor H and two genomic bases as a 5′ overhang. '
                  'The printed 5′-phosphorylated NNDC end pairs N:N, N:N, D:H and C:G with it. '
                  'P5H adds one H:D pair before the junction; the mix is 1:3 P5:P5H.')


def p5_ligated():
    top = [Segment('adapter 5′ A', 'A', 'r1'), Segment('TruSeq Read 1 arm', TRUSEQ_READ1[1:], 'r1'),
           *foki_fragment_top()]
    sc = Scene()
    sc.strand('top', top, label='P5-adapter-ligated DNA (P5 member)')
    sc.anneal('bottom', complement_segments(top[1:]), to='top',
              pair=("TruSeq Read 1 arm'", 'TruSeq Read 1 arm'))
    sc.junction('top', 'TruSeq Read 1 arm', 'anchor terminal G', 'top-strand ligation')
    sc.junction('bottom', "genomic 3′ end'", "genomic DNA'", 'NNDC ligation')
    return sc


def n5_tagged():
    top = n5_tagged_top()
    sc = Scene()
    sc.strand('N5-tagged strand', top, label='N5-tagged cDNA amplicon strand')
    sc.anneal('pMENTs', [Segment('ME complement', ME_RC, 'me'), Segment('terminal ddC', 'C')],
              to='N5-tagged strand', pair=('ME complement', 'mosaic end'),
              unpaired=('terminal ddC',), mod5='P', mod3='ddC', label='non-transferred pMENTs')
    sc.anneal('partner', complement_segments(top[3:]), to='N5-tagged strand',
              pair=("transcript interval'", 'transcript interval'), label='9-nt gap before the partner 3′ end')
    sc.strand('upstream fragment', [role('TSO-end fragment cut off by the same insertion')],
              label='Separate upstream fragment, no PA-F site')
    return sc


def gap_filled():
    sc = Scene()
    add_duplex(sc, 'N5 library precursor', n5_tagged_top(), 'Gap-filled N5-tagged cDNA')
    sc.strand('upstream fragment', [role('TSO-end fragment cut off by the same insertion')],
              label='Separate upstream fragment, no PA-F site')
    return sc


# --------------------------------------------------------------- graph
def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('nuclei','Source3.6million permeabilizedHeLa nuclei containingDNA/nativeRNA; celltreatmenttimepointunassigned',K.BIOLOGICAL,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,label,kind,**kw),role)
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def op(key,label,kind,ins=(),product='Source copresentDNA/RNA/reagentmixture; residualsubstrates retained until physicalworkup',geometry=None,state=None):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Source-specific parallel/plate composition or complete reaction geometry remainsunassembled, not assertedabsent.'
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(key,label,*,state=None,product='Recovered preparation; recovery and carryover unquantified',step_label=None):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);a=g.product(key+'_kept',product,K.MOLECULAR,state=x.state if state is None else state);w=g.product(key+'_waste','Source separatedworkupfractions',K.WASTE);g.react(key,step_label or label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Source physicalworkup, no perfect molecular specificity.');x=a
    def primer(key, name, order, state, **chem):
        return stock(key, name, K.OLIGO, R.STRUCTURAL, state=state,
                     chemical_state=chem or Construct([Segment(name.split()[0], order)]))
    # Independent source stock assembly, chosen1ul and explicitremainder.
    da=g.input('dna_adapter','SourcebarcodedDNAadapterfamily, selectedtubeidentityunassigned; Table1 DNA#01 wholeordering '+DNA1,K.OLIGO,state=dna_scene(),chemical_state={'source_representative':'/5Phos/'+DNA1,'source_role':'R01cellbarcode, exactsample/tubeunassigned','source_codes':R01_CODES})
    pm=g.input('pments','Source5Phos/'+ME_RC+'ddC',K.OLIGO,state=pments_scene(),chemical_state={'five_prime':'P','three_prime':'ddC','additional_terminal_modified_base':(len(ME_RC),'ddC'),'source_ordering':'5Phos/'+ME_RC+'ddC'})
    ac=g.input('anneal_condition','Source50uMeach,95C5min/cool20C-0.1Csec',K.CONDITION);duplex=g.product('annealed_adapter','Source1ul selectedannealedDNAadapter/pMENTs aliquot; wholepreparedstockvolume/remainderunassigned',K.MOLECULAR,state=tn5_duplex())
    g.react('anneal','SourceindependentDNAadapterannealing',S.HYBRIDIZATION,((da,R.TEMPLATE),(pm,R.STRUCTURAL),(ac,R.CONDITION)),(duplex,))
    enzyme=g.input('unloaded_patn5','Source6ulunloadedproteinA-Tn50.5mgml',K.MOLECULAR);lc=g.input('load_condition','Source1ulannealedadapter+6ulproteinA-Tn5,RT30min4C10min; labelled0.5mgmlcomplexstock/dilutionbridgeunassigned',K.CONDITION);loaded=g.product('loaded_stock','Source7ulpreparedbarcodedproteinA-Tn5stock',K.MOLECULAR)
    g.react('load_tn5','Source actual independenttransposomeloading',S.BINDING,((enzyme,R.TEMPLATE),(duplex,R.STRUCTURAL),(lc,R.CONDITION)),(loaded,))
    aliquot=g.product('loaded_aliquot','Source1ulpreparedcomplexselectedforthisR01tube',K.MOLECULAR);rem=g.product('loaded_remainder','Untransferredpreparedtransposomestock,nominal6ul;laterfateunassigned',K.MOLECULAR);g.react('loaded_split','Source1ulof7ulstockaliquot',S.SPLIT,((loaded,R.TEMPLATE),),(aliquot,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferredstockisnotaddedtothesample.'))
    ab=g.input('biotin_ab','Source10ulanti-biotin0.2mgml',K.SELECTION);bc=g.input('ab_load_condition','Source20ulMedBuffer1RT60minrotation',K.CONDITION);abcomplex=g.product('ab_complex','Preparedsourceanti-biotin/proteinA-Tn5/adaptercomplex',K.SELECTION)
    g.react('ab_load','Source antibodyprecomplexwiththeONEselectedloadedstockaliquot',S.BINDING,((aliquot,R.TEMPLATE),(ab,R.SELECTION),(bc,R.CONDITION)),(abcomplex,))
    op('fix','Source2.5mlNIB-HEPES+123ul37percentformaldehyde,RT10min',S.CROSS_LINKING,(cond('fix_condition','Sourceformaldehyde'),))
    clean('fix_wash','Source600g4C8min,washcoldNIB-Tris,pellet10min')
    op('nucleosome_deplete','Source800ulr2.1/0.3percentSDS42C30min300rpm',S.PERMEABILIZATION,(cond('deplete_condition','SourceSDSnucleosomedepletion'),),product='SourcefixeddepletednucleiwithDNA/RNAandreleasedmaterialbeforewashing')
    clean('deplete_wash','Source600g10min,2x200ulNIB-Trisand1x200ulr2.1/0.1percentTritonwash')
    op('incise','Source84ulbuffer+8ulFpg+8ulEndoIV37C16h',S.DIGESTION,(stock('fpg','SourceFpg'),stock('endoiv','SourceEndoIV')),product='SourceDNAwithprocessedlesions/AP/SSBendsandresiduallesions,nativeRNAretained; noideal lesion-removalguarantee')
    clean('incise_spin','Source600g10minretainnuclei,resuspend79ulNEBuffer3labelingmixture')
    nts=stock('biotin_nts','Source4ulmixture5uMeachdATP/dCTP/dGTP/biotin-dUTP; dTTPpre-repaircontrolnotselected',K.MOLECULAR,R.STRUCTURAL,chemical_state={'nucleotides':('dATP','dCTP','dGTP','biotin-dUTP')})
    op('repair_label','Sourceadd5ulBstfull-length+10ulTaqDNAligase+2ulNAD+4ulnucleotides,37C6h',S.EXTENSION,(stock('bst','SourceBstfull-length'),stock('taq_ligase','SourceTaqDNAligase'),nts,cond('repair_condition','SourceNAD/labelingbuffer')),product='Sourcebiotin-dUrepair-incorporatedDNAandresidualnicked/unprocessedDNA; freebiotinnucleotides/nativeRNAcopresentuntilwash')
    clean('pretarget_wash','Source600g4C10min,twice200ulMedBuffer1wash')
    chosen=g.product('r01_nuclei','Sourceoneoftwelve300k-nucleialiquots,50ulMedBuffer1',K.MOLECULAR);others=g.product('other_r01_nuclei','Other11sourcealiquotsfromsame3.6millionnucleipreparation',K.MOLECULAR);g.react('r01_split','Source12tubes;oneexplicitrouteplusparallelremainder',S.PARTITION,((x,R.TEMPLATE),),(chosen,others));x=chosen
    op('target_bind','Sourceaddpreparedantibody-transposomecomplex,4Covernightrotation',S.BINDING,((abcomplex,R.SELECTION),))
    clean('target_wash','Source600g4C10min,twice50ulMedBuffer2withoutEDTA')
    template=g.product('tag_template','Nuclear DNA at labelled damage and native RNA in one R01 tube',K.MOLECULAR,state=nuclear_start());cat=g.product('retained_tn5','Same-tube retainedproteinA-Tn5fromloaded_aliquot,notnewstock',K.CATALYST);ad=g.product('retained_adapter','R01 adapter loaded in the tethered protein A-Tn5',K.ADAPTER,state=tn5_duplex())
    g.react('retained_components','Representcopresentcomponentsofretainedloadedstock;no physicalfractionationornewaddition',S.GENERIC,((x,R.TEMPLATE),),(template,cat,ad),changes_molecule=False);x=template
    tagged = Scene()
    tagged.strand('Damage-derived DNA', barcoded('DNA', 1), label='DNA strand carrying the R01 adapter', mod5='P')
    tagged.strand('Native RNA', [role('nuclear RNA'), Segment('poly(A) tail', 'A' * 16)], label='Native nuclear RNA')
    op('tag','Tethered Tn5 joins the R01 adapter to DNA near labelled damage',S.TAGMENTATION,((cat,R.CATALYST),(ad,R.STRUCTURAL),cond('tag_condition','2 µL of 250 mM MgCl2 in Med Buffer 2; 37 °C, 550 rpm, 60 min')),product='R01-tagged DNA and native RNA in the nuclei',state=tagged)
    op('tag_stop','Source16.5ul40.5mMEDTA',S.QUENCHING,(cond('edta','SourceEDTA'),),product='Quenched tagmentation',state=tagged);clean('tag_spin','Source1000g4C10min;retainnucleiforRT')
    rtprimers=[stock('rt_t','PublishedTable1 RNA#01_RE representative '+RT_T,K.OLIGO,R.STRUCTURAL,state=Construct(r01_parts('RNA')),chemical_state={'source_ordering':'/5Phos/'+RT_T,'priming':'sourceT16VN;AMlabelT15retainedasversionqualified','R01_role':'cellbarcode'}),stock('rt_n','PublishedTable1 RNA#01_NRE representative '+RT_N,K.OLIGO,R.STRUCTURAL,chemical_state={'source_ordering':'/5Phos/'+RT_N,'priming':'randomN6,notUMI','R01_role':'cellbarcode'}),stock('tso','SourceTSO '+TSO,K.OLIGO,R.STRUCTURAL,chemical_state={'source_ordering':TSO,'three_prime':'rG/rG/LNAG'}),stock('maxima','SourceMaximaReverseHMinus1Uul'),stock('rt_nts','SourceRT0.5mMdNTPs;per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL),
              cond('rt_condition','20 µL RT mix with 2.5 µM barcoded T15 and N6 primers and 2 µM TSO; 42 °C 90 min, then the staged 50/8/12/25/37/45 °C programme')]
    reverse_transcribed = round_state(1)
    op('rt','Reverse transcription copies RNA from an R01 primer and switches onto the TSO',S.REVERSE_TRANSCRIPTION,rtprimers,product='R01-tagged DNA and template-switched cDNA in the nuclei',state=reverse_transcribed)
    other_ready=g.product('other_r01_ready','Sourceother11tubesafterparallelR01tagging/RT;completeotherstockassembly/geometryunassembled',K.MOLECULAR);g.react('other_r01','Actualparallelother11R01routes,notnewbiologicalmaterial',S.MAGIC,((others,R.TEMPLATE),),(other_ready,),reason='Sourceother11tube-specifictransposome/RTpreparationsknownbutnotfullyassembledinthisselectedpartialgraph.')
    pooled=g.product('r01_pool','Sourceall12R01tubespooled,cooled2min/Triton4.8ul5percent',K.MOLECULAR,state=reverse_transcribed);g.react('pool_r01','SourcephysicalR01poolbeforecombinatorialligation',S.POOL,((x,R.TEMPLATE),(other_ready,R.TEMPLATE)),(pooled,));x=pooled
    clean('r01_pool_spin','Source1000g4C10minretainnuclei',state=reverse_transcribed)
    for n,raw,link in [(2,R02,LINK2),(3,R03,LINK3)]:
        donor = Scene()
        donor.strand(f'R0{n} member', r02_parts() if n == 2 else r03_parts(),
                     mod5='P' if n == 2 else '', label=f'Representative R0{n} plate member')
        donor.strand(f'R0{n} linker', [Segment('Source linker', link)], label=f'Linker-R0{n}')
        plate=stock(f'r0{n}_plate',f'SourcepreparedR0{n}barcodedadapterplates,5ulworkingstockperwell;whole50ulstock/remainingnineworkingplatesnotassembled',K.ADAPTER,R.STRUCTURAL,state=donor,chemical_state={'source_representative':raw,'linker':link,'preparation':'6ul100uMbarcodedoligo+44ul12.5uMlinker,95C5min/cool20C-0.1Csec;ten5ulworkingplates','cell_barcode':'combinatorialR0'+str(n),'R03_random_N10':'notstatedtobetheUMI'})
        joined = round_state(n)
        label = ('Linker-R02 splints an R02 barcode oligo onto the R01 5′ end' if n == 2 else
                 'Linker-R03 splints an R03 oligo, adding BC3 and the PA-F handle')
        op(f'ligate_r0{n}',label,S.LIGATION,(plate,stock(f'ligase_r0{n}','SourcefreshT4DNAligase'),
            cond(f'ligation_buffer_r0{n}', 'T4 DNA ligase buffer, NEBuffer r3.1, BSA and water; 20 µL per well with 5 µL annealed adapter; 37 °C, 300 rpm, 30 min'),
            stock(f'ligation_bsa_r0{n}', 'Source BSA additive', K.MOLECULAR, R.STRUCTURAL)),
           geometry=splint_geometry(n, x.state),
           product=f'Nuclei carrying R0{n}-ligated DNA and cDNA', state=joined)
        op(f'block_r0{n}','SourceR02blocking30min'if n==2 else'SourceR03terminationwithoutfurtherincubation',S.QUENCHING,(stock(f'blocker_r0{n}',BLOCK2 if n==2 else QUENCH3,K.OLIGO,R.STRUCTURAL),cond(f'block_condition{n}','SourceR02ligasebuffer vsR03EDTAtermination')),state=x.state)
        clean(f'pool_r0{n}',f'SourcephysicalR0{n}pool/pellet;retainnuclei,notcomputationalsorting')
    selected=g.product('selected_sublibrary','Source5000–10000nucleisublibraryin35ulPBS',K.MOLECULAR,state=x.state);other_sub=g.product('other_sublibraries','Otherpooledbarcodednuclei/sublibraries;amount/fateunassigned',K.MOLECULAR);g.react('sublibrary','Sourceactualsublibraryaliquoting',S.SPLIT,((x,R.TEMPLATE),),(selected,other_sub));g.mark_terminal(Terminal(other_sub.id,Disposition.UNRESOLVED,'Unselectednucleiarephysicalremainder,notdiscardedreads.'));x=selected
    released = round_state(3, rna=False)
    op('pk','Lysis releases the barcoded DNA and cDNA strands',S.DEPROTEINIZATION,(stock('pk_enzyme','SourceProteinaseK'),cond('pk_condition','5 µL each of 4 M NaCl, 10% SDS and 10 mg/mL proteinase K; 55 °C, 850 rpm, 2 h')),product='Released barcoded DNA and cDNA; RNA and protein fragments co-present',state=released)
    clean('lysate_clean','Source1xSPRI/elute12.5ul;DNA/cDNAretained')
    op('tail','TdT adds a poly(C) tail to each 3′ end',S.TAILING,(stock('tdt','SourceTdT'),stock('dctp','SourcedCTP',K.MOLECULAR,R.STRUCTURAL),cond('tail_condition','1.5 µL 10× TdT buffer and 0.5 µL 1 mM dCTP; 95 °C 5 min, ice 5 min; 1 µL TdT at 37 °C 30 min; 75 °C 20 min')),product='Poly(C)-tailed barcoded DNA and cDNA',state=round_state(3, tail=True, rna=False))
    op('anchor','The Anchor oligo pairs with the poly(C) tail and copies each barcoded strand',S.EXTENSION,(stock('anchor_primer','Source'+ANCHOR,K.OLIGO,R.STRUCTURAL,state=Construct(ANCHOR_PARTS),chemical_state={'source_ordering':ANCHOR,'three_prime':'degenerateH=A/C/T;terminalPS'}),stock('anchor_kapa','SourcefreshKAPAHiFiHS'),stock('anchor_nts','Sourcefresh0.6ul10mMdNTPs;per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL),cond('anchor_condition','Anchor Mix (6 µL 5× KAPA HiFi buffer, 0.6 µL 10 mM dNTPs, 0.6 µL 10 µM Anchor, 0.6 µL KAPA HiFi HS); 16 linear cycles with 47 °C annealing')),product='Anchor-primed copies paired with the barcoded strands',state=anchor_state())
    # Preamplification: PA-F primes on the copied R03 end of each Anchor copy.
    template_state = x.state
    pre_ins=[stock('preamp_enzyme','SourcefreshKAPAHiFiHS'),stock('preamp_nts','Sourcefresh0.5ul10mMdNTPs; per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL),
             primer('preamp_primer0','SourcePA-F '+PA_F,PA_F,oligo_scene(PA_F)),primer('preamp_primer1','SourcePA-R '+PA_R,PA_R,oligo_scene(PA_R)),
             cond('preamp_condition','4 µL 5× KAPA HiFi buffer, 0.5 µL 10 mM dNTPs, 2 µL 10 µM PA-F and PA-R, 0.5 µL KAPA HiFi HS; 5 cycles of 98 °C 20 s, 65 °C 20 s, 72 °C 2.5 min')]
    pa_f_input = pre_ins[2][0]
    geometry = StrandPCRGeometry(
        template_state,
        tuple(PCRStrandContact(name, pa_f_input.id, pa_f_input.chemical_state, len(PA_F))
              for name in ('DNA copy', 'cDNA copy')),
        'PA-F pairs with the copied R03 end of each Anchor-primed copy. PA-R pairs with the '
        'first PA-F product at the Anchor-derived (DNA) or TSO-derived (cDNA) handle.')
    op('preamp','PA-F and PA-R amplify the DNA and cDNA copies together',S.PCR,pre_ins,geometry=geometry,
       product='Mixed DNA and cDNA amplicons',state=amplicons())
    first_dna_copy = geometry.bindings()[0].product('Conditional full-length PA-F daughter')
    later = PrimerExtension(
        first_dna_copy, pre_ins[3][0].chemical_state, len(PA_R),
        'A full PA-F copy creates the complementary PA-R site at the Anchor end.')
    g.annotate(DetailView('preamp', 'PA-R contact on the first PA-F daughter',
                          later.statement, state=later.rows()))
    clean('preamp_clean','SourceSPRI0.2x10ul+0.65x32.5uldouble-size-selection/elute35ul')
    common=x
    dna=g.product('dna_tube','Source17ulmixedDNA/cDNAintoDNAconstructiontube',K.MOLECULAR,state=common.state);rna=g.product('rna_tube','Mixed DNA and cDNA amplicons in the RNA construction tube',K.MOLECULAR,state=common.state);unused=g.product('split_remainder','Sourceuntransferrednominal1ulmixedeluate',K.MOLECULAR);g.react('modal_split','Physical35ul→17ulDNA+17ulRNA+nominal1ulremainder,NOTmolecularspeciespurification',S.SPLIT,((common,R.TEMPLATE),),(dna,rna,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferredeluate.'))
    for modality,start in [('dna',dna),('rna',rna)]:
        x=start
        is_dna = modality == 'dna'
        enzyme='SbfI-HF' if is_dna else 'NotI-HF'
        keep = 'DNA amplicons' if is_dna else 'cDNA amplicons'
        cut = ('cDNA-derived amplicons cut at the SbfI site of the RT primer' if is_dna else
               'DNA-derived amplicons cut at the NotI site of the R01 adapter')
        selected_view = amplicons(dna=is_dna, cdna=not is_dna, cut=cut)
        op(modality+'_digest1',f'{enzyme} cuts the other modality; {keep} stay intact',S.DIGESTION,
           (stock(modality+'_digest1_enzyme','Source'+enzyme),cond(modality+'_digest1_condition',f'{enzyme} in rCutSmart, 37 °C 60 min')),
           product=f'Intact {keep} and cut amplicons of the other modality',state=selected_view)
        clean(modality+'_clean1','Source1.8xSPRI/elute11ul')
        # Second preamplification: exact sites on the retained amplicon.
        copy = dna_copy() if is_dna else cdna_copy()
        second = Construct(copy, name=f'{keep[:-1]} before the second PCR')
        names = ('SourcePA-F '+PA_F, 'SourcePA-R '+PA_R if is_dna else 'SourceTSOprimer '+PA_R)
        ins=[stock(modality+'_second_pcr_enzyme','SourcefreshKAPAHiFiHS'),stock(modality+'_second_pcr_nts','Sourcefresh0.5ul10mMdNTPs; per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL),
             primer(modality+'_second_pcr_primer0',names[0],PA_F,oligo_scene(PA_F)),
             primer(modality+'_second_pcr_primer1',names[1],PA_R,oligo_scene(PA_R)),
             cond(modality+'_second_pcr_condition','4 µL 5× KAPA HiFi buffer, 0.5 µL 10 mM dNTPs, 2 µL 10 µM PA-F and '+('PA-R' if is_dna else 'TSO primer')+', 0.5 µL KAPA HiFi HS; '+('5' if is_dna else '7')+' cycles of 98 °C 20 s, 65 °C 20 s, 72 °C 2.5 min')]
        geometry = PCRGeometry.exact(
            second, PCRPrimer('PA-R' if is_dna else 'TSO primer', PA_R, len(PA_R)), PCRPrimer('PA-F', PA_F, len(PA_F)),
            statement=('PA-R pairs at the Anchor-derived handle and PA-F at the copied R03 end of the intact DNA amplicon.'
                       if is_dna else
                       'The TSO primer (the PA-R sequence) pairs at the TSO-derived handle and PA-F at the copied '
                       'R03 end. An Anchor extension before the TSO copy carries a second PA-R site.'))
        retained = Scene()
        add_duplex(retained, keep[:-1], copy, ('Damage-derived DNA amplicon' if is_dna else 'Transcript-derived cDNA amplicon'))
        op(modality+'_second_pcr',f'PA-F and {"PA-R" if is_dna else "the TSO primer"} re-amplify the intact {keep}',S.PCR,ins,geometry=geometry,
           product=f'Re-amplified {keep}',state=retained)
        clean(modality+'_clean2','Source1.8xSPRI/elute'+('20ul'if is_dna else'17ul'))
        cutters = ('SbfI-HF','FokI') if is_dna else ('NotI-HF',)
        if is_dna:
            digest_view, digest_label = foki_view(), 'FokI cuts inside the Anchor and leaves a 4-nt 5′ overhang at the genomic end'
        else:
            digest_view, digest_label = amplicons(dna=False, cut=cut), 'A second NotI digestion cuts DNA-derived amplicons that escaped the first'
        op(modality+'_digest2',digest_label,S.DIGESTION,tuple(stock(modality+'_cut_'+str(j),'Source'+e)for j,e in enumerate(cutters))
           +(cond(modality+'_digest2_condition',' and '.join(cutters)+' in rCutSmart, 37 °C 60 min'),),
           product=('Genomic-end fragments and released Anchor ends' if is_dna else 'Intact cDNA amplicons and cut DNA-derived amplicons'),state=digest_view)
        if is_dna:
            fragment, _ = foki_products()
            clean('dna_clean3','Source1.25xSPRI/elute10ul',state=fragment,product='Recovered genomic-end fragments',
                  step_label='Bead cleanup removes the short released Anchor ends')
            p5_stock = p5_stock_scene()
            mix=stock('p5_adapter_mix','Source2ulTOTALreadyP5/P5Hcomplexmix1:3;NNDC/D/HsourcebaseclassesnotUMIs',K.ADAPTER,R.STRUCTURAL,state=p5_stock,chemical_state={'top':P5_TOP,'bottom':'5Phos/'+P5_BOTTOM,'h_top':P5H_TOP,'h_bottom':'5Phos/'+P5H_BOTTOM,'source_preparation':'anneal50uMeach95C5min/cool20C-0.1Csec,mix1:3;selectedstockandremainingstockquantityunassembled'})
            op('dna_adapter2','The NNDC end of the P5 adapter pairs with the FokI overhang and ligase seals both strands',S.LIGATION,(mix,stock('dna_ligase','SourcefreshT4DNAligase'),
                cond('dna_ligation_buffer', '2 µL 10× T4 DNA ligase buffer, 2 µL P5 adapter mix, 4 µL water, 2 µL T4 DNA ligase; 4 °C 10 min, 10 °C 15 min, 16 °C 15 min, 25 °C 45 min')),
               geometry=p5_ligation_geometry(x.state),product='P5-adapter-ligated genomic-end fragments',state=p5_ligated())
            clean('dna_adapter_clean','Source1.25xSPRI/elute30ul')
        else:
            clean('rna_clean3','Source1.25xSPRI/elute10ul')
            transposome = g.input('rna_tn5_loaded', 'Single prepared Tn5–N5 transposome stock', K.MOLECULAR)
            adapter = g.product('rna_tn5_adapter', 'Loaded N5 adapter (Adaptor A with pMENTs)', K.ADAPTER, state=n5_adapter_scene())
            enzyme_part = g.product('rna_tn5_catalyst', 'Transposase component of the same stock', K.CATALYST)
            g.react('rna_tn5_inventory', 'Identify the co-present transposome components', S.GENERIC,
                    ((transposome, R.TEMPLATE),), (adapter, enzyme_part), changes_molecule=False)
            op('rna_tagment','Tn5 inserts the N5 adapter into the cDNA amplicon',S.TAGMENTATION,
               ((adapter, R.STRUCTURAL), (enzyme_part, R.CATALYST), cond('rna_tagment_condition','10 µL 2× Tagmentation Buffer and 0.5 µL 0.05 mg/mL Tn5-N5; 37 °C, 550 rpm, 30 min')),
               product='N5-tagged cDNA fragments', state=n5_tagged())
            clean('rna_tag_clean','SourceQIAquickPCRpurification/elute30ul0.1xelutionbuffer')
        # Indexing PCR.
        index_name = ('SourceP5XX '+P5_INDEX) if is_dna else ('SourceN5XX '+N5_INDEX)
        forward_state = (oligo_scene(P5_INDEX.replace('*',''),index=(P5,8,TRUSEQ_READ1)) if is_dna
                         else oligo_scene(N5_INDEX,index=(P5,8,S5)))
        forward_chem = ({'source_ordering':P5_INDEX,'phosphorothioate_after':(len(P5_INDEX)-3,)} if is_dna
                        else {'source_ordering':N5_INDEX})
        source = 'Published Methods, Indexing PCR and sequencing'
        ins=[stock(modality+'_index_enzyme','SourcefreshNEBQ5'),
             stock(modality+'_index_nts','Sourcefresh1ul10mMdNTPs; per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL),
             stock(modality+'_index_primer0',index_name,K.OLIGO,R.STRUCTURAL,state=forward_state,chemical_state=forward_chem),
             stock(modality+'_index_primer1','SourceP7XX '+P7_INDEX,K.OLIGO,R.STRUCTURAL,state=oligo_scene(P7_INDEX,index=(P7,6,P7_ARM)),chemical_state={'source_ordering':P7_INDEX}),
             stock(modality+'_index_q5_buffer','Source 10 µL of 5× Q5 reaction buffer',K.CONDITION,R.CONDITION,source=source),
             stock(modality+'_index_water','Source 5 µL water contribution to the indexing mixture',K.CONDITION,R.CONDITION,source=source)]
        if is_dna:
            template = Construct(list(p5_ligated().strands['top'].segs), name='P5-adapter-ligated DNA')
            ins.append(cond('dna_index_condition','72 °C 5 min; 98 °C 30 s; 8–10 cycles of 98 °C 10 s, 63 °C 30 s, 72 °C 1 min; 72 °C 1 min'))
            forward = PCRPrimer('P5XX', P5_INDEX.replace('*',''), len(TRUSEQ_READ1))
        else:
            op('rna_index_initial_hold','Polymerase fills the 9-nt gap and copies the N5 adapter onto the partner strand',
               S.EXTENSION, ins+[cond('rna_index_hold_condition','72 °C for 5 min in the assembled indexing mixture')],
               product='Gap-filled N5-tagged cDNA and the indexing reaction components',state=gap_filled())
            carried = []
            for item, port in ins:
                kept = g.product(item.id+'_retained', 'Co-present component after the initial indexing hold',
                                 item.kind, state=item.state, chemical_state=item.chemical_state)
                carried.append((kept, port))
            cycling_input = g.product('rna_index_cycling_input', 'Gap-filled N5-tagged cDNA passed into PCR',
                                      K.MOLECULAR, state=x.state)
            g.react('rna_index_carry_components', 'Track the original components in the same heated mixture',
                    S.GENERIC, ((x,R.TEMPLATE),), (cycling_input, *(item for item,_ in carried)),
                    changes_molecule=False, source=source)
            x = cycling_input
            ins = carried + [cond('rna_index_condition','98 °C 30 s; 8–10 cycles of 98 °C 10 s, 63 °C 30 s, 72 °C 1 min; 72 °C 1 min')]
            template = Construct(n5_tagged_top(), name='Gap-filled N5-tagged cDNA')
            forward = PCRPrimer('N5XX', N5_INDEX, len(S5))
        final = library('DNA' if is_dna else 'RNA')
        geometry = PCRGeometry.exact(
            template, forward, PCRPrimer('P7XX', P7_INDEX, len(PA_F) - 1),
            statement=('P5XX pairs with the whole TruSeq Read 1 arm of the ligated adapter; P7XX pairs with '
                       'the PA-F site at the R03 end. Index members remain unassigned.' if is_dna else
                       'N5XX pairs with the copied S5 handle; P7XX pairs with the PA-F site at the R03 end. '
                       'Index members remain unassigned.'))
        op(modality+'_index',('P5XX' if is_dna else 'N5XX')+' and P7XX add the flow-cell ends and sample indexes',S.PCR,ins,geometry=geometry,
           product=('Indexed damage-derived DNA library' if is_dna else 'Indexed transcript-derived library'),state=final)
        clean(modality+'_final_clean','Source0.85x42.5ulSPRIcleanup')
        if not is_dna:
            g.declare_reviewed_scope(
                ('rna_tn5_loaded', 'rna_tn5_inventory', 'rna_tagment', 'rna_tagment_condition', 'rna_tag_clean_condition',
                 'rna_tag_clean', 'rna_index_enzyme', 'rna_index_nts', 'rna_index_primer0',
                 'rna_index_primer1', 'rna_index_q5_buffer', 'rna_index_water', 'rna_index_hold_condition',
                 'rna_index_initial_hold', 'rna_index_carry_components', 'rna_index_condition', 'rna_index',
                 'rna_final_clean_condition', 'rna_final_clean'),
                'Published Methods, Endonuclease digestion and second adapter tagging; Indexing PCR and sequencing')
        run_source = 'Study GSE268567 records and NCBI run metadata for the paired HeLa ' + modality.upper() + ' libraries'
        instrument = g.input(modality + '_novaseq6000', 'Illumina NovaSeq 6000',
                             K.CONDITION, source=run_source)
        lib = g.product(modality + '_library', 'HeLa ' + modality.upper() + ' library at sequencing submission',
                        K.LIBRARY, state=x.state)
        load = modality + '_load'
        g.react(load, 'Submit the HeLa library for sequencing',
                S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, load, lib.id), run_source)
        g.sequence(lib, SequencingPlan(
            library=final, primers=DNA_PRIMERS if is_dna else RNA_PRIMERS,
            acquired_roles=('Read 1', 'Read 2'),
            unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
            read_lengths={'Read 1': 100, 'Read 2': 100},
            read_uses={'Read 1': 'include', 'Read 2': 'extract'},
            deposited_reads=tuple(DepositedReadLayout(
                run, (('Read 1', bases), ('Read 2', bases)), f'https://www.ncbi.nlm.nih.gov/sra/{run}'
            ) for run, bases in HELA_DEPOSITS[modality]),
            limitation='Read cycles are those of the first HeLa batch (100-base mates); the second '
                       'batch stores 150-base mates. The Methods give a separate 100 + 8 + 8 + 100 '
                       'NovaSeq X schedule. The HeLa index cycles, the index members and the UMI '
                       'position remain open; P7XX prints six i7 bases.',
        ))
    g.annotate(SourceDiscrepancy(
        'dna_index', 'Read 2 barcode windows do not fit the printed 8-base BC2 and BC3 oligos',
        (SourceClaim('Published Methods, Data analysis, Preprocessing of Paired-Damage-seq data',
                     'first bases of BC1, BC2 and BC3 lie within Read 2 positions 84–87, 47–50 and 10–13'),
         SourceClaim('Published Supplementary Table 1, sheets 3–6 (R02 and R03 plates)',
                     '8-base BC2 and BC3, ten random bases before BC3 and a 0–3-base phase block after it; '
                     'with the R01 oligos these place BC3 at 11, BC2 at 49–52 and BC1 at 88–91')),
        'The model places the barcodes from the printed oligos; the readout shows the zero-phase member.',
        'The stated BC3 window agrees; BC2 overlaps it in part and BC1 (88–91) lies after it (84–87). '
        'The analysis locates each barcode by matching the linker sequences.',
        'Whether the windows use another counting convention or come from an earlier design is not stated.',
    ))
    # The published Methods support these operational classes on the selected HeLa route.
    g.declare_reviewed_scope(
        ('nuclei',), 'Associated PMC12182908 Methods, HeLa sample preparation and '
                     'Cell fixation and nucleosome depletion.')
    g.declare_reviewed_scope(
        ('dna_adapter', 'pments', 'anneal_condition', 'anneal', 'unloaded_patn5',
         'load_condition', 'load_tn5', 'loaded_split'),
        'Associated PMC12182908 Methods line 129, Assembly of transposomes, and '
        'published Supplementary Table 1, conditional adapter ordering and stock classes.')
    g.declare_reviewed_scope(
        ('rt_t', 'rt_n', 'tso', 'maxima', 'rt_nts', 'rt_condition', 'rt', 'other_r01',
         'pool_r01', 'r01_pool_spin', 'r01_pool_spin_condition'),
        'Published Methods, Reverse transcription and pooling. The graph preserves the '
        'selected R01 branch and a parallel remainder.')
    g.declare_reviewed_scope(
        ('r02_plate', 'r03_plate',
         'ligate_r02', 'ligase_r02', 'ligation_buffer_r02', 'ligation_bsa_r02',
         'blocker_r02', 'block_condition2', 'block_r02', 'pool_r02_condition', 'pool_r02',
         'ligate_r03', 'ligase_r03', 'ligation_buffer_r03', 'ligation_bsa_r03',
         'blocker_r03', 'block_condition3', 'block_r03', 'pool_r03_condition', 'pool_r03',
         'sublibrary', 'pk_enzyme', 'pk_condition', 'pk', 'lysate_clean', 'lysate_clean_condition'),
        'Published Methods, Annealing of barcode plates and Ligation-based combinatorial barcoding; '
        'Supplementary Table 1 linkers and plate members.')
    g.declare_reviewed_scope(
        ('fix', 'fix_condition', 'fix_wash', 'fix_wash_condition', 'nucleosome_deplete',
         'deplete_condition', 'deplete_wash', 'deplete_wash_condition'),
        'Associated PMC12182908 Methods line 157, Cell fixation and nucleosome depletion')
    g.declare_reviewed_scope(
        ('fpg', 'endoiv', 'incise', 'incise_spin', 'incise_spin_condition', 'biotin_nts',
         'bst', 'taq_ligase', 'repair_condition', 'repair_label'),
        'Associated PMC12182908 Methods line 161, DNA damage enzymatic labeling')
    g.declare_reviewed_scope(
        ('biotin_ab', 'ab_load_condition', 'ab_load', 'pretarget_wash',
         'pretarget_wash_condition', 'r01_split', 'target_bind', 'target_wash',
         'target_wash_condition', 'retained_components', 'tag', 'tag_condition',
         'tag_stop', 'edta', 'tag_spin', 'tag_spin_condition'),
        'Published Methods, Antibody staining and targeted tagmentation')
    g.declare_reviewed_scope(
        ('tdt', 'dctp', 'tail_condition', 'tail', 'anchor_primer', 'anchor_nts', 'anchor_kapa',
         'anchor_condition', 'anchor', 'preamp_enzyme', 'preamp_nts', 'preamp_primer0',
         'preamp_primer1', 'preamp_condition', 'preamp', 'preamp_clean_condition', 'preamp_clean'),
        'Published Methods, Preamplification of barcoded DNA/cDNA; Supplementary Table 1 Anchor, PA-F and PA-R')
    g.declare_reviewed_scope(
        ('modal_split', 'p5_adapter_mix', 'dna_ligase', 'dna_ligation_buffer',
         'dna_adapter2', 'dna_adapter_clean', 'dna_adapter_clean_condition',
         *(name + '_' + step for name in ('dna', 'rna') for step in (
             'digest1', 'digest1_enzyme', 'digest1_condition', 'clean1', 'clean1_condition',
             'second_pcr', 'second_pcr_enzyme', 'second_pcr_nts', 'second_pcr_primer0',
             'second_pcr_primer1', 'second_pcr_condition', 'clean2', 'clean2_condition', 'digest2',
             'digest2_condition', 'cut_0', 'clean3', 'clean3_condition')), 'dna_cut_1'),
        'Published Methods, Endonuclease digestion and second adapter tagging; Supplementary Table 1 P5 adapters')
    g.declare_reviewed_scope(
        ('dna_index_enzyme', 'dna_index_nts', 'dna_index_primer0', 'dna_index_primer1',
         'dna_index_q5_buffer', 'dna_index_water', 'dna_index_condition', 'dna_index',
         'dna_final_clean_condition', 'dna_final_clean'),
        'Published Methods, Indexing PCR and sequencing; Supplementary Table 1 P5XX and P7XX')
    g.add_source_item(SourceItem(
        'final_vor', 'Final published Methods',
        'Reviewed 2026-12-20 from the user-supplied Nature Methods PDF (user_bai_s41592-025-02632-3.pdf). '
        'Its Methods match the associated manuscript PMC12182908 in every procedural sentence checked '
        '(barcode-plate and adapter annealing, transposome assembly, fixation, damage labeling, targeted '
        'tagmentation, RT, R02/R03 ligation, lysis, TdT tailing, anchor extension, preamplification, '
        'SbfI/FokI digestion, second adapter tagging, indexing, NovaSeq X 100+8+8+100) apart from copy '
        'editing. The supplied MOESM3 is byte-identical to the workbook already read. The Paired-Tag and '
        'SIMPLE-seq citations attribute steps whose complete recipes the Methods print.'))
    g.cover_source_item(SourceCoverage('final_vor', 'modelled', 'dna_library'))
    g.add_source_item(SourceItem(
        'pending', 'Final library assembly and read geometry',
        'Earlier modelling gap: the DNA and RNA library endpoints had a placeholder for the insert, '
        'the R01/R02/R03 barcodes and the linkers.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'rna_library'))
    return g

PAGE_FILE = 'paired-damage-seq.html'

DNA_OMIT = frozenset({'tag_stop', 'tag_spin', 'pool_r01', 'r01_pool_spin', 'block_r02', 'pool_r02',
                      'block_r03', 'pool_r03', 'sublibrary', 'lysate_clean', 'preamp_clean',
                      'modal_split', 'dna_clean1', 'dna_clean2', 'dna_adapter_clean',
                      'dna_final_clean', 'dna_load'})
RNA_OMIT = frozenset({'rna_clean1', 'rna_clean2', 'rna_clean3', 'rna_tag_clean',
                      'rna_index_carry_components', 'rna_final_clean', 'rna_load'})


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
    dna_lib = graph.sequencing['dna_library'].library
    starts = read2_barcode_starts(dna_lib)
    parts = [
        head(TITLE), '<main class="wrap" data-protocol-complete="true">', f'<h1>{TITLE}</h1>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        info('<a href="https://doi.org/10.1038/s41592-025-02632-3">Bai et al., Nature Methods (2025)</a>. '
             'HeLa nuclei, Methods and Supplementary Table 1. INFERRED: the library molecules are '
             'assembled from the printed oligos; one representative barcode member, the zero-phase R03 '
             'member, the P5 adapter member and an oligo(dT)-primed cDNA are drawn. Standard Illumina '
             'sequencing primers are inferred. <a href="#sequencing-readout">Jump to the readout</a>.'),
        '<p>Fpg and Endo IV process oxidative lesions, and repair synthesis marks the sites with '
        'biotin-dU. An anti-biotin antibody tethers protein A-Tn5, which joins a tube-specific R01 '
        'barcode (BC1) to nearby DNA. Reverse transcription gives RNA in the same nuclei the same '
        'BC1. Two split-pool ligation rounds add BC2 and BC3 to both. After lysis, poly(C) tailing '
        'and Anchor extension give every molecule common PCR handles. The amplified mixture is '
        'divided: one tube becomes the DNA damage library and the other the transcriptome library.</p>',
        '<h2>Damage-derived DNA library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'dna_library', stop_steps=frozenset({'retained_components'}), omit_unchanged=DNA_OMIT),
            caption='INFERRED — from targeted tagmentation to the indexed DNA library'),
        '<h2>Transcript-derived library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'rna_library', stop_steps=frozenset({'modal_split'}), omit_unchanged=RNA_OMIT),
            caption='INFERRED — RNA tube, from the preamplified mixture shared with the DNA tube to the indexed library'),
        '<details><summary>PCR primer contact on the first preamplification copy</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Full DNA preparation, including damage labelling, washes and aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'dna_library')), '</details>',
        '<details><summary>Full RNA-tube preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rna_library', stop_steps=frozenset({'modal_split'}))),
        '</details>',
        info('The published Read 2 barcode windows differ from the positions given by the printed '
             'BC2 and BC3 oligo lengths.'),
        '<details><summary>Published Read 2 barcode-window discrepancy</summary>',
        render_annotations(graph, AnnotationSlot.INTRO), '</details>',
        '<section id="sequencing-readout" class="sequencing-run">', '<h2>Sequencing readout</h2>',
        f'<p>In both libraries Read 1 maps the genomic or transcript-derived sequence. Read 2 begins '
        f'with the ten random R03 bases and reads BC3, BC2 and BC1 from cycles {starts[0]}, {starts[1]} '
        f'and {starts[2]} (zero-phase R03 member; the 0–3-base phase block delays BC2 and BC1). '
        f'The three barcodes assign the DNA and RNA reads to the same nucleus.</p>',
        '<h3>Damage-derived DNA library</h3>',
        SequencingReadout('dna_library', caption='INFERRED — P5-ligated FokI end and P7XX end; '
                          'Read 1 starts at the Anchor G').render_library(graph),
        '<h3>Transcript-derived library</h3>',
        SequencingReadout('rna_library', caption='INFERRED — N5 tagmentation end and P7XX end; '
                          'oligo(dT)-primed member').render_library(graph),
        '</section>',
        '</main>',
    ]
    return '\n'.join(parts)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from zipfile import ZipFile
    from xml.etree import ElementTree as E
    c=Check();g=protocol_graph()
    c('pMENTswholemodeledpolymerretainsadditionalddC',''.join(s.top for s in g.materials['pments'].state.strands['oligo'].segs),ME_RC+'C')
    c('LoadedMEinventoryretainsadditionalddC',''.join(s.top for s in tn5_duplex().strands['pments'].segs),ME_RC+'C')
    c('SourcepMENTsterminalmodifiedbaseposition',g.materials['pments'].chemical_state['additional_terminal_modified_base'],(len(ME_RC),'ddC'))
    c('Bothlabelingcatalystscoadded',[p.material for p in g.steps['incise'].inputs if p.role==R.CATALYST],['fpg','endoiv'])
    c('Selectedrepairpoolretainsbiotin-dU',g.materials['biotin_nts'].chemical_state['nucleotides'],('dATP','dCTP','dGTP','biotin-dUTP'))
    c('Loadedstockexplicitselectedaliquot',g.steps['loaded_split'].inputs[0].material,'loaded_stock')
    c('Unusedloadedstocknotconsumed',g.terminals['loaded_remainder'].disposition,Disposition.UNRESOLVED)
    c('Tagmentusesproducedsame-stockcomponents',[p.material for p in g.steps['tag'].inputs if p.role in{R.CATALYST,R.STRUCTURAL}],['retained_tn5','retained_adapter'])
    c('RTconsumessourcemolecularnucleotides',[(i.material,i.role)for i in g.steps['rt'].inputs if i.material=='rt_nts'],[('rt_nts',R.STRUCTURAL)])
    c('RTaftertagmentpelleting',g.steps['rt'].inputs[0].material,'tag_spin_kept')
    c('ActualR01poolusesproducedparallelpreparation',[p.material for p in g.steps['pool_r01'].inputs],['rt_product','other_r01_ready'])
    c('Modalbranchisphysicalaliquotnotpurification',g.steps['modal_split'].kind,S.SPLIT)
    c('DNAbranchSbfIbeforeFokI',g.steps['dna_digest1'].inputs[1].material,'dna_digest1_enzyme')
    c('RNAroutetagmentssourcetaggedcDNA',g.steps['rna_tagment'].inputs[0].material,'rna_clean3_kept')
    stock = g.materials['p5_adapter_mix'].state
    c('Each P5-family opposite strand keeps the exact partial-length Table 1 body',
      tuple(''.join(part.top for part in stock.strands[key].segs)
            for key in ('P5 reverse', 'P5H reverse')),
      (P5_BOTTOM, P5H_BOTTOM))
    # Assembled molecules carry the printed oligos through every handoff.
    rounds = g.materials['ligate_r03_product'].state.strands['Damage-derived DNA']
    c('R03-ligated DNA strand reproduces the printed R03, R02 and DNA_#01 bodies',
      (''.join(p.top for p in rounds.segs[:4]), ''.join(p.top for p in rounds.segs[4:7]),
       ''.join(p.top for p in rounds.segs[7:12])),
      (R03.replace('AAACAAAC', 'N' * 8), R02[7:].replace('AAACAAAC', 'N' * 8), DNA1.replace(R01_CODES[0], 'NNNN')))
    dna_lib, rna_lib = (g.sequencing[k].library for k in ('dna_library', 'rna_library'))
    c('DNA library ends are the printed P5XX and P7XX orders',
      (dna_lib.top().startswith(P5_INDEX.replace('*', '')), dna_lib.top().endswith(revcomp(P7_INDEX))), (True, True))
    c('RNA library ends are the printed N5XX and P7XX orders',
      (rna_lib.top().startswith(N5_INDEX), rna_lib.top().endswith(revcomp(P7_INDEX))), (True, True))
    c('FokI overhang is the Anchor G, the Anchor H and two genomic bases', foki_cut()[1] - foki_cut()[0], 4)
    c('Both libraries carry the three cell barcodes once',
      [[seg.feature.id for seg in lib if seg.feature and seg.feature.role == 'cell_barcode'] for lib in (dna_lib, rna_lib)],
      [['pds_bc1', 'pds_bc2', 'pds_bc3']] * 2)
    computed = [read2_barcode_starts(dna_lib, phase) for phase in R03_PHASE]
    c('Read 2 barcode starts from the printed oligos (phase 0 and 3)', computed, [(11, 49, 88), (11, 52, 91)])
    c('Published BC1 window conflicts with the printed oligos (registered discrepancy)',
      any(lo <= computed[0][2] <= hi for lo, hi in PUBLISHED_READ2_WINDOWS[2:]), False)
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41592-025-02632-3_41592_2025_2632_MOESM3_ESM.xlsx'
    if have(c,Source(path,'https://doi.org/10.1038/s41592-025-02632-3')):
        with ZipFile(path)as z:
            shared=[''.join(e.itertext())for e in E.fromstring(z.read('xl/sharedStrings.xml'))]
            for name,seq in [('pMENTs','5Phos/'+ME_RC+'ddC'),('DNA1','/5Phos/'+DNA1),('RTT','/5Phos/'+RT_T),('RTN','/5Phos/'+RT_N),('TSO',TSO),('Anchor',ANCHOR),('R02',R02),('R03',R03),('LinkerR02',LINK2),('BlockerR02',BLOCK2),('LinkerR03',LINK3),('QuencherR03',QUENCH3),('AdaptorA',ADAPTER_A),('P5top',P5_TOP),('P5bottom','5Phos/'+P5_BOTTOM),('P5Htop',P5H_TOP),('P5Hbottom','5Phos/'+P5H_BOTTOM),('PA-F',PA_F),('PA-R',PA_R),('P5',P5_INDEX),('N5',N5_INDEX),('P7',P7_INDEX)]:c('Wholepublishedsourceordering '+name,seq in shared,True)
    c('Selected source scope satisfies publication requirements',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
