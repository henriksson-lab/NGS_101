"""CRISP-seq: MARS-seq single-cell transcriptomes with a parallel UGI-seq guide-identifier library.

The defining Cell 2016 STAR Methods print the UGI cassette oligo, the UGI ligation adaptor,
the second RT UGI primer, the barcoded intermediate PCR forward primer and the P7_Rd2 reverse
primer. They delegate cell capture, first-strand barcoding, T7 amplification, the transcriptome
library and the final PCR to Jaitin et al. 2014 (MARS-seq). Those delegated components come
from the 2014 Science supplement (Tables S7/S8, Fig. S2, Supplementary Methods), with the RT1
barcode/RMT lengths taken from the CRISP-seq processing section (inferred; see below).
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, Scene, Segment, feature, oligo, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as S,
                            Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from page import head, info
import illumina as il
import seqprimers as sp

PAGE_FILE = 'chem.html'
TITLE = 'CRISP-seq — MARS-seq transcriptomes with a parallel guide-identifier (UGI-seq) library'
NOTE = '01_crisp_seq.html'
SOURCE_FILE = 'CELL2016.pdf.txt'
DOI = 'https://doi.org/10.1016/j.cell.2016.11.039'
SOURCE = ('Jaitin et al., Cell 167:1883–1896 (2016), DOI 10.1016/j.cell.2016.11.039; '
          'STAR Methods pp. e2–e5 (UGI cloning, CRISP-seq library preparation, UGI-seq processing)')
MARS14 = ('Jaitin et al., Science 343:776 (2014), Supplementary Material cited by the CRISP-seq '
          'Methods for MARS-seq: Tables S7–S8, Fig. S2 and Supplementary Methods')
AUTHORITY = SOURCE + '; ' + MARS14
MARS14_DIR = 'mars-seq__10.1126+science.1247651'
MARS14_TABLE = 'scg_jaitin-sm.pdf.txt'   # MANIFEST: Science's own Tables S7–S9 extract

# --- CRISP-seq printed oligos (STAR Methods tables, pp. e3 and e4) -------------------
UGI_CODING_OLIGO = 'ctccctttgggccgcctcCCCGCGTCGACGGATCCNNNNNNNNGacttacaaggcagctgtaga'
WPRE_END = 'CTCCCTTTGGGCCGCCTC'           # 5′ homology arm of the UGI coding oligo
UGI_FLANK = 'CCCGCGTCGACGGATCC'           # BamHI-site flank 5′ of the UGI
DOWNSTREAM = 'GACTTACAAGGCAGCTGTAGA'      # G + 3′ homology arm
ADAPTER = 'ATGATCAAGCGACCACCGAG'          # UGI ligation adaptor, 5′ phosphate / 3′ C3
RT_UGI = 'CTCGGTGGTCGCTTGATCAT'           # second RT UGI primer
FWD_HANDLE = 'CTACACGACGCTCTTCCGATCT'     # partial Read 1 handle of the barcoded forward primer
FWD_ARM = 'TCCCCGCGTCGACGGATC'            # binding arm of the barcoded forward primer
FWD_PRINTED = FWD_HANDLE + 'NNNNNXXXX' + FWD_ARM
P7_RD2 = il.P7 + il.TRUSEQ_READ2          # printed P7_Rd2 PCR reverse (CRISP-seq and 2014 S7)
UGI_PROCESSING_PRIMER = 'TCCCCGCGTCGACGGATCC'

# --- Delegated MARS-seq 2014 components (Table S7/S8) --------------------------------
SPACER = 'CGATTGAGGCCGG'
T7 = 'TAATACGACTCACTATAGGG'
LEADER = 'GC'
HANDLE = 'GACGTGTGCTCTTCCGATCT'           # RT1 partial Read 2 handle
RT1_CONSTANT = SPACER + T7 + LEADER + HANDLE
CB_NT, UMI_NT = 7, 8                      # CRISP-seq UGI-seq processing (cell 7 bp, RMT 8 bp)
POOL = 'GACT'                             # representative lig_NNNX4_ix1
POOL_RANDOM_NT = 3
LIG = 'AGATCGGAAGAGCGTCGTGTAG'
RT2_PRINTED = 'TCTAGCCTTCTCGCAGCACATC'    # Table S7 as printed
RT2_ORIENTED = RT2_PRINTED[::-1]          # read right to left = revcomp(LIG)
P5_RD1 = il.NEBNEXT_UNIVERSAL_PRIMER      # Table S7 P5_Rd1 PCR forward; also CRISP-seq Indel-seq table

# --- Indel-seq (CRISP-seq STAR Methods p. e6), Cebpb pair shown -------------------------
INDEL_RD1_TAIL = 'ACACGACGCTCTTCCGATCT'
INDEL_RD2_TAIL = 'CTGGAGTTCAGACGTGTGCTCTTCCGATCT'
INDEL_PRIMERS = {'Cebpb': ('CCTGGTAGCCCAGGTAGGC', 'TCTCCGACCTCTTCGCCG'),
                 'Itgam': ('TGTCTGGTTAACAGCCTTTG', 'CCATTTCCCATCCTAACTTC')}
INDEL_P7_HEAD = il.P7
INDEL_P7_TAIL = 'GTGACTGGAGTTCAGACGTGTGCT'
INDEL_P7_PRINTED = INDEL_P7_HEAD + 'XXXXXXX' + INDEL_P7_TAIL

for _check, _why in (
        (WPRE_END + UGI_FLANK + 'N' * 8 + DOWNSTREAM == UGI_CODING_OLIGO.upper(),
         'UGI cassette parts must reassemble the printed coding oligo'),
        (RT_UGI == revcomp(ADAPTER), 'second RT UGI primer must be the adaptor reverse complement'),
        ((WPRE_END + UGI_FLANK)[:-1].endswith(FWD_ARM), 'forward arm must match the cassette 5′ of the UGI'),
        (UGI_PROCESSING_PRIMER == FWD_ARM + 'C', 'processing primer is the arm plus the next cassette base'),
        (RT2_ORIENTED == revcomp(LIG), 'oriented RT2 must pair with the ligation handle'),
        (P5_RD1.endswith(FWD_HANDLE) and FWD_HANDLE == RT2_ORIENTED,
         'P5_Rd1 must end in the forward-primer handle'),
        (il.TRUSEQ_READ2.endswith(HANDLE), 'RT1 handle is the 3′ end of TruSeq Read 2'),
        (il.TRUSEQ_READ1.endswith(INDEL_RD1_TAIL) and il.TRUSEQ_READ2.endswith(INDEL_RD2_TAIL)
         and INDEL_P7_TAIL + INDEL_RD2_TAIL[len(INDEL_P7_TAIL) - 4:] == il.TRUSEQ_READ2,
         'Indel-seq tails and the i7 primer must rebuild TruSeq Read 1/2')):
    if not _check:
        raise ValueError(_why)

CELL = feature('cell_barcode_well', 'cell_barcode', 'whitelist',
               whitelist='MARS-seq RT1 well-barcode set used by the study (not printed)')
UMI = feature('umi', 'umi', 'random', note='random molecular tag (RMT)')
UGI = feature('ugi', 'guide_barcode', 'whitelist',
              whitelist='UGI–gRNA pairs assigned by Sanger sequencing of each vector')
PLATE = feature('plate_barcode', 'sample_index', 'unknown',
                note='XXXX of the barcoded forward primer; members not printed')
POOL_BC = feature('pool_barcode', 'sample_index', 'fixed',
                  note='Representative 2014 Table S8 ix1 adapter; members used here not printed')


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


def ph(name, text, length=None, **kw):
    return Segment(name, text, placeholder=True, length_bp=length, **kw)


def rna(s):
    return s.replace('T', 'U')


# --- molecules ---------------------------------------------------------------------
def rt1_parts():
    return [seg('5′ spacer', SPACER, inferred=True), seg('T7 promoter', T7, 't7', inferred=True),
            seg('transcribed leader', LEADER, inferred=True),
            seg('partial Read 2 handle', HANDLE, 'r2', inferred=True),
            ph('cell barcode', 'N' * CB_NT, tag='cbc', feature=CELL, inferred=True),
            ph('UMI', 'N' * UMI_NT, tag='umi', feature=UMI, inferred=True),
            seg('oligo(dT)', 'T' * 20, inferred=True), ph('anchor N', 'N', 1, inferred=True)]


def sense_parts():
    """The fluorophore–WPRE–UGI transcript region, sense orientation, without poly(A)."""
    return [ph('fluorophore–WPRE transcript body', 'N' * 12, note='Fluorophore coding region and WPRE; the aRNA 3′ end lies somewhere in it'),
            seg('WPRE 3′ end', WPRE_END), seg('UGI 5′ flank', UGI_FLANK),
            ph('UGI', 'N' * 8, tag='cbc', feature=UGI),
            seg('UGI 3′ flank', DOWNSTREAM),
            ph('3′ UTR to poly(A) site', 'N' * 12, note='372 bp from the UGI to the SV40 '
               'poly(A) signal; vector sequence not printed')]


def antisense(parts):
    return [Segment(p.name + ' (antisense)', p.top if p.placeholder else revcomp(p.top), p.tag,
                    placeholder=p.placeholder, length_bp=p.length_bp, feature=p.feature,
                    inferred=p.inferred, note=p.note) for p in reversed(parts)]


def mrna_scene():
    sc = Scene()
    sc.strand('UGI transcript', [Segment(p.name, rna(p.top) if not p.placeholder else p.top, p.tag,
                                         placeholder=p.placeholder, length_bp=p.length_bp,
                                         feature=p.feature, note=p.note) for p in sense_parts()]
              + [seg('poly(A) tail', 'A' * 20)], label='Polyadenylated fluorophore transcript carrying the UGI')
    return sc


def first_cdna_parts():
    return rt1_parts() + antisense(sense_parts())


def first_strand_scene():
    sc = Scene()
    sc.strand('first-strand cDNA', first_cdna_parts(),
              label='INFERRED — barcoded first-strand cDNA (RT1 per Jaitin 2014; 7-nt cell barcode, 8-nt UMI)')
    return sc


def duplex_scene():
    return Scene.duplex(first_cdna_parts(), label='INFERRED — double-stranded cDNA with a complete T7 promoter')


def arna_parts():
    parts = first_cdna_parts()
    t7 = [p.name for p in parts].index('T7 promoter')
    body = [Segment(p.name, rna(p.top) if not p.placeholder else p.top, p.tag, placeholder=p.placeholder,
                    length_bp=p.length_bp, feature=p.feature, inferred=p.inferred, note=p.note)
            for p in parts[t7 + 1:]]
    return [seg('transcribed GGG', 'GGG', 't7', inferred=True), *body]


def arna_scene(label='INFERRED — antisense aRNA from T7 transcription'):
    sc = Scene()
    sc.strand('aRNA', arna_parts(), mod3='OH', label=label)
    return sc


def ugi_adapter_scene():
    sc = Scene()
    sc.strand('adapter', [seg('UGI ligation adaptor', ADAPTER, 'r1')], mod5='phosphate',
              mod3='C3 spacer', label='UGI ligation adaptor (5′ phosphate, 3′ C3 blocker)')
    return sc


def ugi_ligation_geometry():
    sc = ugi_adapter_scene()
    parts = arna_parts()
    sc.strand('ligatable aRNA', parts, mod3='OH', label='INFERRED — unfragmented aRNA with its 3′ hydroxyl')
    sc.ligation_end('adapter', 'UGI ligation adaptor', kind='single-strand', polarity='5-prime',
                    text='adaptor 5′ phosphate')
    sc.ligation_end('ligatable aRNA', parts[-1].name, kind='single-strand', polarity='3-prime',
                    owner='substrate', text='aRNA 3′ hydroxyl')
    return AdapterLigationGeometry.known(
        'single-strand', sc,
        statement='T4 RNA ligase I joins the aRNA 3′ hydroxyl to the 5′ phosphate of the UGI '
                  'adaptor; the 3′ C3 blocker prevents adaptor concatemers.')


def ugi_ligated_scene():
    sc = Scene()
    parts = arna_parts()
    sc.strand('UGI aRNA–adaptor', [*parts, seg('UGI ligation adaptor', ADAPTER, 'r1')], mod3='C3 spacer',
              label='INFERRED — aRNA joined to the UGI adaptor (DNA)')
    sc.junction('UGI aRNA–adaptor', parts[-1].name, 'UGI ligation adaptor', 'RNA 3′–adaptor 5′ phosphodiester')
    return sc


def rc_copy(parts):
    out = []
    for p in reversed(parts):
        top = p.top if p.placeholder else revcomp(p.top.replace('U', 'T'))
        name = p.name[:-len(' (antisense)')] if p.name.endswith(' (antisense)') else p.name + ' (copy)'
        out.append(Segment(name, top, p.tag, placeholder=p.placeholder, length_bp=p.length_bp,
                           feature=p.feature, inferred=p.inferred, note=p.note))
    return out


def ugi_cdna_parts():
    return [seg('second RT UGI primer', RT_UGI, 'r1'), *rc_copy(arna_parts())]


def ugi_cdna_scene():
    sc = Scene()
    sc.strand('UGI cDNA', ugi_cdna_parts(), label='INFERRED — sense cDNA primed on the UGI adaptor')
    return sc


def forward_construct():
    return Construct([seg('partial Read 1 handle', FWD_HANDLE, 'r1'),
                      ph('random N5', 'N' * 5, 5, note='Printed random bases; no stated function'),
                      ph('plate barcode', 'N' * 4, tag='idx', feature=PLATE),
                      seg('UGI-flank binding arm', FWD_ARM)], name='Barcoded PCR forward')


def p7_construct():
    return Construct([seg('P7', il.P7, 'p7'), seg('TruSeq Read 2', il.TRUSEQ_READ2, 'r2')], name='P7_Rd2 PCR reverse')


def p5_construct():
    return Construct([seg('P5', il.P5, 'p5'), seg('TruSeq Read 1 (non-P5 part)', il.TRUSEQ_READ1[4:], 'r1')],
                     name='P5_Rd1 PCR forward')


def ugi_p7_extension():
    return PrimerExtension(Construct(ugi_cdna_parts(), name='UGI cDNA'), p7_construct(), len(HANDLE),
                           'The 3′ 20 nt of P7_Rd2 pair with the copied RT1 handle at the cDNA 3′ end.')


def ugi_forward_extension():
    return PrimerExtension(ugi_p7_extension().product('P7 daughter'), forward_construct(), len(FWD_ARM),
                           'The forward-primer arm pairs with the antisense copy of the cassette just '
                           '5′ of the UGI and copies through the UGI to P7.')


def _copied_tail():
    """Sense copy of the poly(A)-proximal RT1 interval and the P7_Rd2 end, with clean labels."""
    return [ph('anchor N (copy)', 'N', 1, inferred=True), seg('oligo(dT) (copy)', 'A' * 20, inferred=True),
            ph('UMI (copy)', 'N' * UMI_NT, tag='umi', feature=UMI, inferred=True),
            ph('cell barcode (copy)', 'N' * CB_NT, tag='cbc', feature=CELL, inferred=True),
            seg('TruSeq Read 2 (copy)', revcomp(il.TRUSEQ_READ2), 'r2'), seg('P7 (copy)', il.P7_RC, 'p7')]


def _same_strand(clean, derived):
    if not PrimerExtension.matches_reference(clean, derived):
        raise ValueError(f'{clean.name}: labelled construct differs from the computed primer extension')
    return clean


def ugi_intermediate():
    sense = {p.name: p for p in sense_parts()}
    clean = Construct([*forward_construct(), seg('UGI 5′ flank (last base)', UGI_FLANK[-1]), sense['UGI'],
                       sense['UGI 3′ flank'], sense['3′ UTR to poly(A) site'], *_copied_tail()],
                      name='Plate-barcoded UGI amplicon')
    return _same_strand(clean, ugi_forward_extension().product())


def ugi_library():
    head_ = [seg('P5', il.P5, 'p5'), seg('TruSeq Read 1 (from P5_Rd1)', il.TRUSEQ_READ1[4:-len(FWD_HANDLE)], 'r1')]
    return Construct([*head_, *ugi_intermediate()], name='INFERRED — UGI-seq library')


# --- transcriptome (MARS-seq) branch ----------------------------------------------
def fragment_parts():
    parts = arna_parts()
    anchor = [p.name for p in parts].index('anchor N')
    return [*parts[:anchor + 1], ph('antisense transcript 3′ region', 'N' * 12, note='Antisense copy of the transcript 3′ region up to the fragmentation site')]


def fragment_scene():
    sc = Scene()
    sc.strand('aRNA fragment', fragment_parts(), mod3='OH',
              label='INFERRED — tag-retaining aRNA 3′-end fragment (any polyadenylated transcript)')
    return sc


def pool_adapter_parts():
    return [seg('pool barcode', POOL, 'idx', feature=POOL_BC),
            ph('adapter random bases', 'N' * POOL_RANDOM_NT, POOL_RANDOM_NT), seg('ligation/RT2 handle', LIG, 'r1')]


def pool_adapter_scene():
    sc = Scene()
    sc.strand('adapter', pool_adapter_parts(), mod5='phosphate', mod3='C3 spacer',
              label='INFERRED — pool-barcoded MARS-seq ligation adapter (Table S8 ix1 shown)')
    return sc


def pool_ligation_geometry():
    sc = pool_adapter_scene()
    parts = fragment_parts()
    sc.strand('ligatable fragment', parts, mod3='OH', label='INFERRED — fragment with a ligatable 3′ hydroxyl')
    sc.ligation_end('adapter', 'pool barcode', kind='single-strand', polarity='5-prime', text='adapter 5′ phosphate')
    sc.ligation_end('ligatable fragment', parts[-1].name, kind='single-strand', polarity='3-prime',
                    owner='substrate', text='RNA 3′ hydroxyl')
    return AdapterLigationGeometry.known(
        'single-strand', sc, statement='T4 RNA ligase I joins the fragment 3′ hydroxyl to the adapter '
                                       '5′ phosphate (Jaitin 2014 Fig. S2, step 8).')


def pool_ligated_scene():
    sc = Scene()
    parts = fragment_parts()
    sc.strand('tagged fragment', [*parts, *pool_adapter_parts()], mod3='C3 spacer',
              label='INFERRED — fragment joined to the pool adapter')
    sc.junction('tagged fragment', parts[-1].name, 'pool barcode', 'RNA 3′–adapter 5′ phosphodiester')
    return sc


def gene_cdna_parts():
    rt2 = seg('RT2 (Table S7 read 5′→3′)', RT2_ORIENTED, 'r1', inferred=True)
    return [rt2, *rc_copy(pool_adapter_parts()[:2]), *rc_copy(fragment_parts())]


def gene_cdna_scene():
    sc = Scene()
    sc.strand('gene cDNA', gene_cdna_parts(), label='INFERRED — RT2 cDNA of the tagged fragment')
    return sc


def gene_p7_extension():
    return PrimerExtension(Construct(gene_cdna_parts(), name='gene cDNA'), p7_construct(), len(HANDLE),
                           'P7_Rd2 pairs with the copied RT1 handle at the cDNA 3′ end.')


def gene_p5_extension():
    return PrimerExtension(gene_p7_extension().product('P7 daughter'), p5_construct(), len(LIG),
                           'The 3′ 22 nt of P5_Rd1 pair with the copied adapter handle.')


def gene_library():
    clean = Construct([*p5_construct(), ph('adapter random bases (copy)', 'N' * POOL_RANDOM_NT, POOL_RANDOM_NT),
                       seg('pool barcode (copy)', revcomp(POOL), 'idx', feature=POOL_BC),
                       ph('sense transcript 3′ region', 'N' * 12, note='Transcript 3′ region from the '
                          'fragmentation site to the poly(A) tail'),
                       *_copied_tail()], name='INFERRED — MARS-seq transcriptome library')
    return _same_strand(clean, gene_p5_extension().product())


# --- Indel-seq branch -------------------------------------------------------------
I7 = feature('indel_i7', 'sample_index', 'unknown', note='Seven-base index chosen per sample; members not printed')


def locus_parts(gene='Cebpb'):
    fwd, rev = INDEL_PRIMERS[gene]
    return [seg(f'{gene} forward site', fwd), ph(f'{gene} exon around the gRNA target', 'N' * 12,
                                                  note='Genomic interval between the printed primers; indels expected here'),
            seg(f'{gene} reverse site (complement)', revcomp(rev))]


def genomic_scene():
    return Scene.duplex(locus_parts(), label='Genomic Cebpb target region in sorted cells')


def infected_scene():
    from chemdraw import complement_segments
    sc = mrna_scene()
    parts = locus_parts()
    sc.strand('Cebpb locus', parts, label='Genomic Cebpb target region (gRNA target exon)')
    sc.anneal('Cebpb locus complement', complement_segments(parts), to='Cebpb locus',
              pair=(parts[0].name + "'", parts[0].name), label='Genomic Cebpb target region')
    return sc


def indel_pcr1_primers(gene='Cebpb'):
    fwd, rev = INDEL_PRIMERS[gene]
    return (Construct([seg('partial Read 1 tail', INDEL_RD1_TAIL, 'r1'), seg(f'{gene} forward site', fwd)],
                      name=f'{gene} Indel-seq partial Rd1'),
            Construct([seg('partial Read 2 tail', INDEL_RD2_TAIL, 'r2'), seg(f'{gene} reverse site', rev)],
                      name=f'{gene} Indel-seq partial Rd2'))


def indel_pcr1_product():
    return Construct([seg('partial Read 1 tail', INDEL_RD1_TAIL, 'r1'), *locus_parts(),
                      seg('partial Read 2 tail (complement)', revcomp(INDEL_RD2_TAIL), 'r2')],
                     name='Cebpb PCR1 amplicon')


def indel_p7_construct():
    return Construct([seg('P7', il.P7, 'p7'), ph('i7 index', 'N' * 7, tag='idx', feature=I7),
                      seg('Read 2 primer part', INDEL_P7_TAIL, 'r2')], name='P7-i7-partial Rd2 reverse')


def indel_library():
    return Construct([*p5_construct(), *locus_parts(),
                      seg('TruSeq Read 2 (complement)', revcomp(il.TRUSEQ_READ2), 'r2'),
                      ph('i7 index (complement)', 'N' * 7, tag='idx', feature=I7),
                      seg('P7 (complement)', il.P7_RC, 'p7')], name='INFERRED — Cebpb Indel-seq library')


def oligos():
    yield oligo('UGI coding oligo (cassette, Gibson insert)', [seg('UGI coding oligo', UGI_CODING_OLIGO.upper())])
    yield oligo('INFERRED — RT1 (Jaitin 2014 constant part; 7-nt barcode, 8-nt UMI)', rt1_parts())
    yield oligo('UGI ligation adaptor', [seg('UGI ligation adaptor', ADAPTER)], mods='/5Phos/ … /3SpC3/')
    yield oligo('Second RT UGI primer', [seg('second RT UGI primer', RT_UGI)])
    yield oligo('Barcoded PCR forward (N5, XXXX plate barcode)', list(forward_construct()))
    yield oligo('P7_Rd2 PCR reverse', list(p7_construct()))
    yield oligo('P5_Rd1 PCR forward (Jaitin 2014 Table S7)', list(p5_construct()))
    yield oligo('INFERRED — MARS-seq ligation adapter (2014 Table S8 ix1)', pool_adapter_parts(), mods='/5Phos/ … /3SpC3/')
    yield oligo('Second RT primer as printed in 2014 Table S7', [seg('RT2', RT2_PRINTED)])
    for gene in INDEL_PRIMERS:
        f, r = indel_pcr1_primers(gene)
        yield oligo(f.name, list(f))
        yield oligo(r.name, list(r))
    yield oligo('P7-i7-partial Rd2 reverse (XXXXXXX = 7-base index)', list(indel_p7_construct()))


# --- graph -------------------------------------------------------------------------
def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')

    def cond(key, text, source=MARS14):
        return g.input(key, text, K.CONDITION, source=source)

    def clean(key, x, label, procedure, source=MARS14):
        sel = g.input(key + '_selection', procedure, K.SELECTION, source=source)
        kept = g.product(key + '_kept', label, x.kind, state=x.state)
        waste = g.product(key + '_waste', 'Supernatant and wash fractions', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste),
                changes_molecule=False, source=source)
        g.discard(waste, 'Physical bead cleanup; recovery is not quantified.')
        return kept

    infected = g.input('infected_cells', 'Cas9 myeloid cells carrying CRISP-seq vectors', K.BIOLOGICAL,
                       state=infected_scene(), primary=True, source=SOURCE)
    mrna = g.product('mrna', 'Single sorted cell in a capture well with the fluorophore–UGI transcript',
                     K.BIOLOGICAL, state=mrna_scene())
    bulk = g.product('indel_cells', 'About 4,000 sorted cells per sample for Indel-seq', K.BIOLOGICAL,
                     state=genomic_scene())
    g.react('sort_cells', 'Sort single cells into capture wells and bulk cells for the editing check',
            S.SPLIT, ((infected, R.TEMPLATE),), (mrna, bulk), changes_molecule=False, source=SOURCE)
    rt1 = g.input('rt1', 'INFERRED — barcoded poly(T) RT1 primer in the capture well', K.OLIGO,
                  state=Construct(rt1_parts(), name='RT1'), inferred=True, source=MARS14)
    sscript = g.input('superscript', 'SuperScript III reverse transcriptase', K.CATALYST, source=MARS14)
    first = g.product('first_cdna', 'Barcoded first-strand cDNA', K.MOLECULAR, state=first_strand_scene(),
                      inferred=True)
    g.react('rt1_step', 'Reverse transcription writes the cell barcode and UMI onto each poly(A) RNA',
            S.REVERSE_TRANSCRIPTION,
            ((mrna, R.TEMPLATE), (rt1, R.STRUCTURAL), (sscript, R.CATALYST),
             (cond('rt1_condition', '42 °C 2 min, 50 °C 50 min, 85 °C 5 min'), R.CONDITION)),
            (first,), source=SOURCE + '; ' + MARS14)
    peers = g.input('peer_wells', 'First-strand cDNA from the other barcoded wells', K.MOLECULAR,
                    state=first.state, source=SOURCE)
    pooled = g.product('pooled_cdna', 'Pooled barcoded cDNA', K.MOLECULAR, state=first.state)
    g.react('pool_wells', 'Pool barcoded wells', S.POOL, ((first, R.TEMPLATE), (peers, R.TEMPLATE)),
            (pooled,), changes_molecule=False, source=SOURCE)
    exo = g.input('exo_i', 'Exonuclease I', K.CATALYST, source=MARS14)
    digested = g.product('exo_cdna', 'cDNA after free RT1 primers are hydrolysed', K.MOLECULAR,
                         state=first.state)
    g.react('exo_digest', 'Exonuclease I hydrolyses unextended RT1 primers', S.DIGESTION,
            ((pooled, R.TEMPLATE), (exo, R.CATALYST), (cond('exo_condition', '37 °C 30 min, then 80 °C 10 min'), R.CONDITION)),
            (digested,), changes_molecule=False, source=MARS14)
    cdna = clean('cdna_cleanup', digested, 'SPRI-recovered pooled cDNA', '1.2× SPRI beads')
    ss_mix = g.input('second_strand_mix', 'NEB second-strand synthesis kit', K.CATALYST, source=MARS14)
    ds = g.product('ds_cdna', 'Double-stranded cDNA', K.MOLECULAR, state=duplex_scene())
    g.react('second_strand', 'Second-strand synthesis completes the T7 promoter', S.EXTENSION,
            ((cdna, R.TEMPLATE), (ss_mix, R.CATALYST), (cond('ss_condition', '16 °C 2.5 h'), R.CONDITION)),
            (ds,), source=MARS14)
    ds = clean('ds_cleanup', ds, 'SPRI-recovered double-stranded cDNA', '1.4× SPRI beads')
    t7 = g.input('t7_polymerase', 'T7 RNA polymerase (NEB HiScribe T7 High Yield kit)', K.CATALYST, source=MARS14)
    ivt = g.product('arna_ivt', 'T7 transcription mixture with antisense aRNA', K.MOLECULAR, state=arna_scene())
    g.react('ivt', 'T7 in vitro transcription copies each barcoded cDNA into many antisense RNAs',
            S.TRANSCRIPTION, ((ds, R.TEMPLATE), (t7, R.CATALYST),
                              (cond('ivt_condition', '37 °C overnight'), R.CONDITION)),
            (ivt,), source=SOURCE + '; ' + MARS14)
    dnase = g.input('dnase', 'DNase I (Turbo DNase in the 2014 Methods)', K.CATALYST, source=SOURCE)
    arna0 = g.product('arna_dnase', 'aRNA after template DNA hydrolysis', K.MOLECULAR, state=ivt.state)
    g.react('dnase_step', 'DNase I hydrolyses the cDNA template', S.DIGESTION,
            ((ivt, R.TEMPLATE), (dnase, R.CATALYST), (cond('dnase_condition', '37 °C 15 min'), R.CONDITION)),
            (arna0,), changes_molecule=False, source=SOURCE + '; ' + MARS14)
    arna = clean('arna_cleanup', arna0, 'SPRI-recovered aRNA', '1.2× SPRI beads', source=SOURCE)

    gene = g.product('gene_fraction', 'Half of the aRNA for the MARS-seq library', K.MOLECULAR, state=arna.state)
    ugi = g.product('ugi_fraction', '10–12% of the aRNA for UGI-seq, not fragmented', K.MOLECULAR, state=arna.state)
    rest = g.product('arna_remainder', 'Unallocated aRNA', K.MOLECULAR, state=arna.state)
    g.react('aliquot_branches', 'Divide the aRNA between the two libraries', S.SPLIT, ((arna, R.TEMPLATE),),
            (gene, ugi, rest), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Remaining aRNA; fate not stated.'))

    # UGI-seq branch
    adapter = g.input('ugi_adapter', 'UGI ligation adaptor', K.ADAPTER, state=ugi_adapter_scene(), source=SOURCE)
    ligase = g.input('ugi_ligase', 'T4 RNA ligase I (as for the MARS-seq samples)', K.CATALYST, source=MARS14)
    ligated = g.product('ugi_ligated', 'aRNA joined to the UGI adaptor', K.MOLECULAR, state=ugi_ligated_scene(),
                        inferred=True)
    g.react('ugi_ligation', 'Ligate the UGI adaptor to the 3′ end of unfragmented aRNA', S.LIGATION,
            ((ugi, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (cond('ugi_ligation_condition', 'DMSO, ATP and PEG; 70 °C 3 min, then 22 °C 2 h'), R.CONDITION)),
            (ligated,), geometry=ugi_ligation_geometry(), source=SOURCE + '; ' + MARS14)
    ligated = clean('ugi_ligation_cleanup', ligated, 'SPRI-recovered UGI ligation product',
                    'SPRI cleanup as for the MARS-seq samples', source=SOURCE)
    rt_ugi = g.input('rt_ugi', 'Second RT UGI primer', K.OLIGO,
                     state=Construct([seg('second RT UGI primer', RT_UGI, 'r1')], name='Second RT UGI primer'),
                     source=SOURCE)
    affinity = g.input('ugi_rt_enzyme', 'AffinityScript reverse transcriptase (as for MARS-seq)', K.CATALYST, source=MARS14)
    ugi_cdna = g.product('ugi_cdna', 'Sense UGI cDNA', K.MOLECULAR, state=ugi_cdna_scene(), inferred=True)
    g.react('ugi_rt', 'The UGI primer anneals to the adaptor and copies the transcript through the cell barcode',
            S.REVERSE_TRANSCRIPTION,
            ((ligated, R.TEMPLATE), (rt_ugi, R.STRUCTURAL), (affinity, R.CATALYST),
             (cond('ugi_rt_condition', '42 °C 2 min, 50 °C 45 min, 85 °C 5 min'), R.CONDITION)),
            (ugi_cdna,), source=SOURCE + '; ' + MARS14)
    fwd = g.input('ugi_forward', 'Barcoded PCR forward primer', K.OLIGO, state=forward_construct(), source=SOURCE)
    rev = g.input('ugi_reverse', 'P7_Rd2 PCR reverse primer', K.OLIGO, state=p7_construct(), source=SOURCE)
    kapa1 = g.input('ugi_pcr_mix', 'PCR mix as in MARS-seq (KAPA ReadyMix)', K.CATALYST, source=MARS14)
    inter = g.product('ugi_pcr', 'Plate-barcoded UGI amplicon', K.MOLECULAR,
                      state=Scene.duplex(list(ugi_intermediate()), label='INFERRED — plate-barcoded UGI amplicon'),
                      inferred=True)
    contact = ugi_p7_extension()
    g.react('ugi_plate_pcr', 'Intermediate PCR adds the plate barcode and P7 around the UGI', S.PCR,
            ((ugi_cdna, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (kapa1, R.CATALYST),
             (cond('ugi_pcr_condition', '10 cycles; other conditions as in MARS-seq', source=SOURCE), R.CONDITION)),
            (inter,), source=SOURCE,
            geometry=StrandPCRGeometry(
                ugi_cdna.state, (PCRStrandContact('UGI cDNA', rev.id, contact.primer, contact.anneal_nt),),
                'P7_Rd2 pairs with the copied RT1 handle at the 3′ end of the UGI cDNA. The forward '
                'primer arm then pairs with the P7 copy just 5′ of the UGI (detail view).'))
    final_mix = g.input('ugi_final_mix', 'PCR mix as in MARS-seq (KAPA ReadyMix)', K.CATALYST, source=MARS14)
    p5 = g.input('ugi_p5', 'P5_Rd1 PCR forward primer (MARS-seq final PCR)', K.OLIGO, state=p5_construct(), source=MARS14)
    rev2 = g.input('ugi_final_reverse', 'P7_Rd2 PCR reverse primer (MARS-seq final PCR)', K.OLIGO,
                   state=p7_construct(), source=SOURCE + '; ' + MARS14)
    ugi_lib = g.product('ugi_library', 'UGI-seq library', K.LIBRARY,
                        state=Scene.duplex(list(ugi_library()), label='INFERRED — UGI-seq library'), inferred=True)
    g.react('ugi_final_pcr', 'Final MARS-seq PCR adds P5 to complete the UGI-seq library', S.PCR,
            ((inter, R.TEMPLATE), (p5, R.STRUCTURAL), (rev2, R.STRUCTURAL), (final_mix, R.CATALYST),
             (cond('ugi_final_condition', 'As in the MARS-seq final PCR; cycle number not stated', source=SOURCE), R.CONDITION)),
            (ugi_lib,), source=SOURCE + '; ' + MARS14,
            geometry=PCRGeometry.exact(
                ugi_intermediate(), PCRPrimer('P5_Rd1 PCR forward', P5_RD1, anneal_nt=len(FWD_HANDLE)),
                PCRPrimer('P7_Rd2 PCR reverse', P7_RD2, anneal_nt=len(il.TRUSEQ_READ2)),
                statement='The 3′ 22 nt of P5_Rd1 equal the forward-primer handle; P7_Rd2 is already '
                          'at the other end of the intermediate amplicon.'))

    # MARS-seq transcriptome branch
    frag_cond = cond('fragment_condition', 'Zn²⁺ fragmentation buffer, 70 °C 3 min')
    frag = g.product('gene_fragments', 'Fragmented aRNA', K.MOLECULAR, state=fragment_scene(), inferred=True)
    g.react('gene_fragmentation', 'Fragment the transcriptome aRNA; only 3′-end fragments keep the cell tag',
            S.FRAGMENTATION, ((gene, R.TEMPLATE), (frag_cond, R.CONDITION)), (frag,), source=SOURCE + '; ' + MARS14)
    frag = clean('gene_fragment_cleanup', frag, 'SPRI-recovered aRNA fragments', '2× SPRI beads')
    pool_adapter = g.input('pool_adapter', 'INFERRED — pool-barcoded MARS-seq ligation adapter', K.ADAPTER,
                           state=pool_adapter_scene(), inferred=True, source=MARS14)
    ligase2 = g.input('gene_ligase', 'T4 RNA ligase I', K.CATALYST, source=MARS14)
    tagged = g.product('gene_ligated', 'Fragments joined to the pool adapter', K.MOLECULAR,
                       state=pool_ligated_scene(), inferred=True)
    g.react('gene_ligation', 'Ligate the pool-barcoded adapter to the fragment 3′ ends', S.LIGATION,
            ((frag, R.TEMPLATE), (pool_adapter, R.STRUCTURAL), (ligase2, R.CATALYST),
             (cond('gene_ligation_condition', 'DMSO, ATP and PEG; 70 °C 3 min, then 22 °C 2 h'), R.CONDITION)),
            (tagged,), geometry=pool_ligation_geometry(), source=SOURCE + '; ' + MARS14)
    tagged = clean('gene_ligation_cleanup', tagged, 'SPRI-recovered pool-ligation product',
                   'Ligation cleanup of the MARS-seq samples', source=SOURCE)
    rt2 = g.input('gene_rt2', 'INFERRED — MARS-seq second RT primer (Table S7 string read 5′→3′)', K.OLIGO,
                  state=Construct([seg('RT2 (Table S7 read 5′→3′)', RT2_ORIENTED, 'r1', inferred=True)],
                                  name='MARS-seq RT2'), inferred=True, source=MARS14)
    affinity2 = g.input('gene_rt_enzyme', 'AffinityScript reverse transcriptase', K.CATALYST, source=MARS14)
    gene_cdna = g.product('gene_cdna', 'RT2 cDNA of tagged fragments', K.MOLECULAR, state=gene_cdna_scene(),
                          inferred=True)
    g.react('gene_rt', 'RT2 anneals to the adapter and copies the fragment through the cell barcode',
            S.REVERSE_TRANSCRIPTION,
            ((tagged, R.TEMPLATE), (rt2, R.STRUCTURAL), (affinity2, R.CATALYST),
             (cond('gene_rt_condition', '42 °C 2 min, 50 °C 45 min, 85 °C 5 min'), R.CONDITION)),
            (gene_cdna,), source=MARS14)
    gene_cdna = clean('gene_rt_cleanup', gene_cdna, 'SPRI-recovered RT2 cDNA', '1.5× SPRI beads')
    p5g = g.input('gene_p5', 'P5_Rd1 PCR forward primer', K.OLIGO, state=p5_construct(), source=MARS14)
    p7g = g.input('gene_p7', 'P7_Rd2 PCR reverse primer', K.OLIGO, state=p7_construct(), source=SOURCE + '; ' + MARS14)
    kapa2 = g.input('gene_pcr_mix', 'KAPA ReadyMix', K.CATALYST, source=MARS14)
    gene_amp = g.product('gene_pcr', 'Amplified MARS-seq library', K.LIBRARY,
                         state=Scene.duplex(list(gene_library()), label='INFERRED — MARS-seq transcriptome library'),
                         inferred=True)
    gcontact = gene_p7_extension()
    g.react('gene_pcr_step', 'PCR adds P5 and P7 and amplifies tagged 3′-end fragments', S.PCR,
            ((gene_cdna, R.TEMPLATE), (p5g, R.STRUCTURAL), (p7g, R.STRUCTURAL), (kapa2, R.CATALYST),
             (cond('gene_pcr_condition', 'Cycle number not stated'), R.CONDITION)),
            (gene_amp,), source=SOURCE + '; ' + MARS14,
            geometry=StrandPCRGeometry(
                gene_cdna.state, (PCRStrandContact('gene cDNA', p7g.id, gcontact.primer, gcontact.anneal_nt),),
                'P7_Rd2 pairs with the copied RT1 handle; P5_Rd1 then pairs with the copied adapter '
                'handle on the P7 daughter (detail view).'))
    gene_lib = clean('gene_final_cleanup', gene_amp, 'MARS-seq transcriptome library', '0.7× SPRI beads')

    # Indel-seq: separate bulk editing check
    cells = bulk
    lysis = g.input('indel_lysis', 'Freeze–thaw, SDS, RNase and proteinase K lysis', K.CATALYST, source=SOURCE)
    gdna = g.product('indel_gdna', 'Released genomic DNA', K.MOLECULAR, state=cells.state)
    g.react('indel_extract', 'Release genomic DNA from the sorted cells', S.EXTRACTION,
            ((cells, R.TEMPLATE), (lysis, R.CATALYST),
             (cond('indel_lysis_condition', 'Three freeze–thaw cycles (37 °C / dry ice, 3 min each); 0.5% SDS 5 min; '
                   'RNase 37 °C 30 min; proteinase K and EDTA 37 °C 2 h, then 65 °C overnight', source=SOURCE),
              R.CONDITION)), (gdna,), changes_molecule=False, source=SOURCE)
    gdna = clean('indel_gdna_cleanup', gdna, 'SPRI-recovered genomic DNA', '2.5 volumes of SPRI beads', source=SOURCE)
    f1, r1 = indel_pcr1_primers()
    f1m = g.input('indel_pcr1_forward', 'Cebpb Indel-seq partial Rd1 primer', K.OLIGO, state=f1, source=SOURCE)
    r1m = g.input('indel_pcr1_reverse', 'Cebpb Indel-seq partial Rd2 primer', K.OLIGO, state=r1, source=SOURCE)
    kapa3 = g.input('indel_pcr1_mix', 'KAPA HiFi PCR mix', K.CATALYST, source=SOURCE)
    pcr1 = g.product('indel_pcr1', 'Cebpb PCR1 amplicon with partial Read 1/2 tails', K.MOLECULAR,
                     state=Scene.duplex(list(indel_pcr1_product()), label='Cebpb PCR1 amplicon'))
    g.react('indel_pcr1_step', 'PCR1 amplifies the target exon and adds partial Read 1 and Read 2 tails', S.PCR,
            ((gdna, R.TEMPLATE), (f1m, R.STRUCTURAL), (r1m, R.STRUCTURAL), (kapa3, R.CATALYST),
             (cond('indel_pcr1_condition', '5 ng gDNA, 50 µL; 98 °C 2 min; 28 × (98 °C 20 s, 60 °C 30 s, 72 °C 40 s); '
                   '72 °C 5 min', source=SOURCE), R.CONDITION)), (pcr1,), source=SOURCE,
            geometry=PCRGeometry.exact(
                Construct(locus_parts(), name='Cebpb target'),
                PCRPrimer(f1.name, f1.top(), anneal_nt=len(INDEL_PRIMERS['Cebpb'][0])),
                PCRPrimer(r1.name, r1.top(), anneal_nt=len(INDEL_PRIMERS['Cebpb'][1])),
                statement='The gene-specific 3′ parts of the printed primers flank the gRNA target exon.'))
    pcr1 = clean('indel_pcr1_cleanup', pcr1, 'SPRI-recovered PCR1 amplicon', '0.8 volumes of SPRI beads', source=SOURCE)
    p5i = g.input('indel_p5', 'P5-Rd1 forward primer', K.OLIGO, state=p5_construct(), source=SOURCE)
    p7i = g.input('indel_p7', 'P7-i7-partial Rd2 reverse primer (one index per sample)', K.OLIGO,
                  state=indel_p7_construct(), source=SOURCE)
    kapa4 = g.input('indel_pcr2_mix', 'KAPA HiFi PCR mix', K.CATALYST, source=SOURCE)
    pcr2 = g.product('indel_pcr2', 'Indexed Indel-seq library', K.LIBRARY,
                     state=Scene.duplex(list(indel_library()), label='INFERRED — Cebpb Indel-seq library'))
    g.react('indel_pcr2_step', 'PCR2 adds P5, the sample index and P7', S.PCR,
            ((pcr1, R.TEMPLATE), (p5i, R.STRUCTURAL), (p7i, R.STRUCTURAL), (kapa4, R.CATALYST),
             (cond('indel_pcr2_condition', '5 ng PCR1, 20 µL; 98 °C 2 min; 2 × (98 °C 20 s, 58 °C 30 s, 72 °C 45 s); '
                   '3 × (98 °C 20 s, 65 °C 30 s, 72 °C 45 s); 72 °C 5 min', source=SOURCE), R.CONDITION)),
            (pcr2,), source=SOURCE,
            geometry=PCRGeometry.exact(
                indel_pcr1_product(), PCRPrimer('P5-Rd1 forward', P5_RD1, anneal_nt=len(INDEL_RD1_TAIL)),
                PCRPrimer('P7-i7-partial Rd2 reverse', indel_p7_construct().top(), anneal_nt=20),
                statement='P5-Rd1 ends in the partial Read 1 tail; the 3′ 20 nt of the indexed reverse '
                          'primer match the start of the partial Read 2 tail.'))
    indel_lib = clean('indel_final_cleanup', pcr2, 'Cebpb Indel-seq library', 'One volume of SPRI beads', source=SOURCE)

    plan_common = dict(primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']), acquired_roles=('Read 1', 'Read 2'),
                       read_lengths={})
    g.sequence(ugi_lib, SequencingPlan(
        library=ugi_library(), read_uses={'Read 1': 'extract', 'Read 2': 'extract'},
        limitation='The Methods report NextSeq 500 (about 4,000 reads per cell for UGI-seq) without '
                   'cycle numbers. Plate barcode, UGI, cell barcode and RMT are all extracted from reads, '
                   'so both ends are read; the read assignment follows the primer sites.', **plan_common))
    g.sequence(gene_lib, SequencingPlan(
        library=gene_library(), read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract'},
        limitation='The Methods report NextSeq 500 (60,000–80,000 reads per cell) without cycle numbers.',
        **plan_common))
    g.sequence(indel_lib, SequencingPlan(
        library=indel_library(), primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Index 1 (i7)'), unassigned_roles=('Read 2',), read_lengths={},
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'demultiplex', 'Read 2': 'include'},
        limitation='The Methods report MiSeq sequencing of samples carrying a 7-base i7 index without '
                   'cycle numbers or read mode. The index read is inferred from the per-sample index '
                   'primer; whether Read 2 was acquired is not stated.'))

    p7_daughter = Scene()
    d = ugi_p7_extension().product('P7 daughter')
    fwd_parts = list(forward_construct())
    p7_daughter.strand('P7 daughter', list(d), label='INFERRED — P7 copy of the UGI cDNA')
    g.annotate(DetailView('ugi_plate_pcr', 'INFERRED — forward-primer contact on the P7 copy',
                          'The 18-nt arm of the barcoded forward primer pairs just 5′ of the UGI on the '
                          'P7 copy; extension copies the UGI, the 3′ UTR, the UMI and the cell barcode.',
                          state=_contact_scene(d, fwd_parts, len(FWD_ARM))))
    gd = gene_p7_extension().product('P7 daughter')
    g.annotate(DetailView('gene_pcr_step', 'INFERRED — P5_Rd1 contact on the P7 copy',
                          'The P7 copy ends in the complement of the RT2 primer; the 3′ 22 nt of P5_Rd1 pair there.',
                          state=_contact_scene(gd, list(p5_construct()), len(LIG))))
    g.annotate(SourceDiscrepancy(
        'gene_rt2', 'Jaitin 2014 Table S7 prints the MARS-seq RT2 in reverse order',
        (SourceClaim('Jaitin 2014 Supplementary Table S7, second RT primer', '5′-TCTAGCCTTCTCGCAGCACATC-3′ as printed'),
         SourceClaim('Jaitin 2014 Supplementary Methods and Fig. S2 step 9',
                     'RT2 is complementary to the ligated adapter (a partial Read 1 primer)')),
        'The transcriptome branch uses the printed string read right to left, CTACACGACGCTCTTCCGATCT.',
        'Read right to left, the string is the exact reverse complement of the Table S8 adapter handle and '
        'the 3′ end of P5_Rd1; it also equals the handle of the CRISP-seq barcoded forward primer.',
        'No 2014 source prints RT2 in the reversed order; CRISP-seq does not reprint it.'))

    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), AUTHORITY)
    g.add_source_item(SourceItem(
        'unassembled_source', 'Remaining source library/input chemistry and full strand/read assembly',
        'CRISP-seq STAR Methods, CRISP-seq library preparation and UGI-seq processing; Jaitin 2014 '
        'Supplementary Material for the delegated MARS-seq steps.'))
    g.cover_source_item(SourceCoverage(
        'unassembled_source', 'modelled', 'ugi_library',
        'Reviewed 2026-12-23. Both libraries are assembled from the printed CRISP-seq oligos and the '
        'delegated Jaitin 2014 Table S7/S8 oligos and Fig. S2 order. RT1 uses the 2014 constant part with '
        'the 7-nt cell barcode and 8-nt RMT reported by the CRISP-seq processing section (inferred).'))
    g.add_source_item(SourceItem(
        'rt1_version', 'RT1 barcode and RMT lengths in the 2016 capture plates',
        'CRISP-seq UGI-seq processing extracts a 7-bp cell barcode and 8-bp RMT; Jaitin 2014 Table S7 '
        'prints a 6-nt barcode and 4-nt RMT with the same constant part.'))
    g.cover_source_item(SourceCoverage(
        'rt1_version', 'modelled', 'rt1',
        'The constant T7/partial Read 2 part is identical in the 2014 Table S7 RT1 and the later MARS-seq2.0 '
        'RT1 set; the barcode and RMT lengths follow the CRISP-seq processing text. The primer is drawn '
        'inferred; the 2016 well-barcode members are not printed.'))
    g.add_source_item(SourceItem(
        'pool_adapter_version', 'Pool-barcoded ligation adapter of the transcriptome library',
        'CRISP-seq delegates the transcriptome ligation to Jaitin 2014; Table S8 prints eight '
        'N3-plus-4-base pool adapters.'))
    g.cover_source_item(SourceCoverage(
        'pool_adapter_version', 'modelled', 'pool_adapter',
        'Drawn from Table S8 (ix1 shown) and marked inferred: CRISP-seq does not reprint the adapter set '
        'and the later MARS-seq2.0 set uses five random bases.'))
    return g


def _contact_scene(template, primer_parts, anneal_nt):
    from assembly_geometry import dna_window
    ext = PrimerExtension(template, Construct(primer_parts), anneal_nt, 'contact view')
    start, end = ext.site()
    t5 = dna_window(template, 0, start, prefix='5′ / ', whole_placeholders=True)
    site = dna_window(template, start, end, prefix='site / ', whole_placeholders=True)
    t3 = dna_window(template, end, len(template), prefix='3′ / ', whole_placeholders=True)
    primer = Construct(primer_parts)
    p5_ = dna_window(primer, 0, len(primer) - anneal_nt, prefix='tail / ', whole_placeholders=True)
    psite = dna_window(primer, len(primer) - anneal_nt, len(primer), prefix='contact / ', whole_placeholders=True)
    sc = Scene()
    sc.strand('template', [*t5, *site, *t3], label=template.name)
    sc.anneal('primer', [*p5_, *psite], to='template', pair=(psite[-1].name, site[0].name),
              unpaired=tuple(p.name for p in p5_), label=primer_parts[0].name + ' primer')
    return sc


def render_page():
    from protocol_views import SequencingReadout, assemble_page
    from batch_page import oligo_rows
    g = protocol_graph().require_publishable()
    ugi_route = workflow_from_protocol_graph(
        g, 'ugi_library', omit_unchanged={'pool_wells', 'cdna_cleanup', 'ds_cleanup',
                                          'arna_cleanup', 'aliquot_branches',
                                          'ugi_ligation_cleanup'})
    gene_route = workflow_from_protocol_graph(
        g, 'gene_final_cleanup_kept', stop_steps={'aliquot_branches'},
        omit_unchanged={'gene_fragment_cleanup', 'gene_ligation_cleanup', 'gene_rt_cleanup', 'gene_final_cleanup'})
    return assemble_page(g, [
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>CRISP-seq links pooled CRISPR perturbations to single-cell transcriptomes. Each lentiviral '
        'guide vector also expresses a fluorophore transcript that carries an 8-nt unique guide identifier '
        '(UGI) 372 bp upstream of its poly(A) signal; Sanger sequencing pairs every UGI with its guide. '
        'Sorted cells go through MARS-seq: the poly(A) primer writes a cell barcode and a molecular tag '
        '(RMT, a UMI) onto every transcript, the pooled cDNA is amplified by T7 transcription, and the '
        'amplified RNA (aRNA) is divided. Half is fragmented into the transcriptome library. About a '
        'tenth is left intact, ligated to a UGI adaptor and amplified with a primer next to the UGI, so '
        'the guide identifier and the cell barcode end up on one short molecule. A separate bulk sort of '
        'about 4,000 cells per sample feeds an amplicon library that measures indels at the gRNA target '
        '(Cebpb shown; the Itgam primers are in the oligo orders). '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        f'<p><a href="{DOI}">Jaitin et al., Cell (2016)</a> · '
        '<a href="https://doi.org/10.1126/science.1247651">MARS-seq, Jaitin et al., Science (2014)</a> · '
        f'<a href="{NOTE}">Research notes</a></p>',
        info('INFERRED — CRISP-seq prints the UGI-seq oligos but delegates capture, T7 amplification, the '
             'transcriptome library and the final PCR to MARS-seq (2014). The RT1 primer, the pool adapter, '
             'the MARS-seq RT2 and P5_Rd1 come from the 2014 supplement; the RT1 barcode and RMT lengths '
             '(7 and 8 nt) come from the CRISP-seq processing section. The vector sequence between the UGI '
             'and the poly(A) site is not printed and is drawn as a placeholder.'),
        AnnotationSlot.INTRO,
        '<h2>UGI-seq: from the guide transcript to the UGI library</h2>',
        workflow_panel(ugi_route),
        '<h2>Transcriptome (MARS-seq) library from the other aRNA fraction</h2>',
        workflow_panel(gene_route),
        '<h2>Indel-seq: editing check on bulk sorted cells</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'indel_final_cleanup_kept', stop_steps={'sort_cells'},
                                                    omit_unchanged={'indel_gdna_cleanup', 'indel_pcr1_cleanup',
                                                                    'indel_final_cleanup'})),
        '<details><summary>Complete preparation including pooling, digestion and bead cleanups</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'ugi_library')),
        workflow_panel(workflow_from_protocol_graph(g, 'gene_final_cleanup_kept', stop_steps={'aliquot_branches'})),
        workflow_panel(workflow_from_protocol_graph(g, 'indel_final_cleanup_kept', stop_steps={'sort_cells'})),
        '</details>',
        AnnotationSlot.BEFORE_WORKFLOW,
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both libraries are pooled and sequenced on a NextSeq 500. Reads are collapsed to molecules by '
        'cell barcode and RMT. UGI-seq reads are kept if they contain the UGI-seq 5′ primer '
        f'<code>{UGI_PROCESSING_PRIMER}</code>; the plate barcode, cell barcode, RMT and UGI are '
        'extracted, and each cell receives a count of UGI molecules (more than one molecule calls the '
        'guide).</p>',
        '<h3>UGI-seq library</h3>',
        SequencingReadout('ugi_library', caption='INFERRED — UGI-seq library',
                          note='Read 1 starts with the random N5 and the plate barcode, then the UGI-seq '
                               'primer and the UGI. Read 2 reads the cell barcode and the RMT.').render_library(g),
        '<h3>MARS-seq transcriptome library</h3>',
        SequencingReadout('gene_final_cleanup_kept', caption='INFERRED — MARS-seq library (Table S8 ix1 adapter)',
                          note='Read 1 reads the adapter random bases, the pool barcode and the transcript 3′ '
                               'end. Read 2 reads the cell barcode and the RMT.').render_library(g),
        '<h3>Indel-seq library (MiSeq)</h3>',
        SequencingReadout('indel_final_cleanup_kept', caption='INFERRED — Cebpb Indel-seq library',
                          note='Read 1 crosses the target exon from the forward gene-specific primer (Read 2, if '
                               'acquired, from the reverse primer); the i7 read identifies the sample.').render_library(g),
        '</section>', AnnotationSlot.SEQUENCING, AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Oligo orders</summary><seq>', *oligo_rows(oligos()), '</seq></details>',
        '</main>',
    ], collapse_detail_views=True)


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Publication gate passes', g.publication_problems(), [])
    c('Three sequencing endpoints', sorted(g.sequencing),
      ['gene_final_cleanup_kept', 'indel_final_cleanup_kept', 'ugi_library'])
    c('UGI branch is not fragmented before ligation', g.steps['ugi_ligation'].inputs[0].material, 'ugi_fraction')
    c('Transcriptome branch is fragmented', g.steps['gene_fragmentation'].inputs[0].material, 'gene_fraction')
    c('UGI library carries the processing primer before the UGI',
      UGI_PROCESSING_PRIMER + 'N' * 8 in ugi_library().top(), True)
    c('Plate barcode is a sample identifier', forward_construct().get('plate barcode').feature.role, 'sample_index')
    p = sources_root() / Path(__file__).resolve().parents[1].name / SOURCE_FILE
    if p.exists():
        text = ''.join(p.read_text().split()).upper()
        indel = [t + x for gene in INDEL_PRIMERS for t, x in zip((INDEL_RD1_TAIL, INDEL_RD2_TAIL), INDEL_PRIMERS[gene])]
        for seq in (UGI_CODING_OLIGO.upper(), ADAPTER, RT_UGI, FWD_PRINTED, P7_RD2, UGI_PROCESSING_PRIMER,
                    P5_RD1, INDEL_P7_PRINTED, *indel):
            c('CRISP-seq transcription ' + seq, seq in text, True)
    else:
        c.skip('CRISP-seq transcription', 'External original unavailable')
    t = sources_root() / MARS14_DIR / MARS14_TABLE
    if t.exists():
        text = ''.join(t.read_text().split()).upper()
        for seq in (RT1_CONSTANT, RT2_PRINTED, '/5PHOS/' + POOL + 'NNN' + LIG + '/3SPC3/'):
            c('Jaitin 2014 Table S7/S8 transcription ' + seq, seq in text, True)
    else:
        c.skip('Jaitin 2014 transcription', 'External original unavailable')
    c('Finished page carries the marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()


if __name__ == '__main__':
    selftest()
