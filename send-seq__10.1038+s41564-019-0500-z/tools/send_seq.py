"""SEnd-seq (Ju, Li and Liu 2019): simultaneous 5' and 3' end sequencing of bacterial transcripts.

Selected preparation: total-RNA SEnd-seq of wild-type E. coli K-12 MG1655, log phase
(GEO GSM3307950).  Wrapper-free protocol module: PAGE_FILE, protocol_graph(), render_page(), selftest().
"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule, closed_circle
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry
from endprep import (ThreePrimeOverhangAdapter, cohesive_ligation_geometry, dA_tailed_scene,
                     repair_and_dA_tail)
from pcr import PCRGeometry, PCRPrimer
import illumina as il
import seqprimers as sp
from page import head, info

PAGE_FILE = 'send-seq.html'
TITLE = 'SEnd-seq'
NOTES = '01_pending_review.html'
DOI = 'https://doi.org/10.1038/s41564-019-0500-z'
AUTHORITY = ('Ju, Li and Liu, Nature Microbiology 4:1907-1918 (2019), doi:10.1038/s41564-019-0500-z; '
             'author-hosted published article, Methods "SEnd-seq pipeline" and Supplementary Table 5.')
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3307950'

# Supplementary Table 5 (verbatim, 5'->3').  3' adaptor-1 is /5Phos/rNrNrNrN rArArCrCrUrGrCrUrArUrCrArArCrUrG /3ddC/.
RT_PRIMER = 'GGGCAGTTGATAGCAGG'           # GGG CAG T /iBiodT/ G ATA GCA GG
ADAPTOR_1 = 'AACCUGCUAUCAACUG'            # after NNNN, before the 3' ddC
ADAPTOR_2 = 'GCUUCCUGCUAUCAACUG'
ADAPTOR_3 = 'AUAGCAACCUGCUAUCAACUG'       # after NNNNNN
FIVE_PRIME_ADAPTOR = 'AAACUCUCCACGU'      # /5SpC3/ then N7; used only to mark processed RNA ends

R5 = Segment('transcript 5′ end region', 'X' * 12, placeholder=True)
RI = Segment('transcript interior', 'X' * 10, placeholder=True,
             note='drawing width only; transcript lengths vary up to 10 kb')
R3 = Segment('transcript 3′ end region', 'X' * 12, placeholder=True)
N4 = Segment('adaptor random bases', 'NNNN', placeholder=True)
AA = Segment('adaptor-1 barcode', 'AA', feature=feature(
    'send.adaptor_barcode', 'sample_index', 'whitelist',
    whitelist='Supplementary Table 5, 3′ adaptors 1-3 (use of the barcode is not stated)'))
SITE_A = Segment('adaptor RT-primer site, 5′ part', ADAPTOR_1[2:11])
SITE_BIO = Segment('adaptor base opposite biotin-dT', ADAPTOR_1[11])
SITE_B = Segment('adaptor RT-primer site, 3′ part', ADAPTOR_1[12:])
DDC = Segment('adaptor 3′ ddC', 'C')
RNA_ADAPTOR = [R5, RI, R3, N4, AA, SITE_A, SITE_BIO, SITE_B, DDC]
ADAPTOR_PARTS = [N4, AA, SITE_A, SITE_BIO, SITE_B, DDC]
PR_GG = Segment('RT primer 5′ overhang', RT_PRIMER[:2])
PR_A = Segment('RT primer, before biotin', RT_PRIMER[2:7])
PR_BIO = Segment('biotin-dT', RT_PRIMER[7], note='internal biotin on the eighth base of the RT primer')
PR_B = Segment('RT primer 3′ part', RT_PRIMER[8:])
PRIMER_PARTS = [PR_GG, PR_A, PR_BIO, PR_B]
TAIL = complement_segments([R5, RI, R3, N4, AA])   # RT copy: TT, N4 copy, then reverse complement of the RNA
CDNA = [*PRIMER_PARTS, *TAIL]
FRAGMENT = [TAIL[4], *PRIMER_PARTS, TAIL[0], TAIL[1], TAIL[2]]  # sheared window spanning the junction
assert ''.join(p.top for p in (PR_GG, PR_A, PR_BIO, PR_B)) == RT_PRIMER
assert revcomp(''.join(p.top for p in (SITE_A, SITE_BIO, SITE_B, DDC)).replace('U', 'T')) == RT_PRIMER[2:]

NEB_SCOPE = ('INFERRED — standard NEBNext Ultra II DNA Library Prep chemistry (E7645 named in the Methods): '
             'end prep, NEBNext hairpin adaptor, USER and NEBNext index primers. The Methods print no adaptor or '
             'primer sequence (user rule 2026-12-20).')
NEB_STEM = 12
NEB_R1_TAIL = len(il.NEBNEXT_ARM_READ1) - NEB_STEM - 1
NEB_ADAPTER = ThreePrimeOverhangAdapter('NEBNext hairpin stem window', il.STEM_COMPLEMENT + 'T', il.STEM)
I5 = feature('send.i5', 'sample_index', 'unknown')
I7 = feature('send.i7', 'sample_index', 'unknown')


def mol(label, *parts):
    return molecule(label, tuple(role(p) for p in parts))


def rna_scene(label='INFERRED — one transcript, 5′ and 3′ end regions drawn'):
    sc = Scene()
    sc.strand('RNA', [R5, RI, R3], label=label, mod3='OH')
    sc.strand('other RNA', [role('other RNA, rRNA and carry-over')], label='Other nucleic acid in the tube')
    return sc


def adaptor_scene():
    sc = Scene()
    sc.strand('3′ adaptor-1', ADAPTOR_PARTS, label='3′ adaptor-1 (RNA, 5′ phosphate, 3′ ddC)', mod5='P', mod3='ddC')
    return sc


def ligation_ready_scene():
    sc = Scene()
    sc.strand('transcript 3′ end', [RI, R3], label='RNA 3′ end (3′-OH)', mod3='OH')
    sc.strand('3′ adaptor-1', ADAPTOR_PARTS, label='3′ adaptor-1', mod5='P', mod3='ddC')
    sc.ligation_end('3′ adaptor-1', N4.name, kind='single-strand', polarity='5-prime', owner='adapter')
    sc.ligation_end('transcript 3′ end', R3.name, kind='single-strand', polarity='3-prime', owner='substrate')
    return sc


def adaptor_ligated_scene(label='RNA with the 3′ adaptor joined'):
    sc = Scene()
    sc.strand('RNA', RNA_ADAPTOR, label=label, mod3='ddC')
    sc.junction('RNA', R3.name, N4.name, '3′ adaptor joined to the RNA 3′ end')
    return sc


def primer_annealed_scene():
    sc = Scene()
    sc.strand('RNA', RNA_ADAPTOR, label='RNA with the 3′ adaptor', mod3='ddC')
    sc.anneal('RT primer', PRIMER_PARTS, to='RNA', pair=(PR_BIO.name, SITE_BIO.name),
              label='Biotinylated RT primer on the adaptor', mod5='OH')
    return sc


def rt_scene():
    sc = Scene()
    sc.strand('RNA', RNA_ADAPTOR, label='RNA with the 3′ adaptor', mod3='ddC')
    sc.anneal('cDNA', CDNA, to='RNA', pair=(TAIL[2].name, R3.name), mod5='OH',
              label='cDNA: RT primer, copy of the adaptor, reverse complement of the transcript')
    return sc


def cdna_scene(label, mod5):
    sc = Scene()
    sc.strand('cDNA', CDNA, label=label, mod5=mod5, mod3='OH')
    return sc


def circle_state(label):
    return closed_circle(label, tuple(CDNA), closure_label='cDNA 3′ end (transcript 5′ end) joined to the RT primer 5′ end')


def fragment_scene(duplex, label):
    if duplex:
        return Scene.duplex(list(FRAGMENT), on=PR_A.name, label=label)
    sc = Scene()
    sc.strand('fragment', FRAGMENT, label=label)
    return sc


def adapted_scene(body, *, opened, label):
    """Both NEBNext hairpin adaptors on a dA-tailed insert; loops closed (dU intact) or USER-opened."""
    def arms(prefix):
        return ([Segment(prefix + ' Read 1 arm tail', il.NEBNEXT_ARM_READ1[:NEB_R1_TAIL], 'r1', inferred=True),
                 Segment(prefix + ' Read 1 stem + T', il.NEBNEXT_ARM_READ1[NEB_R1_TAIL:], 'r1', inferred=True)],
                [Segment(prefix + ' Read 2 stem', il.NEBNEXT_ARM_READ2[:NEB_STEM], 'r2', inferred=True),
                 Segment(prefix + ' Read 2 arm tail', il.NEBNEXT_ARM_READ2[NEB_STEM:], 'r2', inferred=True)])
    top_r1, top_r2 = arms('upper')
    bottom_r1, bottom_r2 = arms('lower')
    junction = Segment('insert 3′ dA', 'A', inferred=True)
    scene = Scene()
    scene.strand('top', [*top_r1, *body, junction, *top_r2], label=label)
    scene.anneal('bottom', [*bottom_r1, *complement_segments(body),
                            Segment('lower insert dA', 'A', inferred=True), *bottom_r2],
                 to='top', pair=(body[1].name + "'", body[1].name),
                 unpaired=('lower Read 1 arm tail', 'lower Read 2 arm tail',
                           'upper Read 1 arm tail', 'upper Read 2 arm tail'))
    if not opened:
        scene.note('top', 'Each hairpin loop runs from the Read 2 arm tail of one strand through a dU into the '
                          'Read 1 arm tail of the other strand; the drawn arm ends are joined through those loops.')
    return scene


def pcr_template(body):
    return Construct([Segment('NEBNext Read 1 arm', il.NEBNEXT_ARM_READ1, 'r1', inferred=True), *body,
                      Segment('insert dA and NEBNext Read 2 arm', 'A' + il.NEBNEXT_ARM_READ2, 'r2', inferred=True)],
                     name='USER-opened SEnd-seq fragment')


def final_library(body=None):
    body = FRAGMENT if body is None else body
    return Construct([
        Segment('P5', il.P5, 'p5', inferred=True),
        Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I5),
        Segment('Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True),
        *body,
        Segment('Read 2 site', revcomp(il.TRUSEQ_READ2), 'r2', inferred=True),
        Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
        Segment('P7', il.P7_RC, 'p7', inferred=True),
    ], name='INFERRED — SEnd-seq library')


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    M = 'Ju et al. 2019 Methods, '

    def cond(key, label):
        return g.input(key, label, K.CONDITION)

    def step(key, label, kind, template, product_label, *, state=None, reagents=(), kind_out=K.MOLECULAR,
             source=None, inferred=False, **kw):
        out = g.product(key + '_out', product_label, kind_out, state=state if state is not None else template.state,
                        inferred=inferred, **({'source': source} if source else {}))
        g.react(key, label, kind, ((template, R.TEMPLATE), *reagents), (out,),
                **({'source': source} if source else {}), **kw)
        return out

    def clean(key, template, label, condition, retained_label='Recovered RNA or DNA'):
        c = cond(key + '_condition', condition)
        kept = g.product(key + '_kept', retained_label, K.MOLECULAR, state=template.state)
        waste = g.product(key + '_waste', 'Material removed by the cleanup; partition not quantified', K.WASTE)
        g.react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (c, R.CONDITION)), (kept, waste))
        g.discard(waste, 'Physical cleanup fraction; no perfect recovery or depletion is asserted.')
        return kept

    def qc(key, template, label, instrument):
        assay = g.product(key + '_assay', label, K.QC)
        kept = g.product(key + '_retained', 'Material retained for library preparation', K.MOLECULAR, state=template.state)
        g.react(key, label, S.SPLIT, ((template, R.TEMPLATE),), (assay, kept))
        g.mark_terminal(Terminal(assay.id, Disposition.QC, instrument))
        return kept

    cells = g.input('cells', 'E. coli K-12 MG1655, wild type, 37 °C log-phase culture (OD600 0.4-0.6)', K.BIOLOGICAL,
                    state=mol('E. coli cells', 'cellular RNA, DNA and protein'), primary=True)
    stop = cond('quench_buffer', '0.5 volume cold stop buffer (5% phenol in ethanol), 15 min on ice')
    x = step('quench', 'Quench the culture with cold stop buffer', S.QUENCHING, cells, 'Quenched cell pellet',
             state=mol('quenched cells', 'quenched E. coli cells'), reagents=((stop, R.CONDITION),))
    lysozyme = g.input('lysozyme', 'Lysozyme (2 mg/mL in TE, 2 min) followed by TRIzol', K.CATALYST)
    extraction = cond('rna_extraction', 'Chloroform phase separation, isopropanol precipitation at -20 °C, 75% ethanol washes')
    x = step('rna_isolation', 'Lyse the cells and isolate total RNA', S.EXTRACTION, x, 'Total RNA',
             state=rna_scene(), reagents=((lysozyme, R.CATALYST), (extraction, R.CONDITION)))
    # 3' adaptor ligation
    adaptor = g.input('adaptor_3p', '3′ adaptor-1 (Supplementary Table 5; adaptors 2 and 3 share the RT-primer site)', K.OLIGO,
                      state=adaptor_scene(),
                      chemical_state={'polymer': 'RNA', 'five_prime': 'P', 'three_prime': 'ddC',
                                      'sequence': 'NNNN' + ADAPTOR_1 + 'C',
                                      'source_ordering': '/5Phos/rNrNrNrNrArArCrCrUrGrCrUrArUrCrArArCrUrG/3ddC/'})
    ligase = g.input('rnl1', 'High-concentration T4 RNA ligase 1', K.CATALYST)
    ligation_conditions = cond('rnl1_conditions', 'ATP, DMSO, 12.5% PEG 8000, RNase inhibitor; 23 °C for 5 h')
    ligated = g.product('adaptor_ligated', 'RNA carrying the 3′ adaptor', K.MOLECULAR, state=adaptor_ligated_scene())
    g.react('ligate_3p', 'Ligate the 3′ adaptor to the RNA 3′ end', S.LIGATION,
            ((x, R.TEMPLATE), (adaptor, R.STRUCTURAL), (ligase, R.CATALYST), (ligation_conditions, R.CONDITION)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', ligation_ready_scene(),
                statement='The 5′-phosphorylated RNA adaptor joins the RNA 3′-OH; its 3′ ddC blocks ligation at the other end.'),
            source=M + '3′-Adaptor ligation; Supplementary Table 5')
    x = clean('ligation_clean', ligated, 'Remove excess adaptor with RNAClean beads',
              'Two 1.5x volumes of RNAClean XP beads; elute in 12 µL water', 'RNA carrying the 3′ adaptor')
    ribozero = g.input('ribozero', 'Ribo-Zero rRNA removal kit (optional step)', K.SELECTION)
    depleted = g.product('rrna_depleted', 'RNA after optional rRNA depletion', K.MOLECULAR, state=x.state)
    rrna = g.product('rrna_removed', 'Ribosomal RNA captured by the kit', K.WASTE)
    g.react('rrna_removal', 'Remove ribosomal RNA (optional)', S.SELECTION, ((x, R.TEMPLATE), (ribozero, R.SELECTION)), (depleted, rrna),
            source=M + 'Ribosomal RNA removal and reverse transcription')
    g.discard(rrna, 'Removed rRNA; the Methods call this step optional and the sample record does not say whether it was used.')
    x = clean('rna_precip', depleted, 'Recover the RNA by ethanol precipitation', 'Ethanol precipitation', 'RNA carrying the 3′ adaptor')
    # RT
    primer = g.input('rt_primer', 'Biotinylated RT primer (Supplementary Table 5)', K.OLIGO,
                     state=molecule('RT primer', tuple(PRIMER_PARTS)),
                     chemical_state={'polymer': 'DNA', 'sequence': RT_PRIMER, 'modifications': 'internal biotin-dT at position 8',
                                     'source_ordering': 'GGGCAGT/iBiodT/GATAGCAGG'})
    anneal = cond('rt_anneal_conditions', '0.5 µL 100 µM primer with dNTPs; 65 °C for 5 min, then ice for 2 min')
    maturase = g.input('maturase', 'Eubacterium rectale maturase reverse transcriptase (gift; purified from E. coli)', K.CATALYST)
    rt_conditions = cond('rt_conditions', '5x maturase buffer, DTT, RNase inhibitor; 42 °C for 90 min, then 85 °C for 10 min')
    rt = g.product('rt_product', 'RNA:cDNA hybrid', K.MOLECULAR, state=rt_scene())
    g.react('rt', 'Anneal the biotinylated primer to the adaptor and reverse transcribe the whole RNA', S.REVERSE_TRANSCRIPTION,
            ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (maturase, R.CATALYST), (anneal, R.CONDITION), (rt_conditions, R.CONDITION)), (rt,),
            source=M + 'Ribosomal RNA removal and reverse transcription')
    naoh = cond('hydrolysis_conditions', '10 µL 1 M NaOH, 70 °C for 15 min; neutralized with 10 µL 1 M HCl')
    cdna_oh = g.product('cdna_ss', 'Single-stranded cDNA', K.MOLECULAR, state=cdna_scene('Single-stranded cDNA (5′-OH)', 'OH'))
    g.react('hydrolyse', 'Hydrolyse the RNA with alkali', S.CHEMICAL_CONVERSION, ((rt, R.TEMPLATE), (naoh, R.CONDITION)), (cdna_oh,),
            source=M + 'Ribosomal RNA removal and reverse transcription')
    x = clean('cdna_clean', cdna_oh, 'Purify the cDNA with phenol-chloroform, ethanol and AMPure beads',
              'Two phenol:chloroform:isoamyl alcohol extractions, ethanol precipitation, 1.5x AMPure XP; elute in 30 µL water',
              'Single-stranded cDNA')
    pnk = g.input('pnk', 'T4 polynucleotide kinase', K.CATALYST)
    pnk_conditions = cond('pnk_conditions', 'PNK buffer and 10 mM ATP; 37 °C for 60 min, then 65 °C for 20 min')
    x = step('phosphorylate', 'Phosphorylate the cDNA 5′ end', S.PHOSPHORYLATION, x, 'Single-stranded cDNA with a 5′ phosphate',
             state=cdna_scene('Single-stranded cDNA (5′ phosphate)', 'P'), reagents=((pnk, R.CATALYST), (pnk_conditions, R.CONDITION)),
             source=M + 'Ribosomal RNA removal and reverse transcription')
    x = clean('pnk_clean', x, 'Clean up with AMPure beads', '1.5x AMPure XP; elute in 20 µL 0.1x TE', 'Phosphorylated cDNA')
    x = qc('cdna_qubit', x, 'Qubit ssDNA measurement of the cDNA', 'Qubit ssDNA assay; analytical aliquot, not returned.')
    # circularization
    ts2126 = g.input('ts2126', 'TS2126 RNA ligase I (a single-stranded DNA/RNA ligase)', K.CATALYST)
    circ_conditions = cond('circ_conditions', 'CutSmart buffer, 1 mM MnCl2, DTT, 0.5 M betaine; 37 °C for 5-16 h')
    circle = g.product('circle', 'Circular cDNA', K.MOLECULAR, state=circle_state('Circular cDNA: RT primer, adaptor copy and transcript, ends joined'))
    g.react('circularize', 'Join the cDNA 3′ end to its 5′ end', S.CIRCULARIZATION,
            ((x, R.TEMPLATE), (ts2126, R.CATALYST), (circ_conditions, R.CONDITION)), (circle,),
            geometry=CircularizationGeometry.known(
                'single-strand intramolecular ligation',
                statement='The single-stranded ligase joins the 5′-phosphorylated RT primer end of each cDNA to its 3′ end, '
                          'which is the reverse complement of the RNA 5′ end. The Methods describe the ligase as favouring '
                          'intramolecular ligation; intermolecular joins are not quantified.'),
            source=M + 'Circularization')
    x = clean('circle_clean', circle, 'Remove the ligase by phenol-chloroform and precipitate the circles',
              'dNTPs and SDS added; two phenol:chloroform:isoamyl alcohol extractions; ethanol precipitation; 130 µL TE', 'Circular cDNA')
    shear = cond('shear_conditions', 'Covaris S220 microTUBE, peak power 145 W for 90 s')
    frag = g.product('fragments', 'Linear single-stranded fragments, one spanning the former junction',
                     K.MOLECULAR, state=fragment_scene(False, 'Sheared cDNA fragment spanning the former circle junction'))
    g.react('shear', 'Fragment the circles by acoustic shearing', S.FRAGMENTATION, ((x, R.TEMPLATE), (shear, R.CONDITION)), (frag,),
            source=M + 'Library preparation')
    sss = g.input('second_strand_kit', 'NEBNext Second Strand cDNA Synthesis Kit (E6114)', K.CATALYST)
    sss_conditions = cond('sss_conditions', '16 °C for 2 h')
    ds = g.product('fragments_ds', 'Double-stranded fragments', K.MOLECULAR, state=fragment_scene(True, 'INFERRED — double-stranded fragment'),
                   inferred=True)
    g.react('second_strand', 'Convert the single-stranded fragments to double-stranded DNA', S.MAGIC,
            ((frag, R.TEMPLATE), (sss, R.CATALYST), (sss_conditions, R.CONDITION)), (ds,),
            reason='The Methods name only the E6114 kit for this single-stranded DNA; the priming mechanism and the resulting '
                   'ends are not reported, so a paired duplex of the same sequence is drawn.',
            source=M + 'Library preparation')
    x = clean('ss_clean', ds, 'Clean up with AMPure beads', '1.8x AMPure XP; elute in 50 µL 0.1x TE', 'Double-stranded fragments')
    # NEBNext Ultra II (inferred)
    insert = Construct(FRAGMENT)
    prepared = repair_and_dA_tail(insert, inferred=True)
    prep_kit = g.input('end_prep_kit', 'NEBNext Ultra II End Prep enzyme mix and buffer', K.CATALYST, source=NEB_SCOPE, inferred=True)
    tailed = g.product('end_prep_product', 'End-repaired, phosphorylated and dA-tailed fragments', K.MOLECULAR,
                       state=dA_tailed_scene(prepared, label='INFERRED — end-prepared fragment with opposed 3′ dA ends'),
                       inferred=True, source=NEB_SCOPE)
    g.react('end_prep', 'INFERRED — end-repair, phosphorylate and dA-tail the fragments', S.END_REPAIR,
            ((x, R.TEMPLATE), (prep_kit, R.CATALYST)), (tailed,), source=NEB_SCOPE,
            reason='The Methods name the NEBNext Ultra II DNA Library Prep Kit (E7645); end preparation is its standard first step.')
    adapter = g.input('neb_adaptor', 'NEBNext Adaptor for Illumina (hairpin with a dU)', K.ADAPTER, state=NEB_ADAPTER.scene(),
                      source=NEB_SCOPE, inferred=True)
    lig_mix = g.input('neb_ligase', 'NEBNext Ultra II Ligation Master Mix and enhancer', K.CATALYST, source=NEB_SCOPE, inferred=True)
    capped = g.product('adapter_ligated', 'Fragments with a hairpin adaptor at each end', K.MOLECULAR,
                       state=adapted_scene(FRAGMENT, opened=False, label='INFERRED — hairpin-capped fragment, loops closed'),
                       inferred=True, source=NEB_SCOPE)
    g.react('adapter_ligation', 'INFERRED — ligate the Illumina hairpin adaptors to both ends', S.LIGATION,
            ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (lig_mix, R.CATALYST)), (capped,),
            geometry=cohesive_ligation_geometry(
                prepared, NEB_ADAPTER,
                statement='The NEBNext adaptor carries a 3′ dT overhang against the 3′ dA of the end-prepared fragment. '
                          'Only the paired stem window is drawn.'),
            source=NEB_SCOPE)
    user = g.input('user_enzyme', 'USER enzyme (uracil-DNA glycosylase and endonuclease VIII)', K.CATALYST, source=NEB_SCOPE, inferred=True)
    opened = g.product('user_product', 'Fragments with forked adaptor ends after USER cleavage', K.MOLECULAR,
                       state=adapted_scene(FRAGMENT, opened=True, label='INFERRED — USER-opened adaptor forks'),
                       inferred=True, source=NEB_SCOPE)
    g.react('user_open', 'INFERRED — USER cleaves each hairpin at its dU and opens the loop', S.DIGESTION,
            ((capped, R.TEMPLATE), (user, R.CATALYST)), (opened,), source=NEB_SCOPE)
    x = clean('ligation_dna_clean', opened, 'Clean up twice with AMPure beads', 'Two 1x AMPure XP cleanups; elute in 50 µL 0.1x TE',
              'Adaptor-ligated fragments')
    beads = g.input('streptavidin_beads', 'Dynabeads M-280 Streptavidin', K.SELECTION)
    wash = cond('capture_washes', 'Four washes in 5 mM Tris-HCl, 1 M NaCl, 0.5 mM EDTA and two TE washes')
    bound = g.product('captured', 'Biotin-bearing fragments on beads', K.MOLECULAR, state=x.state)
    unbound = g.product('capture_flowthrough', 'Fragments without biotin and wash fractions', K.WASTE)
    g.react('capture', 'Capture the biotin-labelled RT-primer-containing fragments on streptavidin beads', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (beads, R.SELECTION), (wash, R.CONDITION)), (bound, unbound), source=M + 'Library preparation')
    g.discard(unbound, 'Unbound fragments are removed; the specificity of the capture is not quantified.')
    q5 = g.input('q5_mix', 'Q5 High-Fidelity 2x Master Mix', K.CATALYST)
    forward = g.input('pcr_forward', 'NEBNext i5 index primer (P5, i5 index, Read 1 site)', K.OLIGO, source=NEB_SCOPE, inferred=True,
                      state=molecule('i5 primer', (Segment('P5', il.P5, 'p5', inferred=True),
                                                   Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I5),
                                                   Segment('Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True))))
    reverse = g.input('pcr_reverse', 'NEBNext i7 index primer (P7, i7 index, Read 2 site)', K.OLIGO, source=NEB_SCOPE, inferred=True,
                      state=molecule('i7 primer', (Segment('P7', il.P7, 'p7', inferred=True),
                                                   Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
                                                   Segment('Read 2 site', il.TRUSEQ_READ2, 'r2', inferred=True))))
    program = cond('pcr_program', '13 cycles for total-RNA SEnd-seq (17 for primary-RNA SEnd-seq), manufacturer program; on the beads')
    pcr = g.product('pcr_product', 'Amplified SEnd-seq library', K.MOLECULAR,
                    state=Scene.duplex(list(final_library()), on=PR_A.name, label='INFERRED — SEnd-seq library, one of two orientations'),
                    inferred=True)
    g.react('pcr', 'INFERRED — amplify the bead-bound fragments with indexed P5/P7 primers', S.PCR,
            ((bound, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), (q5, R.CATALYST), (program, R.CONDITION)), (pcr,),
            geometry=PCRGeometry.exact(
                pcr_template(FRAGMENT), PCRPrimer('i5 primer', il.nebnext_i5_primer('N' * 8)),
                PCRPrimer('i7 primer', il.nebnext_i7_primer('N' * 8)),
                statement='The i5 primer matches the Read 1 arm and the i7 primer pairs with the opened Read 2 arm. '
                          'The Methods name Q5 mix but not the primers; the indexes are not reported.'),
            source=M + 'Library preparation')
    cleaned = clean('library_clean', pcr, 'Remove primers with AMPure beads', 'Two 1x (50 µL) AMPure XP cleanups', 'Amplified SEnd-seq library')
    assay = g.product('tapestation_assay', 'Library aliquot for TapeStation sizing', K.QC)
    library = g.product('library', 'SEnd-seq library', K.LIBRARY, state=cleaned.state, inferred=True)
    g.react('library_qc', 'Measure library concentration and size distribution', S.SPLIT, ((cleaned, R.TEMPLATE),), (assay, library))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Agilent 2200 TapeStation; analytical aliquot, not returned.'))
    g.sequence(library, SequencingPlan(
        library=final_library(),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=(DepositedReadLayout('SRR7609042', (('Read 1', 151), ('Read 2', 151)),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRR7609042'),),
        limitation='Paired-end 150 nt x 2 on a MiSeq or NextSeq 500 (SRR7609042 stores 151 + 151). After quality filtering and '
                   'adaptor trimming the mates are merged with FLASH; a script extracts the 5′ and 3′ end sequences on either side of '
                   'the junction and the full transcript is inferred by mapping both ends to NC_000913.3. Index reads are not reported '
                   'and the fragment ends are random shear positions.'))
    # coverage: every graph input and step is checked against the Methods or Supplementary Table 5
    g.declare_reviewed_scope(('cells', 'quench_buffer', 'quench', 'lysozyme', 'rna_extraction', 'rna_isolation'),
                             M + 'Cellular RNA isolation')
    g.declare_reviewed_scope(('adaptor_3p', 'rnl1', 'rnl1_conditions', 'ligate_3p', 'ligation_clean_condition', 'ligation_clean'),
                             M + '3′-Adaptor ligation; Supplementary Table 5')
    g.declare_reviewed_scope(('ribozero', 'rrna_removal', 'rna_precip_condition', 'rna_precip', 'rt_primer', 'rt_anneal_conditions', 'maturase', 'rt_conditions', 'rt', 'hydrolysis_conditions', 'hydrolyse',
                              'cdna_clean_condition', 'cdna_clean', 'pnk', 'pnk_conditions', 'phosphorylate',
                              'pnk_clean_condition', 'pnk_clean', 'cdna_qubit'),
                             M + 'Ribosomal RNA removal and reverse transcription; Supplementary Table 5')
    g.declare_reviewed_scope(('ts2126', 'circ_conditions', 'circularize', 'circle_clean_condition', 'circle_clean'),
                             M + 'Circularization (ligase of Lama and Ryan cited for attribution)')
    g.declare_reviewed_scope(('shear_conditions', 'shear', 'second_strand_kit', 'sss_conditions', 'second_strand',
                              'ss_clean_condition', 'ss_clean', 'streptavidin_beads', 'capture_washes', 'capture', 'q5_mix',
                              'pcr_program', 'library_clean_condition', 'library_clean', 'library_qc', 'library'),
                             M + 'Library preparation')
    g.declare_reviewed_scope(('end_prep_kit', 'end_prep', 'neb_adaptor', 'neb_ligase', 'adapter_ligation', 'user_enzyme',
                              'user_open', 'ligation_dna_clean_condition', 'ligation_dna_clean', 'pcr_forward', 'pcr_reverse', 'pcr'),
                             M + 'Library preparation (NEBNext Ultra II named; standard vendor chemistry drawn as inferred)')
    return g


def render_page():
    import html
    from protocol_views import SequencingReadout, render_annotations
    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    return '\n'.join((
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + html.escape(TITLE) + '</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · <a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('Total-RNA SEnd-seq of wild-type E. coli K-12 MG1655 in log phase (GEO '
             f'<a href="{GEO}">GSM3307950</a>). A 3′ adaptor is ligated to the RNA, a biotinylated primer on that adaptor primes '
             'reverse transcription through the whole RNA, and the cDNA is circularized so that the RNA 5′ end becomes adjacent to '
             'the RT primer and adaptor copy at the 3′ end. The circle is sheared, the biotin-bearing fragments are captured and '
             'sequenced, so one paired read observes both ends of the same transcript.'),
        info('INFERRED — the Illumina finish. The Methods name the NEBNext Ultra II DNA Library Prep Kit and Q5 master mix for the '
             'amplification but print no adaptor or primer, so the standard NEBNext hairpin adaptor, USER step and index primers are '
             'drawn. Which of the three 3′ adaptors was used for this sample is not reported; adaptor-1 is drawn. The priming of '
             'second-strand synthesis on single-stranded DNA and the optional rRNA removal are not described for this sample.'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'library'), cls='long'),
        SequencingReadout('library', caption='INFERRED — SEnd-seq library; fragment ends are random shear positions').render(g),
        render_annotations(g, AnnotationSlot.SEQUENCING),
        info('The merged read gives the sequence on both sides of the junction. The sequence upstream of the RT primer is the '
             'reverse complement of the RNA 5′ end; the sequence downstream of the adaptor copy is the reverse complement of the '
             'RNA 3′ end. The full transcript between them is inferred by mapping, not read.'),
        '<details><summary>Published 3′ adaptors and RT primer</summary>',
        '<ul><li>3′ adaptor-1: 5′-phosphate, NNNN, ' + ADAPTOR_1 + ', 3′ ddC (RNA)</li>'
        '<li>3′ adaptor-2: 5′-phosphate, NNNN, ' + ADAPTOR_2 + ', 3′ ddC (RNA)</li>'
        '<li>3′ adaptor-3: 5′-phosphate, NNNNNN, ' + ADAPTOR_3 + ', 3′ ddC (RNA)</li>'
        '<li>Biotinylated RT primer: ' + RT_PRIMER[:7] + '[biotin-dT]' + RT_PRIMER[8:] + '</li>'
        '<li>5′ adaptor (processed-RNA enrichment only, not in this route): 5′ C3 spacer, ' + FIVE_PRIME_ADAPTOR + ', N7</li></ul>'
        '<p>Source: Supplementary Table 5.</p></details>',
        '</main>'))


def selftest():
    from checks import Check
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Graph is publishable', g.publishable, True)
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    c('RT primer pairs the 15 nt 3′ part of adaptor-1 including ddC',
      revcomp((SITE_A.top + SITE_BIO.top + SITE_B.top + DDC.top).replace('U', 'T')), RT_PRIMER[2:])
    c('Biotin sits on the eighth RT primer base', RT_PRIMER[7] + str(PR_BIO.top), 'TT')
    c('The circle closes the transcript 5′ copy onto the RT primer 5′ end', (CDNA[-1].name, CDNA[0].name),
      (TAIL[4].name, PR_GG.name))
    c('The sheared fragment spans the former junction', [s.name for s in FRAGMENT][:2], [TAIL[4].name, PR_GG.name])
    c('Circularization follows 5′ phosphorylation', g.steps['circularize'].inputs[0].material, 'cdna_qubit_retained')
    c('The capture follows adaptor ligation and USER opening', g.steps['capture'].inputs[0].material, 'ligation_dna_clean_kept')
    c('PCR amplifies the bead-bound fragments', g.steps['pcr'].inputs[0].material, 'captured')
    src = sources_root() / HERE.parent.name / 's41564-019-0500-z_41564_2019_500_MOESM1_ESM.pdf.txt'
    if src.exists():
        text = ''.join(src.read_text().split())
        for name, bases in (('adaptor-1', ADAPTOR_1), ('adaptor-2', ADAPTOR_2), ('adaptor-3', ADAPTOR_3)):
            c('Supplementary Table 5 ' + name + ' tract', ''.join('r' + b for b in bases) in text, True)
        c('Supplementary Table 5 RT primer with biotin-dT', 'GGGCAGT/iBiodT/GATAGCAGG' in text, True)
    else:
        c.skip('Supplementary Table 5 oligos', 'External source absent')
    c.report()


if __name__ == '__main__':
    selftest()
