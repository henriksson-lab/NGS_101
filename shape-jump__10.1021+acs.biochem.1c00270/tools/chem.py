"""SHAPE-JuMP (Christy et al. 2021): TBIA crosslinking, RT-C8 jumping and two-step PCR.

Sources: published Methods (Christy et al. 2021); structure cassettes and the 3′-cassette
RT primer from the cited Merino et al. 2005 (ref. 5, Figure 7B and Methods); two-step PCR
primer bodies from the cited Smola et al. 2015 (ref. 52, published Table 3).
"""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from page import head, info
from pcr import PCRStrandContact, StrandPCRGeometry
from illumina import INDEX1_PRIMER, P5, P7, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp
from protocol_graph import (AnnotationSlot, Disposition, ProtocolGraph, InputRole as R,
                            MaterialKind as K, SequencingPlan, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, StepKind as S, Terminal)

PAGE_FILE = 'shape-jump.html'
TITLE = 'SHAPE-JuMP'
NOTES = '01_shape_jump.html'
ARTICLE = 'https://doi.org/10.1021/acs.biochem.1c00270'
SOURCE = ('Christy et al., Biochemistry 60, 1971–1982 (2021). Published Methods: In Vitro RNA '
          'Transcript Synthesis and Folding; Cross-Linking, Reverse Transcription, and Sequencing '
          'Library Preparation; Sequencing and Data Analysis.')
MERINO = ('Merino et al., J. Am. Chem. Soc. 127, 4223 (2005), ref. 5: Figure 7B structure cassette '
          'and Methods, Primer Extension (3′-cassette RT primer)')
SMOLA = 'Smola et al., Nat. Protoc. 10, 1643 (2015), ref. 52: published Table 3 two-step library primers'
SEQ_SOURCE = ('INFERRED — standard Illumina Read 1, Read 2 and index read primers for the TruSeq-compatible '
              'ends of the cited two-step design (2026-12-20 standard-vendor rule)')

# Merino et al. 2005 Figure 7B (read from the rendered figure) and Methods.
FIVE_CASSETTE = 'GGCCUUCGGGCCAA'                                  # 5′ linker, -14..-1
THREE_LINKER = 'UCGAUCCGGUUCGCCGGAUCCAAAU'                      # 3′ linker, +1..+25
RT_SITE = 'CGGGCUUCGGUCCGGUUC'                                  # RT primer binding site
RT_PRIMER = 'GAACCGGACCGAAGCCCG'                                # Methods, Primer Extension
if revcomp(RT_PRIMER).replace('T', 'U') != RT_SITE:
    raise ValueError('the Merino RT primer must pair with the 3′-cassette binding site')

P546_P5B_TRACT = 'GGGGAAACUU'
P546_ARCHIVE = 'https://www.ncbi.nlm.nih.gov/sra/SRR13290897'
P546_STORED_READS = (('144.35', '24.23'), ('148.92', '1.43'))


def dna(rna):
    return rna.replace('U', 'T')


# Smola Table 3 bodies; the windows are filled from the Merino cassette (inferred).
STEP1_FWD_ARM = TRUSEQ_READ2[2:]
STEP1_REV_ARM = TRUSEQ_READ1[9:]
UNI_FWD_ARM = TRUSEQ_READ2[:17]
UNI_REV = P5 + TRUSEQ_READ1[4:29]
SMOLA_PRIMERS = {
    'Step1Fwd': (('Partial Illumina Read 2 adapter', STEP1_FWD_ARM), ('Randomized 5 nt', 'NNNNN'),
                 ('5′ structure cassette', dna(FIVE_CASSETTE))),
    'Step1Rev': (('Partial Illumina Read 1 adapter', STEP1_REV_ARM), ('Randomized 5 nt', 'NNNNN'),
                 ('3′-cassette RT primer', RT_PRIMER)),
    'UniFwd': (('P7', P7), ('[Barcode]', 'NNNNNN'), ('Illumina Read 2 adapter overlap', UNI_FWD_ARM)),
    'UniRev': (('P5 and Read 1 adapter', UNI_REV),),
}
SMOLA_PRINTED = {
    'Step1Fwd': ('GACTGGAGTTCAGACGTGTGCTCTTCCGA', 'TCTNNNNN[RNA-specific]'),
    'Step1Rev': ('CCCTACACGACGCTCTTCCGATCTNNNNN[RTprimer]',),
    'UniFwd': ('CAAGCAGAAGACGGCATACGAGAT[Barcode]GTGACTGGAGTTCAGAC',),
    'UniRev': ('AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCG',),
}
WINDOWS = {'Step1Fwd': '[RNA-specific]', 'Step1Rev': '[RTprimer]'}


def smola_printed_form(name):
    """The Table 3 text with the study window replaced by its printed placeholder."""
    parts = SMOLA_PRIMERS[name]
    if name in WINDOWS:
        return ''.join(seq for _, seq in parts[:-1]) + WINDOWS[name]
    return ''.join('[Barcode]' if label == '[Barcode]' else seq for label, seq in parts)


def smola_primer(name):
    segs = [Segment(label + ' (' + name + ')', seq, inferred=True,
                    placeholder=label == '[Barcode]',
                    feature=feature('truseq-barcode', 'sample_index', 'unknown')
                    if label == '[Barcode]' else None)
            for label, seq in SMOLA_PRIMERS[name]]
    return Construct(segs, name=name)


READ1 = sp.custom('Read 1', 'Illumina Read 1 sequencing primer', TRUSEQ_READ1, SEQ_SOURCE)
READ2 = sp.custom('Read 2', 'Illumina Read 2 sequencing primer', TRUSEQ_READ2, SEQ_SOURCE)
INDEX1 = sp.custom('Index 1 (i7)', 'Illumina index read primer', INDEX1_PRIMER, SEQ_SOURCE)


@dataclass(frozen=True)
class ProbedRNA:
    sequence: str
    crosslinks: tuple = ()
    monoadducts: frozenset[int] = frozenset()

    def __post_init__(self):
        if not self.sequence or set(self.sequence) - set('ACGU'):
            raise ValueError('explicit native RNA required')
        for pair in self.crosslinks:
            if (not isinstance(pair, tuple) or len(pair) != 2
                    or any(type(i) is not int or not 0 <= i < len(self.sequence) for i in pair)
                    or pair[0] >= pair[1]):
                raise ValueError('crosslinks connect two distinct ordered RNA 2′-OH sites')
        if any(type(i) is not int or not 0 <= i < len(self.sequence) for i in self.monoadducts):
            raise ValueError('monoadduct positions outside RNA')

    def selected_copy(self, path):
        """cDNA for a caller-supplied 3′→5′ template path; no jump endpoints are predicted."""
        if (not path or any(type(i) is not int or not 0 <= i < len(self.sequence) for i in path)
                or any(a <= b for a, b in zip(path, path[1:]))):
            raise ValueError('explicit unique 3′→5′ template-coordinate path required')
        return ''.join({'A': 'T', 'C': 'G', 'G': 'C', 'U': 'A'}[self.sequence[i]] for i in path)


# ----- molecular states ------------------------------------------------------------------

def rna_parts(target):
    window = (Segment('P5b tract (Fig. 6A)', P546_P5B_TRACT) if target == 'p546'
              else Segment('target RNA interval', 'XXXXXXXX', placeholder=True))
    return [Segment('5′ structure cassette', FIVE_CASSETTE),
            Segment('target RNA, 5′ part', 'XXXXXXXX', placeholder=True,
                    note='Construct boundaries of the IDT template are not printed.'),
            window,
            Segment('target RNA, 3′ part', 'XXXXXXXX', placeholder=True),
            Segment('3′ cassette linker', THREE_LINKER),
            Segment('RT primer binding site', RT_SITE)]


def template_state(target):
    parts = [Segment('T7 promoter', 'XXXXXXXX', placeholder=True,
                     note='Promoter sequence not printed by either source.')]
    for seg in rna_parts(target):
        parts.append(Segment(seg.name + ' (DNA)', seg.top if seg.placeholder else dna(seg.top),
                             placeholder=seg.placeholder))
    return Scene.duplex(parts, label='IDT DNA template with structure cassettes')


def rna_state(target, label, *, note=''):
    sc = Scene()
    sc.strand('rna', rna_parts(target), label=label)
    if note:
        sc.note('rna', note)
    return sc


def primed_state(target, label):
    sc = rna_state(target, label)
    sc.anneal('rt primer', [Segment('3′-cassette RT primer', RT_PRIMER)], to='rna',
              pair=('3′-cassette RT primer', 'RT primer binding site'), label='RT primer (Merino 2005)')
    return sc


def cdna_segments(target):
    """cDNA 5′→3′: complement of every RNA segment, primer first."""
    segs = complement_segments(rna_parts(target))
    out = []
    for seg in segs:
        if seg.name == "RT primer binding site'":
            out.append(Segment('3′-cassette RT primer', RT_PRIMER))
        elif seg.placeholder:
            out.append(Segment(seg.name.rstrip("'") + ' (cDNA)', 'XXXXXXXX', placeholder=True))
        else:
            out.append(Segment(seg.name.rstrip("'") + ' (cDNA)', revcomp(dna(
                next(s.top for s in rna_parts(target) if s.name == seg.name.rstrip("'"))))))
    return out


def copied_state(target):
    sc = rna_state(target, 'Template RNA; its nucleotides are not removed by a jump')
    cdna = cdna_segments(target)
    sc.anneal('cdna', cdna, to='rna', pair=(cdna[0].name, 'RT primer binding site'),
              label='Representative cDNA (a jump would omit an interval)')
    return sc


def pcr1_construct(target):
    """Step1Rev end … cDNA … Step1Fwd end, written on the Read 1 → Read 2 strand."""
    cdna = cdna_segments(target)
    return Construct([
        Segment('Partial Read 1 adapter', STEP1_REV_ARM, inferred=True),
        Segment('Randomized 5 nt (Step1Rev)', 'NNNNN', inferred=True),
        *cdna,
        Segment('Randomized 5 nt (Step1Fwd)', 'NNNNN', inferred=True),
        Segment('Partial Read 2 adapter', revcomp(STEP1_FWD_ARM), inferred=True),
    ], name='Step 1 amplicon')


def library_construct(target):
    body = pcr1_construct(target).segments
    return Construct([
        Segment('P5', TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)], inferred=True),
        Segment('Read 1 site', TRUSEQ_READ1[:9], inferred=True),
        *[Segment('Read 1 site, Step1Rev part' if s.name == 'Partial Read 1 adapter' else s.name,
                  s.top, s.tag, s.placeholder, s.inferred, s.bottom, s.note, s.feature, s.length_bp)
          for s in body[:-1]],
        Segment('Read 2 site', revcomp(TRUSEQ_READ2), inferred=True),
        Segment('TruSeq barcode', 'NNNNNN', placeholder=True, inferred=True,
                feature=feature('truseq-barcode', 'sample_index', 'unknown',
                                note='Study barcode members are not reported')),
        Segment('P7', P7_RC, inferred=True),
    ], name='SHAPE-JuMP library')


# ----- graph -------------------------------------------------------------------------------

def clean(g, key, x, label, condition):
    cond = g.input(key + '_condition', condition, K.CONDITION)
    kept = g.product(key + '_kept', 'Recovered preparation', x.kind if x.kind is K.LIBRARY else K.MOLECULAR,
                     state=x.state)
    rest = g.product(key + '_rest', 'Separated workup fractions', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (cond, R.CONDITION)), (kept, rest))
    g.discard(rest, 'Physically separated in the workup; no perfect partition implied.')
    return kept


def allocate(g, key, x, used_label, remainder_label):
    used = g.product(key + '_used', used_label, x.kind, state=x.state)
    rest = g.product(key + '_remainder', remainder_label, x.kind, state=x.state)
    g.react(key, 'Take the reaction input aliquot', S.SPLIT, ((x, R.TEMPLATE),), (used, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Later use not reported.'))
    return used


def graph_for_control(control='tbia', target='p546'):
    if control not in {'tbia', 'ia', 'none'} or target not in {'rnase_p', 'p546', 'mbox', 'vs', 'groupii'}:
        raise ValueError('source target/control branch required')
    g = ProtocolGraph('SHAPE-JuMP — ' + target + '/' + control, authority=SOURCE,
                      representation='published_instance')
    template = g.input('template', 'IDT DNA template with 5′ and 3′ structure cassettes', K.MOLECULAR,
                       state=template_state(target), primary=True, source=SOURCE + '; ' + MERINO)
    t7 = g.input('t7', 'T7 RNA polymerase (0.05 mg/mL)', K.CATALYST)
    ntp = g.input('transcription_ntp', 'NTPs, 2.5 mM each', K.MOLECULAR)
    tx_c = g.input('transcription_condition', '40 mM Tris pH 8.0, 25 mM MgCl2, 2.5 mM spermidine, '
                   '0.01% Triton X-100, 10 mM DTT, 15 ng/µL template; 37 °C, 4 h', K.CONDITION)
    tx = g.product('transcript', 'RNA transcripts with the DNA template', K.MOLECULAR,
                   state=rna_state(target, 'Cassette-flanked RNA transcript',
                                   note='The DNA template remains until DNase treatment.'))
    g.react('transcribe', 'Transcribe the cassette-flanked RNA', S.TRANSCRIPTION,
            ((template, R.TEMPLATE), (t7, R.CATALYST), (ntp, R.STRUCTURAL), (tx_c, R.CONDITION)), (tx,))
    dnase = g.input('dnase', 'TURBO DNase', K.CATALYST)
    dn = g.product('dnase_product', 'RNA with digested template DNA', K.MOLECULAR,
                   state=rna_state(target, 'Cassette-flanked RNA transcript'))
    g.react('dnase_step', 'Digest the DNA template', S.DIGESTION, ((tx, R.TEMPLATE), (dnase, R.CATALYST)), (dn,))
    x = clean(g, 'rna_cleanup', dn, 'Purify the RNA on beads',
              'RNAClean XP beads; exchange into 0.5× TE')
    fold_c = g.input('fold_condition', '95 °C 1 min, ice 5 min, 37 °C 30 min in folding buffer '
                     '(P546: 100 mM HEPES pH 7.5, 100 mM NaCl, 10 mM MgCl2)', K.CONDITION)
    folded = g.product('folded', 'Folded RNA', K.MOLECULAR, state=x.state)
    g.react('refold', 'Refold the RNA', S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (fold_c, R.CONDITION)),
            (folded,), changes_molecule=False)
    x = allocate(g, 'probe_allocation', folded, 'Folded RNA for one probing reaction (5 pmol)',
                 'Folded RNA not used in this reaction')
    reagent = {'tbia': 'TBIA, 40 mM in DMSO', 'ia': 'IA, 40 mM in DMSO', 'none': 'Neat DMSO'}[control]
    probe = g.input('probe_reagent', reagent, K.MOLECULAR)
    probe_c = g.input('probe_condition', '1/10 volume reagent; 37 °C, ' +
                      ('15 min' if control == 'tbia' else '30 min'), K.CONDITION)
    note = {'tbia': 'TBIA can bridge two 2′-OH groups; it also leaves monoadducts. Positions are not assigned.',
            'ia': 'IA leaves 2′-O monoadducts only.',
            'none': 'No adduct is installed.'}[control]
    probed = g.product('probe_product', {'tbia': 'TBIA-treated RNA', 'ia': 'IA-treated RNA',
                                         'none': 'DMSO-treated RNA'}[control], K.MOLECULAR,
                       state=rna_state(target, 'Probed RNA', note=note))
    g.react('probe', {'tbia': 'Crosslink nearby riboses with TBIA', 'ia': 'Acylate riboses with IA',
                      'none': 'Treat with DMSO only'}[control],
            S.CHEMICAL_CONVERSION if control != 'none' else S.GENERIC,
            ((x, R.TEMPLATE), (probe, R.STRUCTURAL), (probe_c, R.CONDITION)), (probed,),
            changes_molecule=control != 'none',
            **({'reason': 'Solvent-only control.'} if control == 'none' else {}))
    x = clean(g, 'desalt', probed, 'Desalt the probed RNA', 'G-50 spin column')
    primer = g.input('rt_primer', '3′-cassette RT primer (10 pmol)', K.OLIGO, source=MERINO,
                     state=Construct([Segment('3′-cassette RT primer', RT_PRIMER)], name='RT primer'))
    anneal_c = g.input('primer_anneal_condition', '95 °C 1 min, then ice', K.CONDITION)
    primed = g.product('primed_rna', 'RNA with annealed RT primer', K.MOLECULAR,
                       state=primed_state(target, 'Probed RNA'))
    carried = g.product('carried_rt_primer', 'RT primer within the primed preparation', K.OLIGO,
                        state=primer.state)
    g.react('primer_anneal', 'Anneal the RT primer to the 3′ cassette', S.HYBRIDIZATION,
            ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (anneal_c, R.CONDITION)), (primed, carried))
    rt_nt = g.input('rt_nt', 'dNTPs, 200 µM', K.MOLECULAR)
    rt_c = g.input('rt_condition', '20 mM Tris-HCl pH 8.8, 10 mM (NH4)2SO4, 10 mM KCl, 2 mM MgCl2, '
                   '0.1% Triton X-100; 65 °C, 4 h', K.CONDITION)
    rt = g.input('rt_c8', 'RT-C8 reverse transcriptase (0.04 mg/mL)', K.CATALYST)
    copied = g.product('copy', 'RNA–cDNA hybrids', K.MOLECULAR, state=copied_state(target))
    g.react('rt_jump', 'Copy the RNA; crosslinks can make the enzyme skip an interval',
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (rt, R.CATALYST), (carried, R.STRUCTURAL),
                                      (rt_nt, R.NUCLEOTIDES),
                                      (rt_c, R.CONDITION)), (copied,))
    x = clean(g, 'post_rt', copied, 'Desalt the reverse-transcription products', 'G-50 spin column')
    x = allocate(g, 'allocate1', x, 'RT products for step 1 PCR (12 of 50 µL)', 'Remaining RT reaction')

    q5 = g.input('q5', 'Q5 Hot Start DNA polymerase', K.CATALYST)
    pcr_nt = g.input('pcr_nt', 'PCR dNTPs', K.MOLECULAR)
    s1 = {name: g.input('pcr1_' + name.lower(), name + ' (Smola Table 3; window from the Merino cassette)',
                        K.OLIGO, state=smola_primer(name), inferred=True, source=SMOLA + '; ' + MERINO)
          for name in ('Step1Fwd', 'Step1Rev')}
    pcr1_c = g.input('pcr1_condition', '50 µL Q5 Hot Start PCR, 25 cycles', K.CONDITION)
    amp1_c = pcr1_construct(target)
    amp1 = g.product('pcr1_mix', 'Step 1 amplicons', K.MOLECULAR, inferred=True,
                     state=Scene.duplex(list(amp1_c), label='INFERRED — step 1 amplicon'))
    g.react('pcr1', 'Copy the cDNA and add partial Illumina adapters', S.PCR,
            ((x, R.TEMPLATE), (s1['Step1Fwd'], R.STRUCTURAL), (s1['Step1Rev'], R.STRUCTURAL),
             (q5, R.CATALYST), (pcr_nt, R.NUCLEOTIDES), (pcr1_c, R.CONDITION)), (amp1,),
            geometry=StrandPCRGeometry(x.state, (
                PCRStrandContact('cdna', s1['Step1Fwd'].id, s1['Step1Fwd'].state, len(FIVE_CASSETTE)),),
                statement='INFERRED — Step1Fwd pairs through the 14-nt 5′-cassette sequence with the '
                          'cDNA 3′ end; Step1Rev repeats the RT primer and primes on the first copies.'),
            source=SOURCE + '; ' + SMOLA)
    x = clean(g, 'pcr1_clean', amp1, 'Remove excess primers on beads', 'AMPure beads, 1:1')
    dil_c = g.input('dilute_condition', 'Dilute to 0.5 ng/µL', K.CONDITION)
    diluted = g.product('diluted', 'Diluted step 1 amplicons', K.MOLECULAR, state=x.state)
    g.react('dilute', 'Dilute the step 1 product', S.GENERIC, ((x, R.TEMPLATE), (dil_c, R.CONDITION)),
            (diluted,), changes_molecule=False)
    x = allocate(g, 'allocate2', diluted, 'Step 1 amplicons for step 2 PCR (1 ng)', 'Remaining diluted product')
    s2 = {name: g.input('pcr2_' + name.lower(), name + ' (Smola Table 3)', K.OLIGO,
                        state=smola_primer(name), inferred=True, source=SMOLA)
          for name in ('UniFwd', 'UniRev')}
    pcr2_c = g.input('pcr2_condition', 'Q5 Hot Start PCR, 10 cycles', K.CONDITION)
    lib_c = library_construct(target)
    amp2 = g.product('pcr2_mix', 'Indexed library', K.LIBRARY, inferred=True,
                     state=Scene.duplex(list(lib_c), label='INFERRED — indexed SHAPE-JuMP library'))
    g.react('pcr2', 'Complete the Illumina ends and add the TruSeq barcode', S.PCR,
            ((x, R.TEMPLATE), (s2['UniFwd'], R.STRUCTURAL), (s2['UniRev'], R.STRUCTURAL),
             (q5, R.CATALYST), (pcr_nt, R.NUCLEOTIDES), (pcr2_c, R.CONDITION)), (amp2,),
            geometry=StrandPCRGeometry(x.state, (
                PCRStrandContact('bottom', s2['UniRev'].id, s2['UniRev'].state, 20),),
                statement='INFERRED — UniRev pairs over 20 nt of the partial Read 1 adapter added by '
                          'Step1Rev; UniFwd overlaps 15 nt of the Step1Fwd Read 2 arm and adds the '
                          'barcode and P7.'),
            source=SOURCE + '; ' + SMOLA)
    x = clean(g, 'pcr2_clean', amp2, 'Remove short products on beads', 'AMPure beads, 1:1')
    device = g.input('miseq', 'Illumina MiSeq, 300-nt kit (P546, M-Box, VS); 500 nt RNase P; 600 nt group II',
                     K.CONDITION)
    submitted = g.product('submitted_library', 'Indexed library at sequencing', K.LIBRARY,
                          state=x.state, inferred=True)
    g.react('submit_library', 'Pool barcoded libraries for MiSeq sequencing', S.GENERIC,
            ((x, R.TEMPLATE), (device, R.CONDITION)), (submitted,), changes_molecule=False)
    g.sequence(submitted, SequencingPlan(
        library=lib_c, primers=(READ1, READ2, INDEX1), acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation=('Paired MiSeq reads. ' + (
            f'The P546 TBIA replicate SRR13290897 stores variable-length mates (means '
            f'{P546_STORED_READS[0][0]} and {P546_STORED_READS[1][0]} bases) after quality trimming. '
            if target == 'p546' and control == 'tbia' else '') +
            'Cycle counts, the barcode members and the index read are not reported.')))
    g.annotate(SourceDiscrepancy(
        'pcr2_unirev', 'Smola Table 3 gives UniRev the same purpose as UniFwd',
        (SourceClaim('Smola et al. 2015 Table 3, UniFwd row', 'Completes the Illumina adapter on the 5′ end of the amplicon'),
         SourceClaim('Smola et al. 2015 Table 3, UniRev row', 'Completes the Illumina adapter on the 5′ end of the amplicon')),
        'Draw UniRev on the Step1Rev (Read 1) end.',
        'UniRev carries P5 and the Read 1 adapter that overlaps Step1Rev, which the same table places '
        'at the 3′ end of the amplicon. The sequences are unaffected.',
        'None for the drawn molecule.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    for ident in (*g.materials, *g.steps):
        g.declare_reviewed_scope((ident,), SOURCE)
    g.add_source_item(SourceItem(
        'pending', 'Cited cassette and library sequences, native primer contacts and read cycles',
        'The published Methods refer the template cassettes and the RT primer to reference 5 '
        '(Merino et al. 2005) and the two-step PCR to reference 52 (Smola et al. 2015).'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', target='pcr1',
        reason='Reviewed 2026-12-22: Merino 2005 Figure 7B cassettes and Methods RT primer, Smola 2015 '
               'published Table 3 primer bodies; the NIHMS1716012 Supporting Datasets hold analysis '
               'outputs (deletion rates, DMD restraints, PyMOL sessions) and no procedure.'))
    return g


def protocol_graph():
    return graph_for_control(target='p546').require_publishable()


# ----- page --------------------------------------------------------------------------------

def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    readout = SequencingReadout(
        'submitted_library', caption='INFERRED — indexed P546 library from the cited two-step design',
        note='Read 1 starts with five random bases and the RT primer, then reads the cDNA, which is '
             'complementary to the RNA from its 3′ end. Read 2 starts with five random bases and the '
             '5′ cassette, then reads the RNA sequence from its 5′ end. After alignment to the RNA '
             'reference, internal deletions mark places where reverse transcription skipped an '
             'interval, often at a TBIA crosslink. IA and DMSO libraries measure background '
             'deletions. The TruSeq barcode identifies the sample.')
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info(f'<a href="{ARTICLE}">Christy et al. (2021)</a>. TBIA links pairs of nearby 2′-OH groups '
             'in a folded RNA. The engineered reverse transcriptase RT-C8 can skip across such a link, so '
             'the cDNA carries a deletion whose ends report two RNA nucleotides that were close in space. '
             'The example is the Tetrahymena P546 intron domain treated with TBIA.'),
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the structure cassettes and RT primer are drawn from the cited Merino et al. '
             '(2005) design, and the PCR primers from the cited Smola et al. (2015) Table 3; the study '
             'does not print its own orders. The 5′-cassette primer window may extend into the P546 '
             'sequence. Target RNA bases other than the P5b tract are placeholders; crosslink and '
             'deletion positions are not assigned.'),
        AnnotationSlot.INTRO,
        '<h2>From the folded RNA to the indexed library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        readout.render_library(graph),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<details><summary>Published discrepancy in the cited PCR protocol</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Cassette and primer orders</summary>',
        info('Merino et al. (2005) Figure 7B cassettes (RNA) and RT primer; Smola et al. (2015) '
             'Table 3 primers with the cassette windows filled in.'),
        oligo('5′ structure cassette (RNA)', (Segment('5′ cassette', FIVE_CASSETTE),)),
        oligo('3′ structure cassette (RNA)', (Segment('3′ linker', THREE_LINKER),
                                              Segment('RT primer binding site', RT_SITE))),
        oligo('RT primer', (Segment('RT primer', RT_PRIMER),)),
        *[oligo(name, tuple(smola_primer(name))) for name in SMOLA_PRIMERS],
        '</details>',
        f'<details><summary>Matched P546 sequencing archive</summary><p><a href="{P546_ARCHIVE}">'
        'TBIA-treated P546 replicate 1</a> (SRR13290897), paired MiSeq reads.</p>'
        f'<p>{SOURCE}</p></details>',
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    r = ProbedRNA('ACGUAC', ((1, 4),)); copy = r.selected_copy((5, 4, 1, 0))
    c('Selected jumped DNA omits the caller-supplied interval only', copy, 'GTGT')
    c('An RT jump does not delete RNA', r.sequence, 'ACGUAC')
    try:
        r.selected_copy((5, 1, 4)); bad = False
    except ValueError:
        bad = True
    c('Copying path cannot reverse template traversal', bad, True)
    g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    c('No-reagent control does not claim covalent transformation',
      graph_for_control('none').steps['probe'].changes_molecule, False)
    c('Control graphs are complete as well',
      [graph_for_control(b).publication_problems() for b in ('ia', 'none')], [[], []])
    folder = sources_root() / 'shape-jump__10.1021+acs.biochem.1c00270'
    merino = Source(folder / 'user_shapejump_ja043822v.pdf.txt', 'Merino 2005 JACS, Methods')
    if have(c, merino):
        c('Merino Methods print the RT primer', 'GAA\nCCG GAC CGA AGC CCG' in merino.path.read_text()
          or 'GAACCGGACCGAAGCCCG' in ''.join(merino.path.read_text().split()), True)
    template = g.materials['folded'].state.strands['rna'].segs[2]
    structural = Source(folder / 'pdb-1GID.fasta', 'Original PDB 1GID reference FASTA')
    if have(c, structural):
        header, *sequence = structural.path.read_text().splitlines()
        c('Published P5b window occurs once in the structural reference',
          (header.startswith('>1GID_1|'), ''.join(sequence).count(template.top)), (True, 1))
    archive = Source(folder / 'sra-SRX9719891-full.xml', 'Official P546 TBIA replicate SRA XML')
    if have(c, archive):
        record = ET.parse(archive.path)
        reads = record.findall(".//RUN[@accession='SRR13290897']/Statistics/Read")
        c('Matched P546 archive has variable paired reads on MiSeq',
          (record.findtext('.//EXPERIMENT/TITLE'), record.findtext('.//INSTRUMENT_MODEL'),
           tuple((read.get('average'), read.get('stdev')) for read in reads)),
          ('SHAPE-JuMP of P546 Treated with TBIA', 'Illumina MiSeq', P546_STORED_READS))
    smola = Source(folder / 'user_nprot.2015.103.pdf.txt', 'Smola 2015 Nat. Protoc. published Table 3')
    if have(c, smola):
        text = ''.join(smola.path.read_text().split())
        for name in SMOLA_PRIMERS:
            c('Published Table 3 prints ' + name,
              (''.join(SMOLA_PRINTED[name]) == smola_printed_form(name),
               all(piece in text for piece in SMOLA_PRINTED[name])), (True, True))
    c.report()


if __name__ == '__main__':
    selftest()
