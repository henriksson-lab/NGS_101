"""m1A-ID-seq: protocol-owned graph and page.

Authority: Li et al., Nat. Chem. Biol. 12, 311 (2016), doi:10.1038/nchembio.2040,
published Online Methods (m1A-ID-seq; read 2026-12-22 from the version of record) and
Supplementary Figures 3-5; authors' GEO records GSM1906563 / GSM1906565. The library
steps use the named NEBNext Ultra RNA kit (E7530); its standard adaptor and primers are
drawn inferred from the NEB E7335 component orders under the 2026-12-20 vendor rule.
"""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, panel, revcomp
from dumbbell import Dumbbell, OpenedDumbbell
from adapter_ligation import reported_adapter_end
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import illumina as il

# P5 ends in ACAC, the first four bases of TruSeq Read 1; the universal primer shares them.
READ1_AFTER_P5 = il.NEBNEXT_UNIVERSAL_PRIMER[len(il.P5):]
assert il.P5 + READ1_AFTER_P5 == il.NEBNEXT_UNIVERSAL_PRIMER and il.TRUSEQ_READ1.endswith(READ1_AFTER_P5)

import seqprimers as sp
from protocol_model import role
from protocol_graph import (DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceItem, SourceCoverage, SourceClaim, SourceDiscrepancy,
                            SequencingPlan, Terminal, Disposition)
SOURCE = ('Li et al. (2016), doi:10.1038/nchembio.2040, published Online Methods (m1A-ID-seq), '
          'Supplementary Figures 3–5 and author-deposited WT-IP and demethylated sample metadata.')
METHODS = 'Li et al. 2016, published Online Methods, m1A-ID-seq'
KIT = 'NEBNext Ultra RNA Library Prep Kit for Illumina (E7530, unstranded)'
VENDOR = METHODS + '; ' + KIT + '; NEB E7335 NEBNext Multiplex Oligos component orders (inferred)'
STANDARD_BASIS = ('The published Methods name ' + KIT + ' after AMV random-primed reverse '
                  'transcription. Under the 2026-12-20 standard-chemistry rule the NEBNext loop '
                  'adaptor, USER opening, Universal PCR Primer, Index Primer and TruSeq read sites '
                  'are drawn inferred from the NEB E7335 component orders. The index member used '
                  'for each sample is not reported.')
PAGE_FILE = 'm1a-id-seq.html'
TITLE = 'm1A-ID-seq — m1A immunoprecipitation and demethylation comparison'
NATIVE_ARCHIVE = 'Untreated archive run SRR2636907 stores two fixed 101-base reads per spot on HiSeq 2500.'
NATIVE_DEPOSIT = DepositedReadLayout(
    'SRR2636907', (('Read 1', 101), ('Read 2', 101)), 'https://www.ncbi.nlm.nih.gov/sra/SRR2636907')
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
OPENED = il.NEBNEXT_USER_OPENED
I7 = feature('m1a_id.i7', 'sample_index', 'unknown')
INSERT = Segment('IP RNA-derived insert', 'X' * 24, placeholder=True)
# Source SI Figures 4–5 designate position 1322. The base window is from
# human 28S RefSeq NR_003287.4 positions 1313–1331 (1-based).
UPSTREAM = 'CCCGUCUUG'
DOWNSTREAM = 'AACACGGAC'
NATIVE = (*UPSTREAM, 'm1A', *DOWNSTREAM)


def hairpin_oligo():
    """NEBNext Adaptor for Illumina, standard vendor order, inferred."""
    p = il.NEBNEXT_HAIRPIN_DU_POS
    n = HAIRPIN.stem_len
    end = len(HAIRPIN.sequence) - HAIRPIN.overhang_3_len
    seq = HAIRPIN.sequence
    return Construct([
        Segment('5′ stem', seq[:n], 'r2', inferred=True),
        Segment('Read 2-side loop', seq[n:p], 'r2', inferred=True),
        Segment('dU', seq[p:p + 1], 'w1', inferred=True),
        Segment('Read 1-side loop', seq[p + 1:end - n], 'r1', inferred=True),
        Segment('3′ stem', seq[end - n:end], 'r1', inferred=True),
        Segment('3′ dT', HAIRPIN.overhang_3, inferred=True),
    ], name='INFERRED — NEBNext loop adaptor')


UNIVERSAL = Construct([Segment('P5', il.P5, 'p5', inferred=True),
                       Segment('Read 1 arm', READ1_AFTER_P5, 'r1', inferred=True)],
                      name='INFERRED — NEBNext Universal PCR Primer')
INDEX = Construct([Segment('P7', il.P7, 'p7', inferred=True),
                   Segment('i7 index', 'N' * 6, 'idx', placeholder=True, inferred=True, feature=I7),
                   Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2', inferred=True)],
                  name='INFERRED — NEBNext Index Primer; index member unreported')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


def rna_fragment(label, *, methylated=True):
    sc = Scene()
    site = Segment('m1A' if methylated else 'A after AlkB demethylation', 'A',
                   note='N1-methyladenosine' if methylated else 'Demethylated adenosine')
    sc.strand('RNA', [role('RNA 5′ interval'), site, role('RNA 3′ interval')], label=label)
    return sc


def first_strand_view(label):
    rna = Segment('RNA template interval', 'X' * 24, placeholder=True)
    copy = Segment('Random-primed cDNA interval', 'X' * 24, placeholder=True)
    sc = Scene()
    sc.strand('RNA', [rna], label=label)
    sc.anneal('cDNA', [copy], to='RNA', pair=(copy.name, rna.name),
              label='First-strand cDNA; copies that stop at m1A end there')
    return sc


def rna_window(center):
    return (
        Segment('upstream reference interval', UPSTREAM),
        role('m1A1322') if center == 'm1A' else Segment('A1322 after selected demethylation', 'A'),
        Segment('downstream reference interval', DOWNSTREAM),
    )


def molecular_window(center, *, stage='input'):
    scene = Scene()
    upstream, site, downstream = rna_window(center)
    scene.strand('rna', (role('upstream RNA context'), upstream, site, downstream,
                        role('downstream RNA context')), label='Human 28S model interval')
    downstream_context = role('downstream DNA context')
    if stage == 'selected stop':
        first_dna = SelectedRNA(NATIVE).selected_stop(len(UPSTREAM))
        copied = Segment('copied downstream interval', first_dna, inferred=True)
        scene.anneal('cdna', (downstream_context, copied), to='rna',
                     pair=(copied.name, downstream.name), unpaired=(downstream_context.name,),
                     label='Selected cDNA that stops before m1A1322')
    if stage == 'selected copy':
        demethylated = SelectedRNA(NATIVE).demethylated({len(UPSTREAM)})
        first_dna = revcomp(''.join(demethylated.residues).replace('U', 'T'))
        downstream_count = len(DOWNSTREAM)
        copied = Segment('copied downstream interval', first_dna[:downstream_count], inferred=True)
        copied_site = Segment('DNA opposite demethylated A1322', first_dna[downstream_count], inferred=True)
        copied_upstream = Segment('copied upstream interval', first_dna[downstream_count+1:], inferred=True)
        upstream_context = role('upstream DNA context')
        scene.anneal('cdna', (downstream_context, copied, copied_site, copied_upstream,
                             upstream_context), to='rna', pair=(copied.name, downstream.name),
                     unpaired=(downstream_context.name, upstream_context.name),
                     label='Selected first-strand cDNA across A1322')
    return scene


@dataclass(frozen=True)
class SelectedRNA:
    residues:tuple[str,...]
    def __post_init__(self):
        if not self.residues or any(x not in {'A','C','G','U','m1A','m6A'} for x in self.residues):raise ValueError('explicit supported RNA chemical residues required')
    def demethylated(self,positions):
        positions=frozenset(positions)
        if any(type(i)is not int or not 0<=i<len(self.residues) or self.residues[i]!='m1A' for i in positions):raise ValueError('selected demethylation requires actual m1A sites')
        return replace(self,residues=tuple('A' if i in positions else x for i,x in enumerate(self.residues)))
    def selected_stop(self,index):
        if type(index)is not int or not 0<=index<len(self.residues) or self.residues[index]!='m1A':raise ValueError('selected m1A-mediated stop only, not a universal stall prediction')
        suffix=self.residues[index+1:]
        if any(x not in {'A','C','G','U'} for x in suffix):raise ValueError('other modified-site copying choices must be supplied, not predicted')
        return revcomp(''.join(suffix).replace('U','T'))

def comparison_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    rna = g.input('ip_rna', 'IP-enriched RNA prepared for the demethylation comparison',
                  K.MOLECULAR, primary=True, state=molecular_window('m1A'))
    native = g.input('native_ip_rna', 'Untreated IP-enriched RNA from the native comparison',
                     K.MOLECULAR, primary=True, state=molecular_window('m1A'))
    enzyme = g.input('demethylase', 'Purified AlkB demethylase (published Online Methods)',
                     K.CATALYST)
    treated = g.product('treated', 'Selected demethylated 28S RNA; residual RNA remains possible',
                        K.MOLECULAR, state=molecular_window('A'))
    g.react('demethylate', 'Remove the methyl group at the selected m1A1322 site',
            S.CHEMICAL_CONVERSION, ((rna, R.TEMPLATE), (enzyme, R.CATALYST)), (treated,))
    primer = g.input('rt_primer', 'Source AMV priming reagent; exact oligo and geometry unassigned',
                     K.OLIGO)
    rt = g.input('amv', 'AMV reverse transcriptase', K.CATALYST)
    dntp = g.input('dntp', 'Source 0.2 mM dNTP substrate', K.MOLECULAR)
    magnesium = g.input('magnesium', 'Source 10 mM Mg²⁺ condition', K.CONDITION)
    reagents = ((primer, R.STRUCTURAL), (dntp, R.NUCLEOTIDES), (rt, R.CATALYST),
                (magnesium, R.CONDITION))
    hybrid = g.product('hybrid', 'Selected complementary copy across demethylated A1322',
                       K.QC, state=molecular_window('A', stage='selected copy'))
    native_hybrid = g.product('native_hybrid', 'Native RNA with selected pre-m1A RT-stop product',
                              K.QC, state=molecular_window('m1A', stage='selected stop'))
    g.react('rt', 'INFERRED — selected AMV copy across demethylated A1322',
            S.REVERSE_TRANSCRIPTION, ((treated, R.TEMPLATE), *reagents), (hybrid,))
    g.react('native_rt', 'INFERRED — selected AMV stop before native m1A1322',
            S.REVERSE_TRANSCRIPTION, ((native, R.TEMPLATE), *reagents), (native_hybrid,))
    for material in (hybrid, native_hybrid):
        g.mark_terminal(Terminal(material.id, Disposition.QC,
                                 'Selected analytical 28S reverse-transcription comparison.'))
    g.declare_reviewed_scope(
        ('ip_rna', 'native_ip_rna', 'demethylase', 'demethylate', 'rt_primer', 'amv', 'dntp',
         'magnesium', 'rt', 'native_rt'), SOURCE)
    return g


def protocol_graph():
    return library_graph('native', 'GSM1906563').require_publishable()


def _cleanup(g, key, x, label, condition, *, source=METHODS, kept_label=None):
    cond = g.input(key + '_condition', condition, K.SELECTION, source=source)
    kept = g.product(key + '_kept', kept_label or 'Recovered preparation', K.MOLECULAR,
                     state=x.state, inferred=x.inferred)
    waste = g.product(key + '_waste', 'Removed workup fractions', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (cond, R.SELECTION)), (kept, waste),
            source=source, changes_molecule=False)
    g.discard(waste, 'Removed by the stated workup; recovery is not presumed complete.')
    return kept


def library_graph(name, accession):
    if name not in ('native', 'demethylated'):
        raise ValueError('choose the untreated or demethylated IP library')
    g = ProtocolGraph(TITLE + ' / ' + name, authority=SOURCE, representation='published_instance')
    deposit = 'Author-deposited sample record ' + accession
    rna = g.input(name + '_fragments', 'Fragmented HEK293T poly(A)+ RNA (~150 nt)', K.MOLECULAR,
                  primary=True, state=rna_fragment('Fragmented poly(A)+ RNA carrying m1A'),
                  source=METHODS)
    antibody = g.input(name + '_antibody', 'Anti-m1A monoclonal antibody (MBL D345-3)',
                       K.SELECTION, source=METHODS)
    ipp = g.input(name + '_ipp', 'IPP buffer, overnight at 4 °C after RNA denaturation',
                  K.CONDITION, source=METHODS)
    bound = g.product(name + '_bound', 'Antibody-bound m1A-containing RNA fragments',
                      K.MOLECULAR, state=rna.state)
    flow = g.product(name + '_flowthrough', 'Unbound RNA fragments', K.WASTE)
    g.react(name + '_ip', 'Bind m1A-containing fragments with the anti-m1A antibody',
            S.AFFINITY_CAPTURE, ((rna, R.TEMPLATE), (antibody, R.SELECTION), (ipp, R.CONDITION)),
            (bound, flow), source=METHODS)
    g.discard(flow, 'Unbound fragments are removed with the resin washes.')
    resin = g.input(name + '_resin', 'Protein A/G UltraLink resin', K.SELECTION, source=METHODS)
    washes = g.input(name + '_washes', '2 h at 4 °C; washes in IPP, low-salt, high-salt and TEN buffers',
                     K.CONDITION, source=METHODS)
    captured = g.product(name + '_captured', 'Resin-captured antibody–RNA complexes',
                         K.MOLECULAR, state=rna.state)
    wash = g.product(name + '_wash_waste', 'Removed wash fractions', K.WASTE)
    g.react(name + '_resin_capture', 'Capture the complexes on Protein A/G resin and wash',
            S.CLEANUP, ((bound, R.TEMPLATE), (resin, R.SELECTION), (washes, R.CONDITION)), (captured, wash),
            source=METHODS, changes_molecule=False)
    g.discard(wash, 'Wash fractions removed.')
    competitor = g.input(name + '_competitor', '3 mg/mL N1-methyladenosine nucleoside in IPP buffer',
                         K.CONDITION, source=METHODS)
    eluate = g.product(name + '_eluate', 'Competitively eluted m1A-containing RNA', K.MOLECULAR,
                       state=rna.state)
    spent = g.product(name + '_spent_resin', 'Resin and retained antibody after elution', K.WASTE)
    g.react(name + '_elute', 'Release the RNA by competition with free m1A nucleoside',
            S.EXTRACTION, ((captured, R.TEMPLATE), (competitor, R.CONDITION)), (eluate, spent),
            source=METHODS, changes_molecule=False)
    g.discard(spent, 'Resin fraction removed after elution.')
    ip = _cleanup(g, name + '_phenol', eluate, 'Purify the eluted RNA',
                  'Phenol–chloroform extraction and ethanol precipitation',
                  kept_label='Purified m1A-enriched IP RNA')
    reviewed = [rna.id, antibody.id, ipp.id, name + '_ip', resin.id, washes.id, name + '_resin_capture',
                competitor.id, name + '_elute', name + '_phenol_condition', name + '_phenol']
    if name == 'demethylated':
        alkb = g.input('alkb', 'Purified AlkB (protein:RNA about 2:1)', K.CATALYST, source=METHODS)
        buffer = g.input('alkb_buffer', 'MES pH 6.5 with Fe(II), 2-ketoglutarate, ascorbate and '
                         'RNase inhibitor; 2 h at 37 °C', K.CONDITION, source=METHODS)
        demethylated = g.product('alkb_product', 'IP RNA after AlkB demethylation',
                                 K.MOLECULAR, state=rna_fragment('Demethylated IP RNA', methylated=False))
        g.react('demethylate', 'AlkB removes the N1-methyl group from m1A',
                S.CHEMICAL_CONVERSION, ((ip, R.TEMPLATE), (alkb, R.CATALYST), (buffer, R.CONDITION)),
                (demethylated,), source=METHODS,
                reason='Residual m1A can remain where demethylation is incomplete.')
        edta = g.input('alkb_edta', '5 mM EDTA', K.CONDITION, source=METHODS)
        quenched = g.product('alkb_quenched', 'Quenched demethylation reaction', K.MOLECULAR,
                             state=demethylated.state)
        g.react('quench', 'Stop the demethylation with EDTA', S.QUENCHING,
                ((demethylated, R.TEMPLATE), (edta, R.CONDITION)), (quenched,), source=METHODS,
                changes_molecule=False)
        ip = _cleanup(g, 'alkb_phenol', quenched, 'Purify the demethylated RNA',
                      'Phenol–chloroform extraction and ethanol precipitation',
                      kept_label='Purified demethylated IP RNA')
        reviewed += ['alkb', 'alkb_buffer', 'demethylate', 'alkb_edta', 'quench',
                     'alkb_phenol_condition', 'alkb_phenol']
    primer = g.input(name + '_random_rt', 'Random primers', K.OLIGO, source=METHODS,
                     state=Construct([Segment('random primer', 'N' * 6, placeholder=True)]))
    amv = g.input(name + '_amv', 'AMV reverse transcriptase (NEB)', K.CATALYST, source=METHODS)
    nt = g.input(name + '_rt_dntp', 'dNTPs, 0.2 mM each', K.MOLECULAR, source=METHODS)
    rt_buffer = g.input(name + '_rt_buffer', 'Tris pH 7.0, KCl, DTT and 10 mM MgCl₂; 42 °C, 1 h',
                        K.CONDITION, source=METHODS)
    first = g.product(name + '_first_copy', 'First-strand cDNA on the IP RNA', K.MOLECULAR,
                      state=first_strand_view('IP RNA template' if name == 'native'
                                              else 'Demethylated IP RNA template'))
    g.react(name + '_copy', 'Random-primed AMV reverse transcription; copies can stop at m1A',
            S.REVERSE_TRANSCRIPTION, ((ip, R.TEMPLATE), (primer, R.STRUCTURAL), (amv, R.CATALYST),
                                       (nt, R.NUCLEOTIDES), (rt_buffer, R.CONDITION)),
            (first,), source=METHODS)
    second_primer = g.input(name + '_random_second', 'Random primers for second-strand synthesis',
                            K.OLIGO, source=METHODS,
                            state=Construct([Segment('random primer', 'N' * 6, placeholder=True)]))
    second_mix = g.input(name + '_second_mix', 'Kit second-strand synthesis enzyme mix',
                         K.CATALYST, inferred=True, source=VENDOR)
    duplex = g.product(name + '_ds_cdna', 'Double-stranded cDNA', K.MOLECULAR,
                       state=Scene.duplex([INSERT], label='Double-stranded cDNA interval'))
    g.react(name + '_second', 'Random-primed second-strand synthesis replaces the RNA strand',
            S.EXTENSION, ((first, R.TEMPLATE), (second_primer, R.STRUCTURAL),
                          (second_mix, R.CATALYST)), (duplex,), source=METHODS,
            reason='The Methods note that random priming of both strands and end repair lose the '
                   'exact first-strand stop positions; the m1A signal is IP enrichment and its '
                   'loss after demethylation.')
    ds = _cleanup(g, name + '_ds_ampure', duplex, 'Recover the double-stranded cDNA',
                  'AMPure XP beads', source=VENDOR, kept_label='Purified double-stranded cDNA')
    end_mix = g.input(name + '_end_prep', 'NEBNext End Prep enzyme mix and buffer', K.CATALYST,
                      inferred=True, source=VENDOR)
    tailed = g.product(name + '_tailed', 'End-repaired, dA-tailed cDNA', K.MOLECULAR,
                       state=dA_tailed_scene(repair_and_dA_tail(Construct([INSERT]), inferred=True),
                                             label='INFERRED — end-repaired, dA-tailed cDNA'),
                       inferred=True, source=VENDOR)
    g.react(name + '_end_repair', 'INFERRED — repair, phosphorylate and dA-tail the cDNA ends',
            S.END_REPAIR, ((ds, R.TEMPLATE), (end_mix, R.CATALYST)), (tailed,), source=VENDOR)
    adapter_state = hairpin_oligo()
    adapter = g.input(name + '_adaptor', 'INFERRED — NEBNext loop adaptor', K.ADAPTER,
                      state=adapter_state, inferred=True, source=VENDOR)
    ligase = g.input(name + '_ligase', 'NEBNext ligation master mix', K.CATALYST,
                     inferred=True, source=VENDOR)
    *insert, tail = tailed.state.strands['top'].segs
    donor = adapter_state.top()
    closed = Dumbbell(Construct(insert, name='IP cDNA'), donor, donor,
                      name='INFERRED — loop adaptor sealed at both dA-tailed ends',
                      left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
                      insert_overhang=tail.top, adapter_overhang=donor[-1])
    ligated = g.product(name + '_ligated', 'Loop-adaptor-sealed cDNA with free adaptor',
                        K.MOLECULAR, state=closed, inferred=True, source=VENDOR)
    g.react(name + '_ligate', 'INFERRED — seal a loop adaptor to each dA-tailed end',
            S.LIGATION, ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), source=VENDOR,
            geometry=reported_adapter_end(
                'NEBNext loop adaptor', kind='cohesive', polarity='3-prime',
                terminal_sequence=donor[-1], body_sequence=donor[:-1],
                substrate_scenes=(tailed.state,), inferred=True,
                statement='The adaptor 3′ dT pairs with each insert dA (standard NEB E7335 order, inferred).'))
    user = g.input(name + '_user', 'NEBNext USER enzyme', K.CATALYST, inferred=True, source=VENDOR)
    opened = OpenedDumbbell(closed, OPENED, OPENED, name='INFERRED — USER-opened adaptor arms')
    opened_mat = g.product(name + '_opened', 'USER-opened adaptor-ligated cDNA', K.MOLECULAR,
                           state=opened, inferred=True, source=VENDOR)
    g.react(name + '_user_open', 'INFERRED — USER removes the dU and opens both adaptor loops',
            S.DIGESTION, ((ligated, R.TEMPLATE), (user, R.CATALYST)), (opened_mat,), source=VENDOR)
    template = _cleanup(g, name + '_ligation_ampure', opened_mat, 'Recover the adaptor-ligated cDNA',
                        'AMPure XP beads', source=VENDOR, kept_label='Purified adaptor-ligated cDNA')
    single = Construct((
        Segment('USER-opened Read 1 arm', opened.left.right_arm, 'r1', inferred=True),
        INSERT, Segment('Retained insert dA', closed.insert_overhang, inferred=True),
        Segment('USER-opened Read 2 arm', opened.right.left_arm, 'r2', inferred=True),
    ), name='Representative strand after denaturation')
    heat = g.input(name + '_pcr_heat', 'Initial PCR denaturation', K.CONDITION, source=VENDOR)
    separated = g.product(name + '_pcr_strand', single.name, K.MOLECULAR, state=single,
                          chemical_state=single, inferred=True)
    g.react(name + '_separate', 'Separate the opened strands at the start of PCR',
            S.THERMAL_TREATMENT, ((template, R.TEMPLATE), (heat, R.CONDITION)), (separated,),
            source=VENDOR, changes_molecule=False,
            reason='The view follows one strand; the complementary strand is copied in the same way.')
    polymerase = g.input(name + '_polymerase', 'Kit PCR master mix', K.CATALYST, inferred=True,
                         source=VENDOR)
    forward = g.input(name + '_universal', UNIVERSAL.name, K.OLIGO, state=UNIVERSAL,
                      inferred=True, source=VENDOR)
    reverse = g.input(name + '_index', INDEX.name, K.OLIGO, state=INDEX, inferred=True,
                      source=VENDOR)
    contact = len(opened.right.left_arm) + len(closed.insert_overhang)
    first_copy = PrimerExtension(single, INDEX, contact,
                                 'The index primer pairs across the retained dA and the opened Read 2 arm.')
    daughter = first_copy.product('Strand copied from the index primer')
    copied = g.product(name + '_index_copy', daughter.name, K.MOLECULAR, state=daughter,
                       chemical_state=daughter, inferred=True)
    g.react(name + '_index_extension', 'The index primer copies the strand and adds i7 and P7',
            S.EXTENSION, ((separated, R.TEMPLATE), (reverse, R.STRUCTURAL), (polymerase, R.CATALYST)),
            (copied,), geometry=first_copy, source=VENDOR)
    second_copy = PrimerExtension(daughter, UNIVERSAL, len(il.TRUSEQ_READ1),
                                  'The universal primer pairs with the copied Read 1 arm.')
    completed = second_copy.product('INFERRED — NEBNext indexed m1A-ID-seq library strand')
    amplified = g.product(name + '_pcr_product', 'Indexed library before cleanup', K.MOLECULAR,
                          state=completed, inferred=True)
    g.react(name + '_pcr', 'PCR adds P5 from the universal primer and amplifies the library',
            S.PCR, ((copied, R.TEMPLATE), (polymerase, R.CATALYST), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL)), (amplified,), source=VENDOR,
            geometry=PCRGeometry.exact(
                daughter, PCRPrimer(reverse.label, INDEX.top(), contact),
                PCRPrimer(forward.label, UNIVERSAL.top(), len(il.TRUSEQ_READ1)),
                statement='Both standard primers pair on the inferred daughter strand.'))
    library = _cleanup(g, name + '_pcr_ampure', amplified, 'Recover the indexed library',
                       'AMPure XP beads', source=VENDOR, kept_label='Recovered indexed library')
    instrument = g.input(name + '_hiseq_2500', 'Illumina HiSeq 2500, paired-end 2 × 100',
                         K.CONDITION, source=METHODS + '; ' + deposit)
    submitted = g.product(name + '_submission', 'Library presented for paired-end sequencing',
                          K.LIBRARY, state=completed, inferred=True)
    g.react(name + '_submit_library', 'Sequence the library from both ends', S.GENERIC,
            ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=METHODS)
    scope = 'The Methods report paired-end 2 × 100 on HiSeq 2500. '
    if accession == 'GSM1906563':
        scope += NATIVE_ARCHIVE + ' '
    g.sequence(submitted, SequencingPlan(
        library=completed, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 100, 'Read 2': 100},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=(NATIVE_DEPOSIT,) if accession == 'GSM1906563' else (),
        limitation=scope + 'The i7 index carried by the library and its read are not reported. '
              'The sample records state that two artificial 5′ bases added during library '
              'construction were trimmed computationally, with Trim Galore adaptor trimming.'))
    reviewed += [primer.id, amv.id, nt.id, rt_buffer.id, name + '_copy', second_primer.id,
                 name + '_second', instrument.id, name + '_submit_library', submitted.id]
    g.declare_reviewed_scope(tuple(reviewed), METHODS)
    g.declare_reviewed_scope((second_mix.id, name + '_ds_ampure_condition', name + '_ds_ampure',
                              end_mix.id, name + '_end_repair', adapter.id, ligase.id,
                              name + '_ligate', user.id, name + '_user_open',
                              name + '_ligation_ampure_condition', name + '_ligation_ampure',
                              heat.id, name + '_separate', polymerase.id, forward.id, reverse.id,
                              name + '_index_extension', name + '_pcr',
                              name + '_pcr_ampure_condition', name + '_pcr_ampure'), VENDOR)
    g.annotate(SourceDiscrepancy(
        name + '_copy', 'Supplementary Information footer DOI',
        (SourceClaim('Published Supplementary Information (MOESM157), page footers',
                     'Prints doi:10.1038/nbt.2040.'),
         SourceClaim('Published article and publisher supplement link',
                     'The article and its supplement are doi:10.1038/nchembio.2040.')),
        'The model treats the supplement as part of doi:10.1038/nchembio.2040.',
        'Its title, authors and publisher attachment match the article.',
        'None for the chemistry; the footer is a bibliographic misprint.'))
    g.add_source_item(SourceItem('blocked_main', 'Defining main Methods and full library order',
                                 'Published Online Methods for IP, AlkB demethylation, AMV RT and '
                                 'the NEBNext Ultra RNA library.'))
    g.cover_source_item(SourceCoverage('blocked_main', 'modelled', name + '_pcr',
                                       reason=MAIN_REVIEW))
    return g


MAIN_REVIEW = ('Reviewed 2026-12-22: published Online Methods (version of record, user download) '
               'for fragmentation, anti-m1A IP, competitive elution, AlkB demethylation, AMV '
               'random-primed RT, NEBNext Ultra RNA E7530 library construction and HiSeq 2500 '
               '2 × 100 sequencing; the authors’ 2017 Methods Mol Biol chapter §3.7 (same route: '
               'NEBNext second-strand module, NEBNext Ultra DNA library kit, AMPure cleanups). '
               'Standard NEBNext adaptor and primers are inferred under the 2026-12-20 rule; the '
               'index member stays a stated read limitation.')
READOUT = ('Read 1 and Read 2 start in the cDNA insert next to the two adaptor arms and map the two '
           'ends of each IP RNA fragment. The library is unstranded. m1A peaks are regions enriched '
           'in the IP over the input library; demethylation-sensitive peaks lose coverage in the '
           'AlkB-treated library.')


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph()
    comparison = comparison_graph()
    demethylated = library_graph('demethylated', 'GSM1906565')
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info('m1A-ID-seq enriches fragmented poly(A)+ RNA with an anti-m1A antibody. Part of the '
             'enriched RNA is demethylated with AlkB. Untreated and demethylated IP RNA, and the '
             'input, become standard unstranded NEBNext libraries. Peaks that lose signal after '
             'demethylation mark m1A. <a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — ' + STANDARD_BASIS + ' The view follows the untreated wild-type HEK293T '
             'IP library (GSM1906563); the insert is a placeholder.'),
        AnnotationSlot.INTRO,
        '<h2>From fragmented poly(A)+ RNA to the indexed IP library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'native_submission')),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('native_submission', note=READOUT,
                          caption='INFERRED — NEBNext indexed m1A-ID-seq library and read directions'),
        '<details><summary>Demethylated IP-RNA library (GSM1906565)</summary>',
        info('The same IP RNA is treated with AlkB before reverse transcription; the library steps '
             'are unchanged.'),
        workflow_panel(workflow_from_protocol_graph(demethylated, 'demethylated_submission')),
        '</details>',
        '<details><summary>28S m1A1322 reverse-transcription comparison</summary>',
        info('Supplementary Figures 4–5 compare AMV copying of native and demethylated 28S RNA at '
             'm1A1322 (RefSeq NR_003287.4 positions 1313–1331). The cDNA sequences are inferred '
             'selected outcomes; the actual primer and fragment ends are not shown.'),
        workflow_panel(workflow_from_protocol_graph(comparison, 'native_hybrid'), reference=True),
        workflow_panel(workflow_from_protocol_graph(comparison, 'hybrid'), reference=True),
        '</details>',
        '<p class="research-notes"><a href="01_m1a_id_seq.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();x=SelectedRNA(('C','m1A','G','U'))
    c('selected demethylation retains RNA positions and converts m1A to A',x.demethylated({1}).residues,('C','A','G','U'))
    c('native selected stop copies downstream suffix in firstDNA orientation',x.selected_stop(1),'AC')
    c('selected copy does not physically truncate RNA',x.residues,('C','m1A','G','U'))
    try:x.demethylated({0});bad=False
    except ValueError:bad=True
    c('demethylation cannot silently convert ordinary C',bad,True)
    native = protocol_graph()
    demethylated = library_graph('demethylated', 'GSM1906565')
    order = list(demethylated.steps)
    c('AlkB demethylation precedes reverse transcription in the demethylated library',
      order.index('demethylate') < order.index('demethylated_copy'), True)
    c('The untreated library has no demethylation step', 'demethylate' in native.steps, False)
    c('AMV copying receives distinct nucleotide and buffer contributions',
      tuple(port.role for port in native.steps['native_copy'].inputs[-2:]),
      (R.NUCLEOTIDES, R.CONDITION))
    c('USER opening precedes PCR', list(native.steps).index('native_user_open') <
      list(native.steps).index('native_pcr'), True)
    c('Exact archived mate lengths are scoped to the untreated sample',
      (native.sequencing['native_submission'].deposited_reads,
       demethylated.sequencing['demethylated_submission'].deposited_reads),
      ((NATIVE_DEPOSIT,), ()))
    c('Graph passes the publication contract', native.publication_problems(), [])
    c('Page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    src = Source(sources_root()/Path(__file__).resolve().parents[1].name/'user_nchembio.2040.pdf.txt',
                 'Published Online Methods, m1A-ID-seq')
    if have(c, src, label='Published Methods'):
        t = ''.join(src.path.read_text().split())
        c('Published Methods name the NEBNext Ultra RNA kit E7530', 'NEBNextUltraRNALibraryPrepKitforIllumina(E7530)' in t, True)
        c('Published Methods use AMV with random primers', 'AMVReverseTranscriptase(NEB)andrandomprimers' in t, True)
        c('Published Methods demethylate with purified AlkB', 'purifiedAlkB' in t, True)
    c.report()
if __name__=='__main__':selftest()
