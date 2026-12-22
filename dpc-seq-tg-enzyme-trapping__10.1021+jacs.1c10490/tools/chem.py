"""Tg DPC-Seq (Wang lab, JACS 2022): NTHL1 trapping of thymidine glycol and NEBNext library."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, MolecularState, Workflow, complement_segments, feature
import illumina as il
import seqprimers as sp
from dumbbell import Dumbbell
from protocol_graph import (AnnotationSlot, DepositedReadLayout, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, SequencingPlan, Terminal, Disposition)
from adapter_ligation import reported_adapter_end
from pcr import PCRStrandContact, StrandPCRGeometry

TITLE = 'DPC-Seq thymidine-glycol enzyme trapping'
ARTICLE = 'https://doi.org/10.1021/jacs.1c10490'
METHODS = ('Published JACS article (J. Am. Chem. Soc. 2022, 144, 454−462), Experimental Section, '
           'DPC-Seq and the preceding enrichment procedure')
SI = 'Published Supporting Information ja1c10490_si_001, Figure S12 and Table S1'
E7103 = ('NEB E7645/E7103 Ultra II DNA Library Prep manual v6.1 (May 2020), Fig. 1 and §§1–3; '
         'NEBNext Multiplex Oligos (E7335 family) manual p. 5')
AUTHORITY = METHODS + '; ' + SI + '; ' + E7103 + ' for the standard NEBNext adaptor and primers (inferred).'

HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
DU = il.NEBNEXT_HAIRPIN_DU_POS
INDEX = feature('tg_dpc_seq_sample_index', 'sample_index', 'unknown')
LEFT = Segment('Unknown upstream region', 'N' * 12, placeholder=True)
RIGHT = Segment('Unknown downstream region', 'N' * 12, placeholder=True)


def site(trapped):
    if trapped:
        return Segment('Former Tg position (abasic, crosslinked)', 'X', placeholder=True, inferred=True)
    return Segment('Thymidine glycol position', 'T', inferred=True)


def opposite():
    return Segment('Illustrative opposite adenine', 'A', inferred=True)


def tg_duplex(mark, *, trapped=False, tailed=False, label='Selected genomic strand'):
    """Selected lesion interval; after trapping the excised base is replaced by the crosslinked AP site."""
    top = [LEFT, site(trapped), RIGHT]
    bottom = complement_segments(top)
    bottom[1] = opposite()
    tail = Segment('3′ dA', 'A', inferred=True)
    if tailed:
        top.append(tail)
        bottom.append(tail)
    sc = Scene()
    sc.strand('Tg-derived strand', top, mod5='P' if tailed else '', label=label)
    sc.anneal('reciprocal genomic strand', bottom, to='Tg-derived strand',
              pair=(LEFT.name + "'", LEFT.name), unpaired=(bottom[1].name,),
              label='Complementary strand', mod5='P' if tailed else '')
    if tailed:
        for strand in sc.strands:
            sc.ligation_end(strand, tail.name, kind='cohesive', polarity='3-prime', owner='substrate')
    sc.mark('Tg-derived strand', top[1].name, mark)
    return sc


def hairpin_oligo():
    n, seq = HAIRPIN.stem_len, HAIRPIN.sequence
    end = len(seq) - HAIRPIN.overhang_3_len
    return Construct([
        Segment('5′ stem', seq[:n], inferred=True),
        Segment('Read 2-side loop', seq[n:DU], inferred=True),
        Segment('dU', seq[DU:DU + 1], inferred=True),
        Segment('Read 1-side loop', seq[DU + 1:end - n], inferred=True),
        Segment('3′ stem', seq[end - n:end], inferred=True),
        Segment('3′ dT', HAIRPIN.overhang_3, inferred=True),
    ], name='NEBNext Adaptor for Illumina (USER hairpin)')


def opened_scene(mark):
    """USER-opened adaptor on both ends of the selected trapped fragment."""
    r1, r2 = il.NEBNEXT_ARM_READ1, il.NEBNEXT_ARM_READ2
    n = HAIRPIN.stem_len

    def arms(insert, suffix=''):
        return [Segment('Read 1 fork' + suffix, r1[:-n - 1], inferred=True),
                Segment('Read 1-side stem' + suffix, r1[-n - 1:-1], inferred=True),
                Segment('Adaptor dT' + suffix, r1[-1], inferred=True),
                *insert,
                Segment('Insert dA' + suffix, 'A', inferred=True),
                Segment('Read 2-side stem' + suffix, r2[:n], inferred=True),
                Segment('Read 2 fork' + suffix, r2[n:], inferred=True)]
    upper_insert = [LEFT, site(True), RIGHT]
    lower_insert = complement_segments(upper_insert)
    lower_insert[1] = opposite()
    upper = arms(upper_insert)
    lower = arms(lower_insert, ' (lower)')
    scene = Scene()
    scene.strand('upper', upper, label='INFERRED — Tg-derived strand with opened adaptor arms',
                 mod5='OH', mod3='OH')
    scene.anneal('lower', lower, to='upper', pair=(RIGHT.name + "'", RIGHT.name),
                 unpaired=('Read 1 fork (lower)', 'Read 2 fork (lower)', opposite().name),
                 label='INFERRED — complementary strand with opened adaptor arms', mod5='OH', mod3='OH')
    scene.mark('upper', site(True).name, mark)
    return scene


P5_ARM = il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)]
UNIVERSAL_PRIMER = Construct((
    Segment('P5 flow-cell arm', P5_ARM, inferred=True),
    Segment('Read 1 arm', il.TRUSEQ_READ1, inferred=True),
), name='NEBNext Universal PCR Primer')
INDEX_PRIMER = Construct((
    Segment('P7 flow-cell arm', il.P7, inferred=True),
    Segment('i7 index window', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('Read 2 arm', il.TRUSEQ_READ2, inferred=True),
), name='NEBNext Index Primer')
# The library is copied from the complementary strand: Q5 stops at the peptide remnant on the
# Tg-derived strand, so the insert carries the opposite-strand sequence with A at the former site.
FINAL_LIBRARY = Construct((
    Segment('P5 from the universal primer', P5_ARM, inferred=True),
    Segment('Read 1 site from the adaptor', il.TRUSEQ_READ1, inferred=True),
    Segment('Downstream region (complementary strand)', 'N' * 12, placeholder=True),
    Segment('Base opposite the former Tg', 'A', inferred=True),
    Segment('Upstream region (complementary strand)', 'N' * 12, placeholder=True),
    Segment('Insert dA', 'A', inferred=True),
    Segment('Read 2 site from the adaptor and index primer', il.INDEX1_PRIMER, inferred=True),
    Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('P7 from the index primer', il.P7_RC, inferred=True),
), name='INFERRED — NEBNext-indexed Tg DPC-Seq library')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'])


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    x = g.input('dna', 'Genomic DNA from parental HEK293T cells', K.MOLECULAR, primary=True,
                source=METHODS)

    def stock(key, label, kind=K.CATALYST, role=R.CATALYST, **kw):
        return g.input(key, label, kind, **kw), role

    def cond(key, label):
        return stock(key, label, K.CONDITION, R.CONDITION)

    def op(key, label, kind, inputs=(), product=None, state=None, **kw):
        nonlocal x
        if kind == S.GENERIC:
            kw['changes_molecule'] = False
        y = g.product(key + '_product', product or label, K.MOLECULAR, state=state)
        g.react(key, label, kind, ((x, R.TEMPLATE),) + tuple(inputs), (y,), **kw)
        x = y

    def clean(key, label, condition):
        nonlocal x
        c = g.input(key + '_condition', condition, K.CONDITION)
        a = g.product(key + '_kept', 'Retained DNA', K.MOLECULAR, state=x.state)
        w = g.product(key + '_waste', 'Separated fraction', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (c, R.CONDITION)), (a, w))
        g.discard(w, 'Removed in the published workup.')
        x = a

    def aliquot(key, label, rest):
        nonlocal x
        a = g.product(key + '_used', label, K.MOLECULAR, state=x.state)
        b = g.product(key + '_rest', rest, K.MOLECULAR)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (a, b))
        g.mark_terminal(Terminal(b.id, Disposition.UNRESOLVED, rest))
        x = a

    op('fragment', 'Fragment the genomic DNA enzymatically', S.FRAGMENTATION,
       (stock('fragmentase', 'NEBNext dsDNA Fragmentase (M0348)'),
        cond('fragment_condition', 'Digest to 100–300 bp; sonication avoided')),
       product='Fragmented genomic DNA')
    clean('fragment_clean', 'Purify and size-select the fragments',
          'NEBNext Sample Purification Beads')
    aliquot('dna_aliquot', 'Select 10 µg fragmented DNA', 'Remaining fragmented DNA')
    op('pretreat', 'Remove interfering lesions and abasic sites', S.DIGESTION,
       (stock('smug1', 'SMUG1'), stock('fpg', 'Fpg'), stock('endoiv', 'Endo IV'),
        cond('pretreat_condition', '25 mM Tris-HCl pH 7.5, 50 mM NaCl, 5 mM MgCl2, 0.5 mM DTT; 37 °C, 60 min')),
       product='Pretreated genomic DNA', state=tg_duplex('Thymidine glycol'))
    clean('pretreat_clean', 'Purify the pretreated DNA', 'NEBNext Sample Purification Beads')
    nth = stock('nthl1', 'NTHL1 with C-terminal His6 (becomes covalently attached)', K.MOLECULAR,
                R.STRUCTURAL, chemical_state={'protein': 'NTHL1-CterminalHis6'})
    op('trap', 'NTHL1 excises Tg and is trapped on the abasic site by reduction',
       S.CHEMICAL_CONVERSION,
       (nth, stock('reductant', 'NaBH3CN (reduces the Schiff base)', K.MOLECULAR, R.STRUCTURAL),
        cond('trap_condition', '0.8 µM NTHL1, 50 mM Tris-HCl pH 7.0, 1 mM EDTA, 1 mM DTT, 10 mM NaBH3CN, 40 µL; 37 °C, 60 min')),
       product='NTHL1–DNA crosslink at the former Tg', state=tg_duplex('NTHL1 crosslinked to the abasic site', trapped=True))
    resin = g.input('ni_resin', 'HisPur Ni-NTA resin (20 µL)', K.SELECTION)
    block = g.input('salmon_blocker', 'Single-stranded salmon sperm blocking DNA (50 µg)', K.MOLECULAR)
    cc = g.input('capture_condition', '800 µL PBS; 4 °C overnight; pellet at 6000g', K.CONDITION)
    bound = g.product('bound', 'Resin-bound His-tagged crosslinks', K.MOLECULAR, state=x.state)
    unbound = g.product('capture_supernatant', 'Unbound supernatant', K.WASTE)
    g.react('capture', 'Capture the His-tagged crosslinks on Ni-NTA resin', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (resin, R.SELECTION), (block, R.STRUCTURAL), (cc, R.CONDITION)),
            (bound, unbound))
    g.discard(unbound, 'The source discards the first capture supernatant.')
    x = bound
    clean('capture_wash', 'Wash the resin', 'Twice 1 mL PBS, twice 1 mL 20 mM Tris-HCl pH 7.5, 0.2% Tween')
    prepared = tg_duplex('NTHL1 crosslink retained on resin', trapped=True, tailed=True,
                         label='INFERRED — end-prepared strand on resin')
    op('endprep', 'INFERRED — end repair and dA-tailing on the resin', S.END_REPAIR,
       (stock('endprep_enzyme', 'NEBNext Ultra II End Prep Enzyme Mix and Reaction Buffer (E7103S)'),
        cond('endprep_condition', '50 µL water, 3 µL enzyme mix, 7 µL buffer; 20 °C 1 h then 65 °C 30 min, mixing at 1,200 rpm')),
       product='End-prepared DNA on resin', state=prepared, source=METHODS + '; ' + E7103)
    hairpin = hairpin_oligo()
    geometry = reported_adapter_end(
        'NEBNext Adaptor for Illumina', kind='cohesive', polarity='3-prime',
        terminal_sequence=hairpin.top()[-1], body_sequence=hairpin.top()[:-1],
        substrate_scenes=(prepared,), inferred=True,
        statement='INFERRED — the NEBNext hairpin adaptor named in the Methods carries a 3′ dT '
                  'that pairs with each insert dA (E7103 manual Fig. 1).')
    closed = Dumbbell(Construct([LEFT, site(True), RIGHT]), HAIRPIN.sequence, HAIRPIN.sequence,
                      name='INFERRED — hairpin adaptor ligated to both ends',
                      left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
                      overhang_inferred=True)
    op('ligate', 'INFERRED — ligate the NEBNext hairpin adaptor to both ends on the resin', S.LIGATION,
       (stock('adapter', 'NEBNext Adaptor for Illumina (2.5 µL)', K.ADAPTER, R.STRUCTURAL, state=hairpin),
        stock('ligase', 'NEBNext Ultra II Ligation Master Mix and Ligation Enhancer'),
        cond('ligate_condition', '30 µL master mix, 1 µL enhancer; 20 °C 1 h, flipping every 10 min')),
       product='Hairpin-ligated DNA on resin', geometry=geometry, state=closed,
       source=METHODS + '; ' + E7103)
    op('user', 'INFERRED — USER excises the dU and opens both hairpin loops', S.DIGESTION,
       (stock('user_enzyme', 'USER Enzyme (E7500S)'), cond('user_condition', '3 µL; 37 °C, 30 min')),
       product='Y-adaptor DNA on resin', state=opened_scene('NTHL1 crosslink retained on resin'),
       source=METHODS + '; ' + E7103)
    clean('postligation_wash', 'Wash the resin after ligation',
          'Twice PBS, twice 20 mM Tris-HCl pH 7.5, 0.2% Tween')
    op('imidazole', 'Release the His-tagged crosslinks with imidazole', S.GENERIC,
       (cond('imidazole_condition', '20 µL PBS with 500 mM imidazole; 37 °C 30 min, mixing at 1,200 rpm'),),
       product='Imidazole mixture with resin', state=x.state)
    eluate = g.product('imidazole_eluate', 'Eluted crosslinks', K.MOLECULAR, state=x.state)
    spent = g.product('spent_resin', 'Spent resin with residual bound material', K.MOLECULAR)
    g.react('elute_separate', 'Collect the eluate from the resin', S.SPLIT, ((x, R.TEMPLATE),), (eluate, spent))
    g.mark_terminal(Terminal(spent.id, Disposition.UNRESOLVED, 'Residual resin-bound material; later fate not stated.'))
    x = eluate
    op('page_transfer', 'Separate the crosslinks from free DNA by SDS-PAGE and blot to nitrocellulose',
       S.GENERIC, (cond('page_condition', '10% SDS-PAGE at 90 V, 60 min; transfer to nitrocellulose'),),
       product='Blotted crosslinks', state=x.state)
    aliquot('band', 'Excise the 50–250 kDa crosslink band', 'Other membrane regions')
    clean('membrane_wash', 'Wash the membrane slices', 'Cut into 1–2 mm pieces; 500 µL 30 mM Tris pH 8')
    released_view = opened_scene('Peptide remnant at the former Tg position')
    op('proteinase', 'Proteinase K digests NTHL1, leaving a peptide remnant', S.DEPROTEINIZATION,
       (stock('proteinase_k', 'Proteinase K (20 µL)'),
        cond('proteinase_condition', '130 µL 30 mM Tris pH 8; 55 °C overnight then 70 °C 20 min, mixing at 1,200 rpm')),
       product='Released DNA with peptide remnant', state=released_view)
    released = g.product('released_liquid', 'Transferred 150 µL liquid', K.MOLECULAR, state=released_view)
    mem = g.product('residual_membrane', 'Residual membrane', K.MOLECULAR)
    g.react('transfer_150', 'Transfer the liquid from the membrane', S.SPLIT, ((x, R.TEMPLATE),), (released, mem))
    g.mark_terminal(Terminal(mem.id, Disposition.UNRESOLVED, 'Release from the membrane is not assumed complete.'))
    x = released
    clean('release_clean', 'Purify the released DNA', 'QIAquick Nucleotide Removal Kit (28304)')
    q = g.product('bioanalyzer_qc', 'Bioanalyzer aliquot', K.QC)
    kept = g.product('qc_kept', 'Production DNA retained', K.MOLECULAR, state=x.state)
    g.react('qc', 'Take an aliquot for Bioanalyzer QC', S.SPLIT, ((x, R.TEMPLATE),), (kept, q))
    g.mark_terminal(Terminal(q.id, Disposition.QC, 'Bioanalyzer quantification before library PCR.'))
    x = kept
    prep = g.input('kit_pcr_preparation', 'NEBNext Ultra II Q5 Master Mix', K.MOLECULAR,
                   source=E7103, inferred=True)
    poly = g.product('kit_polymerase', 'Q5 polymerase in the master mix', K.CATALYST, inferred=True)
    nts = g.product('kit_nucleotides', 'Nucleotides in the master mix', K.MOLECULAR, inferred=True)
    g.react('pcr_components', 'Identify the co-present roles of the Q5 Master Mix', S.GENERIC,
            ((prep, R.TEMPLATE),), (poly, nts), changes_molecule=False, source=E7103)
    primers = g.input('kit_primer_supply', 'NEBNext Multiplex Oligos for Illumina; set not reported',
                      K.MOLECULAR, inferred=True, source=E7103)
    f = g.product('kit_forward', 'NEBNext Universal PCR Primer', K.OLIGO, state=UNIVERSAL_PRIMER,
                  inferred=True, source=E7103)
    r = g.product('kit_reverse', 'NEBNext Index Primer; i7 member per sample', K.OLIGO,
                  state=INDEX_PRIMER, inferred=True, source=E7103)
    g.react('pcr_primer_components', 'Identify the two primer roles in the oligo supply', S.GENERIC,
            ((primers, R.TEMPLATE),), (f, r), changes_molecule=False, source=E7103)
    op('pcr', 'INFERRED — PCR copies the complementary strand and adds P5, P7 and the i7 index', S.PCR,
       ((poly, R.CATALYST), (nts, R.NUCLEOTIDES), (f, R.STRUCTURAL), (r, R.STRUCTURAL)),
       product='Amplified library', state=Scene.duplex(list(FINAL_LIBRARY), label=FINAL_LIBRARY.name),
       source=METHODS + ' (library construction with E7103S); ' + SI + ' (PCR amplification); ' + E7103,
       geometry=StrandPCRGeometry(
           x.state,
           (PCRStrandContact('lower', r.id, INDEX_PRIMER, len(il.NEBNEXT_ARM_READ2) + 1),),
           'INFERRED — the Index Primer 3′ end spans the insert dA and the opened Read 2 arm. On the '
           'complementary strand its copy reaches the Read 1 arm, where the Universal Primer anneals. '
           'On the Tg-derived strand Q5 stops at the peptide remnant (published Figure S14), so that '
           'copy cannot gain the Read 1 site.'))
    clean('pcr_cleanup', 'INFERRED — purify the amplified library', 'NEBNext Sample Purification Beads')
    final = g.product('final_qc_kept', 'Finished production library', K.MOLECULAR, state=x.state)
    fq = g.product('final_bioanalyzer', 'Post-PCR Bioanalyzer aliquot', K.QC)
    g.react('final_qc', 'Take an aliquot for the second Bioanalyzer assessment', S.SPLIT,
            ((x, R.TEMPLATE),), (final, fq))
    g.mark_terminal(Terminal(fq.id, Disposition.QC, 'Post-PCR Bioanalyzer QC.'))
    x = final
    lib = g.product('library', 'Multiplexed library for HiSeq 4000', K.LIBRARY, state=x.state)
    g.react('load', 'Multiplex the library for HiSeq 4000 sequencing', S.GENERIC,
            ((x, R.TEMPLATE), cond('hiseq', 'Illumina HiSeq 4000')), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 101}, read_uses={'Read 1': 'include'},
        deposited_reads=(DepositedReadLayout('SRR15905056', (('Read 1', 101),),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRX12195495'),),
        limitation='The Methods state multiplexed HiSeq 4000 sequencing. The matched parental HEK293T '
                   'Tg-enriched run SRR15905056 and its input SRR15905054 each store one 101-base read. '
                   'The NEBNext oligo set and index cycles are not reported; a dual-index set would add '
                   'an i5 window between P5 and Read 1.'))
    reviewed = tuple(k for k in (*g.steps, *g.materials))
    g.declare_reviewed_scope(reviewed, METHODS + '; ' + SI + '; ' + E7103)
    g.annotate(SourceDiscrepancy(
        'pcr', 'Library kit name and catalogue number',
        (SourceClaim('Published Experimental Section, DPC-Seq, library construction',
                     '“NEBNext Ultra DNA Library Prep Kit (NEB, E7103S)”.'),
         SourceClaim('NEB manual E7645/E7103 v6.1, title and p. 1',
                     'E7103 is NEBNext Ultra II DNA Library Prep with Sample Purification Beads; '
                     'the first-generation Ultra kit has a different catalogue number.')),
        'The model follows the catalogue number (Ultra II, E7103S), which the Methods also give for '
        'end preparation and ligation.',
        'Both kit generations use the same NEBNext hairpin adaptor, USER opening and NEBNext '
        'Universal/Index primers, so the drawn molecules do not depend on the choice.',
        'The PCR master mix generation and cycle number are not reported.'))
    g.annotate(SourceDiscrepancy(
        'trap', 'Reducing agent named for the trapping step',
        (SourceClaim('Published Figure 1A legend', 'The DPC is “stabilized by NaBH4 reduction”.'),
         SourceClaim('Published Results (labeling optimization), Figure 1B legend and Experimental Section, DPC-Seq',
                     'NaBH3CN gave better labeling and was used for all subsequent experiments; '
                     'genomic labeling uses 10 mM NaBH3CN.')),
        'The model uses NaBH3CN, as stated in the DPC-Seq Methods.',
        'Figure 1B and the Results text agree with the Methods.',
        'Either reductant yields the same reduced NTHL1–AP-site crosslink in this drawing.'))
    g.add_source_item(SourceItem(
        'pending', 'Published article, supporting original and native library geometry',
        'Read 2026-12-22 from the user-supplied published JACS article and SI 001: the DPC-Seq '
        'Experimental Section agrees with the associated manuscript; SI Table S1 lists only model '
        'ODN, ligation and qPCR oligos, and Figure S12 states PCR amplification after membrane '
        'recovery. The NEBNext hairpin adaptor, USER opening and NEBNext Universal/Index primers '
        'are drawn as inferred standard vendor chemistry (2026-12-20 rule).'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'pcr'))
    return g


PAGE_FILE = 'dpc-seq-tg.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    start = graph.materials['endprep_product'].state
    route = Workflow(MolecularState('INFERRED — resin-bound NTHL1 crosslink after end repair and dA-tailing',
                                    tuple(start.rows())), track_graph=False)
    for key, title in (
        ('ligate_product', 'INFERRED — the NEBNext hairpin adaptor joins both ends'),
        ('user_product', 'INFERRED — USER opens both hairpin loops'),
        ('released_liquid', 'After imidazole elution and SDS-PAGE selection, proteinase K leaves a peptide remnant'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title)
    route.react('INFERRED — the index primer copies the complementary strand',
                graph.steps['pcr'].geometry.rows(),
                name='INFERRED — index primer contact on the complementary strand',
                note='Q5 stops at the peptide remnant on the Tg-derived strand.')
    route.react('INFERRED — PCR adds P5, P7 and the i7 index',
                graph.materials['pcr_product'].state.rows(), name=FINAL_LIBRARY.name)
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p><a href="01_dpc-seq-tg.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('DPC-Seq maps thymidine glycol (Tg). The bifunctional glycosylase NTHL1 removes the Tg base and '
             'is trapped on the abasic site by borohydride reduction. The His-tagged crosslinks are '
             'enriched on Ni-NTA resin, where the NEBNext adaptor is ligated, and then by SDS-PAGE. '
             'Proteinase K releases the DNA for library PCR. Read coverage marks Tg-enriched regions at '
             'about 100–300 bp resolution. INFERRED: the NEBNext hairpin adaptor, USER opening and '
             'NEBNext Universal and Index primers are drawn from vendor sequences; the study names the '
             'kit but not the oligo set.'),
        AnnotationSlot.INTRO,
        '<h2>The trapped lesion</h2>',
        panel(graph.materials['trap_product'].state.rows(),
              caption='NTHL1 removes the Tg base and its active-site lysine forms a Schiff base with the '
                      'abasic site; reduction makes the crosslink stable. Flanking genomic bases are unknown.'),
        '<p>The crosslinks are captured on Ni-NTA resin through the His6 tag and washed. End repair, '
        'dA-tailing and adaptor ligation then take place on the resin.</p>',
        '<h2>From the resin-bound crosslink to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full parental HEK293T enrichment and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — NEBNext-indexed Tg DPC-Seq library and Read 1',
            note='Read 1 enters the genomic insert copied from the strand opposite the lesion. Reads are '
                 'aligned to hg38 and peaks are called against input with MACS2; the single-base Tg '
                 'position is not read.'),
        AnnotationSlot.AFTER_WORKFLOW,
        f'<p><a href="{ARTICLE}">Article</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c = Check()
    g = protocol_graph()
    c('Genomic pretreatment precedes NTHL1 trap', g.steps['trap'].inputs[0].material, 'pretreat_clean_kept')
    c('NTHL1 is a physical contributor', [(p.material, p.role) for p in g.steps['trap'].inputs
                                          if p.material == 'nthl1'], [('nthl1', R.STRUCTURAL)])
    c('Blocking DNA is a physical contributor', [(p.material, p.role) for p in g.steps['capture'].inputs
                                                 if p.material == 'salmon_blocker'], [('salmon_blocker', R.STRUCTURAL)])
    c('On-resin end prep after capture wash', g.steps['endprep'].inputs[0].material, 'capture_wash_kept')
    c('USER before the resin wash', g.steps['postligation_wash'].inputs[0].material, 'user_product')
    c('Single adapter ligation', sum(p.material == 'adapter' for s in g.steps.values() for p in s.inputs), 1)
    c('Selected band leaves a physical remainder', g.terminals['band_rest'].disposition, Disposition.UNRESOLVED)
    c('Proteinase after PAGE selection', g.steps['proteinase'].inputs[0].material, 'membrane_wash_kept')
    c('150 µL transfer precedes QIAquick', g.steps['release_clean'].inputs[0].material, 'released_liquid')
    c('PCR follows the Bioanalyzer split', g.steps['pcr'].inputs[0].material, 'qc_kept')
    c('Only Fragmentase fragmentation', sum(s.kind == S.FRAGMENTATION for s in g.steps.values()), 1)
    c('Read 1 starts in the genomic insert', sp.locate(FINAL_LIBRARY, sp.TRUSEQ['R1']).reads[:2], 'NN')
    c('Publishable graph', g.publication_problems(), [])
    c('Page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()


if __name__ == '__main__':
    selftest()
