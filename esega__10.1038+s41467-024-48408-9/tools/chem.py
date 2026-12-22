"""ESEGA: single-stranded ZP-1, APOBEC deamination, five-triphosphate length extension and barcoding PCR.

Synthetic Z/P bases are drawn as one-letter placeholders with a chemical-state record
of the printed six-letter ordering. They are never normalized to ACGT in the input.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph,
                      workflow_panel)
from illumina import TRUSEQ_READ1, TRUSEQ_READ2, NEBNEXT_ARM_READ2
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, StepKind as S, Terminal)
import seqprimers as sp

TITLE = 'ESEGA — sequencing synthetic Z and P bases in ZP-1 DNA'
PAGE_FILE = 'esega.html'
METHODS = ('Published PMC11094070 Methods, Enzymatic conversion of cytidine to uracil, '
           'PCR amplification with standard or AEGIS triphosphates, and NSG of AEGIS DNA')
SI_TABLE1 = 'Published Supplementary Information, Supplementary Table 1 (p. 5)'
EMSEQ = ('NEBNext Enzymatic Methyl-seq v2 manual E8015, sections 1.7A and 1.8 (formamide '
         'denaturation and APOBEC deamination); cited by the Methods for the deamination')
AUTHORITY = f'{METHODS}; Results Fig. 3 and Supplementary Fig. 9; {SI_TABLE1}; {EMSEQ}'

ZP1 = 'TAAGATGAGAGTTGAGGAGAGTTACGTGZACGCPTPGTCAZCACAGTATAGTAGTGTAAGTAGATAGTGGA'
A1 = ('ATGATGAAGCCTGAAGTTCCAGATTCCCATCAGTGATTCTGCGCTGATCATGCTGTATGCCATGTGCATCCTCACC'
      'TAAGATGAGAGTTGAGGAGAGTTA')
B1 = ('GGTGTTAGTCTTGCTGTTGCTGTGACCTCCGAGAAGTGGGTGGCTTATCCAATCGGTAGTAGCGGTGACCTTCTGC'
      'TCCACTATCTACTTACACTACTAT')
A_CODES = ('GAGTCCAT', 'TAGTCGAG', 'CCGATACG', 'TTGCACTG', 'GAAGATTC')
B_CODES = ('CTTCACGA', 'TGAAGCTC', 'GAGATGCT', 'GCAGTATC', 'AACTCGTC')
A_TAIL = 'ATGATGAAGCCTGAAGTTCCA'
B_TAIL = 'GGTGTTAGTCTTGCTGTTGCT'
B_HANDLE = revcomp(NEBNEXT_ARM_READ2) + 'T'
OVERLAP = 24                      # A1 3′ end = ZP-1 5′ end; B1 3′ end = revcomp(ZP-1 3′ end)
if not (A1.endswith(ZP1[:OVERLAP]) and revcomp(B1).startswith(ZP1[-OVERLAP:])):
    raise ValueError('A1-100 and B1-100 must overlap the two ZP-1 ends')
if not TRUSEQ_READ2.endswith(B_HANDLE):
    raise ValueError('B1-Bod handle must be the 3′ part of the TruSeq Read 2 primer site')
# Expected conversion classes (Results, Fig. 3; Supplementary Fig. 9A):
# deaminated C is copied as T, Z as C and P as G after five-triphosphate PCR.
READOUT = {'C': 'T', 'Z': 'C', 'P': 'G'}
SYNTHETIC = {'Z': 'Synthetic base Z', 'P': 'Synthetic base P'}


def barcode_members(which):
    handle, tail, codes = (TRUSEQ_READ1, A_TAIL, A_CODES) if which == 'A' else (B_HANDLE, B_TAIL, B_CODES)
    return tuple(handle + code + tail for code in codes)


def _index(name, which):
    return Segment(name, 'N' * 8, placeholder=True,
                   feature=feature('esega_' + which.lower() + '_barcode', 'sample_index', 'unknown'),
                   note='One of five printed eight-base barcodes; the member used for ZP-1 is not reported')


def primer_construct(name):
    if name in {'A1-100', 'B1-100'}:
        return Construct((Segment(name, A1 if name == 'A1-100' else B1),), name=name)
    which = name[0]
    handle, tail = (TRUSEQ_READ1, A_TAIL) if which == 'A' else (B_HANDLE, B_TAIL)
    site = 'Read 1 site' if which == 'A' else 'Read 2 site'
    return Construct((Segment(site, handle), _index(f'{which} barcode', which),
                      Segment(f'{name[:2]}-100 binding region', tail)), name=name)


def primer_scene(name):
    sc = Scene()
    sc.strand(name, primer_construct(name).segments, label=name)
    return sc


def _zp1_segments(*, deaminated):
    """ZP-1 as printed, with Z/P as one-letter placeholders; optionally C→U."""
    core = ZP1[OVERLAP:-OVERLAP]
    segs = [Segment('Region matching the A1-100 3′ end', ZP1[:OVERLAP])]
    run = ''
    part = 0
    seen = {}
    for base in core:
        if base in SYNTHETIC:
            if run:
                part += 1
                segs.append(Segment(f'ZP-1 core {part}', run, inferred=deaminated))
                run = ''
            seen[base] = seen.get(base, 0) + 1
            segs.append(Segment(f'{SYNTHETIC[base]} ({seen[base]})', base, placeholder=True,
                                note='Synthetic base; drawn as its letter, not as N or ordinary C/G'))
        else:
            run += 'U' if deaminated and base == 'C' else base
    if run:
        part += 1
        segs.append(Segment(f'ZP-1 core {part}', run, inferred=deaminated))
    segs.append(Segment('Region bound by the B1-100 3′ end', ZP1[-OVERLAP:]))
    return segs


def zp1_scene(label, *, deaminated=False):
    sc = Scene()
    sc.strand('ZP-1', _zp1_segments(deaminated=deaminated), label=label)
    return sc


def transliterated_core():
    return ''.join(READOUT.get(b, b) for b in ZP1[OVERLAP:-OVERLAP])


def amplicon_segments():
    return (Segment('A1-100-derived end', A1[:-OVERLAP]),
            Segment('ZP-1 5′ region', ZP1[:OVERLAP]),
            Segment('INFERRED — transliterated ZP-1 core', transliterated_core(), inferred=True,
                    note='Expected class: deaminated C read as T, Z as C, P as G'),
            Segment('ZP-1 3′ region', ZP1[-OVERLAP:]),
            Segment('B1-100-derived end', revcomp(B1)[OVERLAP:]))


def library_segments():
    a_idx = _index('A barcode', 'A')
    b_idx = _index('B barcode', 'B')
    return (Segment('Read 1 site', TRUSEQ_READ1), a_idx, *amplicon_segments(),
            Segment('B barcode (copy)', 'N' * 8, placeholder=True, feature=b_idx.feature,
                    note=b_idx.note),
            Segment('Read 2 site (copy)', revcomp(B_HANDLE)))


def library_construct():
    return Construct(library_segments(), name='INFERRED — barcoded ZP-1 amplicon submitted to Amplicon-EZ')


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')

    def cond(key, text, source=METHODS):
        return g.input(key, text, K.CONDITION, source=source)

    ordered = zp1_scene('Single-stranded ZP-1 as ordered')
    zp1 = g.input('zp1', 'Single-stranded synthetic ZP-1 DNA', K.MOLECULAR, primary=True,
                  state=ordered, source=SI_TABLE1,
                  chemical_state={'polymer': 'DNA with synthetic Z/P', 'alphabet': 'ACGTZP',
                                  'source_ordering': ZP1})
    denatured = g.product('denature_product', 'Denatured single-stranded ZP-1', K.MOLECULAR,
                          state=ordered)
    g.react('denature', 'Denature ZP-1 with formamide and chill', S.THERMAL_TREATMENT,
            ((zp1, R.TEMPLATE), (cond('denature_condition', '20 µL DNA + 4 µL formamide; 85 °C 10 min, then ice'),
                                 R.CONDITION)), (denatured,), source=f'{METHODS}; {EMSEQ}')
    apobec = g.input('apobec', 'APOBEC deaminase premix (EM-seq kit enzyme)', K.CATALYST, source=f'{METHODS}; {EMSEQ}')
    deaminated_scene = zp1_scene('INFERRED — expected deamination product (C → U)', deaminated=True)
    deaminated = g.product('deaminate_product', 'Deaminated ZP-1 with residual unconverted molecules',
                           K.MOLECULAR, state=deaminated_scene)
    g.react('deaminate', 'Deaminate cytosines to uracil with APOBEC', S.CHEMICAL_CONVERSION,
            ((denatured, R.TEMPLATE), (apobec, R.CATALYST),
             (cond('deam_condition', '100 µL APOBEC premix added; 37 °C 3 h'), R.CONDITION)),
            (deaminated,), source=f'{METHODS}; {EMSEQ}')
    stopped = g.product('heat_stop_product', 'Heat-inactivated deamination reaction', K.MOLECULAR,
                        state=deaminated_scene)
    g.react('heat_stop', 'Inactivate the deaminase without purification', S.QUENCHING,
            ((deaminated, R.TEMPLATE), (cond('heat_condition', '90 °C 60 s, without purification'), R.CONDITION)),
            (stopped,), changes_molecule=False, source=METHODS)
    diluted = g.product('dilute_product', 'Diluted deaminated DNA', K.MOLECULAR, state=deaminated_scene)
    g.react('dilute', 'Dilute the treated DNA for PCR', S.GENERIC,
            ((stopped, R.TEMPLATE), (cond('dilution', 'Water dilution; factor not reported'), R.CONDITION)),
            (diluted,), changes_molecule=False, source=METHODS)
    template = g.product('template_aliquot_used', 'Diluted template taken into length extension',
                         K.MOLECULAR, state=deaminated_scene)
    rest = g.product('template_aliquot_rest', 'Remaining diluted template', K.MOLECULAR, state=deaminated_scene)
    g.react('template_aliquot', 'Take an aliquot of diluted template', S.SPLIT, ((diluted, R.TEMPLATE),),
            (template, rest), changes_molecule=False, source=METHODS)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Untransferred diluted template; fate not reported.'))

    a100 = g.input('a1_100', 'A1-100 extension primer', K.OLIGO,
                   state=primer_construct('A1-100'), source=SI_TABLE1)
    b100 = g.input('b1_100', 'B1-100 extension primer', K.OLIGO,
                   state=primer_construct('B1-100'), source=SI_TABLE1)
    taq1 = g.input('length_taq', 'TaKaRa Taq master mix', K.CATALYST, source=METHODS)
    nts = g.input('five_nts', 'Five-triphosphate pool (dATP, dCTP, dGTP, dTTP and dZTP; no dPTP)',
                  K.MOLECULAR, source=METHODS + '; Results Fig. 3',
                  chemical_state={'nucleotides': ('dATP', 'dCTP', 'dGTP', 'dTTP', 'dZTP'),
                                  'concentration_mM': (.2, .2, .2, .2, .05)})
    amplicon = Scene.duplex(amplicon_segments(), label='INFERRED — length-extended, transliterated amplicon')
    length_product = g.product('length_pcr_product', 'Length-extended ZP-1 amplicon population', K.MOLECULAR,
                               state=amplicon)
    g.react('length_pcr', 'Extend both ends of ZP-1 with A1-100 and B1-100', S.PCR,
            ((template, R.TEMPLATE), (a100, R.STRUCTURAL), (b100, R.STRUCTURAL), (taq1, R.CATALYST),
             (nts, R.NUCLEOTIDES),
             (cond('length_program', '50 µL with 5 µL each of 500 nM A1-100 and B1-100, 1 µL template, 25 µL 2× TaKaRa Taq (pH 8.9); dNTPs 0.2 mM each + dZTP 0.05 mM; 95 °C 1 min; 10 cycles of 95 °C 15 s, 60 °C 10 s, 72 °C 30 s'),
              R.CONDITION)),
            (length_product,), source=METHODS,
            geometry=StrandPCRGeometry(
                deaminated_scene,
                (PCRStrandContact('ZP-1', b100.id, primer_construct('B1-100'), OVERLAP),),
                'B1-100 pairs with its last 24 bases to the 3′ end of ZP-1 and copies the treated strand. '
                'A1-100 shares its last 24 bases with the ZP-1 5′ end, so it primes on that copy.'))

    used = g.product('barcode_aliquot_used', 'Length-extension product transferred to barcoding', K.MOLECULAR, state=amplicon)
    rest2 = g.product('barcode_aliquot_rest', 'Remaining length-extension product', K.MOLECULAR, state=amplicon)
    g.react('barcode_aliquot', 'Transfer an aliquot to the barcoding PCR', S.SPLIT, ((length_product, R.TEMPLATE),),
            (used, rest2), changes_molecule=False, source=METHODS)
    g.mark_terminal(Terminal(rest2.id, Disposition.UNRESOLVED, 'Untransferred length-extension product; fate not reported.'))
    a_bod = g.input('a1_bod', 'A1-Bod barcoded forward primer family', K.OLIGO,
                    state=primer_scene('A1-Bod'), source=SI_TABLE1,
                    chemical_state={'polymer': 'DNA', 'source_members': barcode_members('A')})
    b_bod = g.input('b1_bod', 'B1-Bod barcoded reverse primer family', K.OLIGO,
                    state=primer_scene('B1-Bod'), source=SI_TABLE1,
                    chemical_state={'polymer': 'DNA', 'source_members': barcode_members('B')})
    taq2 = g.input('barcode_taq', 'Fresh TaKaRa Taq master mix', K.CATALYST, source=METHODS)
    library_state = Scene.duplex(library_segments(), label='INFERRED — barcoded ZP-1 amplicon')
    barcoded = g.product('barcode_pcr_product', 'Barcoded amplicons with partial Illumina adapters',
                         K.MOLECULAR, state=library_state)
    g.react('barcode_pcr', 'Add barcodes and Read 1 / Read 2 sites by PCR', S.PCR,
            ((used, R.TEMPLATE), (a_bod, R.STRUCTURAL), (b_bod, R.STRUCTURAL), (taq2, R.CATALYST),
             (cond('barcode_program', 'Barcoded primers 0.5 µM; 95 °C 1 min; 12–20 cycles of 95 °C 15 s, 58 °C 10 s, 72 °C 30 s; '
                   'EvaGreen monitoring'), R.CONDITION)),
            (barcoded,), source=METHODS + '; ' + SI_TABLE1,
            geometry=PCRGeometry.exact(
                Construct(amplicon_segments()),
                PCRPrimer('A1-Bod', TRUSEQ_READ1 + 'N' * 8 + A_TAIL, anneal_nt=len(A_TAIL)),
                PCRPrimer('B1-Bod', B_HANDLE + 'N' * 8 + B_TAIL, anneal_nt=len(B_TAIL)),
                statement='A1-Bod ends in the first 21 bases of A1-100 and B1-Bod in the first 21 bases '
                          'of B1-100. Each adds an eight-base barcode and an Illumina read site.'))
    kept_pcr = g.product('page_qc_used', 'Barcoded PCR product retained for gel purification',
                         K.MOLECULAR, state=library_state)
    page = g.product('page_qc_rest', 'Aliquot analysed by denaturing PAGE', K.QC, state=library_state)
    g.react('page_qc', 'Check an aliquot by denaturing PAGE', S.SPLIT, ((barcoded, R.TEMPLATE),),
            (kept_pcr, page), changes_molecule=False, source=METHODS)
    g.mark_terminal(Terminal(page.id, Disposition.QC, 'Analytical gel aliquot.'))
    gel_kept = g.product('gel_kept', 'Gel-purified barcoded amplicon', K.MOLECULAR, state=library_state)
    gel_waste = g.product('gel_waste', 'Gel fractions outside the excised band', K.WASTE)
    g.react('gel_extract', 'Gel-purify the amplicon band', S.CLEANUP,
            ((kept_pcr, R.TEMPLATE), (cond('gel_condition', '2% agarose; QIAquick gel extraction'), R.CONDITION)),
            (gel_kept, gel_waste), source=METHODS)
    g.discard(gel_waste, 'Material outside the excised band.')
    service = cond('service_condition', 'GENEWIZ Amplicon-EZ sequencing service')
    lib = g.product('library', 'Barcoded ZP-1 amplicon submitted to GENEWIZ Amplicon-EZ', K.LIBRARY,
                    state=library_state)
    g.react('service', 'Submit the gel-purified amplicon to Amplicon-EZ', S.GENERIC,
            ((gel_kept, R.TEMPLATE), (service, R.CONDITION)), (lib,), changes_molecule=False, source=METHODS)
    g.sequence(lib, SequencingPlan(
        library=library_construct(),
        primers=(sp.TRUSEQ['R1'],
                 sp.custom('Read 2', 'TruSeq Read 2 (amplicon carries all but its first two bases)',
                           TRUSEQ_READ2, 'Illumina Adapter Sequences, TruSeq Read 2 site', min_anneal=32)),
        acquisition='unspecified',
        limitation='The Methods name GENEWIZ Amplicon-EZ and merge read pairs before checking the internal '
                   'barcodes. The service adds the flow-cell ends to the partial-adapter amplicon by its own '
                   'undisclosed procedure. The selected archive SRR28789876 (HiSeq 2000) stores one '
                   'variable-length field (mean 248.33 bases). Read cycles and any service index reads are not reported.'))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), AUTHORITY)

    g.add_source_item(SourceItem(
        'amplicon_ez_finishing', 'Service completion of the partial-adapter amplicon',
        'The Methods submit gel-purified amplicons carrying partial TruSeq Read 1 and Read 2 sites to '
        'GENEWIZ Amplicon-EZ.'))
    g.cover_source_item(SourceCoverage(
        'amplicon_ez_finishing', 'modelled', 'library',
        'Reviewed 2026-12-22. The submitted molecule is fully specified by Supplementary Table 1 and is '
        'the drawn library. Amplicon-EZ adds the flow-cell ends by an internal service procedure that '
        'the study does not modify and no source discloses. The readout draws the standard TruSeq read '
        'primers as candidates on the printed read sites (user rule of 2026-12-20).'))
    g.add_source_item(SourceItem(
        'zp_geometry', 'Copying of Z, P and deaminated C in the five-triphosphate PCR',
        'Results Fig. 3 and Supplementary Fig. 9A report the expected readout of deaminated ZP-1 '
        'after five-triphosphate PCR.'))
    g.cover_source_item(SourceCoverage(
        'zp_geometry', 'modelled', 'length_pcr',
        'The amplicon core is drawn as the expected class (C→T, Z→C, P→G), marked inferred. '
        'The population also holds incompletely converted copies; Figure 3D reports per-position base fractions.'))
    g.add_source_item(SourceItem(
        'five_nt_formulation', 'dZTP supplementation of the TaKaRa master mix',
        'The NSG paragraph lists a standard 2× TaKaRa Taq master mix; the PCR paragraph gives the five-triphosphate pool.'))
    g.cover_source_item(SourceCoverage(
        'five_nt_formulation', 'modelled', 'five_nts',
        'The graph supplies the published five-triphosphate concentrations. How dZTP was added to the master mix '
        'is a formulation detail that does not change the drawn molecules.'))

    g.annotate(SourceDiscrepancy(
        'barcode_pcr', 'Barcoded primer table cited as Supplementary Table 2',
        (SourceClaim('Methods, NSG of AEGIS DNA', 'The exact primer sequences are in Supplementary Table 2'),
         SourceClaim('Supplementary Information p. 5–6',
                     'A1-Bod-1–5 and B1-Bod-1–5 (A1-100/B1-100 tails) are in Supplementary Table 1; '
                     'Table 2 lists the C-bod/D-bod primers of the C-100/D-100 templates')),
        'The model uses the A1-Bod and B1-Bod families from Supplementary Table 1.',
        'Only the Table 1 primers end in the A1-100 and B1-100 sequences used for length extension.',
        'The cross-reference appears to point to the wrong table; the article does not say so.'))
    return g


def render_page():
    from protocol_views import SequencingReadout, assemble_page
    g = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        g, 'library', omit_unchanged={'heat_stop', 'dilute', 'template_aliquot',
                                      'barcode_aliquot', 'page_qc', 'gel_extract'})
    return assemble_page(g, [
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>ESEGA reads synthetic DNA that carries the extra base pair Z:P. APOBEC deaminates ordinary '
        'cytosines on the single strand. A PCR with dZTP but no dPTP then copies Z as C and P as G, '
        'while deaminated C is copied as T. Comparing the base calls with the template positions '
        'locates Z and P. This page follows the synthetic test strand ZP-1 through deamination and '
        'the two PCRs to the barcoded amplicon. <a href="#sequencing-readout">Sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/s41467-024-48408-9">Defining article (Nat. Commun. 2024)</a> · '
        '<a href="01_esega.html">Research notes</a></p>',
        info('INFERRED — the converted bases in the amplicon core are the expected classes reported in '
             'Figure 3 and Supplementary Figure 9. The sample barcodes are drawn as N because the '
             'members used for ZP-1 are not reported.'),
        AnnotationSlot.INTRO,
        '<h2>From ZP-1 to the barcoded amplicon</h2>',
        workflow_panel(route),
        '<details><summary>Complete preparation including aliquots, gel checks and purification</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'library')), '</details>',
        SequencingReadout('library', caption='Barcoded ZP-1 amplicon with its Illumina read sites',
                          note='Read 1 starts in the A barcode and Read 2 in the B barcode. The '
                               'barcodes identify the sample; the reads are merged and the core '
                               'base calls are compared with the ZP-1 positions. GENEWIZ adds the '
                               'flow-cell ends; these are not drawn.'),
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check(); g = protocol_graph()
    c('Publication gate passes', g.publication_problems(), [])
    c('Raw six-letter source substrate preserved', g.materials['zp1'].chemical_state['source_ordering'], ZP1)
    c('Synthetic bases not normalized in the input',
      ''.join(s.top for s in g.materials['zp1'].state.strands['ZP-1'].segs), ZP1)
    c('Five-triphosphate pool excludes dPTP', g.materials['five_nts'].chemical_state['nucleotides'],
      ('dATP', 'dCTP', 'dGTP', 'dTTP', 'dZTP'))
    c('Second PCR consumes the 5 µL transfer', g.steps['barcode_pcr'].inputs[0].material, 'barcode_aliquot_used')
    c('Expected transliterated core', transliterated_core(), 'TGTGCATGTGTGGTTACTATAGT')
    c('Barcode declared as sample identifier', primer_construct('A1-Bod').segments[1].feature.role, 'sample_index')
    path = sources_root() / Path(__file__).resolve().parents[1].name / \
        's41467-024-48408-9_supp_41467_2024_48408_MOESM1_ESM.pdf.txt'
    if have(c, Source(path, 'https://doi.org/10.1038/s41467-024-48408-9')):
        compact = ''.join(path.read_text().split())
        for name, seq in [('ZP1', ZP1), ('A1', A1), ('B1', B1)] + [
                (f'{w}Bod{i + 1}', seq) for w in ('A', 'B') for i, seq in enumerate(barcode_members(w))]:
            c('Whole source ordering ' + name, seq in compact, True)
    c('Finished page carries the marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()


if __name__ == '__main__':
    selftest()
