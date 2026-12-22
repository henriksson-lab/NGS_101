"""Click display (Zeng et al., NAR 2023, with the 2024 correction): mock-library panning and NGS.

Sources: published article PMC10484664 (Table 1, Methods), published Supplementary Table S1
and Figure S3, and the published correction PMC11662653 (Fig. 1A/1C/2B, corrected oligo
table).  Illumina TruSeq sites come from the primer sequences of Supplementary Table S1.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SequencingPlan, Terminal, Disposition, SourceDiscrepancy, SourceClaim,
                            AnnotationSlot)
from pcr import PCRGeometry
from page import head, info
import illumina as il
import seqprimers as sp

PAGE_FILE = 'chem.html'
SOURCE_OLIGO_EXCEPTIONS = {'oligo2': 'Oligo 2 carries /5DBCON/ and internal CnvK; checked verbatim in the 2024 correction table.'}
TITLE = 'Click display — mock-library panning and NGS'
SOURCE = ('Zeng et al., Nucleic Acids Res. 2023, doi:10.1093/nar/gkad643, PMC10484664 Table 1 and Methods; '
          'Supplementary Table S1 and Figure S3; correction doi:10.1093/nar/gkae1172 (PMC11662653)')

# Supplementary Table S1 (verbatim, whitespace removed) and the 2024 corrected oligo table.
OLIGO1 = '/5AzideN/AAAA/i5-TAMK/AAAAAAAAAAAAAAAAAAAAACC/3Puro/'
OLIGO2 = '/5DBCON/AAATTCCA/i3Cyan/GCCGCCCCCCGTCCT'
ARM1_LEFT, ARM1_RIGHT = 'AAAA', 'A' * 21 + 'CC'
ARM2_LEFT, ARM2_RIGHT = 'AAATTCCA', 'GCCGCCCCCCGTCCT'
F1938 = ('TTGAGGAGAGTAGGACCTGTTTAACTTTAAGAAGGAGGATATATCCATATACGAAATTAATACGACTCACTATAGGGAGACC'
         'ACAACGGTTTCCCTCTAGAAATAATTTTGTTTAAC')
R2643 = 'AAACCCCTCCGTTTAGAGAGGGGTTATGCTAGTTATTCCACGCCGCCCCCCGTCCT'
NGS_F_TAIL = il.TRUSEQ_READ1
NGS_F_SITE = 'ATCTGGGATCCGACCTGGGT'
ROUND_BARCODES = ('AA', 'AC', 'AT', 'AG')
NGS_R = 'GACTGGAGTTCAGACGTGTGCTCTTCCGATCT' + 'GTACCCGAGCTCGATTGCAG'
NGS_F = [NGS_F_TAIL + bc + NGS_F_SITE for bc in ROUND_BARCODES]

PROMOTER = F1938[57:74]
LEADER = F1938[74:]
DS_SITE_REV = revcomp(R2643)           # transcript-sense 3′ end of the PCR product
SITE = DS_SITE_REV[:15]                 # ML annealing site (Fig. 2B)
OPPOSITE_K = DS_SITE_REV[15]
ARM_PAIR = DS_SITE_REV[16:22]
TAIL = DS_SITE_REV[22:]
if (SITE != 'AGGACGGGGGGCGGC' or revcomp(ARM2_RIGHT) != SITE or revcomp(ARM2_LEFT[2:]) != ARM_PAIR
        or not F1938.endswith(LEADER)):
    raise ValueError('Click display primer geometry no longer matches Fig. 2B')


def rna(s):
    return s.replace('T', 'U')


def ph(name, n=8):
    return Segment(name, 'X' * n, placeholder=True)


def mrna_segments():
    return [Segment('mRNA 5′ leader', rna(LEADER)), ph('DARPin mRNA region'),
            Segment('ML annealing site', rna(SITE)), Segment('base opposite CnvK', rna(OPPOSITE_K)),
            Segment('arm 2 5′ contact', rna(ARM_PAIR)), Segment('mRNA 3′ tail', rna(TAIL))]


def arm2_segments():
    return [Segment('arm 2 5′ dA', ARM2_LEFT[:2]), Segment('arm 2 pairing', ARM2_LEFT[2:]),
            Segment('CnvK', 'K', placeholder=True, note='photoreactive CnvK, not an ordinary base'),
            Segment('arm 2 site', ARM2_RIGHT)]


def arm1_segments():
    return [Segment('arm 1 5′ dA', ARM1_LEFT),
            Segment('internal TAMRA', 'T', placeholder=True, note='internal TAMRA-labelled nucleotide'),
            Segment('arm 1 poly(dA)', ARM1_RIGHT)]


def ml_scene():
    sc = Scene()
    sc.strand('arm1', arm1_segments(), label='Oligo 1 arm (azide-derived end joined to arm 2)',
              mod5='triazole bridge', mod3='puromycin')
    sc.strand('arm2', arm2_segments(), label='Oligo 2 arm (DBCO-derived end joined to arm 1)',
              mod5='triazole bridge')
    sc.note('arm1', 'The 5′ azide of oligo 1 and the 5′ DBCO of oligo 2 are consumed in one 5′–5′ triazole.')
    return sc


def complex_scene(stage):
    """mRNA annealed to the ML arm 2; stage is hybrid, peptide or cdna."""
    sc = Scene()
    m = mrna_segments()
    sc.strand('mRNA', m, label='mRNA')
    arm2 = arm2_segments()
    if stage == 'cdna':
        arm2 = arm2 + complement_segments(m[:2], "′ cDNA")
    sc.anneal('arm2', arm2, to='mRNA', pair=('arm 2 site', 'ML annealing site'),
              unpaired=('arm 2 5′ dA', 'CnvK'), label='ML arm 2' if stage != 'cdna' else 'ML arm 2 extended into cDNA',
              mod5='triazole bridge')
    sc.strand('arm1', arm1_segments(), label='ML arm 1',
              mod5='triazole bridge',
              mod3='puromycin' if stage == 'hybrid' else 'puromycin–nascent peptide')
    if stage != 'hybrid':
        sc.note('arm1', 'Peptide–puromycin is covalently carried on arm 1; the CnvK crosslink holds arm 2 to the mRNA.')
    return sc


def template_segments():
    return [Segment('primer 1938 5′ extension', F1938[:57]), Segment('T7 promoter', PROMOTER, 't7'),
            Segment('transcript leader', LEADER), ph('DARPin library region'),
            Segment('ML annealing site (DNA)', SITE), Segment('site opposite CnvK', OPPOSITE_K),
            Segment('arm 2 5′ contact (DNA)', ARM_PAIR), Segment('3′ end of primer 2643 site', TAIL)]


def template_scene(label='DNA template'):
    return Scene.duplex(template_segments(), label=label)


def library(barcode):
    bc = (Segment('round barcode', barcode, feature=feature(
        'click.round', 'sample_index', 'fixed', note='R0–R3 round label; not a UMI'))
        if barcode else Segment('round barcode', 'NN', placeholder=True, feature=feature(
            'click.round', 'sample_index', 'whitelist', whitelist='AA, AC, AT or AG for R0–R3',
            note='R0–R3 round label; not a UMI')))
    return Construct((
        Segment('TruSeq Read 1 site', il.TRUSEQ_READ1, 'r1'), bc,
        Segment('N-cap primer site', NGS_F_SITE), ph('DARPin amplicon', 12),
        Segment('C-cap primer site', revcomp(NGS_R[32:])),
        Segment('TruSeq Read 2 site (reverse complement)', revcomp(NGS_R[:32]), 'r2'),
    ), name='Click display round amplicon with Illumina sequencing sites')


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')

    def cond(key, text):
        return g.input(key, text, K.CONDITION)

    def cleanup(key, x, label, procedure, state=None):
        sel = g.input(key + '_selection', procedure, K.SELECTION)
        kept = g.product(key + '_kept', label, K.MOLECULAR, state=state or x.state)
        waste = g.product(key + '_waste', 'Material separated at ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste))
        g.discard(waste, 'Physical separation; recovery is not quantified.')
        return kept

    def split(key, x, one, rest, rest_fate=Disposition.UNRESOLVED, rest_state=None):
        a = g.product(key + '_chosen', one, K.MOLECULAR, state=x.state)
        b = g.product(key + '_remainder', rest, K.MOLECULAR, state=rest_state or x.state)
        g.react(key, one, S.SPLIT, ((x, R.TEMPLATE),), (a, b), changes_molecule=False)
        if rest_fate:
            g.mark_terminal(Terminal(b.id, rest_fate, 'Untransferred material; not used further in this route.'))
        return a, b

    def oligo(key, label, segs, mod5='', mod3=''):
        sc = Scene(); sc.strand(key, segs, label=label, mod5=mod5, mod3=mod3)
        return g.input(key, label, K.OLIGO, state=sc)

    # ML linker from the two corrected oligos.
    o1 = oligo('oligo1', 'Oligo 1: 5′ azide, internal TAMRA, 3′ puromycin', arm1_segments(), '5′ azide', 'puromycin')
    o2 = oligo('oligo2', 'Oligo 2: 5′ DBCO, internal CnvK, mRNA-complementary 3′ end', arm2_segments(), '5′ DBCO')
    click_cond = cond('click_cond', 'Equal volumes of 0.5 mM oligos in DNA duplex buffer; room temperature, dark, 10 min')
    ml = g.product('ml', 'Modified linker ML and unreacted oligos', K.MOLECULAR, state=ml_scene())
    g.react('click', 'Join oligo 1 and oligo 2 by copper-free azide–DBCO click chemistry', S.CHEMICAL_CONVERSION,
            ((o1, R.TEMPLATE), (o2, R.STRUCTURAL), (click_cond, R.CONDITION)), (ml,))
    ml_store = g.product('ml_stock', 'ML stock', K.MOLECULAR, state=ml.state)
    g.react('ml_dilute', 'Dilute the linker for storage', S.GENERIC,
            ((ml, R.TEMPLATE), (cond('ml_dilute_cond', 'Ten-fold dilution in DNA duplex buffer; stored at −80 °C'), R.CONDITION)),
            (ml_store,), changes_molecule=False)
    ml_rounds = [g.product('ml_round%d' % i, 'ML aliquot for round %d' % i, K.MOLECULAR, state=ml.state)
                 for i in (1, 2, 3)]
    ml_rest = g.product('ml_remaining', 'Remaining ML stock', K.MOLECULAR, state=ml.state)
    g.react('ml_allocate', 'Give each panning round its own ML aliquot', S.SPLIT, ((ml_store, R.TEMPLATE),),
            (*ml_rounds, ml_rest), changes_molecule=False)
    g.mark_terminal(Terminal(ml_rest.id, Disposition.UNRESOLVED, 'Untransferred ML stock.'))

    tmpl = g.input('input_template', 'Naive N3C DARPin DNA with 0.01% D3G86 DNA, PCR-amplified with primers 1938 and 2643',
                   K.MOLECULAR, primary=True, state=template_scene())
    production, reference = split('r0_allocate', tmpl, 'DNA for the panning rounds',
                                  'Round 0 reference DNA for NGS', rest_fate=None)
    target = g.input('target', 'Biotinylated eGFP (200 nM)', K.MOLECULAR)
    f_primer = g.input('primer_1938', 'Primer 1938 (T7 promoter side)', K.OLIGO,
                       state=Construct([Segment('primer 1938', F1938)]))
    r_primer = g.input('primer_2643', 'Primer 2643 (terminator side)', K.OLIGO,
                       state=Construct([Segment('primer 2643', R2643)]))
    ngs_r = g.input('ngs_r', 'DARPin_NGS_R primer', K.OLIGO, state=Construct((
        Segment('TruSeq Read 2 arm', NGS_R[:32], 'r2'), Segment('C-cap primer', NGS_R[32:]))))
    libs = []

    def ngs(n, sample):
        f = g.input('ngs%d_f' % n, 'DARPin_NGS_F%d primer (round barcode %s)' % (n, ROUND_BARCODES[n]),
                    K.OLIGO, state=Construct((Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1, 'r1'),
                                              Segment('round barcode', ROUND_BARCODES[n], feature=feature(
                                                  'click.round', 'sample_index', 'fixed',
                                                  note='R0–R3 round label; not a UMI')),
                                              Segment('N-cap primer site', NGS_F_SITE))))
        pol = g.input('ngs%d_q5' % n, 'Q5 High-Fidelity DNA polymerase', K.CATALYST)
        lib_state = library(ROUND_BARCODES[n])
        lib = g.product('ngs%d_pcr_product' % n, 'Round %d amplicon with Illumina sites and round barcode' % n,
                        K.MOLECULAR, state=lib_state)
        g.react('ngs%d_pcr' % n, 'Add TruSeq sequencing sites and the round barcode by PCR', S.PCR,
                ((sample, R.TEMPLATE), (f, R.STRUCTURAL), (ngs_r, R.STRUCTURAL), (pol, R.CATALYST)), (lib,),
                geometry=PCRGeometry.unavailable(Construct((ph('Selected DARPin DNA', 12),)),
                    reason='The DARPin_NGS_F primer site differs from the Figure S3 D3G86 sequence by one base '
                           'and the DARPin region of the library is randomized, so the landing sites are shown '
                           'only on the product.'))
        lib = cleanup('ngs%d_gel' % n, lib, 'Gel-purified round %d library' % n, 'ZymoClean Gel DNA Recovery')
        lib, _ = split('ngs%d_allocate' % n, lib, 'Round %d library contribution (150 ng)' % n,
                       'Remaining round %d library' % n)
        libs.append(lib)

    ngs(0, reference)
    x = production
    for n in (1, 2, 3):
        k = 'r%d' % n
        x_template = x
        pure = g.input(k + '_purexpress', 'PURExpress solutions A and B with murine RNase inhibitor', K.CATALYST)
        c1 = cond(k + '_tx_cond', '80 nM DNA, 2 µM ML, 25 µL; 37 °C 20 min')
        cx = g.product(k + '_hybrid', 'mRNA annealed to ML arm 2', K.MOLECULAR, state=complex_scene('hybrid'))
        g.react(k + '_transcribe', 'Transcribe the DNA; the new mRNA 3′ end anneals to ML arm 2', S.TRANSCRIPTION,
                ((x_template, R.TEMPLATE), (ml_rounds[n - 1], R.STRUCTURAL), (pure, R.CATALYST), (c1, R.CONDITION)),
                (cx,))
        cuv = cond(k + '_uv_cond', 'UV irradiation, 30 s')
        cl = g.product(k + '_crosslinked', 'CnvK-crosslinked mRNA–ML', K.MOLECULAR, state=complex_scene('hybrid'))
        g.react(k + '_uv', 'Crosslink CnvK of ML to the mRNA', S.CROSS_LINKING, ((cx, R.TEMPLATE), (cuv, R.CONDITION)), (cl,))
        bsai = g.input(k + '_bsai_enzyme', 'BsaI-HF v2', K.CATALYST)
        bs = g.product(k + '_bsai_out', 'mRNA–ML with the DNA template cut', K.MOLECULAR, state=cl.state)
        g.react(k + '_bsai', 'Cut the DNA template to end further transcription', S.DIGESTION,
                ((cl, R.TEMPLATE), (bsai, R.CATALYST), (cond(k + '_bsai_cond', '37 °C 10 min without shaking'), R.CONDITION)),
                (bs,), changes_molecule=False)
        tr = g.product(k + '_ribosome', 'Ribosome-bound mRNA–ML with nascent peptide', K.MOLECULAR, state=cl.state)
        g.react(k + '_translate', 'Translate the mRNA in the same tube', S.GENERIC,
                ((bs, R.TEMPLATE), (cond(k + '_tl_cond', '37 °C 30 min with shaking'), R.CONDITION)), (tr,),
                changes_molecule=False)
        pep = g.product(k + '_peptide', 'Peptide–puromycin–ML–mRNA', K.MOLECULAR, state=complex_scene('peptide'))
        g.react(k + '_transfer', 'Transfer the nascent peptide to the puromycin on ML', S.CHEMICAL_CONVERSION,
                ((tr, R.TEMPLATE), (cond(k + '_tf_cond', 'Room temperature 20 min without shaking'), R.CONDITION)), (pep,))
        stopped = g.product(k + '_edta_out', 'Ribosome-inactivated reaction', K.MOLECULAR, state=pep.state)
        g.react(k + '_edta', 'Inactivate the ribosome with EDTA', S.QUENCHING,
                ((pep, R.TEMPLATE), (cond(k + '_edta_cond', '30 mM EDTA, room temperature 5 min; MgCl2 added to neutralize'), R.CONDITION)),
                (stopped,), changes_molecule=False)
        rt = g.input(k + '_rt_enzyme', 'SuperScript reverse transcriptase with dNTPs and DTT', K.CATALYST)
        cd = g.product(k + '_cdna', 'cDNA–ML–peptide complex', K.MOLECULAR, state=complex_scene('cdna'))
        g.react(k + '_rt', 'Extend ML arm 2 along the mRNA to make the covalently linked cDNA', S.REVERSE_TRANSCRIPTION,
                ((stopped, R.TEMPLATE), (ml_rounds[n - 1], R.SELF_PRIMER), (rt, R.CATALYST),
                 (cond(k + '_rt_cond', 'Reaction expanded 3–5-fold; 42 or 50 °C 30 min'), R.CONDITION)), (cd,))
        y = cleanup(k + '_imac', cd, 'His-tagged protein–cDNA complexes', 'One-step Ni-NTA IMAC purification')
        bound = g.product(k + '_bound', 'Complexes bound to biotinylated eGFP', K.MOLECULAR, state=y.state)
        g.react(k + '_bind', 'Bind displayed proteins to the biotinylated target', S.BINDING,
                ((y, R.TEMPLATE), (target, R.STRUCTURAL)), (bound,), changes_molecule=False)
        y = cleanup(k + '_pull', bound, 'Target-bound complexes on beads',
                    'Streptavidin or neutravidin magnetic beads, repeated washes')
        taq = g.input(k + '_taq', 'Taq DNA polymerase', K.CATALYST)
        pcr = g.product(k + '_pcr_out', 'PCR copies of the selected DNA', K.MOLECULAR, state=template_scene('Selected DNA copies'))
        g.react(k + '_pcr', 'Amplify the cDNA with the T7 promoter and terminator primers', S.PCR,
                ((y, R.TEMPLATE), (f_primer, R.STRUCTURAL), (r_primer, R.STRUCTURAL), (taq, R.CATALYST)), (pcr,),
                geometry=PCRGeometry.unavailable(Construct((ph('Selected cDNA', 12),)),
                    reason='Primer 1938 anneals on the cDNA copy of the mRNA leader and adds the upstream promoter; '
                           'primer 2643 closes the terminator end. The DARPin region is randomized.'))
        y = cleanup(k + '_gel', pcr, 'Gel-purified round %d DNA' % n, 'Agarose gel purification')
        sample, rest = split(k + '_sample', y, 'Round %d DNA for NGS' % n,
                             'Round %d DNA for the next round' % n,
                             rest_fate=Disposition.UNRESOLVED if n == 3 else None)
        ngs(n, sample)
        x = rest
    pooled = g.product('pool_out', 'Equal-mass pool of the round 0–3 libraries', K.MOLECULAR, state=library(None))
    g.react('pool', 'Pool the four round libraries', S.POOL, tuple((libs[i], R.TEMPLATE) for i in (1, 0, 2, 3)), (pooled,),
            changes_molecule=False)
    loaded = g.product('library', 'Pooled amplicons sequenced by Amplicon-EZ on a MiSeq', K.LIBRARY,
                       state=library(None))
    g.react('submit', 'Submit the pool for MiSeq sequencing', S.GENERIC,
            ((pooled, R.TEMPLATE), (cond('seq_service', 'Azenta Amplicon-EZ MiSeq paired-end run'), R.CONDITION)),
            (loaded,), changes_molecule=False)
    g.sequence(loaded, SequencingPlan(
        library=library(None),
        primers=(sp.TRUSEQ['R1'],
                 sp.custom('Read 2', 'TruSeq Read 2 (library carries all but its first two bases)',
                           il.TRUSEQ_READ2, 'Illumina Adapter Sequences, TruSeq Read 2 site',
                           min_anneal=32)),
        acquisition='unspecified',
        limitation='The source reports MiSeq paired-end sequencing by Amplicon-EZ and FLASH merging of the mates; '
                   'read cycles, the sequencing-primer orders and any vendor-added flow-cell or index sequences '
                   'are not reported. The library drawn is the PCR amplicon from the Supplementary Table S1 primers.'))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)

    g.annotate(SourceDiscrepancy(
        'click', 'Oligo 1 and oligo 2 end groups and names reversed in the original article',
        (SourceClaim('Original article Fig. 1A, Fig. 2B, Fig. S1, Introduction and Table S1',
                     'Oligo 1 carries DBCO and oligo 2 carries azide (names exchanged in Table S1)'),
         SourceClaim('Correction doi:10.1093/nar/gkae1172, items 1–5',
                     'Oligo 1 is /5AzideN/…/3Puro/ and oligo 2 is /5DBCON/…; the article text is unrewritten')),
        'The model uses the corrected oligo identities and end groups.',
        'The correction states that the published version of record is left unrewritten and gives the corrected '
        'oligo table, text and figures.',
        'The correction does not alter the arm sequences, so the click junction is unaffected.'))
    g.annotate(SourceDiscrepancy(
        'r1_bsai', 'Template-cutting enzyme labelled BstI in Fig. 1C but BsaI in Table 1 and Methods',
        (SourceClaim('Correction doi:10.1093/nar/gkae1172, corrected Fig. 1C step c', 'DNA template removal is labelled BstI'),
         SourceClaim('Article Table 1 and Methods', 'BsaI-HF v2 (BsaI-HF) cleaves the DNA template')),
        'The model follows the explicit recipe: BsaI-HF v2.',
        'The Table 1 reagent list and the Methods both name BsaI-HF, and the template carries a BsaI site in the T7 promoter region.',
        'The label in the figure may be a lettering slip; the published text does not say so.'))
    g.annotate(SourceDiscrepancy(
        'ngs0_pcr', 'NGS forward-primer site differs from the D3G86 sequence by one base',
        (SourceClaim('Supplementary Table S1, DARPin_NGS_F0–F3', 'Locus arm atctgggatccgacctgggt'),
         SourceClaim('Supplementary Figure S3, D3G86 template', 'Corresponding sequence atctgggatccgatctgggt')),
        'The primers are drawn as printed and landing sites are not drawn on the randomized template.',
        'Both strings were read in the published supplement text.',
        'The mock library may carry a variant at this base; the supplement does not say, and a single internal '
        'mismatch would still permit priming.'))
    return g


def render_page():
    from protocol_views import SequencingReadout, assemble_page
    g = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        g, 'library',
        omit_unchanged={'r0_allocate', 'r1_translate', 'r1_edta',
                        'r1_imac', 'r1_pull', 'r1_gel', 'r1_sample',
                        'ngs1_gel', 'ngs1_allocate'})
    return assemble_page(g, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>Click display links each protein to its own cDNA through a modified puromycin linker (ML) built by '
        'copper-free click chemistry. The linker anneals to the 3′ end of the mRNA, is crosslinked by CnvK and '
        'accepts the nascent peptide; reverse transcription then extends the linker into cDNA. Complexes are '
        'panned against biotinylated eGFP, and the recovered cDNA is amplified for the next round and, with '
        'round-barcoded primers, for MiSeq sequencing. <a href="#sequencing-readout">Sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1093/nar/gkad643">Zeng et al., Nucleic Acids Res. 2023</a> · '
        '<a href="https://doi.org/10.1093/nar/gkae1172">correction 2024</a> · '
        '<a href="01_chem.html">Research notes</a></p>',
        info('The DARPin coding region of the library is randomized and drawn as an unassigned interval. The '
             'primer-derived ends are drawn from Supplementary Table S1.'),
        AnnotationSlot.INTRO,
        '<h2>From the click linker to the round-barcoded amplicon</h2>',
        workflow_panel(route),
        '<details><summary>All panning rounds and the library pool</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'library')), '</details>',
        SequencingReadout('library', caption='Pooled round 0–3 amplicons with Illumina sequencing sites',
                          note='The two-base round barcode follows the Read 1 site and assigns each read to '
                               'panning round R0 to R3; it is not a molecular identifier. The paired mates are merged '
                               'in analysis and translated; merging does not change the physical DNA.'),
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check(); g = protocol_graph()
    c('Publication gate passes', g.publication_problems(), [])
    c('Transcription precedes UV crosslinking', g.steps['r1_uv'].inputs[0].material, 'r1_hybrid')
    c('Each round uses its own ML aliquot', g.steps['r2_transcribe'].inputs[1].material, 'ml_round2')
    c('Next round starts from the round DNA not used for NGS', g.steps['r2_transcribe'].inputs[0].material, 'r1_sample_remainder')
    c('Round 3 remainder is retained unresolved', g.terminals['r3_sample_remainder'].disposition, Disposition.UNRESOLVED)
    c('Pool receives four physical library contributions', len(g.steps['pool'].inputs), 4)
    c('Round barcodes', tuple(f[len(il.TRUSEQ_READ1):len(il.TRUSEQ_READ1) + 2] for f in NGS_F), ROUND_BARCODES)
    src = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                 'nar_gkad643_supp_gkad643_supplemental_files_Supplementary_Material.pdf.txt',
                 'Published supplement Table S1')
    if have(c, src, label='Table S1 transcription'):
        text = ''.join(src.path.read_text().split()).upper()
        for name, seq in (('primer 1938', F1938), ('primer 2643', R2643), ('Oligo 2 arm', ARM2_LEFT),
                          ('DARPin_NGS_R', NGS_R), ('DARPin_NGS_F0', il.TRUSEQ_READ1 + 'AA' + NGS_F_SITE)):
            c('Table S1 contains ' + name, seq in text, True)
    c('Finished page carries the marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
