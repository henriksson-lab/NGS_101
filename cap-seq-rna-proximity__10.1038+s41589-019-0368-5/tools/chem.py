"""CAP-seq (RNA proximity labeling), Wang et al. 2019: published Methods route to the NEBNext library."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, Scene, Segment, feature, oligo, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import (NEBNEXT_ARM_READ1, NEBNEXT_ARM_READ2, NEBNEXT_UNIVERSAL_PRIMER, P7, P7_RC,
                      TRUSEQ_READ2)
import seqprimers as sp
from page import head, info
from protocol_model import role
from protocol_graph import (AnnotationSlot, Highlight, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, Terminal, Disposition, SourceCoverage,
                            SourceItem, SequencingPlan)
from pcr import PCRGeometry, PCRPrimer

def clean(g, key, x, procedure, *, state=None):
    reagent = g.input(key + '_condition', procedure, K.CONDITION, source=METHODS)
    out = g.product(key + '_kept', 'Recovered ' + x.label[0].lower() + x.label[1:], K.MOLECULAR,
                    state=state, inferred=state is not None, source=METHODS)
    waste = g.product(key + '_separated', 'Removed supernatant and washes', K.WASTE, source=METHODS)
    g.react(key, 'Purify on beads', S.CLEANUP, ((x, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste),
            changes_molecule=False, source=METHODS)
    g.discard(waste, 'Bead supernatant and ethanol washes.')
    return out


SOURCE = ('Wang et al. 2019, Nat Chem Biol, DOI 10.1038/s41589-019-0368-5: published article '
          'Methods and Supplementary Information (MOESM15), especially Supplementary Fig. 16.')
METHODS = ('Published Methods, Wang et al. 2019 (labeling and purification of cellular RNA, '
           'enrichment, library construction for next-generation sequencing).')
ADAPTER_REFERENCE = ('Adaptor arms and primers inferred from NEB E7770 / NEBNext Multiplex Oligos '
                     'documentation (standard vendor chemistry).')
PAGE_FILE = 'cap-seq.html'
TITLE = 'CAP-seq — RNA proximity labeling'


MTND1_ORDERS = (
    ('MTND1 forward', 'CGATTCCGCTACGACCAACT'),
    ('MTND1 reverse', 'GGAATGCTGGAGATTGTAATGGG'),
)
MTND1_WINDOW = 'AACTTCCTACCACTCACCCT'
MTND1_FRAGMENT_SPACER = 'AAAA'  # positions 4176–4179, between G4175 and the window
MTND1_QPCR_REFERENCE = (
    'CGATTCCGCTACGACCAACTCATACACCTCCTATGAAAAAACTTCCTACCACTCACCCTAGC'
    'ATTACTTATATGATATGTCTCCATACCCATTACAATCTCCAGCATTCC'
)
MTND1_QPCR_START = 4141

MTND1_SOURCE = ('Source Data Figure 2, sheet A-Mito enriched RNAs, MT-ND1; '
                'NC_012920.1 positions 4180–4199')


def rt_qpcr_orders():
    """Exact validation orders in published Supplementary Table 3."""
    for name, sequence in MTND1_ORDERS:
        yield oligo(name, [Segment(name, sequence)])


def mtnd1_qpcr_reference():
    forward, reverse = (PCRPrimer(name, sequence) for name, sequence in MTND1_ORDERS)
    template = Construct([Segment('MT-ND1 reference interval 4141–4250', MTND1_QPCR_REFERENCE)])
    return PCRGeometry.exact(template, forward, reverse,
                             statement='Both published qPCR primers bind the MT-ND1 reference interval.')


def forked_adapter_scene():
    """Linear forked adaptor: the NEBNext arms after loop opening (inferred)."""
    stem = NEBNEXT_ARM_READ2[:12]
    top = [Segment('Read 1 arm', NEBNEXT_ARM_READ1[:-13], inferred=True),
           Segment('Adaptor stem', NEBNEXT_ARM_READ1[-13:-1], inferred=True),
           Segment('Adaptor 3′ T', 'T', inferred=True)]
    bottom = [Segment('Adaptor stem partner', stem, inferred=True),
              Segment('Read 2 arm (truncated)', NEBNEXT_ARM_READ2[12:], inferred=True)]
    sc = Scene()
    sc.strand('adapter top', top, label='INFERRED — linear forked adaptor')
    sc.anneal('adapter bottom', bottom, to='adapter top', pair=(bottom[0].name, top[1].name),
              unpaired=(bottom[1].name,), mod5='p', label='INFERRED — linear forked adaptor')
    sc.ligation_end('adapter top', top[-1].name, kind='cohesive', polarity='3-prime', owner='adapter')
    return sc


def ligated_scene(insert):
    """Both cDNA ends sealed to forked adaptors; the unpaired arms splay apart."""
    from chemdraw import complement_segments
    r1, stem, r2 = NEBNEXT_ARM_READ1[:-13], NEBNEXT_ARM_READ1[-13:-1], NEBNEXT_ARM_READ2
    left = [Segment('Read 1 arm', r1, inferred=True), Segment('Adaptor stem', stem, inferred=True),
            Segment('Adaptor 3′ T', 'T', inferred=True)]
    right = [Segment('cDNA 3′ dA', 'A', inferred=True),
             Segment('Adaptor stem partner', r2[:12], inferred=True),
             Segment('Read 2 arm (truncated)', r2[12:], inferred=True)]
    bottom = [Segment('Read 1 arm (right end)', r1, inferred=True),
              Segment('Adaptor stem (right end)', stem, inferred=True),
              Segment('Adaptor 3′ T (right end)', 'T', inferred=True),
              *complement_segments(list(insert)),
              Segment('cDNA 3′ dA (bottom)', 'A', inferred=True),
              Segment('Adaptor stem partner (left end)', r2[:12], inferred=True),
              Segment('Read 2 arm (left end)', r2[12:], inferred=True)]
    insert = list(insert)
    sc = Scene()
    sc.strand('top', [*left, *insert, *right], label='INFERRED — adaptor-ligated cDNA')
    sc.anneal('bottom', bottom, to='top', pair=('Adaptor stem (right end)', 'Adaptor stem partner'),
              unpaired=('Read 1 arm (right end)', 'Read 2 arm (left end)'),
              label='INFERRED — adaptor-ligated cDNA')
    sc.junction('top', left[-1].name, insert[0].name, 'ligation')
    sc.junction('top', insert[-1].name, right[0].name, 'ligation')
    sc.note('top', 'The unpaired Read 1 and Read 2 arms at each end splay apart.')
    return sc


def final_library(insert, index_seg):
    """Amplified library: P5 universal primer + insert + completed Read 2 arm + i7 + P7."""
    from dataclasses import replace as _replace
    return Construct((
        Segment('P5 + Read 1 primer site', NEBNEXT_UNIVERSAL_PRIMER[:-1], inferred=True),
        Segment('Adaptor 3′ T', 'T', inferred=True),
        *insert,
        Segment('cDNA 3′ dA', 'A', inferred=True),
        Segment('Read 2 primer site', revcomp(TRUSEQ_READ2)[1:], inferred=True),
        _replace(index_seg, name='i7 index (complement)'),
        Segment('P7', P7_RC, inferred=True),
    ), name='INFERRED — amplified CAP-seq cDNA library')


HANDLING_STEPS = frozenset({'fragment_cleanup', 'click_cleanup', 'set_aside_input',
                            'purify_eluate', 'allocate_enrich', 'ds_cleanup', 'ligation_cleanup',
                            'library_cleanup'})


def render_page():
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>CAP-seq (chromophore-assisted proximity labeling and sequencing) marks RNA near a '
        'targeted miniSOG photosensitizer. Blue light lets miniSOG oxidize nearby guanosines, which '
        'then react with the amine probe propargylamine (PA). After extraction and fragmentation, '
        'click chemistry attaches biotin to the PA alkyne, streptavidin enriches the labelled RNA, '
        'and a standard Illumina cDNA library reports which transcripts were near miniSOG. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('This page follows the mitochondrial-matrix experiment (mito-miniSOG, total RNA). '
             'INFERRED — MT-ND1 is one transcript the study reports as enriched; its window, the '
             'labelled guanosine and the fragment ends are illustrative. The library is built with '
             'the NEBNext Ultra II RNA kit (E7770); its adaptor and PCR primers are not named, so '
             'standard TruSeq-compatible NEBNext sequences are drawn and the index member is open.'),
        AnnotationSlot.INTRO,
        '<h2>From labelled RNA in cells to the indexed library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_cleanup_kept',
                                                    omit_unchanged=HANDLING_STEPS)),
        '<details><summary>Full preparation with cleanups, DNase treatment and pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_for_ngs')),
        '</details>',
        '<details><summary>Independent MT-ND1 RT-qPCR check</summary>',
        info('A separate 2 µl aliquot of ENRICH RNA is reverse-transcribed with ProtoScript II and '
             'measured by qPCR. The Supplementary Table 3 primers bind the MT-ND1 reference interval.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'mtnd1_qpcr_measurement',
                                                    stop_steps={'allocate_enrich'})),
        panel(mtnd1_qpcr_reference().rows(), caption='Table 3 primers on MT-ND1 reference DNA'),
        *rt_qpcr_orders(),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            'library_for_ngs',
            caption='INFERRED — amplified NEBNext cDNA library with standard TruSeq read and index primer contacts.',
            note='Both 150-base mates read cDNA and are mapped to GRCh38 without strand information. '
                 'Gene counts from labelled samples are compared with no-PA controls and with the '
                 'INPUT RNA libraries to call enriched transcripts.',
            reads=(SourceRead('Read 1', 150, 'cDNA from one fragment end', 'include'),
                   SourceRead('Read 2', 150, 'cDNA from the opposite end', 'include'))),
        '<p class="research-notes"><a href="01_cap_seq.html">Research notes</a></p></main>',
    ))


def mtnd1_rna(label, note, *, fragment=False, mod5='', mod3=''):
    """Representative MT-ND1 RNA; the labelled guanosine is an illustrative choice."""
    site = Segment('Labelled guanosine (illustrative)', 'G', inferred=True)
    spacer = Segment('MT-ND1 RNA 4176–4179', MTND1_FRAGMENT_SPACER.replace('T', 'U'))
    window = Segment('Internal MT-ND1 RNA interval', MTND1_WINDOW.replace('T', 'U'), note=MTND1_SOURCE)
    segs = [site, spacer, window]
    if not fragment:
        segs = [role('MT-ND1 RNA toward 5′ end'), *segs, role('MT-ND1 RNA toward 3′ end')]
    scene = Scene()
    scene.strand('RNA template', segs, label=label, mod5=mod5, mod3=mod3)
    scene.note('RNA template', note)
    return scene, window


def protocol_graph():
    g = ProtocolGraph('CAP-seq RNA proximity — mitochondrial-matrix library', authority=SOURCE,
                      representation='published_instance')
    cells = g.input('cells', 'HEK293T cells stably expressing mito-miniSOG', K.MOLECULAR,
                    primary=True, source=METHODS)
    labelled, _ = mtnd1_rna('INFERRED — MT-ND1 RNA with a PA-labelled guanosine',
                            'Light-activated miniSOG oxidizes nearby guanosines; PA adds an alkyne.')
    pa = g.input('pa_probe', 'Propargylamine (PA) probe', K.MOLECULAR, source=METHODS)
    light = g.input('blue_light', 'Blue LED illumination, 24 mW cm⁻², 20 min, with 10 mM PA',
                    K.CONDITION, source=METHODS)
    in_cell = g.product('labelled_rna', 'PA-labelled RNA in the illuminated cells', K.MOLECULAR,
                        state=labelled, inferred=True, source=METHODS)
    g.react('photo_label', 'Label RNA near miniSOG with PA', S.CHEMICAL_CONVERSION,
            ((cells, R.TEMPLATE), (pa, R.STRUCTURAL), (light, R.CONDITION)), (in_cell,),
            source=METHODS,
            reason='The Methods and Fig. 1 establish guanosine photo-oxidation and PA conjugation. '
                   'The adduct structure in cellular RNA is not assigned.')
    trizol_lysis = g.input('trizol_lysis', 'TRIzol lysis, chloroform extraction and isopropanol precipitation',
                           K.CONDITION, source=METHODS)
    total = g.product('total_rna', 'Total RNA with PA-labelled transcripts', K.MOLECULAR,
                      state=deepcopy(labelled), inferred=True, source=METHODS)
    debris = g.product('lysis_separated', 'Organic phase, interphase and cell debris', K.WASTE,
                       source=METHODS)
    g.react('extract', 'Extract total RNA from the labelled cells', S.EXTRACTION,
            ((in_cell, R.TEMPLATE), (trizol_lysis, R.CONDITION)), (total, debris),
            changes_molecule=False, source=METHODS)
    g.discard(debris, 'Non-RNA phases of the TRIzol extraction.')
    fragment_state, _ = mtnd1_rna('INFERRED — fragmented MT-ND1 RNA',
                                  'Magnesium fragmentation leaves 5′ OH and 3′ phosphate ends (NEB).',
                                  fragment=True, mod5='OH', mod3='p')
    frag_mix = g.input('fragmentation_module', 'NEBNext Magnesium RNA Fragmentation Module', K.CATALYST,
                       source=METHODS)
    frag_cond = g.input('fragmentation_conditions', '94 °C for 5 min with magnesium', K.CONDITION,
                        source=METHODS)
    fragments = g.product('fragments', 'Fragmented total RNA', K.MOLECULAR, state=fragment_state,
                          inferred=True, source=METHODS)
    g.react('fragment', 'Fragment the total RNA', S.FRAGMENTATION,
            ((total, R.TEMPLATE), (frag_mix, R.CATALYST), (frag_cond, R.CONDITION)), (fragments,),
            source=METHODS,
            reason='Mitochondrial-matrix samples are fragmented without mRNA isolation. '
                   'The fragment boundaries shown are illustrative.')
    fragments = clean(g, 'fragment_cleanup', fragments, 'RNA Clean & Concentrator column',
                      state=fragment_state)
    dnase = g.input('dnase', 'DNase I', K.CATALYST, source=METHODS)
    dnased = g.product('dnase_treated', 'DNase-treated RNA fragments', K.MOLECULAR,
                       state=fragment_state, inferred=True, source=METHODS)
    g.react('dnase_digest', 'Digest residual DNA', S.DIGESTION, ((fragments, R.TEMPLATE), (dnase, R.CATALYST)),
            (dnased,), changes_molecule=False, source=METHODS,
            reason='DNase I removes contaminating DNA; the RNA fragments are unchanged.')
    clicked_state, _ = mtnd1_rna('INFERRED — biotinylated MT-ND1 RNA fragment',
                                 'Copper-catalysed click joins biotin-azide to the PA alkyne.',
                                 fragment=True, mod5='OH', mod3='p')
    biotin = g.input('biotin_azide', 'Biotin-azide', K.MOLECULAR, source=METHODS)
    click_cond = g.input('click_conditions', 'CuSO4, THPTA and sodium ascorbate, room temperature, 10 min',
                         K.CONDITION, source=METHODS)
    clicked = g.product('clicked', 'Biotin-conjugated RNA fragments', K.MOLECULAR, state=clicked_state,
                        inferred=True, source=METHODS)
    g.react('click', 'Attach biotin to the labelled RNA', S.CHEMICAL_CONVERSION,
            ((dnased, R.TEMPLATE), (biotin, R.STRUCTURAL), (click_cond, R.CONDITION)), (clicked,),
            source=METHODS)
    clicked = clean(g, 'click_cleanup', clicked, 'RNA Clean & Concentrator column', state=clicked_state)
    input_rna = g.product('input_rna', 'INPUT RNA set aside before enrichment', K.MOLECULAR,
                          state=clicked_state, inferred=True, source=METHODS)
    to_capture = g.product('to_capture', 'RNA carried into streptavidin enrichment', K.MOLECULAR,
                           state=clicked_state, inferred=True, source=METHODS)
    g.react('set_aside_input', 'Set aside an INPUT aliquot', S.SPLIT, ((clicked, R.TEMPLATE),),
            (input_rna, to_capture), changes_molecule=False, source=METHODS,
            reason='2 µg of purified total RNA is kept as INPUT; the remainder is enriched.')
    g.mark_terminal(Terminal(input_rna.id, Disposition.UNRESOLVED,
                             'INPUT libraries follow the same library steps (11 PCR cycles); not drawn.'))
    beads = g.input('beads', 'Dynabeads MyOne Streptavidin C1, blocked with BSA and yeast tRNA',
                    K.SELECTION, source=METHODS)
    bound_state, _ = mtnd1_rna('INFERRED — biotinylated RNA held on streptavidin',
                               'Unlabelled RNA is washed away.', fragment=True, mod5='OH', mod3='p')
    bound = g.product('bound', 'Biotinylated RNA bound to streptavidin beads', K.MOLECULAR,
                      state=bound_state, inferred=True, source=METHODS)
    unbound = g.product('capture_other', 'Unbound RNA and washes', K.WASTE, source=METHODS)
    g.react('capture', 'Capture biotinylated RNA on streptavidin beads', S.AFFINITY_CAPTURE,
            ((to_capture, R.TEMPLATE), (beads, R.SELECTION)), (bound, unbound), source=METHODS)
    g.discard(unbound, 'Supernatant and high-salt washes.')
    fa = g.input('formamide', '95% formamide, 10 mM EDTA, 1.5 mM biotin; 65 °C then 90 °C, 5 min each',
                 K.CONDITION, source=METHODS)
    rna_window, reference_site = mtnd1_rna('INFERRED — eluted MT-ND1 RNA fragment',
                                           'The label position relative to the copied window is illustrative.',
                                           fragment=True, mod5='OH', mod3='p')
    eluate = g.product('eluate', 'Eluted enriched RNA', K.MOLECULAR, state=rna_window, inferred=True,
                       source=METHODS)
    residual = g.product('residual', 'Spent streptavidin beads', K.WASTE, source=METHODS)
    g.react('elute', 'Release the enriched RNA from the beads', S.EXTRACTION,
            ((bound, R.TEMPLATE), (fa, R.CONDITION)), (eluate, residual),
            changes_molecule=False, source=METHODS)
    g.discard(residual, 'Beads after elution.')
    # ENRICH RNA: the published Methods dilute the eluate into TRIzol and recover it.
    trizol = g.input('enrich_trizol', 'TRIzol extraction with glycogen carrier', K.CONDITION,
                     source=METHODS)
    enrich = g.product('enrich_rna', 'ENRICH RNA recovered from the eluate', K.MOLECULAR,
                       state=rna_window, inferred=True, source=METHODS)
    enrich_waste = g.product('enrich_rna_separated', 'Discarded TRIzol phases', K.WASTE,
                             source=METHODS)
    g.react('purify_eluate', 'Recover the enriched RNA from the eluate', S.CLEANUP,
            ((eluate, R.TEMPLATE), (trizol, R.CONDITION)), (enrich, enrich_waste),
            changes_molecule=False, source=METHODS)
    g.discard(enrich_waste, 'Organic and interphase material from the RNA purification.')
    analytical_rna = g.product('analytical_rna', 'ENRICH RNA aliquot for RT-qPCR', K.MOLECULAR,
                               state=rna_window, inferred=True, source=METHODS)
    library_rna = g.product('library_rna', 'ENRICH RNA aliquot for library construction',
                            K.MOLECULAR, state=rna_window, inferred=True, source=METHODS)
    g.react('allocate_enrich', 'Divide the ENRICH RNA between RT-qPCR and library construction',
            S.SPLIT, ((enrich, R.TEMPLATE),), (analytical_rna, library_rna),
            changes_molecule=False, source=METHODS,
            reason='The Methods reverse-transcribe 2 µl of ENRICH RNA for qPCR and 13 µl for the library.')

    # Library RT with the E7770 random primer.
    copied = deepcopy(rna_window)
    primer_site = MTND1_WINDOW[-6:]
    rt_primer_seg = Segment('Random primer (member complementary to this site)', revcomp(primer_site),
                            inferred=True)
    copied_seg = Segment('Copied MT-ND1 cDNA interval', revcomp(MTND1_WINDOW[:-6]), inferred=True,
                         note=MTND1_SOURCE)
    copied.anneal('cDNA', (rt_primer_seg, copied_seg), to='RNA template',
                  pair=(rt_primer_seg.name, reference_site.name), shift=len(MTND1_WINDOW) - 6,
                  label='INFERRED — first-strand cDNA from a random primer')
    copied.note('cDNA', 'One random primer member anneals here; the native fragment ends are open.')
    primer_state = Scene()
    primer_state.strand('oligo', [Segment('Random primer', 'N' * 6, placeholder=True, inferred=True)],
                        label='INFERRED — random primer; length not stated in the Methods')
    rt_primer = g.input('rt_primer', 'NEBNext Ultra II random primer', K.OLIGO, state=primer_state,
                        inferred=True, source=METHODS)
    rt_enzyme = g.input('rt_enzyme', 'NEBNext First Strand Synthesis Enzyme Mix', K.CATALYST,
                        source=METHODS)
    rt_conditions = g.input('rt_conditions', 'First-strand incubation, 25 °C 10 min, 42 °C 25 min, '
                            '70 °C 15 min', K.CONDITION, source=METHODS)
    cdna = g.product('cdna', 'RNA–cDNA hybrid from random-primed reverse transcription', K.MOLECULAR,
                     state=copied, inferred=True, source=METHODS)
    g.react('rt', 'Copy the enriched RNA into first-strand cDNA', S.REVERSE_TRANSCRIPTION,
            ((library_rna, R.TEMPLATE), (rt_primer, R.STRUCTURAL), (rt_enzyme, R.CATALYST),
             (rt_conditions, R.CONDITION)), (cdna,), source=METHODS)

    # Separate RT-qPCR arm (ProtoScript II, random primers, Supplementary Table 3 primers).
    qpcr_rt_primer = g.input('qpcr_rt_primer', 'Random primers for the qPCR reverse transcription',
                             K.OLIGO, state=deepcopy(primer_state), inferred=True, source=METHODS)
    qpcr_rt_enzyme = g.input('qpcr_rt_enzyme', 'ProtoScript II reverse transcriptase', K.CATALYST,
                             source=METHODS)
    analytical_cdna = g.product('analytical_cdna', 'cDNA for the MT-ND1 qPCR assay', K.MOLECULAR,
                                state=deepcopy(copied), inferred=True, source=METHODS)
    g.react('qpcr_rt', 'Reverse-transcribe the qPCR aliquot', S.REVERSE_TRANSCRIPTION,
            ((analytical_rna, R.TEMPLATE), (qpcr_rt_primer, R.STRUCTURAL),
             (qpcr_rt_enzyme, R.CATALYST)), (analytical_cdna,), source=METHODS)
    validation_source = METHODS + ' RT–qPCR analysis; Supplementary Table 3 and Figure 20'
    assay_primers = []
    for key, (name, bases) in zip(('mtnd1_forward', 'mtnd1_reverse'), MTND1_ORDERS):
        order = Scene()
        order.strand('oligo', [Segment(name, bases)])
        assay_primers.append(g.input(key, name, K.OLIGO, state=order, source=validation_source))
    assay_mix = g.input('mtnd1_qpcr_mix', 'PowerUp SYBR Green Master Mix', K.CATALYST,
                        source=validation_source)
    amplicon = Scene.duplex([Segment('MT-ND1 qPCR amplicon 4141–4250', MTND1_QPCR_REFERENCE)],
                            label='MT-ND1 qPCR amplicon on the reference sequence')
    assay = g.product('mtnd1_qpcr', 'MT-ND1 qPCR amplicon', K.QC, state=amplicon,
                      source=validation_source)
    measurement = g.product('mtnd1_qpcr_measurement', 'MT-ND1 qPCR measurement', K.QC,
                            source=validation_source)
    g.react('mtnd1_assay', 'Measure MT-ND1 enrichment by qPCR', S.PCR,
            ((analytical_cdna, R.TEMPLATE), (assay_primers[0], R.STRUCTURAL),
             (assay_primers[1], R.STRUCTURAL), (assay_mix, R.CATALYST)), (assay, measurement),
            geometry=PCRGeometry.unavailable(
                analytical_cdna.state,
                reason='The two published primers bind the reference amplicon (closed qPCR view); '
                       'the drawn cDNA window lies inside the amplicon and lacks both primer sites.'),
            source=validation_source)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material outside the sequencing library.'))
    g.mark_terminal(Terminal(measurement.id, Disposition.QC, 'Separate analytical result.'))

    # Second strand, cleanup and end preparation (NEBNext Ultra II RNA, E7770).
    insert = Construct((Segment('MT-ND1 cDNA insert (representative window)', MTND1_WINDOW,
                                inferred=True, note=MTND1_SOURCE),), name='ds cDNA')
    ds_state = Scene.duplex(list(insert), label='INFERRED — double-stranded cDNA, non-directional')
    second_mix = g.input('second_strand_mix', 'NEBNext Second Strand Synthesis Enzyme Mix and buffer',
                         K.CATALYST, source=METHODS)
    ds = g.product('ds_cdna', 'Double-stranded cDNA', K.MOLECULAR, state=ds_state, inferred=True,
                   source=METHODS)
    g.react('second_strand', 'Replace the RNA with a second cDNA strand', S.EXTENSION,
            ((cdna, R.TEMPLATE), (second_mix, R.CATALYST)), (ds,), source=METHODS,
            reason='The kit second-strand mix removes the RNA and synthesizes the complementary '
                   'DNA strand; no dUTP marking is used in E7770.')
    ds = clean(g, 'ds_cleanup', ds, 'Bead cleanup of the double-stranded cDNA, 1.8× VAHTS beads',
               state=ds_state)
    endprep = g.input('end_prep_mix', 'NEBNext Ultra II End Prep Enzyme Mix and buffer', K.CATALYST,
                      source=METHODS)
    prepared_model = EndPreparedDuplex(insert, five_prime_phosphate=True, overhang_inferred=True)
    prepared = g.product('end_prepared', 'End-prepared cDNA with 3′ dA tails', K.MOLECULAR,
                         state=dA_tailed_scene(prepared_model, 'INFERRED — end-repaired, dA-tailed cDNA'),
                         inferred=True, source=METHODS)
    g.react('end_prep', 'Repair the cDNA ends and add 3′ dA', S.END_REPAIR,
            ((ds, R.TEMPLATE), (endprep, R.CATALYST)), (prepared,), source=METHODS)

    # Adaptor ligation: the Methods use a "linearized" adaptor and report no USER step.
    adapter_scene = forked_adapter_scene()
    adapter = g.input('adaptor', 'INFERRED — linear TruSeq-compatible forked adaptor', K.ADAPTER,
                      state=adapter_scene, inferred=True, source=METHODS + ' ' + ADAPTER_REFERENCE)
    ligase = g.input('ligation_mix', 'NEBNext Ultra II Ligation Master Mix and Ligation Enhancer',
                     K.CATALYST, source=METHODS)
    ligated_state = ligated_scene(insert)
    ligated = g.product('adaptor_ligated', 'cDNA with an adaptor at each end', K.MOLECULAR,
                        state=ligated_state, inferred=True, source=METHODS)
    g.react('ligate', 'Ligate the forked adaptor to both cDNA ends', S.LIGATION,
            ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
            source=METHODS,
            geometry=AdapterLigationGeometry.known(
                'cohesive', adapter_scene, prepared.state,
                statement='INFERRED — the adaptor 3′ T faces the cDNA 3′ dA at each end.'))
    ligated = clean(g, 'ligation_cleanup', ligated,
                    'Bead cleanup removing free adaptor, 0.9× VAHTS beads', state=ligated_state)

    # Index PCR with a primer mix (members not named).
    universal = g.input('universal_primer', 'INFERRED — P5 universal primer of the primer mix',
                        K.OLIGO, inferred=True, source=METHODS + ' ' + ADAPTER_REFERENCE,
                        state=Construct([Segment('P5 universal primer', NEBNEXT_UNIVERSAL_PRIMER,
                                                 inferred=True)], 'P5 universal primer'))
    index_seg = Segment('i7 sample index', 'N' * 8, placeholder=True, inferred=True,
                        feature=feature('capseq_rna.sample_index', 'sample_index', 'unknown',
                                        note='Alternated between biological replicates; members not reported'))
    index_primer = g.input('index_primer', 'INFERRED — i7 index primer of the primer mix', K.OLIGO,
                           inferred=True, source=METHODS + ' ' + ADAPTER_REFERENCE,
                           state=Construct([Segment('P7', P7, inferred=True), index_seg,
                                            Segment('Read 2 arm', TRUSEQ_READ2, inferred=True)],
                                           'i7 index primer'))
    q5 = g.input('q5_mix', 'Q5 Master Mix', K.CATALYST, source=METHODS)
    cycles = g.input('pcr_cycles', '15 cycles for ENRICH libraries, 98 °C 10 s and 65 °C 75 s',
                     K.CONDITION, source=METHODS)
    library_construct = final_library(insert, index_seg)
    library_state = Scene.duplex(list(library_construct), label=library_construct.name)
    library = g.product('library', 'Amplified indexed cDNA library', K.LIBRARY, state=library_state,
                        inferred=True, source=METHODS)
    g.react('index_pcr', 'Amplify the adaptor-ligated cDNA and add P5, P7 and the index', S.PCR,
            ((ligated, R.TEMPLATE), (universal, R.STRUCTURAL), (index_primer, R.STRUCTURAL),
             (q5, R.CATALYST), (cycles, R.CONDITION)), (library,), source=METHODS,
            geometry=PCRGeometry.unavailable(
                ligated_state, reason='The forked arms are unpaired; each primer site forms on '
                'the strand copied in the first cycle. The primer-mix members are not reported.'))
    library = clean(g, 'library_cleanup', library, 'Bead cleanup of the amplified library, 0.9× VAHTS beads',
                    state=library_state)
    acquisition_source = METHODS + ' Next-generation sequencing; Reporting Summary, Randomization'
    others = g.input('other_libraries', 'Seven other indexed libraries in the same pool', K.MOLECULAR,
                     source=acquisition_source)
    pool = g.product('library_for_ngs', 'Pool of eight indexed libraries for HiSeq X Ten',
                     K.LIBRARY, state=library_state, inferred=True, source=acquisition_source)
    g.react('pool', 'Pool eight libraries equally for sequencing', S.POOL,
            ((library, R.TEMPLATE), (others, R.TEMPLATE)), (pool,), source=acquisition_source)
    g.sequence(pool, SequencingPlan(
        library=Construct(library_state.strands['top'].segs, library_construct.name),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1']),
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The Methods report 150-base paired reads on the HiSeq X Ten. Read primer '
                   'contacts follow the inferred TruSeq-compatible adaptor arms. The index '
                   'members and the index read are not reported.'))
    scope = [k for k in g.steps] + [k for k in g.materials if g.producer_of(k) is None] + ['library_for_ngs']
    g.declare_reviewed_scope(tuple(k for k in scope if not k.startswith(('mtnd1_', 'qpcr_'))), METHODS)
    g.declare_reviewed_scope(tuple(k for k in scope if k.startswith(('mtnd1_', 'qpcr_'))),
                             validation_source)
    g.add_source_item(SourceItem(
        'replicate_indexes', 'Published Reporting Summary, Research design: Randomization',
        'Library indexes were alternated between biological replicates. '
        'The source does not assign members.'))
    g.cover_source_item(SourceCoverage('replicate_indexes', 'modelled', 'index_pcr'))
    g.add_source_item(SourceItem('unreviewed_main', 'Defining main Methods and full original library/readout geometry',
                                 'https://doi.org/10.1038/s41589-019-0368-5'))
    g.cover_source_item(SourceCoverage(
        'unreviewed_main', 'modelled', 'index_pcr',
        reason='Reviewed 2026-12-21 from the published Nat Chem Biol PDF (institutional access): '
               'Methods sections on labeling and purification, enrichment, RT–qPCR, library '
               'construction (NEBNext Ultra II RNA E7770) and sequencing (HiSeq X Ten, PE150). '
               'Standard NEBNext/TruSeq parts are drawn as inferred under the 2026-12-20 rule.'))
    g.annotate(Highlight(
        'ligate', 'Linear adaptor without a USER step',
        'The Methods call the ligated adaptor “linearized” and list no USER treatment. The schematic therefore draws a linear forked adaptor whose arms match '
        'the NEBNext adaptor after loop opening. A hairpin adaptor opened by an unreported USER '
        'step would give the same amplified library.'))
    return g

def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Fragmentation and DNase precede click (Methods order)',
      (g.steps['dnase_digest'].inputs[0].material, g.steps['click'].inputs[0].material),
      ('fragment_cleanup_kept', 'dnase_treated'))
    c('Library and qPCR RT use separate ENRICH RNA aliquots',
      (g.steps['rt'].inputs[0].material, g.steps['qpcr_rt'].inputs[0].material),
      ('library_rna', 'analytical_rna'))
    insert = g.materials['ds_cdna'].state.strands['top'].segs[0]
    c('The copied MT-ND1 window is the library insert',
      insert.top, MTND1_WINDOW)
    c('The insert is carried into the sequenced pool',
      any(seg.top == MTND1_WINDOW for seg in g.materials['library_for_ngs'].state.strands['top'].segs), True)
    base = Path(sources_root()) / Path(__file__).resolve().parents[1].name
    reference = Source(base / 'refseq-NC_012920.1.fasta', 'https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1')
    if have(c, reference):
        chromosome = ''.join(reference.path.read_text().splitlines()[1:])
        offset = MTND1_QPCR_START - 1
        c('The separate qPCR comparison uses the exact reference amplicon',
          chromosome[offset:offset + len(MTND1_QPCR_REFERENCE)], MTND1_QPCR_REFERENCE)
        c('The representative RNA is MT-ND1 4175–4199 (G, spacer, window)',
          chromosome[4174:4199], 'G' + MTND1_FRAGMENT_SPACER + MTND1_WINDOW)
        geometry = mtnd1_qpcr_reference()
        c('The reference geometry checks both source qPCR primer contacts',
          (geometry.forward_hit.start, geometry.reverse_hit.end), (0, len(MTND1_QPCR_REFERENCE)))
    article = Source(base / 's41589-019-0368-5.pdf.txt', 'https://doi.org/10.1038/s41589-019-0368-5')
    if have(c, article):
        text = ' '.join(article.path.read_text().split())
        for phrase in ('NEBNext Ultra II RNA Library Prep Kit for Illumina (NEB, E7770)',
                       '2.5 μl Adaptor (linearized)', '13 μl ENRICH RNA',
                       'NEBNext Magnesium RNA Fragmentation Module',
                       '150 base paired reads on the Illumina HiSeq X Ten'):
            c('Published Methods state: ' + phrase, phrase in text, True)
    c('Graph is publishable', g.publication_problems(), [])
    c.report()


if __name__ == '__main__':
    selftest()
