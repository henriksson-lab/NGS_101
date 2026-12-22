"""m6A-SEAL: HEK293T affinity-enriched library and matched input.

Authority: Wang et al., Nat. Chem. Biol. 16, 896 (2020), published Methods (read
2026-12-22 from the version of record) and Supplementary Information; authors' GEO
records. The library steps use the named NEBNext Ultra II RNA kit; its standard adaptor
and primers are drawn inferred from the NEB E7335 component orders (2026-12-20 rule).
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Construct, Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from adapter_ligation import reported_adapter_end
from dumbbell import Dumbbell, OpenedDumbbell
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import illumina as il

# P5 ends in ACAC, the first four bases of TruSeq Read 1; the universal primer shares them.
READ1_AFTER_P5 = il.NEBNEXT_UNIVERSAL_PRIMER[len(il.P5):]
assert il.P5 + READ1_AFTER_P5 == il.NEBNEXT_UNIVERSAL_PRIMER and il.TRUSEQ_READ1.endswith(READ1_AFTER_P5)

import seqprimers as sp
from protocol_graph import (DepositedReadLayout, InputRole as R, MaterialKind as K, ProtocolGraph,
                            SequencingPlan, SourceItem, SourceCoverage, SourceClaim, SourceDiscrepancy,
                            StepKind as S, Terminal, Disposition)
from protocol_model import role

PAGE_FILE = 'm6a-seal.html'
TITLE = 'm6A-SEAL — human poly(A) RNA and matched input'
SOURCE = ('Wang et al. 2020, published Methods, Supplementary Fig. 1 and Table 1, and authors’ '
          'matched HEK293T replicate-1 GEO records GSM4487614 and GSM4487610')
METHODS = 'Wang et al. 2020, published Methods, m6A-SEAL-seq and library construction'
KIT = 'NEBNext Ultra II RNA Library Prep Kit for Illumina'
KIT_SOURCE = (METHODS + '; NEB E7770/E7775 manual v3.1 (May 2020); NEB E7335 NEBNext Multiplex '
              'Oligos component orders (inferred)')
STANDARD_BASIS = ('The published Methods name the ' + KIT + '. Under the 2026-12-20 standard-'
                  'chemistry rule the kit random priming, second strand, end prep, NEBNext loop '
                  'adaptor, USER opening, Universal PCR Primer, Index Primer and TruSeq read sites '
                  'are drawn inferred from the NEB E7770 manual and E7335 component orders. The '
                  'index member is not reported.')
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
OPENED = il.NEBNEXT_USER_OPENED
I7 = feature('m6a_seal.i7', 'sample_index', 'unknown')
INSERT = Segment('RNA-derived insert', 'X' * 24, placeholder=True)
UNIVERSAL = Construct([Segment('P5', il.P5, 'p5', inferred=True),
                       Segment('Read 1 arm', READ1_AFTER_P5, 'r1', inferred=True)],
                      name='INFERRED — NEBNext Universal PCR Primer')
INDEX = Construct([Segment('P7', il.P7, 'p7', inferred=True),
                   Segment('i7 index', 'N' * 6, 'idx', placeholder=True, inferred=True, feature=I7),
                   Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2', inferred=True)],
                  name='INFERRED — NEBNext Index Primer; index member unreported')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


def hairpin_oligo():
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
HEK_RUNS = {'input': 'SRR11581703', 'enriched': 'SRR11581699'}


def selected_site_state(label, modification):
    scene = Scene()
    site = Segment('Selected adenosine', 'A', note=modification)
    scene.strand('RNA', [role('RNA before site'), site, role('RNA after site')],
                 label=label)
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    methods = METHODS
    origin = 'Study HEK293T GEO sample GSM4487610, Extraction protocol, lines 32–35'
    total = graph.input('hek_total_rna', 'HEK293T total RNA extracted in TRIzol',
                        K.MOLECULAR, primary=True, source=origin)
    beads = graph.input('poly_a_oligodt_beads', 'Magnetic beads bearing oligo(dT)25',
                        K.SELECTION, source=origin)
    recovered_rna = Scene()
    tail = Segment('Visible interval of RNA poly(A) tail', 'AAA',
                   note='Three bases show the poly(A) sequence class. The tail length is unresolved.')
    recovered_rna.strand('RNA', [role('Transcript and unshown tail bases'), tail],
                         label='Recovered polyadenylated RNA')
    rna = graph.product('poly_a_rna', 'Recovered HEK293T poly(A) RNA for fragmentation',
                        K.MOLECULAR, state=recovered_rna)
    remainder = graph.product('poly_a_capture_remainder', 'Other RNA and capture material outside the eluate',
                              K.MOLECULAR)
    graph.react('recover_polya', 'Recover polyadenylated RNA by oligo(dT)25 bead selection',
                S.AFFINITY_CAPTURE, ((total,R.TEMPLATE),(beads,R.SELECTION)), (rna,remainder),
                source=origin)
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                                 'The matched sample record does not specify the downstream fate of these fractions.'))
    graph.declare_reviewed_scope((total.id,beads.id,'recover_polya'),origin)
    magnesium = graph.input('fragmentation_mix', 'NEBNext magnesium fragmentation module',
                             K.CONDITION)
    fragmented = graph.product('fragmented_rna', 'Fragmented HEK293T poly(A) RNA',
                               K.MOLECULAR, state=selected_site_state('Selected RNA site', 'm6A'))
    graph.react('fragment_rna', 'Fragment the poly(A) RNA', S.FRAGMENTATION,
                ((rna, R.TEMPLATE), (magnesium, R.CONDITION)), (fragmented,))
    fto = graph.input('fto', 'Recombinant human FTO (aa 31–505), 0.2 µM', K.CATALYST, source=methods)
    fto_buffer = graph.input('fto_buffer', 'Fe(II), L-ascorbate, α-ketoglutarate, HEPES pH 7.0; 37 °C, 5 min',
                             K.CONDITION, source=methods)
    hydroxymethyl = graph.product('hydroxymethyl_rna', 'Selected hm6A RNA after FTO oxidation',
                                  K.MOLECULAR, state=selected_site_state('Selected oxidized site', 'hm6A'))
    graph.react('fto_oxidation', 'Oxidize the selected m6A site to hm6A', S.CHEMICAL_CONVERSION,
                ((fragmented, R.TEMPLATE), (fto, R.CATALYST), (fto_buffer, R.CONDITION)), (hydroxymethyl,),
                source=methods)
    dtt = graph.input('dtt_labeling', '200 mM freshly prepared DTT', K.MOLECULAR, source=methods)
    acidic = graph.input('acidic_labeling', 'HEPES pH 4.0; 37 °C, 3 h', K.CONDITION, source=methods)
    dithiolated = graph.product('dithiolated_rna', 'Selected dm6A RNA with a free sulfhydryl group',
                                K.MOLECULAR, state=selected_site_state('Selected labeling intermediate', 'dm6A'))
    graph.react('add_dtt', 'Convert the hm6A site to the sulfhydryl-bearing dm6A intermediate',
                S.CHEMICAL_CONVERSION, ((hydroxymethyl, R.TEMPLATE), (dtt, R.STRUCTURAL), (acidic, R.CONDITION)),
                (dithiolated,))
    mtsea = graph.input('mtsea_biotin', 'MTSEA-XX-biotin, 100 µM', K.MOLECULAR, source=methods)
    label_conditions = graph.input('biotin_conditions', 'HEPES pH 7.0, EDTA, 20% DMF; 25 °C, 1 h',
                                   K.CONDITION, source=methods)
    tagged = graph.product('tagged_rna', 'Selected biotin-tagged RNA',
                           K.MOLECULAR, state=selected_site_state('Selected tagged RNA', 'dm6A linked to biotin'))
    graph.react('add_biotin', 'Attach biotin to the sulfhydryl-bearing RNA', S.CHEMICAL_CONVERSION,
                ((dithiolated, R.TEMPLATE), (mtsea, R.STRUCTURAL), (label_conditions, R.CONDITION)), (tagged,))
    control = graph.product('input_rna', 'Biotin-labeled input reserved before affinity capture',
                            K.MOLECULAR, state=tagged.state)
    enrichment = graph.product('enrichment_rna', 'Biotin-labeled RNA allocated to affinity capture',
                               K.MOLECULAR, state=tagged.state)
    graph.react('reserve_input', 'Reserve a matched input from the biotin-labeled RNA', S.SPLIT,
                ((tagged, R.TEMPLATE),), (control, enrichment), changes_molecule=False, source=methods)
    beads = graph.input('streptavidin', 'Dynabeads MyOne Streptavidin C1', K.SELECTION, source=methods)
    captured = graph.product('captured_rna', 'Bead-associated RNA', K.MOLECULAR, state=enrichment.state)
    unbound = graph.product('unbound_rna', 'Unbound capture fraction', K.WASTE)
    graph.react('capture_rna', 'Capture biotin-tagged RNA on streptavidin beads', S.AFFINITY_CAPTURE,
                ((enrichment, R.TEMPLATE), (beads, R.SELECTION)), (captured, unbound))
    graph.discard(unbound, 'The unbound material lies outside the selected recovered RNA.')
    wash = graph.input('bead_wash', 'Source high-salt wash buffer', K.SELECTION, source=methods)
    washed = graph.product('washed_beads', 'Washed bead-associated RNA', K.MOLECULAR, state=captured.state)
    wash_waste = graph.product('bead_wash_waste', 'Separated high-salt washes', K.WASTE)
    graph.react('wash_beads', 'Wash the captured RNA on the beads', S.CLEANUP,
                ((captured, R.TEMPLATE), (wash, R.SELECTION)), (washed, wash_waste), source=methods)
    graph.discard(wash_waste, 'The washes do not enter the recovered RNA library.')
    retained = washed
    eluates = []
    for ordinal in ('first', 'second'):
        dtt = graph.input(ordinal + '_elution_dtt', 'Separate DTT elution aliquot',
                          K.MOLECULAR, source=methods)
        eluate = graph.product(ordinal + '_eluate', ordinal.capitalize() + ' RNA eluate',
                               K.MOLECULAR,
                               state=selected_site_state('DTT-eluted RNA', 'Post-elution tag chemistry unresolved'))
        left = graph.product(ordinal + '_bead_residual', 'Bead fraction after removing this eluate',
                             K.MOLECULAR, state=retained.state)
        graph.react(ordinal + '_elution', 'Elute RNA and collect the supernatant', S.CLEANUP,
                    ((retained, R.TEMPLATE), (dtt, R.STRUCTURAL)), (eluate, left), source=methods)
        graph.declare_reviewed_scope((dtt.id, ordinal + '_elution'), methods)
        eluates.append((eluate, R.TEMPLATE))
        retained = left
    graph.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED,
                                 'Bead-associated recovery and downstream fate unassigned.'))
    combined = graph.product('combined_eluates', 'Combined first and second RNA eluates',
                             K.MOLECULAR, state=eluate.state)
    graph.react('pool_eluates', 'Combine the two RNA eluates', S.POOL,
                tuple(eluates), (combined,), changes_molecule=False, source=methods)
    ethanol = graph.input('ethanol_recovery', 'Source ethanol precipitation', K.SELECTION, source=methods)
    recovered = graph.product('recovered_rna', 'Recovered RNA for the enrichment library',
                              K.MOLECULAR, state=combined.state)
    residual = graph.product('precipitation_waste', 'Separated precipitation fraction', K.WASTE)
    graph.react('recover_eluates', 'Recover the combined RNA by ethanol precipitation', S.CLEANUP,
                ((combined, R.TEMPLATE), (ethanol, R.SELECTION)), (recovered, residual), source=methods)
    graph.discard(residual, 'Excluded precipitation fraction. Recovery is unassigned.')
    graph.declare_reviewed_scope((wash.id, 'wash_beads', 'pool_eluates', ethanol.id, 'recover_eluates'),
                                 methods)
    graph.declare_reviewed_scope(
        ('poly_a_rna', 'fragmentation_mix', 'fragment_rna', 'fto', 'fto_buffer',
         'fto_oxidation', 'dtt_labeling', 'acidic_labeling', 'add_dtt', 'mtsea_biotin',
         'biotin_conditions', 'add_biotin',
         'streptavidin', 'capture_rna'), SOURCE)
    graph.declare_reviewed_scope(('reserve_input',), methods)
    for prefix, preparation in (('input', control), ('enriched', recovered)):
        add_library(graph, prefix, preparation)
    graph.annotate(SourceDiscrepancy(
        'reserve_input', 'When the matched input RNA is reserved',
        (SourceClaim('Published Methods, m6A-SEAL-seq and library construction',
                     'Part of the biotin-labeled RNA is saved as input after FTO, DTT and biotin labeling.'),
         SourceClaim('GEO input record GSM4487614 / GSM4487615, extraction protocol',
                     'An aliquot of fragmented poly(A)+ RNA is reserved for the input library before labeling.')),
        'The model reserves the input after labeling, as in the published Methods.',
        'The published article is the version of record; both inputs carry the same RNA sequence.',
        'Which collection point the deposited input libraries actually used.'))
    graph.annotate(SourceDiscrepancy(
        'enriched_second', 'Library kit: Ultra II RNA or Ultra II Directional RNA',
        (SourceClaim('Published Methods, m6A-SEAL-seq and library construction',
                     'NEBNext Ultra II RNA Library Prep Kit for Illumina.'),
         SourceClaim('GEO HEK293T sample records',
                     'NEBNext Ultra II Directional RNA Library Prep Kit.')),
        'The model draws the published non-directional kit (dNTP second strand).',
        'NEB distinguishes the two kits (E7770 versus E7760); both share the adaptor, USER and PCR primers drawn here.',
        'Whether the human libraries are strand-specific; the read assignment to RNA strand is left open.'))
    graph.add_source_item(SourceItem(
        'full_methods', 'Resolve the matched input discrepancy and the historical library mixture',
        'Published Methods, kit identity and standard NEBNext chemistry.'))
    graph.cover_source_item(SourceCoverage('full_methods', 'modelled', 'enriched_pcr', reason=(
        'Reviewed 2026-12-22: published Methods (version of record) for FTO oxidation, DTT labeling, '
        'MTSEA-XX-biotin coupling, input reservation, streptavidin capture, DTT elution and the '
        'NEBNext Ultra II RNA library; HiSeq X Ten PE150. Input timing and kit name conflicts '
        'with GEO are declared as source discrepancies; standard NEBNext adaptor and primers are '
        'inferred under the 2026-12-20 rule; the index member stays a stated read limitation.')))
    return graph


def _cleanup(graph, key, material, label, *, kept_label, state=None):
    beads = graph.input(key + '_beads', 'Kit-compatible purification beads', K.SELECTION,
                        inferred=True, source=KIT_SOURCE)
    kept = graph.product(key, kept_label, K.MOLECULAR, state=state or material.state,
                         inferred=True, source=KIT_SOURCE)
    removed = graph.product(key + '_removed', 'Removed workup fractions', K.WASTE, inferred=True)
    graph.react(key + '_cleanup', label, S.CLEANUP, ((material, R.TEMPLATE), (beads, R.SELECTION)),
                (kept, removed), source=KIT_SOURCE, changes_molecule=False)
    graph.discard(removed, 'Removed by the kit bead cleanup.')
    return kept


def add_library(graph, prefix, preparation):
    reviewed = []
    primer = graph.input(prefix + '_rt_primer', 'Kit random primer mix', K.OLIGO, inferred=True,
                         source=KIT_SOURCE,
                         state=Construct([Segment('random primer', 'N' * 6, placeholder=True)]))
    rt = graph.input(prefix + '_rt', 'Kit first-strand synthesis enzyme mix', K.CATALYST,
                     inferred=True, source=KIT_SOURCE)
    rna_region = Segment('RNA template interval', 'X' * 24, placeholder=True)
    copy = Segment('First-strand cDNA interval', 'X' * 24, placeholder=True)
    hybrid = Scene()
    hybrid.strand('RNA', [rna_region], label='RNA fragment')
    hybrid.anneal('cDNA', [copy], to='RNA', pair=(copy.name, rna_region.name),
                  label='Random-primed first-strand cDNA')
    first = graph.product(prefix + '_first', 'First-strand cDNA on the RNA fragment', K.MOLECULAR,
                          state=hybrid, inferred=True)
    graph.react(prefix + '_make_first', 'INFERRED — random-primed first-strand synthesis',
                S.REVERSE_TRANSCRIPTION, ((preparation, R.TEMPLATE), (primer, R.STRUCTURAL),
                                          (rt, R.CATALYST)), (first,), source=KIT_SOURCE)
    second_mix = graph.input(prefix + '_ds_mix', 'Kit second-strand synthesis enzyme mix',
                             K.CATALYST, inferred=True, source=KIT_SOURCE)
    duplex = graph.product(prefix + '_duplex', 'Double-stranded cDNA', K.MOLECULAR,
                           state=Scene.duplex([INSERT], label='Double-stranded cDNA interval'),
                           inferred=True)
    graph.react(prefix + '_second', 'INFERRED — second-strand synthesis replaces the RNA strand',
                S.EXTENSION, ((first, R.TEMPLATE), (second_mix, R.CATALYST)), (duplex,),
                source=KIT_SOURCE)
    ds = _cleanup(graph, prefix + '_clean_cdna', duplex, 'INFERRED — recover the double-stranded cDNA',
                  kept_label='Purified double-stranded cDNA')
    end_mix = graph.input(prefix + '_end_mix', 'Kit Ultra II End Prep enzyme mix and buffer',
                          K.CATALYST, inferred=True, source=KIT_SOURCE)
    tailed = graph.product(prefix + '_end_prepared', 'End-repaired, dA-tailed cDNA', K.MOLECULAR,
                           state=dA_tailed_scene(repair_and_dA_tail(Construct([INSERT]), inferred=True),
                                                 label='INFERRED — end-repaired, dA-tailed cDNA'),
                           inferred=True, source=KIT_SOURCE)
    graph.react(prefix + '_end_prep', 'INFERRED — repair, phosphorylate and dA-tail the cDNA ends',
                S.END_REPAIR, ((ds, R.TEMPLATE), (end_mix, R.CATALYST)), (tailed,), source=KIT_SOURCE)
    adapter_state = hairpin_oligo()
    adapter = graph.input(prefix + '_adapter', 'INFERRED — NEBNext loop adaptor', K.ADAPTER,
                          state=adapter_state, inferred=True, source=KIT_SOURCE)
    ligase = graph.input(prefix + '_ligase', 'Kit ligation master mix and enhancer', K.CATALYST,
                         inferred=True, source=KIT_SOURCE)
    *insert, tail = tailed.state.strands['top'].segs
    donor = adapter_state.top()
    closed = Dumbbell(Construct(insert, name='cDNA'), donor, donor,
                      name='INFERRED — loop adaptor sealed at both dA-tailed ends',
                      left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
                      insert_overhang=tail.top, adapter_overhang=donor[-1])
    ligated = graph.product(prefix + '_adapted', 'Loop-adaptor-sealed cDNA with free adaptor',
                            K.MOLECULAR, state=closed, inferred=True, source=KIT_SOURCE)
    graph.react(prefix + '_ligate', 'INFERRED — seal a loop adaptor to each dA-tailed end',
                S.LIGATION, ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
                (ligated,), source=KIT_SOURCE,
                geometry=reported_adapter_end(
                    'NEBNext loop adaptor', kind='cohesive', polarity='3-prime',
                    terminal_sequence=donor[-1], body_sequence=donor[:-1],
                    substrate_scenes=(tailed.state,), inferred=True,
                    statement='The adaptor 3′ dT pairs with each insert dA (standard NEB E7335 order, inferred).'))
    user = graph.input(prefix + '_adapter_user', 'Kit USER enzyme', K.CATALYST, inferred=True,
                       source=KIT_SOURCE)
    opened = OpenedDumbbell(closed, OPENED, OPENED, name='INFERRED — USER-opened adaptor arms')
    opened_mat = graph.product(prefix + '_opened_adapter', 'USER-opened adaptor-ligated cDNA',
                               K.MOLECULAR, state=opened, inferred=True, source=KIT_SOURCE)
    graph.react(prefix + '_open_adapter', 'INFERRED — USER removes the dU and opens both adaptor loops',
                S.DIGESTION, ((ligated, R.TEMPLATE), (user, R.CATALYST)), (opened_mat,),
                source=KIT_SOURCE)
    template = _cleanup(graph, prefix + '_pcr_template', opened_mat,
                        'INFERRED — recover the adaptor-ligated cDNA',
                        kept_label='Purified adaptor-ligated cDNA')
    single = Construct((
        Segment('USER-opened Read 1 arm', opened.left.right_arm, 'r1', inferred=True),
        INSERT, Segment('Retained insert dA', closed.insert_overhang, inferred=True),
        Segment('USER-opened Read 2 arm', opened.right.left_arm, 'r2', inferred=True),
    ), name='Representative strand after denaturation')
    heat = graph.input(prefix + '_pcr_heat', 'Initial PCR denaturation', K.CONDITION,
                       inferred=True, source=KIT_SOURCE)
    separated = graph.product(prefix + '_pcr_strand', single.name, K.MOLECULAR, state=single,
                              chemical_state=single, inferred=True)
    graph.react(prefix + '_separate', 'Separate the opened strands at the start of PCR',
                S.THERMAL_TREATMENT, ((template, R.TEMPLATE), (heat, R.CONDITION)), (separated,),
                source=KIT_SOURCE, changes_molecule=False,
                reason='The view follows one strand; the complementary strand is copied in the same way.')
    pcr_mix = graph.input(prefix + '_pcr_mix', 'NEBNext Ultra II Q5 Master Mix', K.CATALYST,
                          inferred=True, source=KIT_SOURCE)
    forward = graph.input(prefix + '_pcr_forward', UNIVERSAL.name, K.OLIGO, state=UNIVERSAL,
                          inferred=True, source=KIT_SOURCE)
    reverse = graph.input(prefix + '_pcr_reverse', INDEX.name, K.OLIGO, state=INDEX,
                          inferred=True, source=KIT_SOURCE)
    contact = len(opened.right.left_arm) + len(closed.insert_overhang)
    first_copy = PrimerExtension(single, INDEX, contact,
                                 'The index primer pairs across the retained dA and the opened Read 2 arm.')
    daughter = first_copy.product('Strand copied from the index primer')
    copied = graph.product(prefix + '_index_copy', daughter.name, K.MOLECULAR, state=daughter,
                           chemical_state=daughter, inferred=True)
    graph.react(prefix + '_index_extension', 'The index primer copies the strand and adds i7 and P7',
                S.EXTENSION, ((separated, R.TEMPLATE), (reverse, R.STRUCTURAL), (pcr_mix, R.CATALYST)),
                (copied,), geometry=first_copy, source=KIT_SOURCE)
    second_copy = PrimerExtension(daughter, UNIVERSAL, len(il.TRUSEQ_READ1),
                                  'The universal primer pairs with the copied Read 1 arm.')
    completed = second_copy.product('INFERRED — NEBNext indexed m6A-SEAL library strand')
    amplified = graph.product(prefix + '_amplified', 'Indexed library before cleanup', K.MOLECULAR,
                              state=completed, inferred=True)
    graph.react(prefix + '_pcr', 'PCR adds P5 from the universal primer and amplifies the library',
                S.PCR, ((copied, R.TEMPLATE), (pcr_mix, R.CATALYST), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL)), (amplified,), source=KIT_SOURCE,
                geometry=PCRGeometry.exact(
                    daughter, PCRPrimer(reverse.label, INDEX.top(), contact),
                    PCRPrimer(forward.label, UNIVERSAL.top(), len(il.TRUSEQ_READ1)),
                    statement='Both standard primers pair on the inferred daughter strand.'))
    library = _cleanup(graph, prefix + '_library', amplified, 'INFERRED — recover the indexed library',
                       kept_label='Recovered indexed human library')
    acquisition_source = 'Wang et al. 2020, published Methods and Supplementary Table 1, human HEK293T runs'
    hiseq = graph.input(prefix + '_hiseq_xten', 'Illumina HiSeq X Ten, paired-end 150',
                        K.CONDITION, source=acquisition_source)
    submitted = graph.product(prefix + '_submitted_library',
                              'Library presented for paired-end sequencing',
                              K.LIBRARY, state=completed, inferred=True, source=acquisition_source)
    graph.react(prefix + '_submit_library', 'Sequence the library from both ends',
                S.GENERIC, ((library, R.TEMPLATE), (hiseq, R.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((hiseq.id, prefix + '_submit_library', submitted.id),
                                 acquisition_source)
    graph.sequence(submitted, SequencingPlan(
        library=completed, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(DepositedReadLayout(HEK_RUNS[prefix], (('Read 1', 150), ('Read 2', 150)),
                         f'https://www.ncbi.nlm.nih.gov/sra/{HEK_RUNS[prefix]}'),),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='Published Methods and Supplementary Table 1 report HiSeq X Ten PE150 for the '
                   'human libraries. The i7 index carried by the library and its read are not '
                   'reported. Reads were trimmed with cutadapt to remove adaptor.'))
    graph.declare_reviewed_scope((
        prefix + '_rt_primer', prefix + '_rt', prefix + '_make_first', prefix + '_ds_mix',
        prefix + '_second', prefix + '_clean_cdna_beads', prefix + '_clean_cdna_cleanup',
        prefix + '_end_mix', prefix + '_end_prep', prefix + '_adapter', prefix + '_ligase',
        prefix + '_ligate', prefix + '_adapter_user', prefix + '_open_adapter',
        prefix + '_pcr_template_beads', prefix + '_pcr_template_cleanup', prefix + '_pcr_heat',
        prefix + '_separate', prefix + '_pcr_mix', prefix + '_pcr_forward', prefix + '_pcr_reverse',
        prefix + '_index_extension', prefix + '_pcr', prefix + '_library_beads',
        prefix + '_library_cleanup'), KIT_SOURCE)


READOUT = ('Read 1 and Read 2 start in the cDNA insert next to the two adaptor arms and map the '
           'two ends of each RNA fragment. m6A regions are those enriched in the streptavidin-'
           'captured library over the matched input library.')


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info('m6A-SEAL labels m6A chemically instead of using an antibody. FTO oxidizes m6A to '
             'hm6A, DTT converts it to a thiol-bearing dm6A and MTSEA-XX-biotin tags that thiol. '
             'Tagged RNA is captured on streptavidin, released with DTT and made into a standard '
             'NEBNext library; a reserved input is sequenced in parallel. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — ' + STANDARD_BASIS + ' The view follows the HEK293T replicate-1 '
             'enriched library (GSM4487610); the RNA site and insert are placeholders.'),
        AnnotationSlot.INTRO,
        '<h2>From HEK293T poly(A) RNA to the affinity-enriched library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'enriched_submitted_library')),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('enriched_submitted_library', note=READOUT,
                          caption='INFERRED — NEBNext indexed m6A-SEAL library and read directions'),
        '<details><summary>Matched input library (GSM4487614)</summary>',
        info('The reserved input RNA goes through the same library steps without streptavidin capture.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'input_submitted_library')),
        '</details>',
        '<p class="research-notes"><a href="01_m6a-seal.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check('Matched input is allocated from biotin-labeled RNA',
          graph.steps['reserve_input'].inputs[0].material, 'tagged_rna')
    check('End preparation receives purified cDNA on both routes',
          tuple(graph.steps[prefix + '_end_prep'].inputs[0].material
                for prefix in ('input', 'enriched')),
          ('input_clean_cdna', 'enriched_clean_cdna'))
    check('Enriched cDNA uses the actual recovered affinity fraction',
          graph.steps['enriched_make_first'].inputs[0].material, 'recovered_rna')
    check('USER opening precedes PCR on the enriched route',
          list(graph.steps).index('enriched_open_adapter') < list(graph.steps).index('enriched_pcr'), True)
    check('Graph passes the publication contract', graph.publication_problems(), [])
    check('Page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    src = Source(sources_root()/Path(__file__).resolve().parents[1].name/'user_ye_s41589-020-0525-x.pdf.txt',
                 'Published Methods, m6A-SEAL-seq and library construction')
    if have(check, src, label='Published Methods'):
        t = ''.join(src.path.read_text().split())
        check('Published Methods name the non-directional Ultra II RNA kit',
              'LibraryconstructionwasperformedusingNEBNextUltraIIRNALibraryPrepKitforIllumina' in t, True)
        check('Published Methods reserve labeled RNA as input', '50ngbiotin-labeledRNAwassavedasinput' in t, True)
    check.report()
