"""Luo2018 snmC-seq2: native RP-H, actual ss Adaptase substrate, printed index pair."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from illumina import TRUSEQ_READ2
from protocol_model import role
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (ProtocolGraph, MaterialKind, InputRole, StepKind,
                            SequencingPlan, Terminal, Disposition)
import seqprimers as sp

TITLE = 'snmC-seq2 — indexed single-nucleus methylomes'
NOTES = '01_snmc-seq2.html'
SOURCE = ('Luo et al., Nature Communications2018, '
          '<a href="https://doi.org/10.1038/s41467-018-06355-2">doi:10.1038/s41467-018-06355-2</a>; '
          'published PMC6147798 Methods141–153 and original MOESM1 SupplementaryMethods/Table2.')
SUMMARY = ("The published NovaSeq run reports forward and reverse reads from bisulfite-treated "
           "genomic DNA. The mapping summary reports the two mates separately. Template "
           "read lengths and index acquisition remain unassigned.")
CAVEAT = ('AD002 and Table2 index pair1 are source-printed representatives, not assigned to every '
          'experimental nucleus. INFERRED — the Adaptase adapter stub is drawn as the standard Illumina '
          'TruSeq Read 2 site: the source places the synthetic tail at the start of reverse reads, so the '
          'standard Read 2 primer must end at the tail, and the printed P7 primer 3′ 27 bases match that site. '
          'Swift does not print the stub; its exact 5′ end chemistry and any extra bases remain undisclosed. '
          'The P5 site is inferred on the RP-H complement after successful first copying. '
          'The source10bp index definitions determine the primer subregions; no generic8bp '
          'TruSeq shell or canonical P7 boundary is substituted. Acquisition cycles remain unassigned.')
INLINE = 'CGATGT'
RP_HANDLE = 'TTCCCTACACGACGCTCTTCCGATCT'
P5_INDEX_1 = 'AATGATACGGCGACCACCGAGATCTACACACGATCAGACACTCTTTCCCTACACGACGCTCT'
P7_INDEX_1 = 'CAAGCAGAAGACGGCATACGAGATAGGCAATGGTGACTGGAGTTCAGACGTGTGCTCTT'
P5_INDEX_1_CODE = 'ACGATCAGAC'
P7_INDEX_1_CODE = 'CATTGCCTAT'
# INFERRED: 3′ Adaptase stub carried by the copied strand. Luo et al. place the synthetic
# tail at the start of reverse reads (Results, PMC6147798), so the standard Illumina Read 2
# primer ends at the tail; the printed Table 2 P7 primer's 3′ end equals that primer's first
# 27 bases. Swift does not print the stub (vendor chemistry; standard TruSeq site inferred).
ADAPTASE_STUB = revcomp(TRUSEQ_READ2)
INLINE_FEATURE = feature('snmc2_inline', 'cell_barcode', 'whitelist',
                          whitelist='Luo2018 published eight RP-H barcodes', group='cell_identity',
                          note='Together with dual library-pool indexes identifies a nucleus.')
I5_FEATURE = feature('snmc2_i5', 'sample_index', 'fixed', group='cell_identity',
                     note='Published Table2 pair1 representative;10bp source code, not acquisition cycles.')
I7_FEATURE = feature('snmc2_i7', 'sample_index', 'fixed', group='cell_identity',
                     note='Published Table2 pair1 representative;10bp source code, not acquisition cycles.')


def random_parts():
    return [Segment('RP-H partial Read1 handle', RP_HANDLE),
            Segment('inline cell barcode', INLINE, 'cbc', feature=INLINE_FEATURE),
            Segment('H9 A/C/T random priming tract', 'H' * 9, placeholder=True)]


def _unique_start(sequence, word):
    if sequence.count(word) != 1:
        raise ValueError('Printed index must have one unique position in its printed primer')
    return sequence.index(word)


def p5_footprint_length():
    lengths = [n for n in range(1, len(RP_HANDLE) + 1)
               if P5_INDEX_1.endswith(RP_HANDLE[:n])]
    if not lengths:
        raise ValueError('Printed P5 primer must overlap source RP-H handle')
    return max(lengths)


def copied_p5_reference():
    return Construct([
        Segment('copied RP-H handle', RP_HANDLE, inferred=True),
        *random_parts()[1:],
        role('copied genomic or lambda DNA insert'),
        role('Adaptase low-complexity tail; about 8 nt, length varies'),
        adaptase_stub(),
    ], name='INFERRED paired RP-H reference after first copy')


def adaptase_stub():
    return Segment('INFERRED Adaptase stub (TruSeq Read 2 site)', ADAPTASE_STUB, inferred=True)


def library():
    i5 = _unique_start(P5_INDEX_1, P5_INDEX_1_CODE)
    i7 = _unique_start(P7_INDEX_1, revcomp(P7_INDEX_1_CODE))
    overlap = p5_footprint_length()
    footprint = revcomp(P7_INDEX_1[i7 + len(P7_INDEX_1_CODE):])
    if not ADAPTASE_STUB.endswith(footprint):
        raise ValueError('Printed P7 primer must anneal to the inferred Adaptase stub')
    return Construct([
        Segment('P5 primer upstream region', P5_INDEX_1[:i5]),
        Segment('source i5 code', P5_INDEX_1_CODE, feature=I5_FEATURE),
        Segment('P5 primer downstream region', P5_INDEX_1[i5 + len(P5_INDEX_1_CODE):]),
        Segment('remaining RP-H handle', RP_HANDLE[overlap:]),
        *random_parts()[1:], role('copied genomic or lambda DNA insert'),
        role('Adaptase low-complexity tail; about 8 nt, length varies'),
        Segment('INFERRED Adaptase stub 5′ bases', ADAPTASE_STUB[:len(ADAPTASE_STUB) - len(footprint)],
                inferred=True),
        Segment('P7 primer annealing footprint', footprint),
        Segment('source i7 code', P7_INDEX_1_CODE, feature=I7_FEATURE),
        Segment('P7 primer upstream region reverse complement', revcomp(P7_INDEX_1[:i7])),
    ], name='snmC-seq2 representative source-primer endpoint'), ()


FINAL_LIBRARY, SEQ_PRIMERS = library()
FINAL_CAPTION = ('Representative indexed library carried into the sequencing pool. '
                 'The printed PCR oligos establish the outer arms. The native Adaptase junction remains open.')
SEQUENCING_INTRO = 'Published NovaSeq sequencing and the snmC-seq2 mapping summary establish forward and reverse reads. Template and index cycle counts remain open.'
SEQUENCING_ENDING = SEQUENCING_INTRO
SHOW_READ_CONTENT = False
READ_SPECS = (
    sp.read_spec('Read 1', None, 'Forward read included in reported mapping statistics', 'include'),
    sp.read_spec('Read 2', None, 'Starts on the Adaptase-derived tail before mapping the insert', 'include'),
    sp.read_spec('Index 1 (i7)', None, 'Index acquisition and cycles unassigned', 'undetermined'),
    sp.read_spec('Index 2 (i5)', None, 'Index acquisition and cycles unassigned', 'undetermined'),
)
SOURCE_OLIGO_EXCEPTIONS = {'random_primer': 'Original published SupplementaryMethods prints /5SpC3/ followed by the exact handle/barcode and nine H1 mix specifications (first H1:33340033); main Results explicitly defines RP-H as A/C/T. The source guard does not expand this custom synthesis notation to H9.'}


def oligos():
    yield oligo('P5L_AD002_H', random_parts(), mods='/5SpC3/ before the printed sequence')
    yield oligo('Table2 P5 primer1', [Segment('P5 primer', P5_INDEX_1)])
    yield oligo('Table2 P7 primer1', [Segment('P7 primer', P7_INDEX_1)])


def converted_state():
    sc = Scene()
    for identity in ('nuclear genomic DNA', 'unmethylated lambda DNA spike-in'):
        for strand in (1, 2):
            sc.strand(identity + str(strand), [role(identity + ' converted strand' + str(strand) + ': physical U at converted C; protected methyl-C retained')], label=identity + '; independent original DNA strand')
    return sc


def primed_state(*, adapted=False, denatured=False):
    sc = Scene()
    for identity in ('genomic DNA-derived copy', 'lambda DNA-derived copy'):
        parts = [*random_parts(), role(identity + '; copying converted U installs A')]
        if adapted:
            parts.extend((role('Adaptase low-complexity tail; about 8 nt, length varies'),
                          adaptase_stub()))
        label = identity + ('; single-strand Adaptase precursor' if adapted or denatured else '; original/copy duplex occupancy unassigned before denaturation')
        sc.strand(identity, parts, label=label, mod5='SpC3')
        sc.strand(identity + ' original', [role('original converted template beside ' + identity + '; physical U remains; later fate unassigned')], label='independent original DNA template population')
    return sc


def post_pcr_state():
 sc=Scene.duplex(list(FINAL_LIBRARY),label='expected amplified library population',unpaired=tuple(p.name+"'" for p in FINAL_LIBRARY if p.is_role_token()))
 sc.strand('residual0',[role('possible co-carried original genomic DNA; U/C chemistry/integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual1',[role('possible co-carried original lambda DNA; U chemistry/integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual2',[role('possible co-carried5′C3 RP-H/Adaptase genomic-copy templates; integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual3',[role('possible co-carried5′C3 RP-H/Adaptase lambda-copy templates; integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 return sc

POST_PCR_STATE=post_pcr_state()

def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    nucleus = g.input('nucleus', 'single nucleus sorted to384-well plate', MaterialKind.BIOLOGICAL, primary=True)
    lambda_dna = g.input('lambda', 'unmethylated lambda DNA in digestion buffer', MaterialKind.MOLECULAR)
    proteinase = g.input('proteinase', 'ProteinaseK/M-digestion buffer', MaterialKind.CATALYST)
    released = g.product('released', 'released nuclear DNA beside lambda spike-in', MaterialKind.MOLECULAR)
    g.react('release_dna', 'Digest sorted nucleus in source digestion buffer', StepKind.DEPROTEINIZATION,
            ((nucleus, InputRole.TEMPLATE), (lambda_dna, InputRole.SPIKE_IN), (proteinase, InputRole.CATALYST)), (released,))
    bs = g.input('bisulfite', '15µl CT conversion reagent;98°C8min,64°C3.5h', MaterialKind.CONDITION)
    converted = g.product('converted', 'bisulfite-converted original DNA', MaterialKind.MOLECULAR, state=converted_state())
    g.react('convert', 'Bisulfite-convert original genomic and lambda DNA', StepKind.CHEMICAL_CONVERSION,
            ((released, InputRole.TEMPLATE), (bs, InputRole.CONDITION)), (converted,))
    primer_state = Scene(); primer_state.strand('primer', random_parts(), label='representative RP-H AD002', mod5='SpC3')
    primer = g.input('random_primer', 'source P5L_AD002_H representative', MaterialKind.OLIGO, state=primer_state)
    binding = g.input('binding', '80µl M-binding buffer; Zymo384-well binding plate', MaterialKind.SELECTION)
    cleaned = g.product('cleaned', 'desulfonated/washed DNA eluted in7µl primer solution', MaterialKind.MOLECULAR, state=converted.state)
    eluted_primer = g.product('eluted_random_primer', 'RP-H from the elution solution in the same well',
                              MaterialKind.OLIGO,state=primer.state)
    bs_waste = g.product('bs_waste', 'binding/desulfonation/wash non-retained fractions', MaterialKind.WASTE)
    g.react('recover_bs', 'Bind, wash, desulfonate15min, wash twice and elute converted DNA', StepKind.CLEANUP,
            ((converted, InputRole.TEMPLATE), (binding, InputRole.SELECTION), (primer, InputRole.STRUCTURAL)),
            (cleaned, bs_waste, eluted_primer))
    g.discard(bs_waste, 'Source plate-cleanup non-retained fractions; species composition unassigned.')
    heat = g.input('denature', '95°C3min then ice2min', MaterialKind.CONDITION)
    annealed = g.product('annealed', 'denatured converted DNA with RP-H', MaterialKind.MOLECULAR, state=cleaned.state)
    annealing_primer = g.product('annealing_random_primer', 'Same RP-H after the denaturation hold',
                                 MaterialKind.OLIGO,state=primer.state)
    g.react('denature_dna', 'Denature converted DNA with indexed RP-H', StepKind.THERMAL_TREATMENT,
            ((cleaned, InputRole.TEMPLATE), (eluted_primer, InputRole.STRUCTURAL), (heat, InputRole.CONDITION)),
            (annealed, annealing_primer))
    polymerase = g.input('strand_polymerase', 'Klenow exo-minus random-priming mix', MaterialKind.CATALYST)
    primed = g.product('primed', 'RP-H-initiated DNA copies', MaterialKind.MOLECULAR, state=primed_state())
    g.react('random_prime', 'Random extension:4°C5min,25°C5min,37°C60min', StepKind.EXTENSION,
            ((annealed, InputRole.TEMPLATE), (annealing_primer, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (primed,))
    exo = g.input('exo', 'ExonucleaseI', MaterialKind.CATALYST)
    rsap = g.input('rsap', 'rSAP', MaterialKind.CATALYST)
    treated = g.product('treated', 'treated expected RP-H copies', MaterialKind.MOLECULAR, state=primed.state)
    chemistry_products = g.product('chemistry_products', 'ExoI hydrolysis/rSAP reaction products; recovery unassigned', MaterialKind.MOLECULAR)
    g.react('exo_rsap', 'ExoI+rSAP treatment:37°C30min', StepKind.DIGESTION,
            ((primed, InputRole.TEMPLATE), (exo, InputRole.CATALYST), (rsap, InputRole.CATALYST)), (treated, chemistry_products))
    others = g.input('other_seven', 'seven independently inline-barcoded reactions from the two384-well plates', MaterialKind.MOLECULAR)
    pooled = g.product('pooled', 'eight reaction pool; selected AD002 lineage shown', MaterialKind.MOLECULAR, state=treated.state)
    g.react('pool_eight', 'Pool eight quadrants with distinct RP-H inline barcodes', StepKind.POOL,
            ((treated, InputRole.TEMPLATE), (chemistry_products, InputRole.TEMPLATE),
             (others, InputRole.TEMPLATE)), (pooled,))
    recovery_source = "Luo et al. (2018), Supplementary Methods, Steps 6–10"
    spri = g.input('spri', '0.8× SPRI beads', MaterialKind.SELECTION)
    bound = g.product('priming_bound', 'Pooled DNA retained on SPRI beads',
                      MaterialKind.MOLECULAR, state=pooled.state)
    waste = g.product('priming_waste', 'Removed binding supernatant', MaterialKind.WASTE)
    g.react('purify_primed', 'Bind pooled DNA to SPRI beads and remove the supernatant',
            StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
            (bound, waste), source=recovery_source)
    g.discard(waste, 'Removed on the magnet. Molecular composition remains open.')
    ethanol = g.input('priming_ethanol', 'Fresh 80% ethanol', MaterialKind.CONDITION)
    washed = g.product('priming_washed', 'Washed bead-bound priming products',
                       MaterialKind.MOLECULAR, state=pooled.state)
    washes = g.product('priming_wash_waste', 'Three removed ethanol washes', MaterialKind.WASTE)
    g.react('wash_priming_beads', 'Wash the bead-bound DNA three times with ethanol',
            StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
            (washed, washes), source=recovery_source)
    g.discard(washes, 'Removed before EB elution.')
    eb = g.input('priming_eb', '10 µL EB buffer', MaterialKind.CONDITION)
    purified = g.product('purified', 'SPRI eluate transferred to a clean 96-well plate',
                         MaterialKind.MOLECULAR, state=pooled.state)
    beads_left = g.product('priming_spent_beads', 'Excluded SPRI beads', MaterialKind.WASTE)
    g.react('transfer_priming_eluate', 'Elute DNA and transfer the supernatant to a clean plate',
            StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (eb, InputRole.CONDITION)),
            (purified, beads_left), source=recovery_source)
    g.discard(beads_left, 'Magnet-retained beads excluded from eluate transfer.')
    g.declare_reviewed_scope(('priming_ethanol', 'wash_priming_beads', 'priming_eb',
                              'transfer_priming_eluate'), recovery_source)
    adapt_heat = g.input('adapt_heat', '95°C3min then ice2min', MaterialKind.CONDITION)
    denatured = g.product('denatured', 'denatured RP-H copies for Adaptase', MaterialKind.MOLECULAR, state=primed_state(denatured=True))
    g.react('denature_copies', 'Denature recovered copies before Adaptase', StepKind.THERMAL_TREATMENT,
            ((purified, InputRole.TEMPLATE), (adapt_heat, InputRole.CONDITION)), (denatured,))
    stub_state = Scene()
    stub_state.strand('stub', [adaptase_stub()], label='INFERRED Adaptase adapter stub; Swift does not print it')
    adapter = g.input('adaptase_end', 'Adaptase adapter stub (inferred TruSeq Read 2 site)', MaterialKind.ADAPTER,
                      state=stub_state, inferred=True)
    adaptase = g.input('adaptase', 'Swift Adaptase module', MaterialKind.CATALYST)
    adapted = g.product('adapted', 'single-strand Adaptase-completed copies', MaterialKind.MOLECULAR, state=primed_state(adapted=True))
    g.react('adaptase_complete', 'Adaptase37°C30min then95°C2min', StepKind.ADAPTER_ATTACHMENT,
            ((denatured, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (adaptase, InputRole.CATALYST)), (adapted,))
    primer_source = "Luo et al. snmC-seq2 Library preparation, PMC6147798 Methods and Supplementary Table 2"
    mix = g.input('index_primer_mix', 'One custom P5/P7 indexing primer mix',
                  MaterialKind.MOLECULAR, source=primer_source)
    def primer_parts(name, sequence, physical_index, index_feature):
        start = _unique_start(sequence, physical_index)
        end = start + len(physical_index)
        return Construct([Segment(name + ' upstream region', sequence[:start]),
                          Segment(name + ' index', physical_index, 'cbc', feature=index_feature),
                          Segment(name + ' downstream region', sequence[end:])], name=name)

    p5 = g.product('p5', 'Printed Table 2 P5 primer 1', MaterialKind.OLIGO,
                   state=primer_parts('P5', P5_INDEX_1, P5_INDEX_1_CODE, I5_FEATURE))
    p7 = g.product('p7', 'Printed Table 2 P7 primer 1', MaterialKind.OLIGO,
                   state=primer_parts('P7', P7_INDEX_1, revcomp(P7_INDEX_1_CODE), I7_FEATURE))
    g.react('index_mix_components', 'Identify the two indexed primers in the same custom mix',
            StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=primer_source)
    g.declare_reviewed_scope((mix.id, 'index_mix_components'), primer_source)
    kapa = g.input('kapa', '2× KAPA HiFi HotStart ReadyMix KK2602', MaterialKind.CATALYST,
                   source=primer_source)
    paired_region = copied_p5_reference()
    first_copied = g.product('first_copied', 'representative copied RP-H region within the indexing PCR',
                             MaterialKind.MOLECULAR, state=paired_region, inferred=True)
    g.react('first_copy', 'INFERRED — P7-mediated first copy exposes a complementary RP-H region',
            StepKind.EXTENSION, ((adapted, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                                 (p7, InputRole.STRUCTURAL), (kapa, InputRole.CATALYST)), (first_copied,),
            reason='Local view within the same PCR mix, conditional on successful extension through RP-H. '
                   'The printed P7 primer anneals to the inferred TruSeq Read 2 stub.')
    amplified = g.product('amplified', '15-cycle indexed pool; representative lineage endpoint', MaterialKind.LIBRARY, state=POST_PCR_STATE)
    g.react('index_pcr', 'Continue amplification with printed dual-index pair within the 15-cycle PCR', StepKind.PCR,
            ((first_copied, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL),
             (kapa, InputRole.CATALYST)), (amplified,),
            geometry=PCRGeometry.exact(
                paired_region, PCRPrimer('printed Table2 P5 primer1', P5_INDEX_1, p5_footprint_length()),
                PCRPrimer('printed Table2 P7 primer1', P7_INDEX_1,
                          len(P7_INDEX_1) - _unique_start(P7_INDEX_1, revcomp(P7_INDEX_1_CODE))
                          - len(P7_INDEX_1_CODE)),
                statement='The exact P5 suffix pairs with a copied RP-H segment after first extension. '
                          'The printed P7 primer 3′ end pairs with the INFERRED TruSeq Read 2 Adaptase stub.'))
    paired_amp = g.input('paired_amp', 'Indexed library in the corresponding PCR plate well',
                         MaterialKind.MOLECULAR)
    clean1 = g.product('clean1', 'First 0.8× SPRI recovered pool', MaterialKind.LIBRARY,
                       state=POST_PCR_STATE)
    waste1 = g.product('waste1', 'First library-cleanup non-retained fraction', MaterialKind.WASTE)
    cleanup_source = 'Luo et al. 2018, published snmC-seq2 Supplementary Methods steps 17–22'
    magnet_workup = g.input('magnet_workup', 'Magnetic separation, washes and elution',
                            MaterialKind.CONDITION, source=cleanup_source)
    round1 = g.product('first_plate_pool', 'Corresponding indexed PCR well contents combined with SPRI beads',
                       MaterialKind.LIBRARY, state=POST_PCR_STATE)
    g.react('pool_first_plate_pairs', 'Combine corresponding PCR wells from four plates into two',
            StepKind.POOL, ((amplified, InputRole.TEMPLATE), (paired_amp, InputRole.TEMPLATE),
                           (spri, InputRole.SELECTION)), (round1,),
            changes_molecule=False, source=cleanup_source)
    g.react('cleanup1', 'Recover the first combined plate eluates',
            StepKind.CLEANUP, ((round1, InputRole.TEMPLATE), (magnet_workup, InputRole.CONDITION)),
            (clean1, waste1), source=cleanup_source)
    g.discard(waste1, 'Physical cleanup fraction.')
    other_pair = tuple(g.input(
        'other_pair_' + plate, 'Indexed product from the corresponding well of original PCR plate ' + plate,
        MaterialKind.MOLECULAR, source=cleanup_source) for plate in ('3', '4'))
    peer_well = g.product('other_first_plate_pool', 'Corresponding PCR well contents from the other plate pair',
                          MaterialKind.LIBRARY)
    g.react('pool_other_first_plate_pair', 'Combine the other pair of corresponding PCR wells with SPRI beads',
            StepKind.POOL, tuple((material, InputRole.TEMPLATE) for material in other_pair) +
            ((spri, InputRole.SELECTION),), (peer_well,), changes_molecule=False, source=cleanup_source)
    paired_eluate = g.product('paired_eluate', 'First cleanup eluate from the corresponding well of the other plate',
                              MaterialKind.MOLECULAR)
    peer_excluded = g.product('other_first_plate_waste', 'Excluded first workup fractions from the other pair',
                              MaterialKind.WASTE)
    g.react('cleanup_other_first_pair', 'Recover the first cleanup eluate of the other pair',
            StepKind.CLEANUP, ((peer_well, InputRole.TEMPLATE), (magnet_workup, InputRole.CONDITION)),
            (paired_eluate, peer_excluded), changes_molecule=False, source=cleanup_source)
    g.discard(peer_excluded, 'Physical cleanup fraction.')
    g.declare_reviewed_scope(('other_pair_3', 'other_pair_4', 'pool_other_first_plate_pair',
                              'cleanup_other_first_pair'), cleanup_source)
    clean2 = g.product('clean2', 'Second 0.8× SPRI recovered pool', MaterialKind.LIBRARY,
                       state=POST_PCR_STATE)
    waste2 = g.product('waste2', 'Second library-cleanup non-retained fraction', MaterialKind.WASTE)
    round2 = g.product('second_plate_pool', 'Corresponding first-cleanup eluates combined with fresh SPRI beads',
                       MaterialKind.LIBRARY, state=POST_PCR_STATE)
    g.react('pool_second_plate_pairs', 'Combine corresponding eluates from two plates into one',
            StepKind.POOL, ((clean1, InputRole.TEMPLATE), (paired_eluate, InputRole.TEMPLATE),
                           (spri, InputRole.SELECTION)), (round2,),
            changes_molecule=False, source=cleanup_source)
    g.react('cleanup2', 'Recover the second combined plate eluates',
            StepKind.CLEANUP, ((round2, InputRole.TEMPLATE), (magnet_workup, InputRole.CONDITION)),
            (clean2, waste2), source=cleanup_source)
    g.declare_reviewed_scope((magnet_workup.id, 'pool_first_plate_pairs', 'pool_second_plate_pairs',
                              round1.id, round2.id), cleanup_source)
    g.discard(waste2, 'Physical cleanup fraction.')
    column_source = 'Luo et al. 2018, published snmC-seq2 Supplementary Methods steps 22–26'
    peer_wells_state = Scene()
    peer_wells_state.strand('peer column wells', (
        role('Seven other second-SPRI eluates from the same column; index members unassigned'),
    ), label='Separately recovered peer well contributions')
    other_wells = g.input('other_column_wells', 'Recovered eluates from the seven other wells in the column',
                          MaterialKind.LIBRARY, state=peer_wells_state, source=column_source)
    column = g.product('column_pool', 'Column eluates pooled in one of 12 tubes',
                       MaterialKind.LIBRARY, state=(*clean2.state.rows(), *other_wells.state.rows()))
    g.react('pool_column', 'Combine the eight recovered eluates from one plate column', StepKind.POOL,
            ((clean2, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)), (column,),
            changes_molecule=False, source=column_source)
    clean3 = g.product('clean3', 'Third 0.8× SPRI recovered column pool',
                       MaterialKind.LIBRARY, state=column.state)
    waste3 = g.product('waste3', 'third library-cleanup non-retained fraction', MaterialKind.WASTE)
    g.react('cleanup3', 'Third final 0.8× SPRI cleanup', StepKind.CLEANUP,
            ((column, InputRole.TEMPLATE), (spri, InputRole.SELECTION)), (clean3, waste3))
    g.discard(waste3, 'Physical cleanup fraction.')
    measurement_source = 'Luo et al. 2018, Supplementary Protocol step 26 and Methods, PMC6147798 line 153'
    measured = g.product('measured_pool', 'Column pool retained for sequencing',
                         MaterialKind.LIBRARY, state=clean3.state)
    qc = g.product('qubit_qc', 'Aliquot of the third SPRI-cleaned column pool',
                   MaterialKind.QC)
    g.react('quantify', 'Reserve a sample of the recovered column pool for measurement',
            StepKind.SPLIT, ((clean3, InputRole.TEMPLATE),), (measured, qc),
            changes_molecule=False, source=measurement_source)
    qubit = g.input('qubit_reagent', 'Qubit dsDNA BR assay reagent', MaterialKind.CONDITION,
                    source=measurement_source)
    result = g.product('qubit_result', 'Assayed aliquot from the column pool', MaterialKind.QC)
    estimate = g.product('column_pool_concentration', 'Measured dsDNA concentration of the column pool',
                         MaterialKind.CONDITION)
    g.react('measure_column_pool', 'Measure concentration by Qubit dsDNA BR',
            StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
            (result, estimate), changes_molecule=False, source=measurement_source)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Assayed material remains outside the sequencing pool.'))
    g.declare_reviewed_scope(('quantify', qubit.id, 'measure_column_pool', result.id),
                             measurement_source)
    peer_columns_state = Scene()
    peer_columns_state.strand('peer column pools', (
        role('Other independently recovered and measured column pools; index members unassigned'),
    ), label='Peer library stocks from the 12-tube set')
    other_columns = g.input('other_columns', 'Other measured column pools from the 12-tube set',
                            MaterialKind.LIBRARY, state=peer_columns_state, source=column_source)
    library_out = g.product('library', FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=(*measured.state, *other_columns.state.rows()))
    g.react('pool_for_sequencing', 'Normalize concentrations and pool the libraries for sequencing',
            StepKind.POOL, ((measured, InputRole.TEMPLATE), (other_columns, InputRole.TEMPLATE),
                            (estimate, InputRole.CONDITION)), (library_out,),
            changes_molecule=False, source=measurement_source)
    g.sequence(library_out, SequencingPlan(
        library=FINAL_LIBRARY, acquired_roles=('Read 1', 'Read 2'),
        limitation='Luo et al. report NovaSeq acquisition and compute snmC-seq2 mapping '
                   'from forward and reverse reads. Native mouse cortical sample GSM3070753 links an indexed '
                   'processed specimen to this study. Template cycles, index acquisition and '
                   'exact Swift stub bases (inferred TruSeq Read 2 site) remain unprinted.',
    ))
    g.declare_reviewed_scope((
        'nucleus','lambda','proteinase','release_dna','released','bisulfite','convert','converted',
        'binding','recover_bs','cleaned','random_primer','denature','denature_dna','annealed',
        'strand_polymerase','random_prime','primed','exo','rsap','exo_rsap','treated','other_seven',
        'pool_eight','pooled','spri','purify_primed','purified','adapt_heat','denature_copies','denatured',
        'adaptase_end','adaptase','adaptase_complete','adapted','p5','p7','kapa','first_copy','index_pcr','amplified',
        'paired_amp','cleanup1','clean1','paired_eluate','cleanup2','clean2','other_column_wells','pool_column','cleanup3',
        'other_columns','pool_for_sequencing','library'), SOURCE)
    return g.require_publishable()
