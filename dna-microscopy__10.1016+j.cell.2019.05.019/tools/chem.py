"""Protocol-owned, source-qualified incomplete preparation graph."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from assembly_geometry import OverlapExtension
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRPrimer
from protocol_model import role
from seqprimers import TRUSEQ, locate
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as K, MolecularRelation, ProtocolGraph,
    SequencingPlan, SourceCoverage, SourceItem, StepKind as S, Terminal,
)


def unknown(label):
    scene = Scene()
    scene.strand('preparation', [Segment('Unresolved region', '[' + label + ']', placeholder=True)])
    return scene


def op(graph, key, material, label, kind, reagent):
    enzymatic = kind in {S.DIGESTION, S.DEPROTEINIZATION}
    stock = graph.input(key + '_stock', reagent, K.CATALYST if enzymatic else K.CONDITION)
    retained = graph.product(key + '_product', label, K.MOLECULAR, state=material.state,
                             chemical_state=material.chemical_state)
    graph.react(key, label, kind, ((material, R.TEMPLATE), (stock, R.CATALYST if enzymatic else R.CONDITION)),
                (retained,), changes_molecule=enzymatic)
    return retained


def cleanup(graph, key, material, label):
    condition = graph.input(key + '_condition', label, K.CONDITION)
    retained = graph.product(key + '_kept', 'Recovered preparation', K.MOLECULAR,
                             state=material.state, chemical_state=material.chemical_state)
    waste = graph.product(key + '_waste', 'Separated workup fractions', K.WASTE)
    graph.react(key, label, S.CLEANUP, ((material, R.TEMPLATE), (condition, R.CONDITION)),
                (retained, waste))
    graph.discard(waste, 'Discarded during physical workup.')
    return retained


def split(graph, key, material, labels):
    outputs = [graph.product(f'{key}_{i}', label, K.MOLECULAR, state=material.state,
                             chemical_state=material.chemical_state)
               for i, label in enumerate(labels)]
    graph.react(key, key.replace('_', ' ').capitalize(), S.SPLIT, ((material, R.TEMPLATE),), outputs)
    return outputs


def pcr_inputs(graph, key, primers, polymerase):
    stocks = [graph.input(f'{key}_p{i}', name, K.OLIGO, state=state)
              for i, (name, state) in enumerate(primers)]
    enzyme = graph.input(key + '_enzyme', polymerase, K.CATALYST)
    return (*((primer, R.STRUCTURAL) for primer in stocks), (enzyme, R.CATALYST))


def pcr(graph, key, material, label, primers, product_state, program, geometry=None):
    inputs = pcr_inputs(graph, key, primers, 'Platinum Taq HiFi DNA polymerase')
    amplification_source = "Published DNA microscopy STAR Methods, Library preparation, p. e3"
    conditions = graph.input(key + "_conditions", program,
                             K.CONDITION, source=amplification_source)
    graph.declare_reviewed_scope((conditions.id,), amplification_source)
    product = graph.product(key + '_product', 'Amplified DNA with PCR mixture', K.MOLECULAR,
                            state=product_state)
    geometry = geometry or PCRGeometry.unavailable(
        material.state,
        reason='The figure omits portions of the transcript and stagger regions, so full '
               'operational primer placement and product lengths are unresolved.',
    )
    graph.react(key, label, S.PCR,
                ((material, R.TEMPLATE), *inputs, (conditions, R.CONDITION)),
                (product,), geometry=geometry, source=amplification_source)
    return product


def oligo_scene(name, seq, mod3=''):
    scene = Scene()
    scene.strand(name, [Segment(name, seq)], mod3=mod3)
    return scene


def finish(g, recovered):
    library = g.product('library', 'Recovered indexed concatemer library', K.LIBRARY,
                        state=recovered.state)
    g.react('library_identity', 'Identify the recovered material for sequencing', S.GENERIC,
            ((recovered, R.TEMPLATE),), (library,), changes_molecule=False)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_lengths={'Read 1': R1_CYCLES, 'Index 1 (i7)': INDEX_CYCLES, 'Read 2': R2_CYCLES},
        read_uses={'Read 1': 'extract', 'Index 1 (i7)': 'demultiplex',
                   'Read 2': 'extract_then_include'},
        limitation='Figure S1D establishes the region order. STAR Methods identifies SBS3/SBS12 '
                   'and the 8-nt sample barcode. Table S1 gives run lengths and sample IDs. '
                   'Omitted transcript and stagger sections prevent exact cycle coordinates; '
                   'the complete rev-ill-X body and sample-specific index bases remain unresolved. '
                   'Published parsing filters on the mean quality of both mates before checking '
                   'the primer and stagger intervals.'))
    return cover_source(g)


SOURCE='Weinstein et al., Cell (2019), version of record, Fig. 1, STAR Methods pp. e2–e4 and Fig. S1D. Selected fourplex RNA-transcript assay; Tables S1/S2 supply RT and amplification oligos; final index-primer geometry remains open.'

# Published Table S2. Lowercase records the authors' read-parsing tolerance.
OE1A_OVERLAP = 'tattcccatggcgcgcca'
OE4B_OVERLAP = 'ggcgcgccatgggaataa'
SBS3LC = 'CCCACTTCTCTCGACGCTCTTCCGATCT'


def overlap_primer(name, overlap, binding_tail):
    scene = Scene()
    scene.strand(name, [
        Segment('Overlap', overlap),
        Segment('Random event tag (first half)', 'N' * 5, placeholder=True,
                feature=feature(f'{name.lower()}_uei_1', 'umi', 'random')),
        Segment('Fixed spacer', 'AT'),
        Segment('Random event tag (second half)', 'N' * 5, placeholder=True,
                feature=feature(f'{name.lower()}_uei_2', 'umi', 'random')),
        Segment('Priming tail', binding_tail),
    ], mod5='/5Acryd/')
    return scene


def amplification_primers():
    return (
        ('OE1a', overlap_primer('OE1a', OE1A_OVERLAP, OE1A_TAIL)),
        ('OE4b', overlap_primer('OE4b', OE4B_OVERLAP, OE4B_TAIL)),
        ('psbs12s', oligo_scene('psbs12s', TRUSEQ_READ2[9:])),
        ('s8B', oligo_scene('s8B', 'ATGAGTGGCTTCAAATTCACGC')),
        ('s4B17-GAPDH-LF3', oligo_scene('s4B17-GAPDH-LF3', 'TGGTCTCAACATATCGCATGACATCAAGAAGGTGGTGAAGCAGGC')),
        ('s4B17-RFP-LF2B', oligo_scene('s4B17-RFP-LF2B', 'TGGTCTCAACATATCGCTCAGTTCATGTACGGCTCCAAGGCCTAC')),
        ('s4B17-GFP-LF1B', oligo_scene('s4B17-GFP-LF1B', 'TGGTCTCAACATATCGCACCATCTTCTTCAAGGACGACGGCAACT')),
        ('s8B17-actb-LF1', oligo_scene('s8B17-actb-LF1', 'TGGCTTCAAATTCACGCAAACTGGAACGGTGAAGGTGACAGCAG')),
    )


def recovery_primers():
    return (
        ('SBS3LC', oligo_scene('SBS3LC', SBS3LC)),
        ('rev-ill-214', oligo_scene('rev-ill-214', P7 + 'AGGATCTA' + TRUSEQ_READ2)),
        ('10T-OE-P', oligo_scene('10T-OE-P', 'T' * 10 + OE4B_OVERLAP.upper(), mod3='/3Phos/')),
        ('10T-OEc-P', oligo_scene('10T-OEc-P', 'T' * 10 + OE1A_OVERLAP.upper(), mod3='/3Phos/')),
    )


@dataclass(frozen=True)
class UMIComposition:
 four_way_positions:int=20
 two_way_positions:int=9
 @property
 def length(self):return self.four_way_positions+self.two_way_positions
 @property
 def capacity(self):return 4**self.four_way_positions*2**self.two_way_positions
# The published main text reports the composition, and Table S1 specifies the mask.
UMI_COMPOSITION=UMIComposition()

PAGE_FILE = 'dna_microscopy.html'
UMI_MASK = 'NNNNNNNWWSNNNWWWNNNSWWNNNNNNN'
OE1A_TAIL = 'ttgaggtgtcctaaacttacgc'
OE4B_TAIL = 'tggagtggtctcaacatatcgc'
R1_CYCLES = 103
R2_CYCLES = 151
INDEX_CYCLES = 8

# Table S1, sample 1, in printed order. Case is part of the read-parsing specification.
SAMPLE1_RT = (
    ('ACTB beacon 1', 'ggtgtcctaaacttacgc', 'TCAGATCGGAAGAGCGTCGAGAGAAGTGGGGTGGCTTTN'),
    ('ACTB beacon 2', 'ggtgtcctaaacttacgc', 'TCAGAGATCGGAAGAGCGTCGAGAGAAGTGGGGTGGCTTTN'),
    ('ACTB beacon 3', 'ggtgtcctaaacttacgc', 'TCAGTCAGATCGGAAGAGCGTCGAGAGAAGTGGGGTGGCTTTN'),
    ('GAPDH target', 'TGTGCTCTTCCGATCTT', 'TCTTACTCCTTGGAGGCCATGT'),
    ('GFP target', 'TGTGCTCTTCCGATCTGA', 'ATCTTGAAGTTCACCTTGATGC'),
    ('RFP target', 'TGTGCTCTTCCGATCTACT', 'CCATGGTCTTCTTCTGCATT'),
)
BEACON_UMI = feature('dna_microscopy_beacon', 'umi', 'random')
TARGET_UMI = feature('dna_microscopy_target', 'umi', 'random')
SAMPLE_INDEX = feature('dna_microscopy_sample', 'sample_index', 'fixed')


def rt_parts(prefix, suffix, identifier):
    return [
        Segment('RT handle and stagger', prefix),
        Segment('Transcript UMI', UMI_MASK, placeholder=True, feature=identifier),
        Segment('3′ RT region', suffix),
    ]


def sample1_pool():
    scene = Scene()
    for name, prefix, suffix in SAMPLE1_RT:
        identifier = BEACON_UMI if 'beacon' in name else TARGET_UMI
        scene.strand(name, rt_parts(prefix, suffix, identifier))
    return scene


def transcript_region():
    # The source diagram crops the transcript upstream of the RT site.
    _, prefix, suffix = SAMPLE1_RT[3]
    footprint = suffix[-20:]
    return [
        Segment('Upstream GAPDH RNA', '[GAPDH RNA]', placeholder=True),
        Segment('GAPDH RT footprint', revcomp(footprint).replace('T', 'U')),
    ]


def rt_scene(stage):
    scene = Scene()
    rna = transcript_region()
    scene.strand('rna', rna, label='GAPDH RNA in fixed cells')
    if stage == 'rna':
        return scene
    _, prefix, suffix = SAMPLE1_RT[3]
    primer = rt_parts(prefix, suffix, TARGET_UMI)
    # The table's two bases immediately after the UMI precede the Figure S1D footprint.
    primer[-1:] = [Segment('3′ stagger', suffix[:-20]), Segment('RT footprint', suffix[-20:])]
    if stage == 'cdna':
        primer.append(Segment('Copied GAPDH region', '[GAPDH cDNA]', placeholder=True))
        unpaired = ('Copied GAPDH region',)
    else:
        unpaired = ()
    scene.anneal('target', primer, to='rna', pair=('RT footprint', rna[-1].name),
                 unpaired=unpaired, label='GAPDH RT ultramer' if stage == 'bound' else 'GAPDH first-strand cDNA')
    if stage == 'bound':
        scene.arrow('target', 'Reverse transcription')
    return scene


def monomers():
    scene = Scene()
    for name, flank, tail, identifier in (
        ('Beacon copy', OE1A_OVERLAP, OE1A_TAIL, BEACON_UMI),
        ('Target copy', OE4B_OVERLAP, OE4B_TAIL, TARGET_UMI),
    ):
        primer_name = 'OE1a' if name == 'Beacon copy' else 'OE4b'
        oligo = overlap_primer(primer_name, flank, tail).strands[primer_name]
        scene.strand(name, [*oligo.segs,
                          Segment('Transcript-side regions', '[transcript-side regions]', placeholder=True),
                          Segment('Transcript UMI', UMI_MASK, placeholder=True, feature=identifier)],
                     rev=name == 'Beacon copy', mod5=oligo.mod5)
    return scene


def extension_copy(side, primer_name, flank, tail):
    primer = overlap_primer(primer_name, flank, tail).strands[primer_name]
    copied = complement_segments(primer.segs)
    return [
        Segment(f'{side} copied primer tail', copied[0].top),
        replace(copied[1], name=f'{side} UEI block 2', tag='umi'),
        Segment(f'{side} spacer', copied[2].top),
        replace(copied[3], name=f'{side} UEI block 1', tag='umi'),
        Segment(f'{side} overlap flank', copied[4].top[:1]),
        Segment('3′ overlap', copied[4].top[1:]),
    ]


def overlap_copies():
    beacon = extension_copy('Beacon', 'OE1a', OE1A_OVERLAP, OE1A_TAIL)
    target = extension_copy('Target', 'OE4b', OE4B_OVERLAP, OE4B_TAIL)
    if revcomp(beacon[-1].top) != target[-1].top:
        raise ValueError('The copied OE ends do not share the expected pairing span')
    return beacon, target


def overlap_geometry():
    beacon, target = overlap_copies()
    left = Construct([
        Segment('Beacon template regions', '[beacon-side regions]', placeholder=True),
        Segment('Beacon UMI', 'N' * len(UMI_MASK), 'umi', placeholder=True, feature=BEACON_UMI),
        Segment('Beacon flank', '[flank]', placeholder=True),
        *beacon,
    ])
    right = Construct([
        *complement_segments(target, suffix=''),
        Segment('Target flank', '[flank]', placeholder=True),
        Segment('Target UMI', 'N' * len(UMI_MASK), 'umi', placeholder=True, feature=TARGET_UMI),
        Segment('Target template regions', '[target-side regions]', placeholder=True),
    ])
    return OverlapExtension('beacon_copy', 'target_copy', left, right, len(beacon[-1].top),
                            'Inferred local pair from Table S2 and Figure S1D; transcript flanks schematic.')


def overlap_precursor_scene(geometry, side):
    if side == 'beacon':
        segments = geometry.left
        overlap = '3′ overlap'
    else:
        segments = complement_segments(tuple(geometry.right))
        overlap = "3′ overlap'"
    scene = Scene()
    scene.strand(side, [replace(part, inferred=True) for part in segments],
                 label=f'{side.capitalize()} copy')
    scene.mark(side, overlap, 'Complementary 3′ end')
    return scene


def overlap_scene(*, annealed, geometry=None):
    geometry = geometry or overlap_geometry()
    beacon = [replace(part, inferred=True) for part in geometry.left]
    target = [replace(part, inferred=True) for part in complement_segments(tuple(geometry.right))]
    scene = Scene()
    scene.strand('beacon', beacon, label='Beacon copy')
    if annealed:
        scene.anneal('target', target, to='beacon', pair=("3′ overlap'", '3′ overlap'),
                     label='Target copy · template')
        scene.arrow('beacon', 'Polymerase copies target-side DNA', length=21)
    else:
        scene.strand('target', target, rev=True, label='Target copy')
        scene.mark('target', "3′ overlap'", 'Complementary 3′ end')
    scene.mark('beacon', '3′ overlap', f'{geometry.overlap_nt} bp at the extending 3′ end')
    return scene


def barcoding_geometry(recovered):
    template = Construct(recovered.strands["concatemer"].segs,
                         name="Recovered concatemer duplex")
    ordered = P5[:-4] + TRUSEQ_READ1
    anneal_nt = next(length for length in range(len(SBS3LC), 0, -1)
                     if SBS3LC.endswith(ordered[-length:]))
    return PCRGeometry.regional(
        template, PCRPrimer("for-ill-sbs3", ordered, anneal_nt),
        reverse_pool="rev-ill-X", reverse_region="SBS12 site",
        statement="The terminal for-ill-sbs3 interval pairs to the recovered "
                  "SBS3LC copy. STAR Methods identifies SBS12 beside the "
                  "rev-ill-X index, but Table S2 does not print that full order.")


def library_scene(stage, joined):
    sample_marker = Segment('Sample index', 'N' * INDEX_CYCLES,
                            placeholder=True, feature=SAMPLE_INDEX)
    layout = list(joined)
    if stage == 'indexed':
        layout = [Segment('P5 extension', P5[:-4], 'p5'), Segment('SBS3 site', TRUSEQ_READ1), *layout,
                  Segment('SBS12 site', revcomp(TRUSEQ_READ2)), sample_marker,
                  Segment('P7-side region', '[P7 side]', placeholder=True)]
    elif stage == 'recovered':
        layout = [Segment('SBS3LC end', SBS3LC), *layout,
                  Segment('SBS12 site', revcomp(TRUSEQ_READ2)),
                  Segment('Intermediate index remnant', revcomp('AGGATCTA')),
                  Segment('P7 end', revcomp(P7), 'p7')]
    scene = Scene()
    scene.strand('concatemer', layout, label='Beacon → target library strand')
    if stage != 'joined':
        bottom = complement_segments(layout)
        scene.anneal('complement', bottom, to='concatemer',
                     pair=("left: 3′ overlap'", 'left: 3′ overlap'),
                     unpaired=tuple(part.name for part in bottom if part.placeholder),
                     label='Complementary PCR strand')
    scene.mark('concatemer', 'left: 3′ overlap', 'Overlap-extension join')
    if stage == 'joined':
        scene.mark('concatemer', 'right: Target UEI block 1', 'Copied from target template', through='right: Target UMI')
    if stage == 'indexed':
        region_map = Construct(layout, 'Fourplex indexed concatemer region map')
        for role, expected_site, expected_strand, label in (
            ('R1', 'SBS3 site', 'bottom', 'R1 →'),
            ('R2', 'SBS12 site', 'top', '← R2'),
        ):
            landing = locate(region_map, TRUSEQ[role])
            if not landing or landing.covers != (expected_site,) or landing.free5 or landing.strand != expected_strand:
                raise ValueError(f'{role} does not match the published inward-facing sequencing site')
            scene.mark('concatemer', landing.covers[0], label)
        scene.mark('concatemer', 'Sample index', '8-nt sample index')
    return scene


def sequencing_sites(indexed):
    scene = deepcopy(indexed)
    for role, strand, anchor in (
        ('R1', 'complement', "SBS3 site'"),
        ('R2', 'concatemer', 'SBS12 site'),
    ):
        primer = TRUSEQ[role]
        scene.anneal(role, [Segment(primer.name, primer.seq)], to=strand,
                     pair=(primer.name, anchor), label=role + ' sequencing primer')
        scene.arrow(role, f'{role} extension')
    return scene


def protocol_graph():
    graph = ProtocolGraph('DNA microscopy — fourplex sample 1', authority=SOURCE,
                          representation='published_instance')
    cells = graph.input('cells', 'Cultured sample 1 cells with ACTB, GAPDH, GFP and RFP RNA',
                        K.BIOLOGICAL, state=rt_scene('rna'), primary=True)
    fixed = op(graph, 'fix_permeabilize', cells, 'Fix for 15 min at room temperature',
               S.CROSS_LINKING, '4% formaldehyde in PBS')
    permeabilized = op(graph, 'permeabilize', fixed, 'Permeabilize for 10 min, wash, acid-treat for 2–3 min',
                       S.PERMEABILIZATION, 'PBS, 0.25% Triton X-100 and 0.1 N HCl')
    washed = cleanup(graph, 'pre_rt_washes', permeabilized, 'Wash with PBS and rinse with water')
    primers = graph.input('rt_ultramers', 'Six sample 1 RT ultramers, 850 nM each',
                          K.OLIGO, state=sample1_pool())
    enzyme = graph.input('rt_reagents',
                         '10 U/µl SuperScript III, 400 µM dNTP, 1 U/µl Superase-In, 1× buffer and 4 µM DTT',
                         K.CATALYST)
    cdna = graph.product('rt_product', 'Tagged beacon and target cDNA in the RT mixture',
                         K.MOLECULAR, state=rt_scene('cdna'))
    graph.react('reverse_transcription', 'Incubate the complete RT mixture at 60°C for 3 min, then 42°C for 1 h',
                S.REVERSE_TRANSCRIPTION, ((washed, R.TEMPLATE), (primers, R.STRUCTURAL), (enzyme, R.CATALYST)),
                (cdna,))
    washed = cleanup(graph, 'post_rt_washes', cdna, 'Wash three times with PBS, hold at 4°C overnight and rinse')
    digested = op(graph, 'exoi', washed, 'Treat with 40 µl Exo I mix at 37°C for 40 min',
                  S.DIGESTION, '1.4 U/µl exonuclease I in 1× buffer')
    washed = cleanup(graph, 'post_exoi_wash', digested, 'Wash three times with PBS, then rinse with water')
    gel_source = 'Published DNA microscopy STAR Methods, In situ amplification (PMC6697087 lines 216–218)'
    gel_stock = graph.input('hydrogel_stock', 'Separate PEG-thiol fraction with BSA and glycerol',
                            K.MOLECULAR, source=gel_source)
    inputs = pcr_inputs(graph, 'in_situ_overlap', amplification_primers(), 'Platinum Taq DNA polymerase')
    dntps = graph.input('gel_dntp', 'dNTPs charged with the PEG acrylate fraction',
                        K.MOLECULAR, source=gel_source)
    gel_buffer = graph.input('gel_pcr_buffer', 'Platinum Taq reaction buffer and MgCl₂',
                             K.CONDITION, source=gel_source)
    acrylate = graph.input('gel_acrylate', 'PEG acrylate for the amplification fraction',
                            K.MOLECULAR, source=gel_source)
    amplification_mix = graph.product('gel_amplification_mix', 'PEG-acrylate fraction with amplification supplies',
                                       K.MOLECULAR)
    graph.react('prepare_gel_amplification_mix', 'Prepare the PEG-acrylate fraction separately',
                S.GENERIC, ((acrylate, R.TEMPLATE), *inputs,
                            (dntps, R.STRUCTURAL), (gel_buffer, R.CONDITION)),
                (amplification_mix,), changes_molecule=False, source=gel_source)
    graph.declare_reviewed_scope((acrylate.id, 'prepare_gel_amplification_mix'), gel_source)
    gel = graph.product('hydrogel_product', 'Polymerized gel containing tagged cDNA',
                        K.MOLECULAR, state=washed.state, chemical_state=washed.chemical_state)
    charged = tuple(
        (graph.product(material.id + '_in_gel', material.label + ' carried in the gel',
                       material.kind, state=material.state), role)
        for material, role in inputs + ((dntps, R.STRUCTURAL), (gel_buffer, R.CONDITION))
    )
    graph.react('hydrogel', 'Mix the loaded PEG fractions, add them to the cells and polymerize the gel',
                S.GENERIC, ((washed, R.TEMPLATE), (gel_stock, R.STRUCTURAL),
                            (amplification_mix, R.STRUCTURAL)),
                (gel, *(material for material, _ in charged)), changes_molecule=False,
                source=gel_source)
    geometry = overlap_geometry()
    beacon = graph.product('beacon_copy', 'Beacon copy in the gel', K.MOLECULAR,
                           state=overlap_precursor_scene(geometry, 'beacon'), chemical_state=geometry.left)
    target = graph.product('target_copy', 'Target copy in the gel', K.MOLECULAR,
                           state=overlap_precursor_scene(geometry, 'target'), chemical_state=geometry.right)
    gel_programme = graph.input('gel_pcr_programme', 'Published 4-plex in-gel amplification programme',
                                K.CONDITION, source=gel_source)
    graph.declare_reviewed_scope((dntps.id, gel_buffer.id, gel_programme.id), gel_source)
    gel_polymerase = graph.product('overlap_carried_polymerase', 'Polymerase in the same gel reaction',
                                  K.CATALYST)
    gel_nucleotides = graph.product('overlap_carried_dntps', 'Available nucleotides in the same gel reaction',
                                    K.MOLECULAR)
    graph.react('in_situ_overlap', 'Copy tagged cDNA with reagents already present in the gel', S.PCR,
                ((gel, R.TEMPLATE), *charged, (gel_programme, R.CONDITION)),
                (beacon, target, gel_polymerase, gel_nucleotides), source=gel_source,
                geometry=PCRGeometry.unavailable(
                    gel.state, reason='The tagged cDNA in the polymerized gel is the PCR precursor. '
                    'The overlap-ready copied strands are products. Complete native primer contacts remain open.'))
    pair = graph.product('overlap_pair', 'INFERRED — annealed copies', K.MOLECULAR,
                         state=overlap_scene(annealed=True, geometry=geometry), chemical_state=geometry)
    graph.react('anneal_copies', 'Pair the two copied 3′ ends within the same gel', S.HYBRIDIZATION,
                ((beacon, R.TEMPLATE), (target, R.STRUCTURAL)), (pair,))
    joined = geometry.product('Local beacon–target concatemer')
    displayed = library_scene('joined', joined)
    displayed.strand(
        'retained precursor classes', [
            role('Possible unjoined tagged cDNA parents and separate overlap-ready copies')
        ],
        label='Independent DNA lineages carried in the same gel',
    )
    displayed.note('retained precursor classes',
                   'The extension join does not consume every molecular class. '
                   'Their recovery after gel dissolution and bead cleanup remains unassigned.')
    amplified = graph.product('in_situ_overlap_product', 'Beacon–target concatemer in the gel', K.MOLECULAR,
                              state=displayed, chemical_state=joined)
    graph.react('extend_overlap', 'Extend across the paired copies in the same thermal program', S.EXTENSION,
                ((pair, R.TEMPLATE), (gel_polymerase, R.CATALYST),
                 (gel_nucleotides, R.NUCLEOTIDES)), (amplified,),
                geometry=geometry, relations=(MolecularRelation.OVERLAP_EXTENSION,))
    graph.declare_overlap_product(amplified)
    released = op(graph, 'dissolve', amplified, 'Dissolve the gel on ice, heat at 72°C for 5 min and mix',
                  S.GENERIC, '4 µl of 460 mM KOH, 100 mM EDTA and 40 mM DTT')
    neutral = op(graph, 'neutralize', released, 'Neutralize and immediately mix',
                 S.QUENCHING, '4 µl of a stock made from 400 µl 1 N HCl and 600 µl 1 M Tris-HCl pH 7.5')
    deproteinized = op(graph, 'protease', neutral, 'Treat with proteinase K at 50°C for 25 min',
                       S.DEPROTEINIZATION, '11.1 µl of 0.35% Tween 20 and 0.35 mg/ml proteinase K in Tris')
    diluted = op(graph, 'dilute', deproteinized, 'Dilute and mix',
                 S.GENERIC, '55 µl of 10 mM Tris-HCl pH 8')
    transferred, remainder = split(graph, 'plate_transfer', diluted,
                                   ('85 µl transferred to a new PCR plate', 'Untransferred mixture'))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'The untransferred fraction is unassigned.'))
    eluate = cleanup(graph, 'ampure1', transferred,
                     'Clean up at 0.65× AMPure XP, wash twice with 70% ethanol and elute in 35 µl Tris')
    pcr_input, remainder = split(graph, 'ex_situ_allocation', eluate,
                                 ('Eluate used at a 1:2 dilution in the PCR', 'Any unused eluate'))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The absolute PCR allocation volume is unassigned.'))
    recovered = pcr(graph, 'interference_pcr', pcr_input,
                    'Re-amplify existing joins for 20 cycles with the two interference oligos',
                    recovery_primers(), library_scene('recovered', pcr_input.chemical_state),
                    'Initial denaturation followed by 20 cycles of denaturation and extension')
    eluate = cleanup(graph, 'ampure2', recovered, 'Clean up at 0.65× AMPure XP and elute in 40 µl Tris')
    pcr_input, remainder = split(graph, 'barcode_allocation', eluate,
                                 ('10 µl eluate used in indexing PCR', '30 µl untransferred eluate'))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'The remaining eluate is unassigned.'))
    indexed = pcr(graph, 'barcode_pcr', pcr_input, 'Amplify with the final adapters and sample index', (
        ('for-ill-sbs3', oligo_scene('for-ill-sbs3', P5[:-4] + TRUSEQ_READ1)),
        ('rev-ill-X', unknown('Sample-specific 8-nt index and full primer unresolved')),
    ), library_scene('indexed', joined),
        'Five cycles with annealing followed by one to five denaturation and extension cycles',
        geometry=barcoding_geometry(pcr_input.state))
    recovered = cleanup(graph, 'ampure_final', indexed, 'Clean up the final library at 0.7× AMPure XP')
    return finish(graph, recovered)


SOURCE_TARGETS = (
    ('STAR Methods pp. e2–e3, Cell seeding and In situ preparation; Figure S1A',
     ('cells', 'fix_permeabilize', 'fix_permeabilize_stock', 'permeabilize', 'permeabilize_stock',
      'pre_rt_washes', 'pre_rt_washes_condition')),
    ('STAR Methods In situ preparation; Table S1 sample 1; Figure S1D reverse transcription',
     ('rt_ultramers', 'rt_reagents', 'reverse_transcription', 'post_rt_washes', 'post_rt_washes_condition',
      'exoi', 'exoi_stock', 'post_exoi_wash', 'post_exoi_wash_condition')),
    ('STAR Methods In situ preparation; Table S2; Figures 1 and S1D',
     ('hydrogel', 'hydrogel_stock', 'in_situ_overlap', 'in_situ_overlap_enzyme', 'anneal_copies', 'extend_overlap',
      *(f'in_situ_overlap_p{i}' for i in range(8)))),
    ('STAR Methods p. e3, Library preparation; Figure S1D re-amplification and post-amplification; Table S2',
     ('dissolve', 'dissolve_stock', 'neutralize', 'neutralize_stock', 'protease', 'protease_stock',
      'dilute', 'dilute_stock', 'plate_transfer', 'ampure1', 'ampure1_condition', 'ex_situ_allocation',
      'interference_pcr', 'interference_pcr_enzyme', *(f'interference_pcr_p{i}' for i in range(4)),
      'ampure2', 'ampure2_condition', 'barcode_allocation', 'barcode_pcr', 'barcode_pcr_enzyme',
      'barcode_pcr_p0', 'barcode_pcr_p1', 'ampure_final', 'ampure_final_condition')),
    ('STAR Methods Sequencing; Table S1 sample 1 run rows',
     ('library_identity', 'library')),
)


def cover_source(graph):
    for locator, targets in SOURCE_TARGETS:
        for target in targets:
            entry = graph.materials.get(target) or graph.steps[target]
            item = SourceItem('published_' + target, entry.label, locator)
            graph.add_source_item(item)
            graph.cover_source_item(SourceCoverage(item.id, 'modelled', target))
    return graph.require_publishable()


def molecular_walkthrough(graph):
    from chemdraw import MolecularState, Workflow
    workflow = Workflow(MolecularState('RNA in cultured cells', tuple(rt_scene('rna').rows())),
                        track_graph=False)

    def advance(title, scene, conditions):
        workflow.react(title, scene.rows(), name=title, note=conditions)

    advance('Fix and permeabilize the bead-plate sample', rt_scene('rna'),
            'For sample 1 the authors used an APTES-treated glass bead partly exposed above cured PDMS '
            'in each PCR well (Fig. S1A). Seed about 250 BT-549-RFP and 125 MDA-MB-231-GFP cells in '
            '50 µl on the fibronectin-treated preparation. Culture 36–48 h. Wash with PBS and fix '
            'in 4% formaldehyde in PBS for 15 min at room temperature. Replace with 3× PBS for 10 min, '
            'then wash twice for 10 min in 1× PBS. Treat with 0.25% Triton X-100 for 10 min, wash '
            'twice with PBS, expose to 0.1 N HCl for 2–3 min and wash three more times with PBS.')
    advance('Bind the UMI-bearing RT ultramers', rt_scene('bound'),
            'Rinse with water. The pool in Table S1 uses three ACTB beacon primers and one target '
            'primer each for GAPDH, GFP and RFP. Each RT primer carries a 29-position transcript UMI; '
            'the local GAPDH pairing follows the primer footprint in Figure S1D.')
    advance('Copy the transcripts into first-strand cDNA', rt_scene('cdna'),
            'In sample 1, use 850 nM of each ultramer with 400 µM dNTP, 1 U/µl Superase-In, '
            '10 U/µl SuperScript III and 1× buffer. The published DTT value is 4 µM. Incubate the '
            'complete mixture at 60°C for 3 min, then 42°C for 1 h and hold at 4°C.')
    advance('Wash and digest excess single-stranded oligos', rt_scene('cdna'),
            'Aspirate, wash three times with PBS and leave the final wash overnight at 4°C. Rinse with '
            'water. Add 40 µl exonuclease I mix (1.4 U/µl, 1× buffer), incubate at 37°C for 40 min and '
            'wash three times with PBS. The drawing follows the retained tagged cDNA.')
    advance('Form the hydrogel and amplify beacon and target copies', monomers(),
            'Rinse with water. Immediately mix the PEG thiol fraction (with BSA and glycerol) and the other '
            'fraction. Add 20 µl and polymerize for 1 h at room temperature. The final mix contains '
            '64 µg/µl four-arm PEG acrylate and 44 µg/µl two-arm PEG thiol, 400 nM each OE1a and OE4b, '
            '300 nM each psbs12s and s8B, 30 nM per LF primer, 1.6 mM MgCl₂, 200 µM dNTP, '
            '0.5 mg/ml BSA, 8% glycerol and Platinum Taq with 1× buffer. Start at 95°C for 2 min, '
            'then run 10 cycles of 95°C for 30 s and 68°C for 1 min. These cycles are designed for linear copying. '
            'The monomer views show overlap-ready strand regions made across the in situ amplification program.')
    advance('INFERRED — expose the complementary 3′ ends', overlap_scene(annealed=False, geometry=graph.materials['overlap_pair'].chemical_state),
            'As amplification proceeds, copying the OE-bearing strands puts the complementary '
            'overlaps at the 3′ ends of the products. Each end has two five-base UEI blocks '
            'separated by a fixed spacer. The UMI lies on the transcript side of each copy.')
    advance('INFERRED — anneal the beacon and target copies', graph.materials['overlap_pair'].state,
            'The opposing copied ends anneal over 17 bases. The beacon 3′ end shown here acts '
            'as a primer for polymerase. Extension across the target template copies its '
            'UEI blocks, flank and UMI onto the growing strand. The arrow shows the direction '
            'of synthesis for the strand followed in the next panel.')
    advance('Extend the paired 3′ end to form the joined concatemer', graph.materials['in_situ_overlap_product'].state,
            'The extended strand runs from the beacon UMI through the two beacon-side and two '
            'target-side random blocks to the target UMI. The four five-base blocks give the join '
            '20 randomized positions. These intermediates describe the same in-gel reaction. '
            'After the initial linear cycles, run 2 cycles of 95°C for 30 s, 55°C for 30 s and 68°C '
            'for 1 min, then 16 cycles of 95°C for 30 s, 60°C for 30 s and 68°C for 1 min. '
            'Finish at 68°C for 1 min, hold at 4°C and store at −20°C.')
    advance('Release the concatemer DNA and clean it up', graph.materials['ampure1_kept'].state,
            'Thaw on ice. Layer 4 µl of 460 mM KOH, 100 mM EDTA and 40 mM DTT over the gel, '
            'hold on ice for 2 h, heat at 72°C for 5 min and mix ten times. Add 4 µl neutralization '
            'stock (400 µl 1 N HCl plus 600 µl 1 M Tris-HCl pH 7.5) and mix immediately. Add '
            '11.1 µl of 0.35% Tween 20 and 0.35 mg/ml proteinase K in 10 mM Tris-HCl pH 8. '
            'Incubate at 50°C for 25 min. Mix in 55 µl 10 mM Tris-HCl pH 8, transfer 85 µl and '
            'clean up with 0.65× AMPure XP for 10 min. Wash twice with 70% ethanol and elute '
            'in 35 µl 10 mM Tris-HCl pH 8.')
    advance('Re-amplify existing concatemers outside the gel', graph.materials['ampure2_kept'].state,
            'Dilute the eluate 1:2 into PCR with 300 nM each SBS3LC and rev-ill-214, '
            '3.3 µM each 3′-phosphorylated interference oligo, 0.02 U/µl Platinum Taq HiFi, '
            '1× HiFi buffer, 1.5 mM MgSO₄ and 200 µM dNTP. Heat at 95°C for 2 min and run '
            '20 cycles of 95°C for 30 s and 68°C for 2 min, then hold at 4°C. The interference '
            'oligos suppress formation of new joins during this PCR. Clean up at 0.65× AMPure XP '
            'and elute in 40 µl 10 mM Tris-HCl pH 8.')
    workflow.pcr('Add the final sequencing ends and sample index', graph.steps['barcode_pcr'].geometry,
                 graph.materials['library'].state.rows(), note=
            'Transfer 10 µl of that 40 µl eluate. PCR with for-ill-sbs3 and the sample-indexed '
            'rev-ill-X (300 nM each), 0.02 U/µl Platinum Taq HiFi, 1× buffer, 2 mM MgSO₄ and '
            '200 µM dNTP. Heat at 95°C for 2 min. Run five cycles of 95°C for 30 s, 58°C for '
            '30 s and 68°C for 2 min, then one to five cycles of 95°C for 30 s and 68°C for '
            '2 min. Hold at 4°C and clean up at 0.7× AMPure XP.')
    return workflow


def overlap_readout_walkthrough(graph):
    from chemdraw import MolecularState, Workflow

    source_rna = graph.materials['cells']
    workflow = Workflow(MolecularState('Selected endogenous GAPDH RNA window',
                                       tuple(source_rna.state.rows())), track_graph=False)
    stages = (
        ('Copy the selected RNA with a UMI-bearing primer', 'rt_product',
         'The GAPDH RNA contact represents the first-strand step in the mixed preparation.'),
        ('Copy the tagged cDNA in the gel', 'beacon_copy',
         'The beacon copy is shown. Target copies carry the other overlap end.'),
        ('INFERRED — anneal the beacon and target copies', 'overlap_pair',
         'The local 3′ contact is reconstructed from Table S2 and Figure S1D.'),
        ('Extend the paired copies to record the join', 'in_situ_overlap_product',
         'The joined strand carries both transcript UMIs and the event identifier.'),
        ('Recover the joined molecules from the gel', 'ampure1_kept',
         'The retained fraction supplies re-amplification.'),
        ('Re-amplify existing joins and recover the product', 'ampure2_kept',
         'Interference oligos suppress new joins during this PCR.'),
        ('Add sequencing ends and recover the indexed library', 'library',
         'The sample index lies next to SBS12. Its exact bases are unassigned.'),
    )
    for action, material_id, note in stages:
        material = graph.materials[material_id]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    return workflow


def rendered_oligos(named_scenes):
    from html import escape
    for name, scene in named_scenes:
        strand = scene.strands[name]
        written = strand.mod5 + ''.join(part.top for part in strand.segs) + strand.mod3
        yield escape(name), f'<code>{escape(written)}</code>'


def render_page():
    from chemdraw import panel, workflow_panel
    from page import caveat, head, table
    from protocol_views import WorkflowSection, assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    sequencing = graph.sequencing['library']
    pool = sample1_pool()
    oligos = list(rendered_oligos((name, pool) for name, _, _ in SAMPLE1_RT))
    oligos += list(rendered_oligos((
        *amplification_primers(), *recovery_primers(),
        ('for-ill-sbs3', oligo_scene('for-ill-sbs3', P5[:-4] + TRUSEQ_READ1)),
    )))
    read_specs = (
        read_spec('Read 1', sequencing.read_lengths['Read 1'],
                  f'SBS3 ({TRUSEQ["R1"].seq}). Begins on the beacon-UMI side, '
                  'reading inward toward the beacon side of the event code.', 'extract'),
        read_spec('Index 1 (i7)', sequencing.read_lengths['Index 1 (i7)'],
                  'Sample index beside SBS12 on the reverse primer. Sample 1 is i388.',
                  'demultiplex'),
        read_spec('Read 2', sequencing.read_lengths['Read 2'],
                  f'SBS12 ({TRUSEQ["R2"].seq}). Begins on the target-UMI side, '
                  'reading inward through the target-side event sequence and target cDNA.',
                  'extract_then_include'),
    )
    return assemble_page(graph, [
        head('DNA microscopy — fourplex spatial transcript imaging'),
        '<main class="wrap" data-protocol-complete="true"><h1>DNA microscopy</h1>',
        '<p>The molecular view follows endogenous ACTB beacon and GAPDH target RNA in '
        'the published mixed fourplex preparation. Paired reads recover the joined cDNA '
        'from both transcripts. Distinct joining events provide links for spatial reconstruction.</p>',
        '<p><a href="https://doi.org/10.1016/j.cell.2019.05.019">Weinstein et al., Cell (2019)</a> · '
        '<a href="01_chem.html">Research notes and source evidence</a></p>',
        '<h2 id="sequencing-readout">NextSeq 550 readout</h2>',
        read_spec_table(read_specs, 'Run lengths are from Table S1. R1 and R2 face inward. '
                        'Exact cycle offsets depend on the complete sample-specific template.'),
        panel(sequencing_sites(graph.materials['library'].state).rows(),
              caption='SBS3 and SBS12 primers on the indexed concatemer region map'),
        '<p>After demultiplexing, the authors parse both transcript UMIs and the two OE-derived '
        'parts of the event identifier. They cluster these identifiers and count distinct events '
        'linking each beacon–target pair for spatial reconstruction.</p>',
        '<p>The local join is inferred from Figure S1D and Table S2. Exact sample index '
        'bases and complete read coordinates remain open.</p>',
        '<p><strong>Final indexing evidence.</strong> STAR Methods assigns rev-ill-214 to '
        're-amplification and rev-ill-X to final indexing. Figure S1D labels the reverse '
        'post-amplification oligo rev-ill-214. The final model retains the 8-base barcode '
        'position with unspecified bases.</p>',
        '<h2>How the concatemer records a joining event</h2>',
        workflow_panel(overlap_readout_walkthrough(graph),
                       caption='Tagged cDNA in the gel to the indexed concatemer library'),
        '<details><summary>Bead-plate setup and preparation conditions</summary>',
        '<h2>Bead-plate setup</h2><p>For sample 1, the authors acid-washed 3 mm glass beads in 1 M HCl '
        'at 50–60°C for 4–5 h and stored them in 90% ethanol. They rinsed the beads in acetone, treated '
        'them with 2% APTES in acetone for 60 s, rinsed four times with water and once with isopropanol, '
        'and dried them for 1 h. They mixed RTV615 PDMS at a 1:10 cross-linker-to-base mass ratio and '
        'mixed and degassed it at 2,000 rpm for 3 min. Dispense about 20 µl per PCR well, spin at 500 × g '
        'for 1 min and equalize the volumes before spinning again. Place one treated bead per well, spin '
        'for 5 min at 500 × g, check that part of the bead remains exposed, then cure at 80°C for 2 h.</p>'
        '<p>Before seeding, rinse twice with 70% ethanol and dry under UV for 45 min. Wash with 100 µl '
        'DPBS and coat with 1:100 fibronectin in DPBS for 1 h at room temperature. Suspend the cells in '
        'DMEM with 10% FBS, 1% NEAA and 1% penicillin–streptomycin. The paper cultures the cell lines at '
        '37°C with 5% CO₂.</p>',
        '<h2>Step-by-step preparation</h2>',
        workflow_panel(molecular_walkthrough(graph), caption='From fixed-cell RNA to the indexed concatemer library'),
        '</details>',
        '<details><summary>Sample 1 oligo orders and mixed-target scope</summary>',
        caveat('The source pool includes ACTB, GAPDH, GFP and RFP. The bead-plate workflow '
               'shows the selected endogenous contact and the source pool retains all members. '
               'The complete rev-ill-X order remains open.'),
        '<h2>Sample 1 oligos</h2><p>Table S1 gives the RT pool. Table S2 gives the amplification primers. '
        'The lowercase stretches retain the authors’ read-parsing tolerance notation.</p>',
        table(('Oligo', 'Published 5′→3′ sequence'), oligos),
        '</details>',
        '<details><summary>Other published samples</summary><p>Samples 2 and 3 use the other fourplex RT pools in Table S1. '
        'The paper uses 850 nM per RT oligo in samples 1–2 and 100 nM in sample 3. Sample 3 uses '
        'a slide chamber (Fig. S1B–C). All three fourplex samples have 103-base R1 and 151-base R2. '
        'The 24-plex preparations use the different oligos and programs described in STAR Methods '
        'and Tables S5/S6, with runs of either 57 or 151 bases for R2.</p></details>',
        '<details><summary>Reaction graph and physical fractions</summary>',
        WorkflowSection('Preparation graph'), '</details></main>',
    ])


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();c('All three aliquot boundaries retain physical remainder',all(k in g.terminals for k in ('plate_transfer_1','ex_situ_allocation_1','barcode_allocation_1')),True);c('Source-qualified graph passes publication validation',g.publication_problems(),[]);c('UMI composition is not 29 unconstrained Ns',UMI_COMPOSITION.capacity<4**UMI_COMPOSITION.length,True)
 joined=g.materials['in_situ_overlap_product']
 recovered=g.materials['ex_situ_allocation_0']
 c('The recovered concatemer retains the actual in-gel joined strand',
   (recovered.state is joined.state, recovered.chemical_state is joined.chemical_state),
   (True, True))
 c('Overlap extension uses polymerase and nucleotides carried from the in-gel reaction',
   tuple(g.producer_of(port.material).id for port in g.steps['extend_overlap'].inputs[1:]),
   ('in_situ_overlap', 'in_situ_overlap'))
 indexed_input=g.materials['barcode_allocation_0'].state.strands['concatemer'].segs
 c('Indexing geometry uses the retained re-amplified concatemer',
   tuple(g.steps['barcode_pcr'].geometry.template), tuple(indexed_input))
 c('Both biological reads and the sample index are declared for acquisition',
   g.sequencing['library'].acquired_roles, ('Read 1', 'Index 1 (i7)', 'Read 2'))
 src=Source(sources_root()/'dna-microscopy__10.1016+j.cell.2019.05.019'/'cell_S0092867419305471_published.pdf.txt','Cell version of record, Fig. 1 Results and STAR Methods pp. e3–e4')
 if have(c,src,label='Published Cell source'):
  t=''.join(src.path.read_text().split());c('Whole canonical sequencing primer bodies verified',all(s in t for s in (TRUSEQ_READ1,TRUSEQ_READ2)),True);c('UEI20nt explicit in overview, not inferred diversity','new20-ntUEI' in t,True);c('Mixed-degeneracy UMI composition verified','[4=20and[2=9' in t,True)
 c.report()
if __name__=='__main__':selftest()
