"""Rapture (Ali et al. 2016): new RAD well barcoding, plate library and RAD-tag capture."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell, OpenedDumbbell
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem,
                            StepKind as S, Terminal)

TITLE = 'Rapture — RAD capture genotyping'
ARTICLE = ('Ali et al., Genetics 202(2), pp. 389–400 (2016), published PDF: Fig. 1, '
           'New RAD Protocol pp. 397–398, Rapture and sequencing pp. 398–399')
FILE_S1 = 'Ali et al. 2016, published File S1, sheet "New RAD"'
FILE_S3 = 'Ali et al. 2016, published File S3 (sample, well and plate barcodes)'
NEB_KIT = ('NEBNext Ultra DNA Library Prep Kit for Illumina (E7370), named by the study '
           '“with no modifications”; standard NEBNext adaptor and TruSeq-style index primer, '
           'drawn from the vendor sequences in lib/illumina.py (inferred)')
SOURCE = ARTICLE + '; ' + FILE_S1 + '; ' + FILE_S3 + '; ' + NEB_KIT

# File S1, well A01 of the New RAD sheet, verbatim.
NEWRAD_A01_TOP = '/5Biosg/GTACGTCCTGCAGGACAAGCTATGCA'
NEWRAD_A01_BOTTOM = '/5Phos/TAGCTTGTCCTGCAGGACGTAC'
ADAPTER_ARM = 'GTACGT'
SBFI_SITE = 'CCTGCAGG'
SBFI_CUTS = (6, 2)  # NEB R3642: CCTGCA^GG, 3' TGCA overhang
SBFI_OVERHANG = SBFI_SITE[SBFI_CUTS[1]:SBFI_CUTS[0]]
WELL_A01 = 'ACAAGCTA'
# File S3, plate 1 "New RAD Plate Barcode (TruSeq)": the index read.
PLATE1_INDEX = 'AGTCAA'
# Expected inline read start from File S3 for well A01.
A01_READ_START = 'GG' + WELL_A01 + 'TGCAGG'

POSTCAP_F_WRITTEN = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGAC*G'
POSTCAP_R_WRITTEN = 'CAAGCAGAAGACGGCATACG*A'
POSTCAP_F = POSTCAP_F_WRITTEN.replace('*', '')
POSTCAP_R = POSTCAP_R_WRITTEN.replace('*', '')
if POSTCAP_F != il.P5 + il.TRUSEQ_READ1[4:21] or POSTCAP_R != il.P7[:21]:
    raise ValueError('published universal primers must be P5/TruSeq Read 1 and P7 prefixes')
# Inferred NEBNext (E7335/E7500 family) single-index primer carrying the plate index.
INDEX_PRIMER = il.P7 + revcomp(PLATE1_INDEX) + il.TRUSEQ_READ2
UNIVERSAL_PRIMER = il.NEBNEXT_UNIVERSAL_PRIMER

CAPTURE_DEPOSIT = DepositedReadLayout('SRR2650312', (('Read 1', 100), ('Read 2', 100)),
                                      'https://www.ncbi.nlm.nih.gov/sra/SRR2650312')

WELL_FEATURE = feature('rapture_well', 'sample_index', 'whitelist', whitelist='Ali et al. File S1/S3')
PLATE_FEATURE = feature('rapture_plate', 'sample_index', 'whitelist', whitelist='Ali et al. File S3')
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL


def _strip(written):
    return written.split('/')[-1]


def adapter_parts():
    top = _strip(NEWRAD_A01_TOP)
    if top != ADAPTER_ARM + SBFI_SITE + WELL_A01 + SBFI_OVERHANG:
        raise ValueError('File S1 A01 top oligo no longer matches its parts')
    if _strip(NEWRAD_A01_BOTTOM) != revcomp(top[:-len(SBFI_OVERHANG)]):
        raise ValueError('File S1 A01 bottom oligo must pair with the top oligo body')
    return (Segment('biotinylated 5′ arm', ADAPTER_ARM),
            Segment('adapter SbfI release site', SBFI_SITE),
            Segment('well barcode (A01)', WELL_A01, 'cbc', feature=WELL_FEATURE),
            Segment('adapter 3′ TGCA overhang', SBFI_OVERHANG))


ARM, SITE, WELL, ADAPTER_OH = adapter_parts()
GENOMIC_GG = Segment('genomic SbfI end GG', SBFI_SITE[SBFI_CUTS[0]:])
GENOMIC_TAIL = Segment('genomic 3′ TGCA overhang', revcomp(SBFI_OVERHANG))
GENOMIC = Segment('trout genomic DNA', 'X' * 24, placeholder=True)
RAD_TAG = Segment('RAD-tag genomic interval', 'X' * 24, placeholder=True)
SITE_REMNANT = Segment('GG left by SbfI release', SBFI_SITE[SBFI_CUTS[0]:])
RELEASE_OH = Segment('released 3′ TGCA overhang', revcomp(SBFI_OVERHANG))


def adapter_scene():
    sc = Scene()
    sc.strand('biotinylated top oligo', [ARM, SITE, WELL, ADAPTER_OH], mod5='biotin',
              label='File S1 A01 biotinylated new RAD adapter')
    bottom = complement_segments([ARM, SITE, WELL])
    sc.anneal('phosphorylated bottom oligo', bottom, to='biotinylated top oligo',
              pair=(bottom[-1].name, ARM.name), mod5='p')
    sc.ligation_end('biotinylated top oligo', ADAPTER_OH.name, kind='cohesive',
                    polarity='3-prime', owner='adapter', text='3′ TGCA')
    return sc


def digested_scene():
    sc = Scene()
    sc.strand('genomic top', [GENOMIC_GG, GENOMIC], label='SbfI-cut genomic end', mod5='p')
    bottom = [*complement_segments([GENOMIC]), Segment('genomic site CC', revcomp(GENOMIC_GG.top)),
              GENOMIC_TAIL]
    sc.anneal('genomic bottom', bottom, to='genomic top', pair=('genomic site CC', GENOMIC_GG.name))
    sc.ligation_end('genomic bottom', GENOMIC_TAIL.name, kind='cohesive', polarity='3-prime',
                    owner='substrate', text='3′ TGCA')
    return sc


def ligated_scene(insert=GENOMIC, label='Biotinylated adapter sealed to the SbfI end'):
    sc = Scene()
    sc.strand('top', [ARM, SITE, WELL, ADAPTER_OH, GENOMIC_GG, insert], mod5='biotin', label=label)
    bottom = [*complement_segments([insert]), Segment('genomic site CC', revcomp(GENOMIC_GG.top)),
              GENOMIC_TAIL, *complement_segments([ARM, SITE, WELL])]
    sc.anneal('bottom', bottom, to='top', pair=(bottom[-1].name, ARM.name))
    sc.junction('top', ADAPTER_OH.name, GENOMIC_GG.name, 'adapter–genomic seal')
    sc.junction('bottom', GENOMIC_TAIL.name, WELL.name + "'", 'genomic–adapter seal')
    return sc


def released_scene():
    sc = Scene()
    sc.strand('top', [SITE_REMNANT, WELL, ADAPTER_OH, GENOMIC_GG, RAD_TAG],
              label='Barcoded RAD tag released from the beads')
    bottom = [*complement_segments([RAD_TAG]), Segment('genomic site CC', revcomp(GENOMIC_GG.top)),
              GENOMIC_TAIL, *complement_segments([SITE_REMNANT, WELL]), RELEASE_OH]
    sc.anneal('bottom', bottom, to='top', pair=(SITE_REMNANT.name + "'", SITE_REMNANT.name))
    sc.note('top', 'The well barcode and the restored partial SbfI site TGCAGG stay on the released DNA.')
    return sc


RELEASED_BODY = Construct([SITE_REMNANT, WELL, ADAPTER_OH, GENOMIC_GG, RAD_TAG],
                          name='Released barcoded RAD tag')
END_PREPARED = EndPreparedDuplex(RELEASED_BODY, five_prime_phosphate=True,
                                 three_prime_overhang='A', overhang_inferred=True)


def plate_index_primer():
    return Construct([Segment('P7', il.P7, 'p7'),
                      Segment('plate index (reverse complement)', revcomp(PLATE1_INDEX), 'cbc',
                              feature=PLATE_FEATURE, inferred=True),
                      Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2')],
                     name='NEBNext index primer with plate 1 index (inferred)')


def universal_primer():
    return Construct([Segment('NEBNext Universal PCR primer', UNIVERSAL_PRIMER, 'p5', inferred=True)],
                     name='NEBNext Universal PCR primer (inferred)')


def final_library():
    lib = Construct([
        Segment('P5 before shared ACAC', il.P5[:-4], 'p5'),
        Segment('Read 1 site', il.TRUSEQ_READ1, 'r1'),
        *RELEASED_BODY.segments,
        Segment('dA junction', 'A'),
        Segment('Index 1 / Read 2 site', il.INDEX1_PRIMER, 'r2'),
        Segment('plate index', PLATE1_INDEX, 'cbc', feature=PLATE_FEATURE),
        Segment('P7 reverse complement', il.P7_RC, 'p7'),
    ], name='Captured Rapture library, well-barcode end at Read 1')
    primers = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError('invalid Rapture library: ' + '; '.join(problems))
    if not sp.locate(lib, sp.TRUSEQ['R1'], n=len(A01_READ_START)).reads.startswith(A01_READ_START):
        raise ValueError('Read 1 must start with the File S3 inline well barcode')
    if not sp.locate(lib, sp.TRUSEQ['I1'], n=6).reads.startswith(PLATE1_INDEX):
        raise ValueError('Index 1 must report the File S3 plate barcode')
    return lib, primers


FINAL_LIBRARY, SEQ_PRIMERS = final_library()


def cleanup(g, key, x, label, beads, *, kind=K.MOLECULAR, source=ARTICLE):
    bead = g.input(key + '_beads', beads, K.SELECTION, source=source)
    kept = g.product(key + '_kept', 'Recovered DNA after bead purification', kind, state=x.state)
    waste = g.product(key + '_waste', 'Supernatant and wash fractions removed on the magnet', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (bead, R.SELECTION)), (kept, waste),
            changes_molecule=False, source=source)
    g.discard(waste, 'Physical bead workup; recovery is not presumed perfect.')
    return kept


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    reviewed = []

    # Well-level digestion and biotinylated-adapter ligation (New RAD Protocol p. 397).
    gdna = g.input('gdna', '50 ng genomic DNA from one rainbow trout sample (well A01)',
                   K.MOLECULAR, primary=True, source=ARTICLE)
    sbfi = g.input('sbfi', 'SbfI-HF in NEBuffer 4', K.CATALYST, source=ARTICLE)
    digest_heat = g.input('sbfi_conditions', '2.4 U in 12 µL; 37 °C 1 h, then 80 °C 20 min',
                          K.CONDITION, source=ARTICLE)
    digested = g.product('sbfi_digest_product', 'SbfI-cut genomic DNA with 3′ TGCA ends',
                         K.MOLECULAR, state=digested_scene())
    g.react('sbfi_digest', 'SbfI cuts genomic DNA, leaving 3′ TGCA overhangs', S.DIGESTION,
            ((gdna, R.TEMPLATE), (sbfi, R.CATALYST), (digest_heat, R.CONDITION)), (digested,),
            source=ARTICLE + '; NEB R3642 cut site')
    adapter = g.input('biotin_well_adapter', 'Biotinylated new RAD adapter with the A01 well barcode',
                      K.ADAPTER, state=adapter_scene(), source=FILE_S1)
    ligase = g.input('t4_ligase', 'T4 DNA ligase mix with rATP in NEBuffer 4', K.CATALYST, source=ARTICLE)
    lig_conditions = g.input('ligation_conditions', '2 µL 50 nM adapter; 20 °C 1 h, then 65 °C 15 min',
                             K.CONDITION, source=ARTICLE)
    adapter_state = adapter.state
    geometry = AdapterLigationGeometry.known(
        'cohesive', digested.state, adapter_state,
        contact_pairs=((adapter_state.overhangs[0], digested.state.overhangs[0]),),
        statement='File S1 prints the adapter top oligo ending in 3′ TGCA, the overhang SbfI '
                  'leaves on genomic DNA (NEB R3642). The two 3′ TGCA overhangs pair; the '
                  'adapter bottom oligo carries the 5′ phosphate for the second seal.')
    ligated = g.product('ligation_mixture', 'Adapter-tagged genomic fragments with free adapter',
                        K.MOLECULAR, state=ligated_scene())
    g.react('ligation', 'The well-barcoded biotinylated adapter seals to the SbfI end', S.LIGATION,
            ((digested, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (lig_conditions, R.CONDITION)), (ligated,), geometry=geometry, source=SOURCE)

    used = g.product('well_aliquot_0', 'Ligated well aliquot taken into the plate pool',
                     K.MOLECULAR, state=ligated.state)
    rest = g.product('well_aliquot_1', 'Remaining well ligation reserved for additional library preparation',
                     K.MOLECULAR, state=ligated.state)
    share = g.input('well_aliquot_volume', '5 µL of each well ligation', K.CONDITION, source=ARTICLE)
    g.react('well_aliquot', 'Take an aliquot of the well ligation for pooling', S.SPLIT,
            ((ligated, R.TEMPLATE), (share, R.CONDITION)), (used, rest), changes_molecule=False,
            source=ARTICLE)
    g.mark_terminal(Terminal(rest.id, Disposition.STORED, 'Reserved remainder of the well ligation.'))
    other = g.input('other_wells', 'Ligations from the other 95 wells, each with its own well barcode',
                    K.MOLECULAR, primary=True, source=ARTICLE + '; ' + FILE_S1)
    pool = g.product('plate_pool', 'Plate pool of 96 differently barcoded ligations',
                     K.MOLECULAR, state=ligated.state)
    g.react('plate_pooling', 'Pool the 96 well-barcoded ligations', S.POOL,
            ((used, R.TEMPLATE), (other, R.TEMPLATE)), (pool,), changes_molecule=False, source=ARTICLE)
    x = cleanup(g, 'ampure_pool', pool, 'Purify the plate pool with 1× AMPure XP',
                'AMPure XP (1×); resuspend in 210 µL low TE')

    # Shearing and RAD-tag isolation.
    sonicator = g.input('shear_conditions', 'Bioruptor NGS, 9 cycles of 30 s on / 90 s off; more if needed',
                        K.CONDITION, source=ARTICLE)
    sheared = g.product('sheared_pool', 'Sheared plate pool; adapter-tagged ends continue to random shear ends',
                        K.MOLECULAR, state=ligated_scene(RAD_TAG, 'Sheared adapter-tagged RAD fragment'))
    g.react('shear', 'Sonication shears the genomic DNA behind the tagged SbfI end', S.FRAGMENTATION,
            ((x, R.TEMPLATE), (sonicator, R.CONDITION)), (sheared,), source=ARTICLE)
    kept = g.product('fragment_analyzer_kept', 'Sheared pool retained after analytical sampling',
                     K.MOLECULAR, state=sheared.state)
    qc = g.product('fragment_analyzer_sample', 'Fragment analyzer shearing check', K.QC, state=sheared.state)
    g.react('fragment_analyzer', 'Sample the sheared pool for fragment analysis', S.SPLIT,
            ((sheared, R.TEMPLATE),), (kept, qc), changes_molecule=False, source=ARTICLE)
    g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Shearing efficiency check.'))
    streptavidin = g.input('m280_beads', 'Dynabeads M-280 streptavidin; binding, 1× and 56 °C buffer washes',
                           K.SELECTION, source=ARTICLE)
    bound = g.product('rad_streptavidin_kept', 'Bead-bound biotinylated RAD-tag fragments',
                      K.MOLECULAR, state=sheared.state)
    unbound = g.product('rad_streptavidin_waste', 'Untagged sheared genomic DNA in supernatant and washes',
                        K.WASTE)
    g.react('rad_streptavidin', 'Streptavidin beads retain biotin-tagged RAD fragments', S.SELECTION,
            ((kept, R.TEMPLATE), (streptavidin, R.SELECTION)), (bound, unbound), changes_molecule=False,
            source=ARTICLE)
    g.discard(unbound, 'Fragments without the biotinylated adapter are washed away.')
    release_enzyme = g.input('release_sbfi', 'SbfI-HF (2 µL in 40 µL NEBuffer 4)', K.CATALYST, source=ARTICLE)
    release_conditions = g.input('release_conditions', '37 °C 1 h', K.CONDITION, source=ARTICLE)
    released = g.product('release_mix', 'Released barcoded RAD tags in the supernatant',
                         K.MOLECULAR, state=released_scene())
    remnant = g.product('release_beads', 'Beads holding the biotinylated adapter stub GTACGTCCTGCA',
                        K.WASTE)
    g.react('release', 'SbfI cuts the adapter site and frees the barcoded RAD tag', S.DIGESTION,
            ((bound, R.TEMPLATE), (release_enzyme, R.CATALYST), (release_conditions, R.CONDITION)),
            (released, remnant), source=ARTICLE + '; ' + FILE_S1)
    g.discard(remnant, 'The supernatant with the liberated DNA is removed from the beads.')
    x = cleanup(g, 'ampure_release', released, 'Purify the released DNA with 1× AMPure XP',
                'AMPure XP (1×); elute in 55.5 µL low TE')

    # NEBNext Ultra library preparation (standard kit, no modifications).
    end_mix = g.input('neb_end_prep_mix', 'NEBNext End Prep enzyme mix and buffer', K.CATALYST,
                      source=NEB_KIT, inferred=True)
    tailed = g.product('neb_end_prepared', 'Blunted, phosphorylated, dA-tailed RAD fragments',
                       K.MOLECULAR, inferred=True,
                       state=dA_tailed_scene(END_PREPARED, label='INFERRED — end-prepared barcoded RAD tag'))
    g.react('neb_end_prep', 'INFERRED — end prep removes the TGCA overhang and adds 3′ dA',
            S.END_REPAIR, ((x, R.TEMPLATE), (end_mix, R.CATALYST)), (tailed,), source=NEB_KIT)
    hairpin = Construct([Segment('NEBNext adaptor', HAIRPIN.sequence)], name='NEBNext Adaptor for Illumina')
    donor = g.input('neb_adapter', 'NEBNext Adaptor for Illumina (USER-cleavable hairpin)', K.ADAPTER,
                    state=hairpin, inferred=True, source=NEB_KIT)
    neb_ligase = g.input('neb_ligase', 'NEBNext Blunt/TA ligase master mix', K.CATALYST,
                         inferred=True, source=NEB_KIT)
    *body, tail_a = tailed.state.strands['top'].segs
    closed_state = Dumbbell(Construct(body, name=RELEASED_BODY.name), HAIRPIN.sequence, HAIRPIN.sequence,
                            name='INFERRED — hairpin-ligated RAD tag', insert_overhang=tail_a.top,
                            adapter_overhang=HAIRPIN.sequence[-1],
                            left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len)
    closed = g.product('neb_adapted', 'Hairpin adaptor ligated to both dA-tailed ends', K.MOLECULAR,
                       state=closed_state, inferred=True)
    g.react('neb_ligation', 'INFERRED — the NEBNext hairpin adaptor seals to each dA tail', S.LIGATION,
            ((tailed, R.TEMPLATE), (donor, R.STRUCTURAL), (neb_ligase, R.CATALYST)), (closed,),
            geometry=reported_adapter_end(
                'NEBNext hairpin adaptor', kind='cohesive', polarity='3-prime',
                terminal_sequence=HAIRPIN.sequence[-1], body_sequence=HAIRPIN.sequence[:-1],
                substrate_scenes=(tailed.state,),
                statement='Standard NEBNext adaptor (vendor oligo sequence) with a 3′ dT that pairs '
                          'with the end-prepared 3′ dA. The study used the kit unmodified.'),
            source=NEB_KIT)
    user = g.input('user_enzyme', 'USER enzyme (UDG and Endo VIII)', K.CATALYST, inferred=True, source=NEB_KIT)
    opened_state = OpenedDumbbell(closed_state, il.NEBNEXT_USER_OPENED, il.NEBNEXT_USER_OPENED,
                                  name='INFERRED — USER-opened adaptor-ligated RAD tag')
    opened = g.product('neb_opened', 'USER-opened adaptor-ligated RAD tags', K.MOLECULAR,
                       state=opened_state, inferred=True)
    g.react('user_open', 'INFERRED — USER removes the dU and opens each hairpin loop', S.DIGESTION,
            ((closed, R.TEMPLATE), (user, R.CATALYST)), (opened,), source=NEB_KIT,
            reason='The opened molecules and released loop fragments stay together until bead cleanup.')
    opened = cleanup(g, 'neb_ligation_cleanup', opened, 'Purify the USER-treated ligation',
                     'AMPure XP or NEBNext sample purification beads', source=NEB_KIT)
    insert = opened_state.closed.insert
    strands = Scene()
    for name, left, payload, right in (
            ('opened upper strand', opened_state.left, list(insert), opened_state.right),
            ('opened lower strand', opened_state.right, complement_segments(tuple(insert)), opened_state.left)):
        strands.strand(name, [Segment('5′ adaptor arm', left.right_arm, 'r1', inferred=True), *payload,
                              Segment('insert dA', opened_state.closed.insert_overhang, inferred=True),
                              Segment('3′ adaptor arm', right.left_arm, 'r2', inferred=True)],
                       label='INFERRED — strand of a USER-opened adaptor molecule')
    heat = g.input('initial_pcr_heat', 'Initial PCR denaturation', K.CONDITION, source=NEB_KIT, inferred=True)
    universal = g.input('universal_primer', 'NEBNext Universal PCR primer', K.OLIGO,
                        state=universal_primer(), inferred=True, source=NEB_KIT)
    index_primer = g.input('plate_index_primer', 'NEBNext index primer carrying the plate 1 index',
                           K.OLIGO, state=plate_index_primer(), inferred=True, source=NEB_KIT + '; ' + FILE_S3)
    polymerase = g.input('neb_pcr_polymerase', 'NEBNext High-Fidelity 2× PCR master mix', K.CATALYST,
                         inferred=True, source=NEB_KIT)
    separated = g.product('denatured_opened', 'Single strands of the opened adaptor molecules',
                          K.MOLECULAR, state=strands, inferred=True)
    kept_universal = g.product('retained_universal_primer', universal.label, K.OLIGO, state=universal.state)
    kept_index = g.product('retained_index_primer', index_primer.label, K.OLIGO, state=index_primer.state)
    kept_polymerase = g.product('retained_pcr_polymerase', polymerase.label, K.CATALYST)
    g.react('denature_opened', 'INFERRED — the opened strands separate at the first PCR denaturation',
            S.THERMAL_TREATMENT,
            ((opened, R.TEMPLATE), (heat, R.CONDITION), (universal, R.STRUCTURAL),
             (index_primer, R.STRUCTURAL), (polymerase, R.CATALYST)),
            (separated, kept_universal, kept_index, kept_polymerase), changes_molecule=False, source=NEB_KIT)
    plate_library = g.product('plate_library', 'Plate-indexed RAD library', K.MOLECULAR,
                              state=FINAL_LIBRARY, inferred=True)
    g.react('plate_index_pcr', 'INFERRED — PCR completes the adaptor arms and adds the plate index',
            S.PCR,
            ((separated, R.TEMPLATE), (kept_universal, R.STRUCTURAL), (kept_index, R.STRUCTURAL),
             (kept_polymerase, R.CATALYST)), (plate_library,),
            geometry=StrandPCRGeometry(
                separated.state,
                (PCRStrandContact('opened upper strand', kept_index.id, kept_index.state,
                                  len(opened_state.right.left_arm) + len(opened_state.closed.insert_overhang)),),
                'The index primer 3′ end pairs across the insert dA and the opened adaptor arm; '
                'the universal primer needs the copied opposite arm.'),
            source=NEB_KIT + '; ' + FILE_S3)
    plate_library = cleanup(g, 'neb_pcr_cleanup', plate_library, 'Purify the plate-indexed library',
                            'AMPure XP or NEBNext sample purification beads', source=NEB_KIT)

    # Rapture capture of selected RAD loci and universal amplification (pp. 398–399).
    other_plates = g.input('other_plates', 'Other plate libraries, each with its own plate index',
                           K.MOLECULAR, primary=True, source=ARTICLE + '; ' + FILE_S3)
    combined = g.product('plate_library_pool', 'Combined plate-indexed libraries', K.MOLECULAR,
                         state=plate_library.state)
    g.react('pool_libraries', 'Combine the plate libraries for capture', S.POOL,
            ((plate_library, R.TEMPLATE), (other_plates, R.TEMPLATE)), (combined,),
            changes_molecule=False, source=ARTICLE)
    pre = g.product('pre_post_capture_0', 'Library sequenced without capture (New RAD comparison)',
                    K.MOLECULAR, state=combined.state)
    to_capture = g.product('pre_post_capture_1', 'Library aliquot entering capture', K.MOLECULAR,
                           state=combined.state)
    g.react('pre_post_capture', 'Keep an uncaptured aliquot and capture the rest', S.SPLIT,
            ((combined, R.TEMPLATE),), (pre, to_capture), changes_molecule=False, source=ARTICLE)
    g.mark_terminal(Terminal(pre.id, Disposition.UNRESOLVED,
                             'Separate pre-capture sequencing comparison; not part of the captured library.'))
    baits = g.input('mybaits_baits', 'Biotinylated MYbaits RNA baits for 500 RAD loci (File S2)',
                    K.SELECTION, source=ARTICLE + '; Ali et al. 2016, published File S2')
    captured = g.product('mybaits_capture_kept', 'Library fragments from the 500 targeted RAD loci',
                         K.MOLECULAR, state=to_capture.state)
    off_target = g.product('mybaits_capture_waste', 'Off-target library fragments and washes', K.WASTE)
    g.react('mybaits_capture', 'Hybridization capture keeps fragments from the targeted RAD loci',
            S.SELECTION, ((to_capture, R.TEMPLATE), (baits, R.SELECTION)), (captured, off_target),
            changes_molecule=False, source=ARTICLE + '; MYbaits protocol supplied with the probes')
    g.discard(off_target, 'Fragments that do not hybridize to a bait are washed away.')
    post_f = g.input('postcapture_f', 'Published universal forward primer', K.OLIGO, source=ARTICLE,
                     state=Construct([Segment('universal forward primer', POSTCAP_F)], name=POSTCAP_F_WRITTEN))
    post_r = g.input('postcapture_r', 'Published universal reverse primer', K.OLIGO, source=ARTICLE,
                     state=Construct([Segment('universal reverse primer', POSTCAP_R)], name=POSTCAP_R_WRITTEN))
    capture_polymerase = g.input('postcapture_polymerase', 'Polymerase of the MYbaits post-capture amplification',
                                 K.CATALYST, source=ARTICLE + '; MYbaits protocol')
    amplified = g.product('postcapture_product', 'Amplified captured library', K.MOLECULAR,
                          state=captured.state)
    g.react('postcapture_pcr', 'Universal primers copy the captured library', S.PCR,
            ((captured, R.TEMPLATE), (post_f, R.STRUCTURAL), (post_r, R.STRUCTURAL),
             (capture_polymerase, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.exact(
                captured.state, PCRPrimer('universal forward', POSTCAP_F),
                PCRPrimer('universal reverse', POSTCAP_R),
                statement='Both published universal primers match the P5 and P7 ends that every '
                          'plate-indexed library already carries, so the combined plates amplify together.'),
            source=ARTICLE)
    library = g.product('library', 'Captured rainbow trout Rapture library', K.LIBRARY, state=amplified.state)
    platform = g.input('hiseq_2500', 'Illumina HiSeq 2500, paired-end 100-base reads', K.CONDITION,
                       source=ARTICLE)
    g.react('library_identity', 'Submit the captured library for sequencing', S.GENERIC,
            ((amplified, R.TEMPLATE), (platform, R.CONDITION)), (library,), changes_molecule=False,
            source=ARTICLE)
    g.sequence(library, SequencingPlan(
        library=library.state, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 100, 'Read 2': 100},
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'},
        limitation='The NEBNext adaptor ligates in either orientation, so the well barcode and '
                   'partial restriction site can be on either read; both reads are searched and '
                   'pairs with a match on both are discarded. The plate index is a physical '
                   'TruSeq-style i7 (File S3); the run’s index read is not described. '
                   'SRR2650312 stores two fixed 100-base mates.',
        deposited_reads=(CAPTURE_DEPOSIT,)))

    g.declare_reviewed_scope(tuple(m for m in (*g.materials, *g.steps)), SOURCE)
    g.add_source_item(SourceItem(
        'pending', 'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
        'File S1 adapter orders, File S3 barcodes, NEBNext kit chemistry and MYbaits capture.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'ligation'))
    return g.require_publishable()


PAGE_FILE = 'rapture.html'


def render_page():
    from chemdraw import panel, protocol_graph_panels
    from page import head, info
    from protocol_views import SequencingReadout, deposited_read_layouts

    graph = protocol_graph()
    plan = graph.sequencing['library']
    adapter = graph.materials['biotin_well_adapter'].state
    return '\n'.join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true">', f'<h1>{TITLE}</h1>',
        '<p>Each sample’s SbfI ends receive a biotinylated adapter carrying an eight-base '
        'well barcode. Pooled plates are sheared, the barcoded RAD tags are pulled down and '
        'released, and a standard NEBNext library adds a plate index. Hybridization capture '
        'then keeps chosen RAD loci. '
        '<a href="https://doi.org/10.1534/genetics.115.183665">Ali et al., <i>Genetics</i> (2016)</a>. '
        '<a href="#sequencing-readout">Jump to the readout</a>.</p>',
        info('INFERRED: the NEBNext adaptor, end preparation and index primer are the standard '
             'vendor chemistry of the named kit, which the study used without modification. '
             'The plate index AGTCAA is plate 1 of File S3. Well A01 is shown.'),
        '<h2>From the SbfI end to the captured library</h2>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(('library', 'sbfi_digest_product'),)),
        '<details><summary>File S1 adapter oligos and published universal primers</summary>',
        panel(adapter.rows(), caption='Well A01 new RAD adapter, File S1: '
              f'5′-{NEWRAD_A01_TOP}-3′ and 5′-{NEWRAD_A01_BOTTOM}-3′.'),
        f'<p>Universal post-capture primers (* phosphorothioate): 5′-{POSTCAP_F_WRITTEN}-3′ and '
        f'5′-{POSTCAP_R_WRITTEN}-3′.</p>',
        '</details>',
        SequencingReadout(
            'library', caption='Captured Rapture library, well-barcode end toward Read 1',
            note='Either read can carry the well barcode and partial SbfI site, depending on '
                 'adaptor orientation. Read 1 here begins GGACAAGCTATGCAGG, as listed for well A01 '
                 'in File S3; the other read starts at a random shear end, used to mark duplicates.'
        ).render(graph),
        '<details><summary>Plate 1 capture archive and read processing</summary>',
        deposited_read_layouts(plan), '<p>' + plan.limitation + '</p>', '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Reserved well stock remains physical', 'well_aliquot_1' in g.terminals, True)
    c('Separate pre-capture sequencing arm retained', 'pre_post_capture_0' in g.terminals, True)
    c('Release acts on the bead-bound fraction', g.steps['release'].inputs[0].material, 'rad_streptavidin_kept')
    c('Released and sequenced library share the well barcode segment',
      [s for s in g.materials['library'].state.segments if s.feature and s.feature.id == 'rapture_well'],
      [WELL])
    root = sources_root() / Path(__file__).resolve().parents[1].name
    archive = Source(root / 'sra-SRR2650312-full.xml', 'Matched Plate 1 RAD Capture archive SRR2650312')
    if have(c, archive, label='Matched Rapture archive'):
        run = ET.parse(archive.path).find(".//RUN[@accession='SRR2650312']")
        c('The Plate 1 capture has two fixed 100-base mates',
          [(item.get('average'), item.get('stdev')) for item in run.findall('Statistics/Read')],
          [('100', '0'), ('100', '0')])
    src = Source(root / 'source_pdf_bcd20f0e5deac0bb8a97.pdf.txt',
                 'Published Genetics article pp. 398–399, final Rapture amplification')
    if have(c, src, label='Locally cached published article'):
        _, _, section = src.path.read_text().partition('The universal primers')
        section, _, _ = section.partition('Sequencing, alignments, and coverage analysis')
        section = section.replace('398\n\nO. A. Ali et al.', '')
        orders = ''.join(section.split())
        c('Whole final capture primers and phosphorothioate marks match publication',
          all(order in orders for order in (POSTCAP_F_WRITTEN, POSTCAP_R_WRITTEN)), True)
    s1 = Source(root / 'oup_genetics.115.183665_files1.xls.txt', 'Published File S1 adapter orders')
    if have(c, s1, label='Published File S1'):
        new_rad = s1.path.read_text().split('## sheet Traditional RAD')[0]
        c('File S1 A01 new RAD adapter transcribed verbatim',
          f'A01\t{NEWRAD_A01_TOP}\t{NEWRAD_A01_BOTTOM}' in new_rad.splitlines(), True)
    s3 = Source(root / 'oup_genetics.115.183665_files3.xls.txt', 'Published File S3 barcodes')
    if have(c, s3, label='Published File S3'):
        rows = [line.split('\t') for line in s3.path.read_text().splitlines()]
        a01 = [r for r in rows if r[:2] == ['1', 'A01']]
        c('File S3 plate 1 A01 plate index and inline read start',
          [(r[4], r[6]) for r in a01], [(PLATE1_INDEX, A01_READ_START)])
    c.report()


if __name__ == '__main__':
    selftest()
