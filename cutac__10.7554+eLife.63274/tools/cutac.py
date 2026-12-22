"""Source-owned CUTAC, with an explicitly conditional in-house adapter branch."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = 'CUTAC — low-salt tethered tagmentation of adjacent accessible DNA'
NOTES = '01_cutac.html'
SOURCE = '<a href="https://doi.org/10.7554/eLife.63274">Henikoff et al., eLife (2020)</a>; author <a href="https://doi.org/10.17504/protocols.io.bmbfk2jn">CUTAC Version2, September2020</a> and <a href="https://doi.org/10.17504/protocols.io.8yrhxv6">in-house pA–Tn5 loading</a> originals.'
SUMMARY = 'Antibodies tether pA(G)–Tn5 near transcription-associated nucleosomes; low-salt activation favors nearby accessible DNA. SDS release and Triton neutralization precede gap filling and PCR in the same tube.'
CAVEAT = ('INFERRED — this molecular branch combines the explicitly cited in-house pA–Tn5 adapter pool with the permitted barcoded Buenrostro PCR family. '
          'The paper also uses commercial pAG–Tn5; its loaded oligos are not assigned here, and the in-house pool is not evidence of their identity. '
          'The detailed protocol permits universal OR barcoded i5; the endpoint below is conditional on the barcoded-i5 option, with selected index members unassigned. '
          'Its explicit instruction is “Do not use Nextera or NEBNext primers.” Canonical adapter sequence names do not override that source-specific primer choice. '
          'The gapped A/B view shows carried transfer strands and canonical Tn5 recesses as a selected geometry. Native nontransfer-strand occupancy and competing product recovery remain unresolved.')


# Author-linked 8yrhxv6 original table assigns these bases to the in-house pool.
ME_A = nx.S5 + nx.ME
ME_B = nx.S7 + nx.ME
ME_REVERSE = nx.ME_RC
I5_FEATURE = feature('sample_index_i5', 'sample_index', 'unknown')
INDEX_FEATURE = feature('sample_index_i7', 'sample_index', 'unknown')
I5 = Segment('i5 index (member per sample not reported)', 'N' * 8, 'cbc', placeholder=True, feature=I5_FEATURE)
P5_POOL = Construct((Segment('P5', il.P5, 'p5'), I5, Segment('Buenrostro i5 annealing arm', nx.S5 + nx.ME[:10], 'r1')), name='Buenrostro barcoded i5 family; optional source branch')
I7 = Segment('i7 index (member per sample not reported)', 'N' * 8, 'cbc',
             placeholder=True, feature=INDEX_FEATURE)
# Source-allowed Buenrostro2015 i7 family: P7 + eight bases + S7 + first7 ME bases.
P7_POOL = Construct((Segment('P7', il.P7, 'p7'), I7,
                     Segment('Buenrostro i7 annealing arm', nx.S7 + nx.ME[:7], 'r2')),
                    name='source-allowed Buenrostro2015 i7 family; member per sample not reported')

def paired_end_construct(left, right, *, name):
    """Conditional fragment assembly; adapter identities are explicit local choices."""
    return Construct((Segment('left entry arm', left[:-len(nx.ME)], 's5', inferred=True),
                      Segment('left ME', nx.ME, 'me', inferred=True),
                      role('target-proximal DNA insert'),
                      Segment('right ME reverse complement', nx.ME_RC, 'me', inferred=True),
                      Segment('right entry reverse complement', revcomp(right[:-len(nx.ME)]), 's7', inferred=True)), name=name)

PREAMP_TEMPLATE = paired_end_construct(ME_A, ME_B, name='INFERRED — A/B gap-filled fragment')
FINAL_LIBRARY = Construct((Segment('P5', il.P5, 'p5', inferred=True),
    Segment('candidate i5', 'N' * 8, 'cbc', placeholder=True, feature=I5_FEATURE, inferred=True),
    *PREAMP_TEMPLATE.segments,
    Segment('candidate i7 reverse complement', 'N' * 8, 'cbc', placeholder=True, feature=INDEX_FEATURE, inferred=True),
    Segment('P7 reverse complement', il.P7_RC, 'p7', inferred=True)),
    name='INFERRED — in-house A/B product with barcoded Buenrostro i5/i7')
FINAL_CAPTION = 'INFERRED — conditional in-house A/B branch and permitted barcoded-i5/Buenrostro-i7 family. The source also allows universal i5 and commercial pAG–Tn5; no sample-specific primer assignment or commercial oligo identity is implied.'
SEQ_PRIMERS = ()
SEQUENCING_ENDING = 'The original article reports paired-end sequencing on an Illumina HiSeq2500 Turbo flow cell; read lengths and index acquisition are unassigned. The represented PCR primer family contains an 8-base i7 index and includes barcoded and universal i5 options.'
SEQUENCING_UNAVAILABLE = 'The article reports paired-end sequencing on an Illumina HiSeq 2500 two-lane Turbo flow cell. The standard Nextera Read 1 and Read 2 primers (Illumina adapter sequences) match the Buenrostro arms; they are drawn as inferred vendor chemistry. The article does not report cycle counts or whether index reads were acquired. The 60-base threshold concerns adapter trimming of the GEO datasets.'
READ_USES = {"Read 1": "include", "Read 2": "include"}
READ_SPECS = (
    sp.read_spec("Read 1", "not reported", "One end of an accessible genomic fragment", READ_USES["Read 1"]),
    sp.read_spec("Read 2", "not reported", "Opposite end of the same fragment", READ_USES["Read 2"]),
)
READ_SPECS_NOTE = (
    "The study reports end-to-end alignment of the two mates as a concordant fragment. "
    "The 10–700-base bounds apply to aligned fragment spans. Adapter trimming at the "
    "60-base threshold applies to the downloaded comparison datasets."
)


def pcr_geometry(template=PREAMP_TEMPLATE):
    return PCRGeometry.exact(template,
        PCRPrimer('Buenrostro i5 family', P5_POOL.top(), anneal_nt=len(nx.S5) + 10),
        PCRPrimer('Buenrostro i7 family', P7_POOL.top(), anneal_nt=len(nx.S7) + 7),
        statement='INFERRED — exact inward binding of the source custom PCR arms on the conditional in-house A/B gap-filled template; index members per sample are not reported.')

def adapter_pool_scene():
    sc = Scene()
    for name, seq, tag in (('A', ME_A, 's5'), ('B', ME_B, 's7')):
        core = name + ' mosaic end'
        sc.strand(name, [Segment(name + ' single-strand entry', seq[:-len(nx.ME)], tag),
                         Segment(core, nx.ME, 'me')], label='source ME-' + name)
        sc.anneal(name + '_rev', [Segment(name + ' ME reverse', ME_REVERSE, 'me')],
                  to=name, pair=(name + ' ME reverse', core), label='source phosphorylated MErev', mod5='/5Phos/')
    return sc

def chromatin_scene(label, note=''):
    sc = molecule(label, (role('chromatin DNA'),))
    if note: sc.note('molecule', note)
    return sc

def gapped_ab_scene():
    """A selected in-house product, showing the transferred strands and their recesses."""
    insert = role('paired genomic interval', inferred=True)
    genomic_end = 'X' * nx.TAGMENTATION_GAP
    scene = Scene()
    scene.strand('left_transfer', [
        Segment('transferred A adapter', ME_A, 's5', inferred=True),
        Segment('left genomic overhang', genomic_end, placeholder=True, inferred=True),
        insert,
    ], label='INFERRED — representative strand with transferred A end', mod3='recessed OH')
    opposite_insert, = complement_segments((insert,))
    scene.anneal('right_transfer', [
        Segment('transferred B adapter', ME_B, 's7', inferred=True),
        Segment('right genomic overhang', genomic_end, placeholder=True, inferred=True),
        opposite_insert,
    ], to='left_transfer', pair=(opposite_insert.name,insert.name),
                 unpaired=(opposite_insert.name,),
                 label='INFERRED — representative strand with transferred B end',
                 mod3='recessed OH')
    return scene


def same_end_scene():
    sc = Scene()
    for key, seq in (('AA', ME_A), ('BB', ME_B)):
        state = paired_end_construct(seq, seq, name='INFERRED — ' + key)
        sc.strand(key, list(state), label='INFERRED — ' + key + ' fragment')
    return sc

def oligos():
    return (oligo('in-house ME-A', [Segment('ME-A', ME_A)]),
            oligo('in-house ME-B', [Segment('ME-B', ME_B)]),
            oligo('in-house Tn5MErev', [Segment('MErev', ME_REVERSE)], mods='/5Phos/'))

def protocol_graph():
    graph = ProtocolGraph(TITLE, authority='Henikoff2020 Methods; bmbfk2jn Version2; in-house loading8yrhxv6; custom Buenrostro2015 PCR family')
    cells = graph.input('cells', 'prepared, ConA-bound nuclei', MaterialKind.BIOLOGICAL,
                         state=chromatin_scene('chromatin in prepared cells'), primary=True)
    primary = graph.input('primary_antibody', 'target-specific primary antibody', MaterialKind.SELECTION)
    secondary = graph.input('secondary_antibody', 'appropriate secondary antibody for Protein A recruitment', MaterialKind.SELECTION)
    loaded = graph.input('pa_tn5_stock', 'In-house adapter-loaded Protein A–Tn5 complex',
                         MaterialKind.MOLECULAR, state=adapter_pool_scene(),
                         source='Author-linked 8yrhxv6 original loading table; in-house branch only')
    targeted = graph.product('targeted_cells', 'washed antibody-tethered pA–Tn5 cells', MaterialKind.MOLECULAR,
        state=chromatin_scene('antibody-targeted chromatin', 'antibodies and pA–Tn5 interact noncovalently; the A/B composition of individual Tn5 dimers is not reported'))
    adapters = graph.product('loaded_adapter_pool', 'ME-A/ME-B contribution retained in the tethered complex',
                             MaterialKind.ADAPTER, state=loaded.state)
    tn5 = graph.product('pa_tn5', 'Catalytic contribution retained in the tethered complex',
                        MaterialKind.CATALYST)
    unbound = graph.product('unbound_reagents', 'unbound antibody and pA–Tn5', MaterialKind.WASTE,
                            state=molecule('wash material', (role('unbound targeting reagents'),)))
    graph.react('target_chromatin', 'Bind antibodies and adapter-loaded pA–Tn5; wash', StepKind.AFFINITY_CAPTURE,
                ((cells, InputRole.TEMPLATE), (primary, InputRole.SELECTION), (secondary, InputRole.SELECTION),
                 (loaded, InputRole.STRUCTURAL)), (targeted, adapters, tn5, unbound))
    graph.discard(unbound, 'The CUTAC detailed method washes away unbound antibodies and pA–Tn5 before activation.')
    magnesium = graph.input('magnesium', 'source low-salt magnesium activation option', MaterialKind.CONDITION)
    tagged = graph.product('gapped_ab', 'INFERRED — target-proximal A/B gapped product', MaterialKind.MOLECULAR,
        state=gapped_ab_scene(),
        inferred=True, source='Derived A/B end assignment from the source adapter pool; gap filling explicitly reported in CUTAC Methods')
    same = graph.product('same_end_possibilities', 'INFERRED — A/A and B/B same-end fragments (abundance not reported)', MaterialKind.MOLECULAR,
        state=same_end_scene(), inferred=True, source='End-identity possibilities of the declared pool; not measured product frequencies or absolute amplification claims')
    graph.react('tagment', 'INFERRED — fragment-end classes after source-reported low-salt CUTAC tagmentation', StepKind.TAGMENTATION,
                ((targeted, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST), (magnesium, InputRole.CONDITION)), (tagged, same))
    graph.mark_terminal(Terminal(same.id, Disposition.UNRESOLVED,
        'Same-end fragments carry two copies of one adapter, so only one of the two indexed primers can copy them; any product carries P5 or P7 at both ends and lacks the P5/P7 pair used for paired-end clustering. The CUTAC sources do not report how many fragments fall in these classes or whether they are removed before sequencing.'))
    taps = graph.input('taps_edta_wash', '50 µL 10 mM TAPS pH 8.5, 0.2 mM EDTA bead wash', MaterialKind.CONDITION)
    washed = graph.product('washed_beads', 'bead-bound tagmented chromatin after TAPS wash', MaterialKind.MOLECULAR, state=tagged.state)
    taps_waste = graph.product('tagmentation_liquid', 'removed tagmentation solution and TAPS wash', MaterialKind.WASTE,
                               state=molecule('withdrawn liquid', (role('tagmentation solution and wash; composition not characterized'),)))
    graph.react('taps_wash', 'Chill, magnetize, remove liquid and wash beads in TAPS/EDTA', StepKind.CLEANUP,
                ((tagged, InputRole.TEMPLATE), (taps, InputRole.CONDITION)), (washed, taps_waste))
    graph.discard(taps_waste, 'Article Methods and bmbfk2jn steps35–36 withdraw the tagmentation liquid and the TAPS wash.')
    release = graph.input('sds_release', 'SDS and TAPS release solution', MaterialKind.CONDITION)
    sds_released = graph.product('sds_released_dna', 'Released DNA in SDS before neutralization',
                                 MaterialKind.MOLECULAR, state=tagged.state)
    graph.react('release_dna', 'Release tagmented DNA with SDS at 58 °C', StepKind.DEPROTEINIZATION,
                ((washed, InputRole.TEMPLATE), (release, InputRole.CONDITION)), (sds_released,))
    triton = graph.input('triton_neutralizer', 'Triton X-100 to neutralize SDS', MaterialKind.CONDITION)
    recovered = graph.product('released_dna', 'Released tagmented DNA in neutralized reaction',
                              MaterialKind.MOLECULAR, state=sds_released.state)
    graph.react('neutralize_sds', 'Neutralize SDS before direct PCR', StepKind.QUENCHING,
                ((sds_released, InputRole.TEMPLATE), (triton, InputRole.CONDITION)), (recovered,),
                changes_molecule=False)
    graph.declare_reviewed_scope(('triton_neutralizer', 'neutralize_sds'), SOURCE)
    mix = graph.input('pcr_mix', 'NEBNext 2X PCR Master Mix (non-hot-start)', MaterialKind.CATALYST)
    i5 = graph.input('barcoded_i5', 'Buenrostro barcoded i5 option; member per sample not reported', MaterialKind.OLIGO,
                     state=P5_POOL, source='bmbfk2jn PCR universal OR barcoded i5; represented barcoded branch uses original Buenrostro family')
    i7 = graph.input('barcoded_i7', 'source-allowed Buenrostro i7 family; member per sample not reported', MaterialKind.OLIGO, state=P7_POOL,
                     source='Buenrostro2015 MOESM36 indexed Ad2 family; CUTAC Version2 explicitly requires custom family, excludes Nextera/NEBNext primers')
    pcr_inputs = ((i5, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL), (mix, InputRole.CATALYST))
    pcr_source = 'Published eLife v2 Methods, Library preparation and sequencing; CUTAC Version 2 gap fill and PCR'
    left = recovered.state.strands['left_transfer'].segs
    right_end = recovered.state.strands['right_transfer'].segs[:2]
    filled_template = Construct((*left, *complement_segments(right_end)),
                                name='INFERRED — A/B gap-filled fragment')
    filled = graph.product('gap_filled', 'INFERRED — gap-filled A/B template', MaterialKind.MOLECULAR,
                           state=filled_template, inferred=True, source=pcr_source)
    carried = tuple(
        (graph.product(material.id + '_after_fill', material.label + ' carried from gap fill',
                       material.kind, state=material.state, source=pcr_source), reagent_role)
        for material, reagent_role in pcr_inputs
    )
    graph.react('gap_fill', 'INFERRED — gap-fill the retained A/B preparation (58 °C 5 min, 72 °C 5 min)',
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), *pcr_inputs),
                (filled, *(material for material, _ in carried)), source=pcr_source)
    geometry = pcr_geometry(filled.state)
    amplified = pcr_product(geometry, i5.state, i7.state, name=FINAL_LIBRARY.name,
                            whole_placeholders=True)
    library = graph.product('library', amplified.name, MaterialKind.LIBRARY, state=amplified,
                            inferred=True, source='Conditional in-house A/B and custom barcoded-i5/i7 endpoint')
    graph.react('pcr', 'INFERRED — amplify the checked A/B branch in the same reaction '
                '(98 °C 30 s; 12 cycles of 98 °C 10 s and 60 °C 10 s)',
                StepKind.PCR, ((filled, InputRole.TEMPLATE), *carried), (library,),
                geometry=geometry, source=pcr_source)
    cleanup_source = "Published eLife v2 Methods, Library preparation and sequencing; CUTAC Version 2 steps 42–49"
    clean = graph.input('spri_cleanup', '65 µL (1.3 volumes) SPRI bead slurry', MaterialKind.SELECTION)
    bound = graph.product('spri_bound_library', 'DNA retained on the magnetic bead fraction',
                          MaterialKind.MOLECULAR, state=library.state)
    supernatant = graph.product('spri_binding_waste', 'Separated SPRI supernatant', MaterialKind.WASTE)
    graph.react('bind_library_cleanup', 'Capture amplified library DNA on beads', StepKind.CLEANUP,
                ((library, InputRole.TEMPLATE), (clean, InputRole.SELECTION)), (bound, supernatant),
                changes_molecule=False, source=cleanup_source)
    graph.discard(supernatant,'The bead fraction continues to the ethanol washes.')
    rinse = graph.input('spri_ethanol', 'Two 80% ethanol washes', MaterialKind.CONDITION,
                        source=cleanup_source)
    washed_dna = graph.product('spri_washed_library', 'Washed bead fraction retaining library DNA',
                               MaterialKind.MOLECULAR,state=bound.state)
    rinse_waste = graph.product('spri_ethanol_waste','Removed ethanol washes',MaterialKind.WASTE)
    graph.react('wash_library_beads','Wash retained library DNA on beads',StepKind.CLEANUP,
                ((bound,InputRole.TEMPLATE),(rinse,InputRole.CONDITION)),(washed_dna,rinse_waste),
                changes_molecule=False,source=cleanup_source)
    graph.discard(rinse_waste,'The magnetic bead fraction continues to aqueous elution.')
    workup = graph.input('spri_wash_elution', 'Published 20 µL low-TE elution',
                         MaterialKind.CONDITION, source=cleanup_source)
    ready = graph.product('sequencing_library', amplified.name, MaterialKind.LIBRARY, state=amplified, inferred=True)
    wash = graph.product('pcr_cleanup_wash', 'Residual magnetic beads after aqueous elution', MaterialKind.WASTE)
    graph.react('cleanup_library', 'Elute the washed library DNA and transfer the aqueous fraction',
                StepKind.CLEANUP, ((washed_dna, InputRole.TEMPLATE), (workup, InputRole.CONDITION)), (ready, wash),
                changes_molecule=False, source=cleanup_source)
    graph.discard(wash, 'The eluate is separated from the bead fraction before sampling for QC.')
    graph.declare_reviewed_scope(('bind_library_cleanup',rinse.id,'wash_library_beads',workup.id),cleanup_source)
    graph.annotate(SourceDiscrepancy(
        "cleanup_library", "Published article and detailed protocol list different eluents",
        (SourceClaim("eLife Methods, Library preparation and sequencing",
                     "20 µL 1 mM Tris-HCl pH 8 with 0.1 mM EDTA"),
         SourceClaim("CUTAC Version 2, step 47", "22 µL 10 mM Tris-HCl pH 8")),
        "The selected graph uses the eluent specified in the published article.",
        "The detailed protocol supports magnetic recovery and ethanol wash order.",
        "The exact sample-specific workup outside the published article remains open."))
    qc_sample = graph.input('qc_sample_volume', '2 µL of eluate for TapeStation', MaterialKind.CONDITION)
    qc = graph.product('tapestation_aliquot', 'Library aliquot for TapeStation size and concentration QC',
                       MaterialKind.QC, state=amplified, inferred=True)
    retained = graph.product('retained_indexed_library', 'Indexed library retained for sequencing pool',
                             MaterialKind.LIBRARY, state=amplified, inferred=True)
    graph.react('sample_library_qc', 'Take 2 µL for Agilent 4200 TapeStation QC', StepKind.SAMPLING,
                ((ready, InputRole.TEMPLATE), (qc_sample, InputRole.CONDITION)), (retained, qc),
                changes_molecule=False)
    finishing_source = "Henikoff et al. 2020, eLife 63274 v2, Results and Library preparation and sequencing"
    analyzer = graph.input("tapestation_analyzer", "Agilent 4200 TapeStation",
                           MaterialKind.CONDITION, source=finishing_source)
    profile = graph.product("tapestation_profile", "Library fragment-size and concentration assessment",
                            MaterialKind.QC)
    pool_measurement = graph.product("pool_concentration", "TapeStation concentration estimate for pooling",
                                     MaterialKind.CONDITION)
    graph.react("measure_tapestation", "Assess the withdrawn library sample by TapeStation",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (profile, pool_measurement), changes_molecule=False, source=finishing_source)
    graph.mark_terminal(Terminal(profile.id, Disposition.QC, "Independent analytical material."))
    graph.declare_reviewed_scope((analyzer.id, "measure_tapestation"), finishing_source)
    other = graph.input("other_indexed_libraries", "Other independently indexed CUTAC libraries",
                        MaterialKind.LIBRARY, source=finishing_source)
    pooled = graph.product("sequencing_pool", "Pool of selected indexed CUTAC libraries",
                           MaterialKind.LIBRARY,state=retained.state,inferred=retained.inferred)
    graph.react("pool_libraries", "Combine independently indexed production libraries",
                StepKind.POOL, ((retained, InputRole.TEMPLATE), (other, InputRole.TEMPLATE),
                                 (pool_measurement, InputRole.CONDITION)), (pooled,),
                changes_molecule=False,source=finishing_source)
    pool_beads = graph.input("pool_cleanup_beads", "SPRI beads for source pooled cleanup",
                             MaterialKind.SELECTION,source=finishing_source)
    cleaned = graph.product("cleaned_pool", "Recovered sequencing pool",
                            MaterialKind.LIBRARY,state=pooled.state,inferred=pooled.inferred)
    excluded = graph.product("pool_cleanup_waste", "Physically excluded workup fractions",MaterialKind.WASTE)
    graph.react("recover_pool", "Recover the selected pool after bead cleanup",
                StepKind.CLEANUP,((pooled,InputRole.TEMPLATE),(pool_beads,InputRole.SELECTION)),
                (cleaned,excluded),changes_molecule=False,source=finishing_source)
    graph.discard(excluded,"Outside the recovered sequencing pool.")
    dilution_source = "Henikoff et al. 2020, eLife 63274 v2, Results, at-home library workup"
    dilution = graph.input("submission_diluent", "Diluent for sequencing-core submission; composition unassigned",
                           MaterialKind.CONDITION, source=dilution_source)
    diluted = graph.product("diluted_pool", "Recovered sequencing pool after submission dilution",
                            MaterialKind.LIBRARY, state=cleaned.state, inferred=cleaned.inferred)
    graph.react("dilute_pool", "Dilute the recovered pool as described for at-home submission",
                StepKind.GENERIC, ((cleaned, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=dilution_source)
    graph.declare_reviewed_scope((dilution.id, "dilute_pool"), dilution_source)
    platform = graph.input("hiseq_2500", "Illumina HiSeq 2500, 2-lane Turbo flow cell",
                           MaterialKind.CONDITION,source=finishing_source)
    loaded = graph.product("loaded_pool", "Recovered CUTAC pool presented for sequencing",
                           MaterialKind.LIBRARY,state=cleaned.state,inferred=cleaned.inferred)
    graph.react("load_pool", "Present the recovered pool for sequencing",
                StepKind.GENERIC,((diluted,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),
                (loaded,),changes_molecule=False,source=finishing_source)
    graph.declare_reviewed_scope((other.id,"pool_libraries",pool_beads.id,"recover_pool",
                                  platform.id,"load_pool",loaded.id),finishing_source)
    graph.sequence(loaded, SequencingPlan(library=loaded.state,
        primers=(sp.NEXTERA['R1'], sp.NEXTERA['R2']),
        acquired_roles=tuple(READ_USES), read_uses=READ_USES, limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(('qc_sample_volume', 'sample_library_qc', retained.id), graph.authority)
    graph.declare_reviewed_scope(
        ('target_chromatin', 'tagment', 'release_dna', 'gap_fill', 'pcr', 'cleanup_library', 'cells', 'primary_antibody', 'secondary_antibody', 'pa_tn5_stock', 'loaded_adapter_pool', 'pa_tn5', 'targeted_cells', 'unbound_reagents', 'magnesium', 'gapped_ab', 'same_end_possibilities', 'taps_wash', 'washed_beads', 'tagmentation_liquid', 'taps_edta_wash', 'sds_release', 'released_dna', 'pcr_mix', 'gap_filled', 'barcoded_i5', 'barcoded_i7', 'library', 'spri_cleanup', 'sequencing_library', 'pcr_cleanup_wash'), graph.authority)
    return graph.require_publishable()
