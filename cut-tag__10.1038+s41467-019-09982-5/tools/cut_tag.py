"""Source-owned original2019 bulk CUT&Tag; no shared endpoint recipe."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, panel, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = 'CUT&Tag — original 2019 bulk antibody-tethered tagmentation'
NOTES = '01_cut-tag.html'
SOURCE = '<a href="https://doi.org/10.1038/s41467-019-09982-5">Kaya-Okur et al., <i>Nature Communications</i> (2019)</a>; exact loaded oligos: cited <a href="https://doi.org/10.1101/gr.177881.114">Picelli et al. (2014)</a>; historical author protocol <a href="https://doi.org/10.17504/protocols.io.wnufdew">Version 1 (March 2019)</a>.'
SUMMARY = ("Paired reads map genomic DNA near the antibody target. The original bulk "
           "protocol gives 25 bases per mate as a pooling example. Exact bulk cycles, "
           "index acquisition and loaded primers remain open. The opening recovered DNA "
           "already carries the A/B adapter ends from antibody-tethered pA–Tn5 "
           "tagmentation, shown in the full preparation.")
CAVEAT = ('This page represents the original bulk method, whose PCR uses a universal i5 primer and a uniquely barcoded i7 primer. '
          'The exact universal i5 oligo and choice between the source-allowed Nextera/Buenrostro primer families are not assigned here. '
          'The paper’s separate single-cell method uses 72 i5 and 72 i7 indices. '
          'INFERRED — fragment-end assemblies and possible same-end products below are derived from the two loaded adapter identities; '
          'dimer composition, product frequencies and same-end product fates are not established. '
          'The model follows the published article’s AMPure DNA extraction. Its cited March2019 protocol v1 instead uses phenol/chloroform and ethanol precipitation; these are distinct documented routes, not a claimed publication error.')

# Picelli2014 Methods explicitly assign these canonical bases to the loaded oligos.
ME_A = nx.S5 + nx.ME
ME_B = nx.S7 + nx.ME
ME_REVERSE = nx.ME_RC
INDEX_FEATURE = feature('sample_index_i7', 'sample_index', 'unknown')
I7 = Segment('candidate i7 index; selected member unassigned', 'N' * 8, 'cbc',
             placeholder=True, feature=INDEX_FEATURE)
# Source-allowed Buenrostro2015 i7 family: P7 + eight bases + S7 + first7 ME bases.
P7_POOL = Construct((Segment('P7', il.P7, 'p7'), I7,
                     Segment('Buenrostro i7 annealing arm', nx.S7 + nx.ME[:7], 'r2')),
                    name='source-allowed Buenrostro2015 i7 family; member unassigned')

def paired_end_construct(left, right, *, name):
    """Conditional fragment assembly; adapter identities are explicit local choices."""
    return Construct((Segment('left entry arm', left[:-len(nx.ME)], 's5', inferred=True),
                      Segment('left ME', nx.ME, 'me', inferred=True),
                      role('target-proximal DNA insert'),
                      Segment('right ME reverse complement', nx.ME_RC, 'me', inferred=True),
                      Segment('right entry reverse complement', revcomp(right[:-len(nx.ME)]), 's7', inferred=True)), name=name)

PREAMP_TEMPLATE = paired_end_construct(ME_A, ME_B, name='INFERRED — A/B gap-filled fragment')
_I7_COPY = PrimerExtension(
    PREAMP_TEMPLATE, P7_POOL, len(nx.S7 + nx.ME[:7]),
    "The 3′ end of the source-allowed Buenrostro i7 family pairs to the represented B arm.",
)
TOPOLOGY_PANELS = (
    ("Candidate i7 primer binding",
     panel(_I7_COPY.rows(),
           caption="INFERRED — the Buenrostro i7 primer family can bind the gap-filled B arm. "
                   "The eight-base index lies in the primer's 5′ extension.")),
)
def indexed_library_reference(template):
    return Construct((role('universal i5-derived 5-prime region; configuration unassigned'),
        *template.segments,
        Segment('candidate i7 reverse complement', 'N' * 8, 'cbc', placeholder=True,
                feature=INDEX_FEATURE, inferred=True),
        Segment('P7 reverse complement', il.P7_RC, 'p7', inferred=True)),
        name='INFERRED — bulk CUT&Tag endpoint with source-allowed i7 family')


FINAL_LIBRARY = indexed_library_reference(PREAMP_TEMPLATE)
FINAL_CAPTION = 'INFERRED — conditional A/B-derived endpoint with the cited Buenrostro i7 family. The exact universal i5-derived region, selected i7 member and loaded run primers are unassigned; no dual-variable-index bulk run is implied.'
SEQ_PRIMERS = ()
SEQUENCING_ENDING = 'The published bulk protocol specifies paired-end Illumina sequencing and gives 25 × 25 bases as an economical pooling example. The exact bulk cycle counts and index acquisition remain unassigned. The single-cell 25 × 8 × 8 × 25 run is a separate application.'
SEQUENCING_UNAVAILABLE = 'Exact loaded run-primer oligos and universal-i5 architecture are not declared in this model; PCR-site and run-primer identities are kept separate.'
READ_SPECS = (
    sp.read_spec('Read 1', 'run-specific', 'target-proximal genomic DNA', 'include'),
    sp.read_spec('Read 2', 'run-specific', 'opposite end of target-proximal genomic DNA', 'include'),
)
K562_DEPOSIT = DepositedReadLayout(
    'SRR8383504', (('Read 1', 25), ('Read 2', 25)),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX5193373&rettype=full&retmode=xml',
)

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
    """Two covalent adapter transfers on one selected A/B fragment."""
    sc = Scene()
    core = Segment('genomic duplex interior', 'X' * 24, placeholder=True)
    gap = nx.TAGMENTATION_GAP
    for arm, adapter, tag, interior in (
        ('A', ME_A, 's5', core),
        ('B', ME_B, 's7', complement_segments([core])[0]),
    ):
        entry = Segment(f'{arm} entry', adapter[:-len(nx.ME)], tag, inferred=True)
        mosaic_end = Segment(f'{arm} mosaic end', adapter[-len(nx.ME):], 'me', inferred=True)
        exposed = Segment(f'{arm}-side DNA opposite the gap', 'X' * gap, placeholder=True, inferred=True)
        parts = [entry, mosaic_end, exposed, interior]
        if arm == 'A':
            sc.strand(arm, parts, label='INFERRED — A-bearing target strand')
        else:
            sc.anneal(arm, parts, to='A', pair=(interior.name, core.name),
                      label='INFERRED — B-bearing opposite strand')
        sc.junction(arm, mosaic_end.name, exposed.name, 'Covalent transfer junction')
        sc.mark(arm, exposed.name, 'Opposite strand contains the 9-nt gap')
    sc.note('A', 'The genomic sequence and fragment length vary. Only transferred adapter strands are shown.')
    return sc

def same_end_scene():
    sc = Scene()
    for key, seq in (('AA', ME_A), ('BB', ME_B)):
        state = paired_end_construct(seq, seq, name='INFERRED — ' + key)
        sc.strand(key, list(state), label='INFERRED — ' + key + ' fragment')
    return sc

def oligos():
    return (oligo('Picelli ME-A', [Segment('ME-A', ME_A)]),
            oligo('Picelli ME-B', [Segment('ME-B', ME_B)]),
            oligo('Picelli Tn5MErev', [Segment('MErev', ME_REVERSE)], mods='/5Phos/'))

def protocol_graph():
    graph = ProtocolGraph(TITLE, authority='Kaya-Okur2019 bulk Methods; Picelli2014 oligos; protocols.io wnufdew v1')
    cells = graph.input('cells', 'Washed bulk cells before bead capture', MaterialKind.BIOLOGICAL,
                        state=chromatin_scene('chromatin in bulk cells'), primary=True)
    cona = graph.input('activated_cona', 'Activated Concanavalin A magnetic beads',
                       MaterialKind.SELECTION)
    bead_cells = graph.product('bead_cells', 'ConA-bound cells retained on the magnet',
                               MaterialKind.MOLECULAR, state=cells.state)
    cell_supernatant = graph.product('cell_supernatant', 'Non-retained capture supernatant',
                                     MaterialKind.WASTE)
    graph.react('capture_cells', 'Bind washed cells to ConA beads and remove the supernatant',
                StepKind.AFFINITY_CAPTURE, ((cells, InputRole.TEMPLATE), (cona, InputRole.SELECTION)),
                (bead_cells, cell_supernatant))
    graph.discard(cell_supernatant, 'The bench-top Methods removes the unbound supernatant.')

    primary = graph.input('primary_antibody', 'Target-specific primary antibody', MaterialKind.SELECTION)
    primary_buffer = graph.input('primary_buffer', 'Primary incubation in digitonin Dig-Wash with EDTA',
                                 MaterialKind.CONDITION)
    marked = graph.product('primary_marked', 'Primary-antibody-bound, permeabilized cells on beads',
                           MaterialKind.MOLECULAR)
    primary_waste = graph.product('primary_waste', 'Removed primary incubation liquid', MaterialKind.WASTE)
    graph.react('bind_primary', 'Permeabilize bead-bound cells and bind the primary antibody',
                StepKind.AFFINITY_CAPTURE,
                ((bead_cells, InputRole.TEMPLATE), (primary, InputRole.SELECTION),
                 (primary_buffer, InputRole.CONDITION)), (marked, primary_waste))
    graph.discard(primary_waste, 'The source withdraws this liquid on the magnet.')

    secondary = graph.input('secondary_antibody', 'Secondary antibody for Protein A recruitment',
                            MaterialKind.SELECTION)
    secondary_buffer = graph.input('secondary_buffer', 'Secondary incubation and Dig-Wash',
                                   MaterialKind.CONDITION)
    tether_sites = graph.product('secondary_marked', 'Washed cells with secondary antibody bound',
                                 MaterialKind.MOLECULAR)
    secondary_waste = graph.product('secondary_waste', 'Removed secondary antibody washes',
                                    MaterialKind.WASTE)
    graph.react('bind_secondary', 'Bind secondary antibody and wash',
                StepKind.AFFINITY_CAPTURE,
                ((marked, InputRole.TEMPLATE), (secondary, InputRole.SELECTION),
                 (secondary_buffer, InputRole.CONDITION)), (tether_sites, secondary_waste))
    graph.discard(secondary_waste, 'The source removes unbound antibodies before pA–Tn5 incubation.')

    loading_source = "Kaya-Okur et al. 2019, Methods, Transposome preparation"
    adapters = graph.input('loaded_adapter_pool', 'equimolar preannealed ME-A/ME-B adapter pool',
                           MaterialKind.ADAPTER, state=adapter_pool_scene(),
                           source='Picelli2014 Methods110; Kaya-Okur2019 transposome preparation')
    tn5 = graph.input('pa_tn5', 'Protein A–Tn5 fusion protein',
                      MaterialKind.MOLECULAR, source=loading_source)
    loaded = graph.product('loaded_transposome', 'Preloaded Protein A–Tn5 transposome stock',
                           MaterialKind.MOLECULAR, state=adapters.state, source=loading_source)
    graph.react('load_transposome', 'Assemble the pA–Tn5 and adapter stock before its addition to cells',
                StepKind.BINDING, ((tn5, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL)),
                (loaded,), source=loading_source)
    targeted = graph.product('targeted_cells', 'washed antibody-tethered pA–Tn5 cells', MaterialKind.MOLECULAR,
        state=chromatin_scene('antibody-targeted chromatin', 'antibodies and pA–Tn5 interact noncovalently; dimer adapter pairing unassigned'))
    retained_adapters = graph.product('tethered_adapter_pool', 'Adapter contribution of retained pA–Tn5',
                                      MaterialKind.ADAPTER, state=adapters.state)
    retained_tn5 = graph.product('tethered_pa_tn5', 'Catalyst contribution of retained pA–Tn5',
                                 MaterialKind.CATALYST)
    unbound = graph.product('unbound_reagents', 'unbound pA–Tn5 wash fraction', MaterialKind.WASTE)
    graph.react('target_chromatin', 'Recruit loaded pA–Tn5 and wash before activation', StepKind.BINDING,
                ((tether_sites, InputRole.TEMPLATE), (loaded, InputRole.STRUCTURAL)),
                (targeted, retained_adapters, retained_tn5, unbound))
    graph.discard(unbound, 'The published bulk method washes away unbound pA–Tn5 before activation.')
    magnesium = graph.input('magnesium', 'magnesium activation condition', MaterialKind.CONDITION)
    tagged = graph.product('gapped_ab', 'INFERRED — target-proximal A/B gapped product', MaterialKind.MOLECULAR,
        state=gapped_ab_scene(),
        inferred=True, source='Derived A/B end assignment from the source adapter pool; gap filling explicitly reported in bulk Methods')
    same = graph.product('same_end_possibilities', 'INFERRED — A/A and B/B end possibilities; fates unassigned', MaterialKind.MOLECULAR,
        state=same_end_scene(), inferred=True, source='End-identity possibilities of the declared pool; not measured product frequencies or absolute amplification claims')
    graph.react('tagment', 'INFERRED — fragment-end classes after source-reported targeted tagmentation', StepKind.TAGMENTATION,
                ((targeted, InputRole.TEMPLATE), (retained_adapters, InputRole.STRUCTURAL),
                 (retained_tn5, InputRole.CATALYST), (magnesium, InputRole.CONDITION)), (tagged, same))
    graph.mark_terminal(Terminal(same.id, Disposition.UNRESOLVED,
        'Same-end products are shown explicitly. Their abundance and physical fate are unassigned; absence of both distinct library ends is not proof that single-primer amplification is impossible.'))
    stop = graph.input('tagmentation_stop', 'EDTA and SDS in the published bulk stop reaction',
                       MaterialKind.CONDITION)
    protease = graph.input('extraction_proteinase_k', 'Proteinase K in the same bulk stop reaction',
                           MaterialKind.CATALYST)
    stopped = graph.product('stopped_dna', 'Quenched tagmentation mixture after protease treatment',
                            MaterialKind.MOLECULAR, state=tagged.state)
    graph.react('stop_tagmentation', 'Quench tagmentation and treat with Proteinase K',
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION),
                                     (protease, InputRole.CATALYST)), (stopped,))
    extraction = graph.input('dna_extraction', 'AMPure DNA extraction (published bulk route)', MaterialKind.CONDITION)
    recovered = graph.product('recovered_dna', 'extracted tagmented DNA', MaterialKind.MOLECULAR, state=tagged.state)
    extraction_waste = graph.product('extraction_waste', 'DNA-extraction wash material', MaterialKind.WASTE,
                                     state=molecule('discarded wash fractions', (role('material not recovered with DNA'),)))
    graph.react('extract_dna', 'Recover tagmented DNA by the published AMPure extraction', StepKind.CLEANUP,
                ((stopped, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)), (recovered, extraction_waste))
    graph.discard(extraction_waste, 'The published article withdraws AMPure supernatant and ethanol wash fractions.')
    mix = graph.input('pcr_mix', '25 µL NEBNext HiFi 2× PCR Master Mix in the shared reaction', MaterialKind.CATALYST)
    i5 = graph.input('universal_i5', 'source universal i5 primer; exact oligo unassigned', MaterialKind.OLIGO,
                     state=molecule('universal i5 PCR primer', (role('exact universal i5 oligo unassigned'),)))
    i7 = graph.input('barcoded_i7', 'source-allowed Buenrostro i7 family; member unassigned', MaterialKind.OLIGO, state=P7_POOL,
                     source='Buenrostro2015 MOESM36 indexed Ad2 family; author v1PCR footnote permits this family')
    a_entry, a_me, a_flank, interior = recovered.state.strands['A'].segs
    b_entry, b_me, b_flank, _ = recovered.state.strands['B'].segs
    right_arm = complement_segments((b_entry, b_me, b_flank))
    filled_template = Construct((a_entry, a_me, a_flank, interior, *right_arm),
                                name='INFERRED — A/B gap-filled fragment')
    filled = graph.product('gap_filled', 'INFERRED — gap-filled A/B template', MaterialKind.MOLECULAR,
                            state=filled_template, inferred=True,
                            source='Derived from the retained A/B fragment; original bulk protocol reports gap filling before denaturation')
    amplified_view = indexed_library_reference(filled_template)
    pcr_source = 'Published PMC6488672, CUT&Tag for bench-top application, Methods line 136'
    reagents = ((mix, InputRole.CATALYST), (i5, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL))
    carried = tuple(
        (graph.product(material.id + '_after_fill', material.label, material.kind,
                       state=material.state, source=pcr_source), role_)
        for material, role_ in reagents
    )
    graph.react('gap_fill', 'INFERRED — fill the staggered gaps at 72 °C for 5 min with the PCR mix already present',
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), *reagents),
                (filled, *(material for material, _ in carried)), source=pcr_source)
    amplified = graph.product('amplified_library', 'INFERRED — PCR product before bead cleanup', MaterialKind.MOLECULAR, state=amplified_view,
                              inferred=True, source='Conditional endpoint; source-allowed i7 family with universal-i5 architecture unassigned')
    graph.react('pcr', 'INFERRED — amplify the represented A/B branch in the same tube (article: 98 °C 30 s; 14 cycles 98 °C 10 s / 63 °C 30 s; 72 °C 1 min)', StepKind.PCR,
                ((filled, InputRole.TEMPLATE), *carried), (amplified,),
                geometry=PCRGeometry.single_contact(
                    filled.state,
                    PCRPrimer("Source-allowed Buenrostro i7 family", i7.state.top(),
                              len(nx.S7 + nx.ME[:7]), inferred=True),
                    strand="top",
                    statement="The source-allowed Buenrostro i7 family pairs to the B arm "
                              "on the depicted A/B precursor; the selected i7 member and "
                              "opposite universal i5 contact remain unassigned."))
    beads = graph.input('post_pcr_ampure', '1.1× AMPure XP beads, two 80% ethanol washes, 10 mM Tris pH 8.0 elution', MaterialKind.CONDITION)
    library = graph.product('library', amplified_view.name, MaterialKind.LIBRARY, state=amplified_view,
                            inferred=True, source='Conditional endpoint; source-allowed i7 family with universal-i5 architecture unassigned')
    cleanup_waste = graph.product('post_pcr_waste', 'post-PCR bead supernatant and ethanol washes', MaterialKind.WASTE,
                                  state=molecule('discarded bead fractions', (role('excess primers and material not retained at 1.1× beads; composition not characterized'),)))
    graph.react('post_pcr_cleanup', 'Post-PCR 1.1× AMPure XP clean-up (article bulk Methods)', StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (library, cleanup_waste))
    graph.discard(cleanup_waste, 'The article removes the bead supernatant and ethanol washes and elutes the library in 30 µL Tris.')
    qc_allocation = graph.input('qc_allocation', 'TapeStation analysis portion; volume unreported', MaterialKind.CONDITION)
    qc = graph.product('tapestation_aliquot', 'Library aliquot for TapeStation',
                       MaterialKind.QC, state=amplified_view, inferred=True)
    retained = graph.product('retained_indexed_library', 'Indexed library retained for the sequencing pool',
                             MaterialKind.LIBRARY, state=amplified_view, inferred=True)
    graph.react('size_profile_library', 'Allocate library material to Agilent 4200 TapeStation QC',
                StepKind.SAMPLING, ((library, InputRole.TEMPLATE), (qc_allocation, InputRole.CONDITION)),
                (retained, qc),
                changes_molecule=False)
    analyzer = graph.input('tapestation_analyzer', 'Agilent 4200 TapeStation', MaterialKind.CONDITION)
    profile = graph.product('tapestation_profile', 'Size distribution of the analytical aliquot', MaterialKind.QC)
    graph.react('measure_tapestation', 'Measure the reserved library aliquot on the TapeStation',
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (profile,), changes_molecule=False)
    graph.mark_terminal(Terminal(profile.id, Disposition.QC, 'Recorded DNA size distribution; aliquot volume unassigned.'))
    contribution = graph.product("pool_contribution", "Selected contribution from the retained indexed library",
                                 MaterialKind.LIBRARY, state=retained.state, inferred=retained.inferred)
    remainder = graph.product("pooling_remainder", "Remaining indexed library, if any",
                              MaterialKind.LIBRARY, state=retained.state, inferred=retained.inferred)
    graph.react("allocate_pool_contribution", "Allocate retained indexed library to the sequencing pool",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE),), (contribution, remainder),
                changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred amount and fate remain open."))
    peers = graph.input("other_indexed_libraries", "Other independently indexed libraries",
                        MaterialKind.LIBRARY)
    pooled = graph.product("sequencing_pool", "Pooled indexed libraries for sequencing",
                           MaterialKind.LIBRARY, state=retained.state, inferred=retained.inferred)
    graph.react("pool_libraries", "Mix the indexed library contributions for sequencing",
                StepKind.POOL, ((contribution, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    graph.declare_reviewed_scope(("allocate_pool_contribution", peers.id, "pool_libraries", pooled.id),
                                 "Published PMC6488672 Methods, DNA sequencing and data processing")
    run_source = 'Published PMC6488672 Methods, DNA sequencing and data processing'
    platform = graph.input('illumina_platform', 'Illumina paired-end sequencing platform',
                           MaterialKind.CONDITION, source=run_source)
    submitted = graph.product('submitted_pool', 'Barcoded pool submitted for paired-end sequencing',
                              MaterialKind.LIBRARY, state=pooled.state, inferred=pooled.inferred)
    graph.react('submit_pool', 'Submit the retained barcoded pool for Illumina sequencing',
                StepKind.GENERIC, ((pooled, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, 'submit_pool', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(library=submitted.state,
        acquired_roles=('Read 1', 'Read 2'), limitation=SEQUENCING_UNAVAILABLE,
        deposited_reads=(K562_DEPOSIT,)))
    graph.declare_reviewed_scope(('qc_allocation', 'size_profile_library', analyzer.id, 'measure_tapestation', retained.id), graph.authority)
    graph.declare_reviewed_scope(
        ('activated_cona', 'capture_cells', 'primary_buffer', 'bind_primary',
         'secondary_buffer', 'bind_secondary', 'target_chromatin', 'tagment', 'tagmentation_stop', 'extraction_proteinase_k', 'stop_tagmentation', 'extract_dna', 'gap_fill', 'pcr', 'cells', 'primary_antibody', 'secondary_antibody', 'loaded_adapter_pool', 'pa_tn5', 'load_transposome', 'loaded_transposome', 'targeted_cells', 'unbound_reagents', 'magnesium', 'gapped_ab', 'same_end_possibilities', 'dna_extraction', 'recovered_dna', 'extraction_waste', 'pcr_mix', 'gap_filled', 'universal_i5', 'barcoded_i7', 'amplified_library', 'post_pcr_cleanup', 'post_pcr_ampure', 'post_pcr_waste', 'library'), graph.authority)
    return graph.require_publishable()
