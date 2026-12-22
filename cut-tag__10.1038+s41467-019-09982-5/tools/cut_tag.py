"""Source-owned original2019 bulk CUT&Tag; no shared endpoint recipe."""
from __future__ import annotations
import sys
from dataclasses import replace
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = 'CUT&Tag — original 2019 bulk antibody-tethered tagmentation'
NOTES = '01_cut-tag.html'
SOURCE = '<a href="https://doi.org/10.1038/s41467-019-09982-5">Kaya-Okur et al., <i>Nature Communications</i> (2019)</a>; exact loaded oligos: cited <a href="https://doi.org/10.1101/gr.177881.114">Picelli et al. (2014)</a>; historical author protocol <a href="https://doi.org/10.17504/protocols.io.wnufdew">Version 1 (March 2019)</a>.'
CAVEAT = ('The original bulk PCR uses one shared i5 primer and a different i7 primer for each sample. '
          'The diagram models the full primer family from the cited Buenrostro workbook. '
          'The original bench-top protocol also permits Nextera primers. The article does not report which '
          'v2_Ad1 member served as its universal i5, which v2_Ad2 barcode each sample received, the index '
          'cycles or the sequencing primers loaded. '
          'The same-end fragment examples represent possible products whose yields and fates the study did not measure. '
          'The single-cell workflow uses a separate dual-index design.')

# Picelli2014 Methods explicitly assign these canonical bases to the loaded oligos.
ME_A = nx.S5 + nx.ME
ME_B = nx.S7 + nx.ME
ME_REVERSE = nx.ME_RC
INDEX_FEATURE = feature('sample_index_i7', 'sample_index', 'unknown')
I7 = Segment('sample i7 index (v2_Ad2 barcode not reported per sample)', 'N' * 8, 'cbc',
             placeholder=True, feature=INDEX_FEATURE)
# Source-allowed Buenrostro2015 i7 family: P7 + eight bases + S7 + first7 ME bases.
P7_POOL = Construct((Segment('P7', il.P7, 'p7'), I7,
                     Segment('Buenrostro i7 annealing arm', nx.S7 + nx.ME[:7], 'r2')),
                    name='Buenrostro 2015 v2_Ad2 i7 primer family (one barcode per sample)')

# One fixed v2_Ad1 member across the example bulk pool. The source does not identify it.
AD1_ARM = nx.S5 + nx.ME[:10]
AD2_ARM = nx.S7 + nx.ME[:7]
P5_POOL = Construct((
    Segment('P5', il.P5, 'p5', inferred=True),
    Segment('Shared i5 member', 'N' * 8, 'cbc', placeholder=True, inferred=True),
    Segment('Buenrostro i5 annealing arm', AD1_ARM, 'r1', inferred=True),
), name='Source-allowed Buenrostro i5 family, one shared member')
PCR_SCOPE = ('Conditional Buenrostro v2_Ad1 and v2_Ad2 contacts on the gap-filled A/B fragment. '
             'The cited v1 protocol also allows Nextera primers.')


def paired_end_construct(left, right, *, name):
    """Conditional fragment assembly; adapter identities are explicit local choices."""
    return Construct((Segment('left entry arm', left[:-len(nx.ME)], 's5', inferred=True),
                      Segment('left ME', nx.ME, 'me', inferred=True),
                      role('target-proximal DNA insert'),
                      Segment('right ME reverse complement', nx.ME_RC, 'me', inferred=True),
                      Segment('right entry reverse complement', revcomp(right[:-len(nx.ME)]), 's7', inferred=True)), name=name)


def indexed_library_reference(template):
    anti = Construct(complement_segments(list(template)), name='Opposite strand of the filled A/B fragment')
    sense = PrimerExtension(anti, P5_POOL, len(AD1_ARM), PCR_SCOPE).product()
    indexed = PrimerExtension(sense, P7_POOL, len(AD2_ARM), PCR_SCOPE).product()
    full = PrimerExtension(indexed, P5_POOL, len(AD1_ARM), PCR_SCOPE).product()
    if Construct(complement_segments(list(full))).top().upper() != indexed.top().upper():
        raise ValueError('The reciprocal PCR products must be complementary')
    return Construct([
        replace(part, name=part.name.replace('5′ / ', '').rstrip("'"))
        for part in full
    ], name='INFERRED — P5/P7-ended bulk CUT&Tag library')


FINAL_CAPTION = 'Inferred P5/P7-ended DNA for the A/B fragment class and the cited Buenrostro primer family'
SEQ_PRIMERS = (
    sp.custom('Read 1', 'Nextera Read 1 footprint', nx.READ1_PRIMER,
              'A adapter plus mosaic end; compatible Illumina Nextera contact'),
    sp.custom('Read 2', 'Nextera Read 2 footprint', nx.READ2_PRIMER,
              'B adapter plus mosaic end; compatible Illumina Nextera contact'),
)
SEQUENCING_ENDING = ('The published bulk method reports paired-end Illumina sequencing and gives '
                     '25 × 25 bases as a pooling example. The article does not name the loaded sequencing '
                     'primers or index cycles; the Nextera Read 1 and Read 2 primers match the A/B adapter '
                     'and mosaic-end sites.')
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
        exposed = Segment(f'{arm}-side genomic flank', 'X' * gap, placeholder=True,
                          inferred=True, note='The preceding mosaic end is covalently transferred.')
        parts = [entry, mosaic_end, exposed, interior]
        if arm == 'A':
            sc.strand(arm, parts, label='INFERRED — A-bearing target strand')
        else:
            sc.anneal(arm, parts, to='A', pair=(interior.name, core.name),
                      label='INFERRED — B-bearing opposite strand')
    sc.footer('9-nt gap at each recessed 3′ end', 'A')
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
        state=chromatin_scene('antibody-targeted chromatin', 'antibodies and pA–Tn5 interact noncovalently; each dimer carries A or B adapters in unmeasured combinations'))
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
    same = graph.product('same_end_possibilities', 'INFERRED — A/A and B/B end possibilities (not measured)', MaterialKind.MOLECULAR,
        state=same_end_scene(), inferred=True, source='End-identity possibilities of the declared pool; not measured product frequencies or absolute amplification claims')
    graph.react('tagment', 'INFERRED — fragment-end classes after source-reported targeted tagmentation', StepKind.TAGMENTATION,
                ((targeted, InputRole.TEMPLATE), (retained_adapters, InputRole.STRUCTURAL),
                 (retained_tn5, InputRole.CATALYST), (magnesium, InputRole.CONDITION)), (tagged, same))
    graph.mark_terminal(Terminal(same.id, Disposition.UNRESOLVED,
        'Same-end products are shown explicitly. The study does not measure their abundance or fate; lacking two distinct library ends does not prove that single-primer amplification is impossible.'))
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
    mix = graph.input('pcr_mix', 'NEBNext HiFi 2× PCR Master Mix', MaterialKind.CATALYST)
    pcr_volume = graph.input('pcr_mix_volume', '25 µL master mix with 21 µL DNA and 2 µL of each primer', MaterialKind.CONDITION)
    i5 = graph.input('universal_i5', 'Shared i5 primer (Buenrostro 2015 v2_Ad1 family; the article does not name its member)', MaterialKind.OLIGO,
                     state=P5_POOL, source='Buenrostro2015 MOESM36 v2_Ad1 family; author v1 PCR footnote permits this family')
    i7 = graph.input('barcoded_i7', 'Sample-specific i7 primer (Buenrostro 2015 v2_Ad2 family; per-sample barcode not reported)', MaterialKind.OLIGO, state=P7_POOL,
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
    graph.react('gap_fill', 'Fill the staggered gaps with the PCR mix already present',
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), *reagents, (pcr_volume, InputRole.CONDITION)),
                (filled, *(material for material, _ in carried)), source=pcr_source)
    amplified = graph.product('amplified_library', 'INFERRED — PCR product before bead cleanup', MaterialKind.MOLECULAR, state=amplified_view,
                              inferred=True, source=PCR_SCOPE)
    graph.react('pcr', 'Add P5 and P7 during amplification', StepKind.PCR,
                ((filled, InputRole.TEMPLATE), *carried), (amplified,),
                geometry=PCRGeometry.exact(
                    filled.state,
                    PCRPrimer('Shared i5 primer', i5.state.top(), len(AD1_ARM), inferred=True),
                    PCRPrimer('Sample-specific i7 primer', i7.state.top(), len(AD2_ARM), inferred=True),
                    statement=PCR_SCOPE))
    beads = graph.input('post_pcr_ampure', '1.1× AMPure XP beads, two 80% ethanol washes, 10 mM Tris pH 8.0 elution', MaterialKind.CONDITION)
    library = graph.product('library', amplified_view.name, MaterialKind.LIBRARY, state=amplified_view,
                            inferred=True, source=PCR_SCOPE)
    cleanup_waste = graph.product('post_pcr_waste', 'post-PCR bead supernatant and ethanol washes', MaterialKind.WASTE,
                                  state=molecule('discarded bead fractions', (role('excess primers and material not retained at 1.1× beads; composition not characterized'),)))
    graph.react('post_pcr_cleanup', 'Select the amplified library with AMPure beads', StepKind.CLEANUP,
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
    graph.mark_terminal(Terminal(profile.id, Disposition.QC, 'Recorded DNA size distribution; aliquot volume not reported.'))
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
    graph.sequence(submitted, SequencingPlan(library=submitted.state, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), limitation=SEQUENCING_ENDING,
        deposited_reads=(K562_DEPOSIT,)))
    graph.declare_reviewed_scope(('qc_allocation', 'size_profile_library', analyzer.id, 'measure_tapestation', retained.id), graph.authority)
    graph.declare_reviewed_scope(
        ('activated_cona', 'capture_cells', 'primary_buffer', 'bind_primary',
         'secondary_buffer', 'bind_secondary', 'target_chromatin', 'tagment', 'tagmentation_stop', 'extraction_proteinase_k', 'stop_tagmentation', 'extract_dna', 'gap_fill', 'pcr', 'cells', 'primary_antibody', 'secondary_antibody', 'loaded_adapter_pool', 'pa_tn5', 'load_transposome', 'loaded_transposome', 'targeted_cells', 'unbound_reagents', 'magnesium', 'gapped_ab', 'same_end_possibilities', 'dna_extraction', 'recovered_dna', 'extraction_waste', 'pcr_mix', 'pcr_mix_volume', 'gap_filled', 'universal_i5', 'barcoded_i7', 'amplified_library', 'post_pcr_cleanup', 'post_pcr_ampure', 'post_pcr_waste', 'library'), graph.authority)
    return graph.require_publishable()
