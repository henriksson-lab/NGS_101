"""Private source-qualified iSeq graph for the two mouse brain libraries."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))

from adapter_ligation import reported_adapter_end
from chemdraw import (
    Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel,
)
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from illumina import P5, P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as M, ProtocolGraph, SequencingPlan,
    DetailView, SourceClaim, SourceDiscrepancy, SourceItem, StepKind as K, Terminal,
)
from protocol_model import role

PAGE_FILE = 'iseq.html'
TITLE = 'iSeq'
AUTHORITY = 'Cattenoz et al., RNA (2013), Results p. 259 and Methods p. 266.'
SMALL_RNA = 'Illumina TruSeq Small RNA 15004197 Rev. A, pp. 10–11 and 17–24.'
TRUSEQ_RNA = 'Illumina TruSeq RNA 15008136 Rev. A, pp. 36–64.'
READ_LAYOUT = {'Read 1': 65, 'Read 2': 65}
RA5 = TRUSEQ_SMALL_RNA_RA5.replace('T', 'U')
RA3 = TRUSEQ_SMALL_RNA_RA3
RTP = 'G' + revcomp(RA3)
RP1 = P5 + TRUSEQ_SMALL_RNA_RA5[:21]
RPI_INDEX = feature('iseq_i7', 'sample_index', 'unknown')


def strand(label, *parts, junction=None):
    state = Scene()
    state.strand('molecule', parts or [role(label)], label=label)
    if junction:
        state.junction('molecule', *junction)
    return state


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY)

    def operation(key, label, kind, template, *inputs, state=None, source=None,
                  reason='', geometry=None, output_kind=M.MOLECULAR):
        output = g.product(key + '_product', label, output_kind,
                           state=state if state is not None else strand(label), source=source)
        g.react(key, label, kind, ((template, R.TEMPLATE), *inputs), (output,),
                source=source, reason=reason, geometry=geometry)
        return output

    def reagent(key, label, kind, role_, *, state=None, source=None):
        return g.input(key, label, kind, state=state, source=source), role_

    def aliquot(key, label, template):
        used = g.product(key + '_used', label, M.MOLECULAR, state=template.state)
        remainder = g.product(key + '_remainder', 'Possible remaining stock', M.MOLECULAR,
                              state=template.state)
        g.react(key, label, K.SPLIT, ((template, R.TEMPLATE),), (used, remainder))
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'Remaining stock and later handling are unassigned.'))
        return used

    total = g.input('rna', '30 µg mouse brain total RNA', M.BIOLOGICAL,
                    state=strand('Total RNA'), primary=True)
    figure1 = 'Cattenoz et al., published Figure 1 and Results: The iSeq protocol'
    oxidation = reagent('terminal_oxidation_reagent', 'RNA 3′-end oxidant; exact stock unresolved',
                         M.CONDITION, R.CONDITION, source=figure1)
    oxidized = operation('oxidize_rna_end', 'Oxidize the terminal RNA ribose',
                         K.CHEMICAL_CONVERSION, total, oxidation,
                         state=strand('RNA before labeling', role('RNA backbone'),
                                      role('Oxidized terminal ribose')), source=figure1)
    tag = reagent('biotin', 'Biotin-11 labeling reagent', M.MOLECULAR, R.STRUCTURAL,
                  source=figure1)
    labeling = reagent('biotinylation_conditions', 'Source labeling conditions',
                       M.CONDITION, R.CONDITION, source=figure1)
    tagged = operation('tag_rna', 'Attach biotin to the oxidized RNA 3′ end',
                       K.CHEMICAL_CONVERSION, oxidized, tag, labeling,
                       state=strand('RNA before glyoxal treatment', role('RNA backbone'),
                                    role('Biotin-bearing 3′ end')), source=figure1)
    mask = reagent('glyoxal_borate', 'Glyoxal and boric acid', M.CONDITION, R.CONDITION)
    protected = operation('protect_g', 'Protect guanosines with glyoxal and borate',
                          K.CHEMICAL_CONVERSION, tagged, mask)
    beads = reagent('streptavidin', 'Streptavidin magnetic beads', M.SELECTION, R.SELECTION)
    captured = operation('bind', 'Immobilize tagged RNA on streptavidin beads', K.BINDING, protected, beads)
    nuclease = reagent('rnase_t1', 'RNase T1', M.CATALYST, R.CATALYST)
    i_region = strand('Representative released I-RNA',
                      role('Unassigned RNA sequence'), role('3′ terminal inosine'))
    released = g.product('released', 'I-RNA: collected released RNA', M.MOLECULAR,
                         state=i_region)
    bead_retained = g.product('retained', 'Residual RNA on capture beads', M.MOLECULAR,
                              state=strand('Bead-retained RNA with original 3′ biotin tag'))
    g.react('cleave', 'RNase T1 cleaves accessible sites and releases the I-RNA fraction',
            K.DIGESTION, ((captured, R.TEMPLATE), nuclease), (released, bead_retained))
    precipitation = reagent('i_precipitation_conditions', 'Reported I-RNA precipitation',
                             M.CONDITION, R.CONDITION)
    i_pellet = g.product('i_precipitated_rna', 'Precipitated I-RNA from the released fraction',
                         M.MOLECULAR, state=i_region)
    i_supernatant = g.product('i_precipitation_supernatant', 'Supernatant outside the RNA pellet',
                               M.WASTE)
    g.react('i_precipitate', 'Recover the released I-RNA by precipitation', K.CLEANUP,
            ((released, R.TEMPLATE), precipitation), (i_pellet, i_supernatant),
            changes_molecule=False, source='Cattenoz et al., Results p. 258, The iSeq protocol')
    g.discard(i_supernatant, 'Outside the recovered I-RNA fraction.')
    formamide = reagent('formamide', 'Formamide', M.CONDITION, R.CONDITION)
    eluted = operation('elute', 'Elute the separate B-RNA fraction with formamide',
                       K.EXTRACTION, bead_retained, formamide)
    heat = reagent('heat', 'Heat to remove glyoxal', M.CONDITION, R.CONDITION)
    i_uncapped = operation('i_deprotect', 'Remove glyoxal from the I-RNA fraction',
                           K.CHEMICAL_CONVERSION, i_pellet, heat, state=i_region)
    b_input = operation('b_deprotect', 'Remove glyoxal from the B-RNA fraction',
                        K.CHEMICAL_CONVERSION, eluted, heat)
    tap = reagent('tap', 'TAP', M.CATALYST, R.CATALYST)
    decapped = operation('decap', 'Remove cap-like 5′ modifications', K.CHEMICAL_CONVERSION,
                         i_uncapped, tap, state=i_uncapped.state)
    pnk = reagent('pnk', 'PNK', M.CATALYST, R.CATALYST)
    insert = role('I-RNA insert upstream of the cleavage site')
    terminal_i = role('Selected 3′ terminal inosine')
    i_input = operation('repair', 'Repair the I-RNA termini with PNK', K.END_REPAIR,
                        decapped, pnk, state=strand('Selected repaired I-RNA', insert, terminal_i))
    i_input = aliquot('i_aliquot', 'Use 200 ng of repaired I-RNA', i_input)

    ra3 = Segment('TruSeq RA3', RA3)
    ra5 = Segment('TruSeq RA5', RA5)
    for key, adapter, end in (('ra3', ra3, '5-prime'), ('ra5', ra5, '3-prime')):
        seq = adapter.top
        tip, body = (seq[:1], seq[1:]) if end == '5-prime' else (seq[-1:], seq[:-1])
        geometry = reported_adapter_end(
            adapter.name, kind='single-strand', polarity=end, terminal_sequence=tip,
            body_sequence=body, substrate_scenes=(i_input.state,),
            statement='Kit-defined ligating end; accession-specific terminal modifications remain unassigned.')
        stock = reagent(key, adapter.name, M.ADAPTER, R.STRUCTURAL,
                        state=geometry.scenes[0], source=SMALL_RNA)
        ligase = reagent(key + '_ligase', 'TruSeq RNA ligase preparation', M.CATALYST,
                          R.CATALYST, source=SMALL_RNA)
        retained = i_input.state.strands['molecule'].segs
        if key == 'ra3':
            product = strand('Kit-defined RNA ligation product', *retained, adapter,
                             junction=(retained[-1].name, adapter.name, '3′ adapter junction'))
        else:
            product = strand('Kit-defined RNA ligation product', adapter, *retained,
                             junction=(adapter.name, retained[0].name, '5′ adapter junction'))
            product.junction('molecule', retained[-2].name, retained[-1].name,
                             'Retained 3′ adapter junction')
        i_input = operation(key + '_ligate', 'Ligate ' + adapter.name, K.LIGATION,
                            i_input, stock, ligase, source=SMALL_RNA,
                            state=product, geometry=geometry)

    rtp_contact = Segment('RTP paired 3′ portion', RTP[1:])
    rtp_overhang = Segment('RTP 5′ leader', RTP[:1])
    rt = reagent('irt', 'TruSeq RTP', M.OLIGO, R.STRUCTURAL,
                 state=strand('RTP', rtp_overhang, rtp_contact), source=SMALL_RNA)
    priming_conditions = reagent('irt_annealing', 'TruSeq RTP heating and rapid cooling',
                                 M.CONDITION, R.CONDITION, source=SMALL_RNA)
    primed_view = strand('Representative adapter-ligated I-RNA',
                         *i_input.state.strands['molecule'].segs)
    primed_view.anneal('rtp', [rtp_overhang, rtp_contact], to='molecule',
                       pair=(rtp_contact.name, ra3.name), label='RTP bound to RA3')
    primed = operation('i_prime', 'Anneal RTP to the 3′ adapter before reverse transcription',
                       K.HYBRIDIZATION, i_input, rt, priming_conditions,
                       state=primed_view, source=SMALL_RNA)
    rt_enzyme = reagent('irt_enzyme', 'Reverse transcriptase', M.CATALYST, R.CATALYST, source=SMALL_RNA)
    i_copy = operation('i_copy', 'Reverse-transcribe the adapter-ligated RNA', K.REVERSE_TRANSCRIPTION,
                       primed, (primed, R.SELF_PRIMER), rt_enzyme, source=SMALL_RNA,
                       state=strand('Representative cDNA',
                                    Segment('TruSeq RTP', RTP),
                                    Segment('DNA opposite terminal inosine', 'C', inferred=True),
                                    role('Copied I-RNA upstream of the cleavage site'),
                                    Segment('RA5-derived cDNA', revcomp(TRUSEQ_SMALL_RNA_RA5))))
    rp1 = Construct([Segment('RP1', RP1)], name='TruSeq RP1')
    rpi = strand('TruSeq RPI family', Segment('P7', P7),
                 role('Six-base index choice', molecular_feature=RPI_INDEX),
                 Segment('RPI common arm', TRUSEQ_SMALL_RNA_PCR_ARM))
    first_contact = StrandPCRGeometry(
        i_copy.state, (PCRStrandContact('molecule', 'i_forward', rp1, len(RP1) - len(P5)),),
        'The kit RP1 pairs on the retained representative cDNA when reverse transcription '
        'reaches the RA5 arm. RPI acts on its reciprocal copy. Exact first-cycle occupancy '
        'and the selected index remain open.')
    first, = first_contact.bindings()
    first_copy = first.product('Conditional I-RNA first PCR copy')
    indexed_primer = Construct(rpi.strands['molecule'].segs, name='TruSeq RPI family')
    second = PrimerExtension(
        first_copy, indexed_primer, len(RTP) - 1,
        'The RPI common arm pairs on the new copy of the RA3-complementary RTP interval. '
        'The physical index member and full product distribution remain unresolved.')
    copies = Scene()
    copies.strand('RP1-founded copy', first_copy.segments,
                  label='INFERRED — RP1-founded copy reaching the RTP region')
    copies.strand('RPI-founded copy', second.product().segments,
                  label='INFERRED — reciprocal RPI copy with the index member unresolved')
    copies.strand('other species', [role('Remaining input templates and reaction products')])
    i_lib = amplify(operation, reagent, 'i', i_copy, SMALL_RNA,
                    'RP1 and an RPI member amplify cDNA and add the index', 'RP1', 'RPI family',
                    forward_state=rp1, reverse_state=rpi, geometry=first_contact, state=copies)
    g.annotate(DetailView('i_pcr', 'INFERRED — RPI contact on the reciprocal copy',
                          second.statement, state=second.rows()))
    i_lib = operation('i_selection', 'I-RNA library endpoint with disputed size-selection history',
                      K.MAGIC, i_lib, output_kind=M.LIBRARY, state=i_lib.state,
                      reason='Methods report an AMPure selection for inserts over 100 nt; Results report no size selection. The stage and actual recovery are unresolved.')

    b_input = aliquot('b_aliquot', 'Use 500 ng of B-RNA', b_input)
    fragmentation = reagent('b_fragmentation', 'TruSeq RNA fragmentation conditions', M.CONDITION, R.CONDITION, source=TRUSEQ_RNA)
    fragmented = operation('b_fragment', 'Fragment B-RNA before cDNA synthesis', K.FRAGMENTATION,
                           b_input, fragmentation, source=TRUSEQ_RNA,
                           state=strand('Fragmented B-RNA; selected original tag-bearing class unassigned'))
    b_rt = reagent('brt_primer', 'TruSeq RNA random primer mix', M.OLIGO, R.STRUCTURAL, source=TRUSEQ_RNA)
    b_rt_enzyme = reagent('brt', 'Reverse transcriptase', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    b_copy = operation('b_copy', 'Copy B-RNA fragments', K.REVERSE_TRANSCRIPTION,
                       fragmented, b_rt, b_rt_enzyme, source=TRUSEQ_RNA)
    second = reagent('second_strand', 'Second-strand synthesis mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    insert_b = Segment('B-RNA-derived cDNA', 'X' * 16, placeholder=True)
    duplex = Scene.duplex([insert_b], label='B-RNA-derived duplex DNA')
    b_duplex = operation('b_second', 'Make second-strand cDNA', K.EXTENSION, b_copy, second,
                         source=TRUSEQ_RNA, state=duplex)
    end_mix = reagent('end_mix', 'End repair mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    repaired_ends = Scene()
    repaired_ends.strand('top', [insert_b], label='Blunt end-repaired cDNA', mod5='p')
    repaired_ends.anneal(
        'bottom', [Segment('Complementary cDNA', 'X' * len(insert_b.top), placeholder=True)],
        to='top', pair=('Complementary cDNA', insert_b.name), label='Blunt end-repaired cDNA',
        mod5='p',
    )
    repaired = operation('b_repair', 'Repair and phosphorylate duplex cDNA ends',
                         K.END_REPAIR, b_duplex, end_mix,
                         source=TRUSEQ_RNA, state=repaired_ends)
    tail_mix = reagent('tail_mix', 'A-tailing mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    tailed = operation('b_tail', 'Add 3′ dA to the repaired duplex', K.TAILING, repaired, tail_mix,
                       source=TRUSEQ_RNA, state=dA_tailed_scene(
                           EndPreparedDuplex(Construct([insert_b]), five_prime_phosphate=True)))
    adapter_geometry = reported_adapter_end(
        'TruSeq RNA indexed adapter', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', substrate_scenes=(tailed.state,),
        statement='Rev. A describes one adapter 3′ dT complementary to the substrate 3′ dA. '
                  'The sample index, adapter body and full sealed construct remain unassigned.',
    )
    adapter = reagent('b_adapter', 'TruSeq RNA AR001–AR012 indexed adapter family',
                      M.ADAPTER, R.STRUCTURAL, state=adapter_geometry.scenes[0],
                      source=TRUSEQ_RNA)
    ligase = reagent('b_ligase', 'TruSeq RNA DNA ligase mix', M.CATALYST, R.CATALYST, source=TRUSEQ_RNA)
    b_adapted = operation('b_ligate', 'Ligate a TruSeq RNA indexed adapter to dA-tailed cDNA',
                          K.LIGATION, tailed, adapter, ligase, source=TRUSEQ_RNA,
                          geometry=adapter_geometry)
    ppc_source = TRUSEQ_RNA + ' Enrich DNA Fragments, PCR Primer Cocktail.'
    cocktail, _ = reagent('b_primer_cocktail', 'TruSeq RNA PCR Primer Cocktail',
                         M.MOLECULAR, R.STRUCTURAL, source=ppc_source)
    forward = g.product('b_forward', 'Forward oligo in the cocktail, order unresolved',
                        M.OLIGO)
    reverse = g.product('b_reverse', 'Reverse oligo in the cocktail, order unresolved',
                        M.OLIGO)
    g.react('b_primer_components', 'Represent oligos supplied by one primer cocktail',
            K.GENERIC, ((cocktail, R.TEMPLATE),), (forward, reverse),
            source=ppc_source, changes_molecule=False)
    master_mix = reagent('b_pcr_master_mix', 'TruSeq RNA PCR Master Mix',
                          M.CATALYST, R.CATALYST, source=ppc_source)
    b_lib = operation(
        'b_pcr', 'Enrich the already indexed cDNA by PCR', K.PCR, b_adapted,
        (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), master_mix,
        state=strand('Amplified library', role('Library end'), role('cDNA insert'),
                     role('Opposite library end')),
        source=ppc_source,
        geometry=PCRGeometry.unavailable(
            b_adapted.state,
            reason='The cocktail anneals at the adapter ends. Exact oligo orders '
                   'and occupied geometry are unresolved.'))
    selection = reagent('b_selection_condition', 'Reported B-RNA size selection', M.SELECTION, R.SELECTION)
    b_lib = operation('b_selection', 'B-RNA library endpoint with reported size selection', K.MAGIC,
                      b_lib, selection, state=b_lib.state, output_kind=M.LIBRARY,
                      reason='Results report B-RNA library size selection; its placement and range remain unassigned.')

    platform = g.input('gaiix', 'Illumina Genome Analyzer IIx', M.CONDITION,
                       source=AUTHORITY)
    for prefix, output in (('i', i_lib), ('b', b_lib)):
        allocations = tuple(
            g.product(f'{prefix}_lane_{lane}_allocation', f'Library allocated to lane {lane}',
                      M.LIBRARY, state=output.state)
            for lane in (1, 2)
        )
        g.react(prefix + '_allocate_lanes', 'Allocate this prepared library to its two reported lanes',
                K.SPLIT, ((output, R.TEMPLATE),), allocations,
                source=AUTHORITY, changes_molecule=False)
        mate_use = ('Align as a pair and recover the I-RNA fragment’s 3′ nucleotide. '
                    'A G call opposite reference A marks a candidate inosine.'
                    if prefix == 'i' else
                    'Align as a pair. Fully aligned pairs support background and coverage comparisons.')
        for lane, allocation in enumerate(allocations, 1):
            endpoint = prefix if lane == 1 else prefix + '_lane_2'
            loading = g.product(endpoint + '_sequencing',
                                f'Genome Analyzer IIx library on lane {lane}',
                                M.LIBRARY, state=allocation.state)
            g.react(endpoint + '_load', f'Submit this library allocation on lane {lane}',
                    K.GENERIC, ((allocation, R.TEMPLATE), (platform, R.CONDITION)), (loading,),
                    source=AUTHORITY, changes_molecule=False)
            g.sequence(loading, SequencingPlan(
                acquired_roles=('Read 1', 'Read 2'), read_lengths=READ_LAYOUT,
                read_uses={'Read 1': mate_use, 'Read 2': mate_use},
                limitation='The published Methods report two lanes for each independently prepared '
                           'library. Each lane uses paired 65-nt reads. Index acquisition and '
                           'instrument primer contacts remain open.'))
    g.annotate(SourceDiscrepancy(
        'i_selection', 'I-RNA size-selection history',
        (SourceClaim('Published Results, p. 259', 'No size selection.'),
         SourceClaim('Published Methods, p. 266', 'AMPure selection for inserts over 100 nt.')),
        'Leave the I-RNA selection history unresolved.',
        'Both descriptions refer to preparation of the same I-RNA library.',
        'Exact timing, applied selection, and recovered classes are unassigned.'))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), AUTHORITY)
    g.add_source_item(SourceItem(
        'supplemental_protocol', 'Detailed iSeq Supplemental Protocol',
        'The published Methods p. 266 delegate mouse RNA extraction and fraction preparation details. '
        'The issue PDF identifies the supplemental record at '
        'https://rnajournal.cshlp.org/content/suppl/2012/12/10/rna.036202.112.DC1. '
        'The detailed file remains unread.'))
    g.add_source_item(SourceItem(
        'i_size_history', 'I-RNA size-selection history',
        'Published Results p. 259 and Methods p. 266 give different I-RNA size-selection descriptions.'))
    return g


def amplify(operation, reagent, key, template, source, label, forward, reverse,
            *, forward_state=None, reverse_state=None, geometry=None, state=None):
    f = reagent(key + '_forward', forward, M.OLIGO, R.STRUCTURAL, state=forward_state, source=source)
    r = reagent(key + '_reverse', reverse, M.OLIGO, R.STRUCTURAL, state=reverse_state, source=source)
    pol = reagent(key + '_polymerase', 'Library PCR polymerase', M.CATALYST, R.CATALYST, source=source)
    return operation(key + '_pcr', label, K.PCR, template, f, r, pol, source=source,
                     state=state,
                     geometry=geometry or PCRGeometry.unavailable(
                         template.state,
                         reason="First-cycle primer placement and exact index member remain unassigned."))


def render_page():
    from page import head, info, table
    from seqprimers import read_spec, read_spec_table
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    g = protocol_graph()
    plan = g.sequencing['i_sequencing']
    workflow = workflow_from_protocol_graph(g, 'released', stop_steps={'bind'})
    for material, caption in (
        ('repair_product', 'Expose ligatable ends on the released I-RNA'),
        ('ra3_ligate_product', 'Ligate the 3′ adapter beside the released inosine end'),
        ('ra5_ligate_product', 'Ligate the 5′ adapter'),
        ('i_copy_product', 'Copy the adapted RNA, putting C opposite terminal inosine'),
        ('i_pcr_product', 'INFERRED — amplify the cDNA using the indexed kit primer family'),
    ):
        workflow.react(caption, g.materials[material].state.rows())
    return '\n'.join((
        head(TITLE), '<div class="wrap"><h1>iSeq</h1>',
        '<p><a href="01_iseq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        table(('Library', 'Acquisition', 'Reported use'), (
            ('I-RNA', '2 × 65 bases', 'Find the released fragment’s 3′ nucleotide. A G call opposite genomic A is a candidate inosine.'),
            ('B-RNA', '2 × 65 bases', 'Use the independently retained fraction for coverage and background comparisons.'),
        )),
        info('Each library used two Genome Analyzer IIx lanes. The paired alignment locates '
             'the fragment’s 3′ end. Exact loaded primer contacts and index cycles remain open.'),
        info('The two fractions come from the same mouse-brain RNA. Only I-RNA carries '
             'the released cleavage end used for site calls. The detailed Supplemental '
             'Protocol remains inaccessible. The library reactions follow the named kit references.'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>I-RNA — RNase T1 release</h2>',
        workflow_panel(workflow),
        '<details><summary>Full I-RNA preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'i_sequencing')),
        '</details>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        '<details><summary>B-RNA — bead-retained material</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'b_sequencing')),
        '</details>',
        '<details><summary>Paired read assignments</summary>',
        read_spec_table(tuple(
            read_spec(read, plan.read_lengths[read], plan.read_uses[read], 'include')
            for read in plan.acquired_roles
        ), 'The I-RNA and B-RNA libraries were acquired independently.'),
        '</details></div>',
    ))


def selftest():
    from checks import Check

    g = protocol_graph()
    c = Check()
    c('RNase T1 produces distinct collected and retained inputs', g.steps['cleave'].outputs,
      ('released', 'retained'))
    c('I-RNA index enters at PCR', g.steps['i_pcr'].inputs[2].material, 'i_reverse')
    c('B-RNA adapter enters before PCR', g.steps['b_pcr'].inputs[0].material, 'b_ligate_product')
    c('Supplemental Protocol continues to gate publication',
      "authoritative source item 'supplemental_protocol' is not accounted for" in g.publication_problems(), True)
    c('Conflicting I-RNA size-selection descriptions continue to gate publication',
      "authoritative source item 'i_size_history' is not accounted for" in g.publication_problems(), True)
    c.report()
