"""Protocol-owned model of the original 2009 Hi-C HindIII library."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceCoverage, SourceItem, SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, STEM, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from restriction import Digest, RestrictionEnzyme
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    import seqprimers as sp

    g = protocol_graph().require_publishable()
    start = g.materials['digest_product'].state
    route = Workflow(MolecularState('HindIII-cut chromatin from human GM06990 cells', tuple(start.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('fill_product', 'HindIII ends are filled with biotin-marked cytosines',
         'The filled terminus supplies both a blunt ligation end and a recoverable affinity tag.'),
        ('join_product', 'Proximity ligation puts the contact junction inside the duplex',
         'The selected filled ends create the NheI-sensitive HindIII junction described in Figure 1A.'),
        ('shear_product', 'Shearing releases fragments that retain the internal junction',
         'Removal of terminal biotin precedes shearing. The internal junction still carries biotin.'),
        ('tailed', 'The selected sheared contact fragment gains opposing 3′ dA ends',
         'The internal biotin remains available for streptavidin selection.'),
        ('output', 'Streptavidin retains the marked contact fragment',
         'The size-selected duplex proceeds to adapter ligation on the beads.'),
        ('adapted_capture', 'INFERRED — the period PE adapter joins a selected retained end',
         'The intact local dA/dT junction supports one PE2.0 contact.'),
        ('sequencing_library', 'INFERRED — copying preserves the contact sequence in the library',
         'The representative two-ended copy carries compatible read contacts on opposite sides of the insert.'),
    ):
        route.react(title, g.materials[key].state.rows(), name=title, note=caption)
    plan = g.sequencing['sequencing_library']
    parts = [head(TITLE),
             '<main class="wrap" data-protocol-complete="true" '
             'data-check-reaction-output-sequence="true"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a> · '
             '<a href="#sequencing-readout">Sequencing readout</a></p>', info(SOURCE),
             '<h2>From the HindIII cut to the paired contact library</h2>',
             workflow_panel(route),
             '<section id="sequencing-readout" class="sequencing-run">',
             '<h2>Sequencing readout</h2>',
             sp.diagram(plan.library, plan.primers,
                        caption='INFERRED — paired genomic read entry on the period PE reference'),
             sp.read_spec_table((
                 sp.read_spec('Read 1', 76, 'Genomic sequence at one end of the contact fragment.', 'include'),
                 sp.read_spec('Read 2', 76, 'Opposite genomic end, mapped independently to place the contact.', 'include'),
             ), 'The original supplementary alignment routine uses both mates. The junction lies '
                'inside the retained fragment at a variable distance from the sequenced ends.'),
             info(READOUT), info(CAVEAT), '</section>',
             '<details><summary>Full preparation, analytical comparisons and oligo orders</summary>']
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    parts.extend(('<h2>Full selected HindIII preparation</h2>',
                  workflow_panel(workflow_from_protocol_graph(g, 'sequencing_library'))))
    from protocol_views import render_annotations
    parts.extend([
        '<h2>Production PCR cleanup check</h2>',
        '<p>The comparison gel receives two analytical samples, taken before and after the production cleanup.</p>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'production_cleanup_comparison',
            stop_steps={'post_cleanup_qc', 'pre_cleanup_qc'})),
        '</details>', render_annotations(g, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True), '</main>',
    ])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Every authoritative source item is accounted for', g.publication_problems(), [])
    c("Computed HindIII fill-in junction contains the Figure 1A NheI site",
      "GCTAGC" in HINDIII_FILL.junction, True)
    c("One recessed end acquires the derived HindIII complement",
      "".join(seg.top for seg in g.materials["fill_product"].state.strands["bottom"].segs[2:]),
      HINDIII_FILL.right_new_bottom)
    c('Production PCR consumes the library remaining after trial allocation',
      g.steps['production_pcr'].inputs[0].material, 'production_template')
    c('The four trial reactions consume separate aliquots',
      tuple(g.steps[f'trial_pcr_{cycles}'].inputs[0].material for cycles in (9, 12, 15, 18)),
      ('trial_template_9', 'trial_template_12', 'trial_template_15', 'trial_template_18'))
    c('The two reported Genome Analyzer lanes consume separate aliquots from the same library',
      tuple(g.steps[step].inputs[0].material
            for step in ('load_paired_library', 'load_paired_library_lane_2')),
      ('lane_1_allocation', 'lane_2_allocation'))
    c('Terminal biotin removal is quenched before extraction and shearing',
      g.steps['strip_cleanup_step'].inputs[0].material, 'stripped_quenched')
    c('The sample-level archive has no forced lane assignment',
      tuple(plan.deposited_reads for plan in g.sequencing.values()), ((), ()))
    c('Publishable page carries the graph-complete marker', 'data-protocol-complete="true"' in render_page())
    c('Every physical DNA output has a declared downstream operation or terminal', not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c.report()

PAGE_FILE='hi-c-original.html'
TITLE='Hi-C (original2009)'
NOTES='01_hi-c-original.html'
SOURCE='<a href="https://doi.org/10.1126/science.1181369">Defining article</a>; Associated author manuscript PMC2858594, main112–118 and Fig1caption320; <a href="https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf">Original Supporting Online Material</a>, Hi-C methods pp. 2–5'
CAVEAT='Selected HindIII branch. The local restriction and junction drawings derive from Figure 1A and the HindIII cut site. The original Supporting Online Material identifies biotin-14-dCTP and its removal at unligated ends. The study used unmodified Illumina Paired End adapters and PE1.0/PE2.0 primers; their sequences are drawn, marked inferred, from Illumina’s adapter-sequence reference. One sealed end represents the ligated population. The NcoI replication uses a separate route.'
READOUT = (
    'The Illumina Genome Analyzer reads opposite ends of each retained contact fragment. '
    'The original alignment methods use paired 76-base reads. The HindIII GM06990 archive '
    'sample <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM455133">GSM455133</a> '
    'links to <a href="https://www.ncbi.nlm.nih.gov/sra/SRR027956">SRR027956</a>, '
    'which stores fixed 76-base forward and reverse reads. The archive was matched at the sample level. '
    'The Read 1 and Read 2 sequencing primers are the standard Illumina paired-end primers, drawn as inferred. Which archive run came from which lane is not recorded.'
)
HINDIII = RestrictionEnzyme("HindIII", "AAGCTT", 1, 5)
HINDIII_FILL = Digest(HINDIII, "N", "N").fill_in(biotin_base="C")


def hindiii_end(*, filled=False):
    """One representative right-end duplex, with unknown genomic flanking DNA."""
    cut = HINDIII_FILL.digest.enzyme
    flank = Segment("genomic flank", "N", placeholder=True)
    paired = Segment("paired restriction-site base", cut.site[cut.bottom_cut:])
    overhang = Segment("HindIII overhang", cut.overhang)
    top = [overhang, paired, flank]
    bottom = [
        Segment("genomic flank'", "N", placeholder=True),
        Segment("paired restriction-site base'", revcomp(paired.top)),
    ]
    if filled:
        bottom.extend(
            Segment(f"fill-in base {i + 1}", base)
            for i, base in enumerate(HINDIII_FILL.right_new_bottom)
        )
    scene = Scene()
    scene.strand("top", top, label="HindIII fragment")
    scene.anneal("bottom", bottom, to="top",
                 pair=("paired restriction-site base'", paired.name),
                 label="filled strand" if filled else "recessed 3′ end")
    if filled:
        for i in HINDIII_FILL.biotin_right_bottom:
            scene.mark("bottom", f"fill-in base {i + 1}", "Incorporated biotin-14-dC")
    return scene


def selected_contact_insert():
    """One retained Hi-C molecule keeps its source-calculated internal junction."""
    left = Segment('First genomic flank', 'N' * 8, placeholder=True)
    right = Segment('Second genomic flank', 'N' * 8, placeholder=True)
    core = [Segment(f'Contact base {position + 1}', base, inferred=True)
            for position, base in enumerate(HINDIII_FILL.junction)]
    return Construct([left, *core, right], name='Selected Hi-C contact fragment')


def mark_contact(view):
    for strand, suffix, positions in (
        ('top', '', HINDIII_FILL.junction_biotin_top),
        ('bottom', "'", HINDIII_FILL.junction_biotin_bottom),
    ):
        for position in positions:
            view.mark(strand, f'Contact base {position + 1}' + suffix, 'Internal biotin-14-dC')
    cut = HINDIII_FILL.digest.enzyme.bottom_cut
    view.junction('top', f'Contact base {cut}', f'Contact base {cut + 1}',
                  text='Blunt-end ligation')
    return view


def hindiii_junction():
    return mark_contact(Scene.duplex(list(selected_contact_insert()),
                                     label='INFERRED — selected internal contact'))


SOM_SOURCE = ('Original Science Supporting Online Material, Section I, Biotin pull-down and Paired End sequencing, '
              'and Section II, Read alignment and Heatmap generation')
PE_SOURCE = 'Illumina Adapter Sequences #1000000002694 v16, obsolete Paired End DNA oligos, p. 72'


def paired_end_adapter():
    tail = Segment('PE adapter 3′ dT', TRUSEQ_READ1[-1], inferred=True)
    top_core = Segment('PE adapter top stem', TRUSEQ_READ1[-len(STEM)-1:-1])
    bottom_core = Segment('PE adapter bottom stem', STEM)
    scene = Scene()
    scene.strand('PE top', [Segment('PE adapter top arm', TRUSEQ_READ1[:-len(STEM)-1]),
                            top_core, tail])
    scene.anneal('PE bottom', [bottom_core, Segment('PE adapter bottom arm', 'GGTTCAGCAGGAATGCCGAG')],
                 to='PE top', pair=(bottom_core.name, top_core.name),
                 unpaired=('PE adapter bottom arm',), mod5='p')
    scene.ligation_end('PE top', tail.name, kind='cohesive', polarity='3-prime')
    return scene



def sealed_pe_end(adapter, captured):
    """Selected one-end product retaining the actual modeled contact interval."""
    top_arm, top_stem, tail = adapter.strands['PE top'].segs
    bottom_stem, bottom_arm = adapter.strands['PE bottom'].segs
    *insert, _opposite_tail = captured.strands['top'].segs
    bottom_parts = captured.strands['bottom'].segs
    *_, d_a = bottom_parts
    scene = Scene()
    scene.strand('top', [top_arm, top_stem, tail, *insert])
    scene.anneal('bottom', [*bottom_parts, bottom_stem, bottom_arm],
                 to='top', pair=(d_a.name, tail.name), unpaired=(bottom_arm.name,))
    scene.junction('top', tail.name, insert[0].name, 'Adapter 3′ to insert 5′')
    scene.junction('bottom', d_a.name, bottom_stem.name, 'Insert 3′ to adapter 5′')
    return mark_contact(scene)

def finish_library(g, captured):
    adapter = paired_end_adapter()
    donor = g.input('pe_adapter', 'Historical Illumina PE adapter duplex',
                    K.ADAPTER, state=adapter, source=PE_SOURCE)
    ligase = g.input('pe_ligase', 'Source T4 DNA ligase', K.CATALYST)
    atp = g.input('pe_ligation_atp', 'Source ligation ATP', K.MOLECULAR)
    adapted = g.product('adapted_capture', 'On-bead preparation after PE adapter ligation',
                        K.MOLECULAR, state=sealed_pe_end(adapter, captured.state), inferred=True)
    g.react('ligate_pe', 'INFERRED — attach PE adapters to dA-tailed DNA on beads', S.LIGATION,
            ((captured, R.TEMPLATE), (donor, R.STRUCTURAL), (ligase, R.CATALYST),
             (atp, R.STRUCTURAL)), (adapted,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', captured.state, donor.state,
                statement='The original supplement names Illumina Paired End adapters. '
                          'The historical adapter orders give a 3′ dT opposite the insert dA. '
                          'The product view selects a sealed end. Native occupancy remains unassigned.'))
    wash_source = 'Original SOM, Biotin pull-down and Paired End sequencing, lines 76–78'
    washed = cleanup(g, 'adapter_wash', 'Wash away non-ligated adapters', adapted, adapted.state)
    transfer_buffer = g.input('adapter_transfer_buffer', 'Tween Wash Buffer for new-tube transfer',
                              K.CONDITION, source=wash_source)
    transferred = g.product('transferred_library_beads', 'DNA-bearing beads in the new tube',
                            K.MOLECULAR, state=washed.state)
    g.react('transfer_library_beads', 'Transfer the retained beads in fresh wash buffer',
            S.GENERIC, ((washed, R.TEMPLATE), (transfer_buffer, R.CONDITION)), (transferred,),
            changes_molecule=False, source=wash_source)
    washed = cleanup(g, 'adapter_bb_wash', 'Recover beads after the binding-buffer wash',
                     transferred, transferred.state)
    washed = cleanup(g, 'adapter_neb_wash', 'Recover beads after the NEBuffer 2 washes',
                     washed, washed.state)
    suspension = g.input('adapter_pcr_resuspension', 'NEBuffer 2 for the final bead suspension',
                         K.CONDITION, source=wash_source)
    suspended = g.product('pcr_bead_suspension', 'Adapter-bearing beads resuspended for trial and production PCR',
                          K.MOLECULAR, state=washed.state)
    g.react('resuspend_library_beads', 'Resuspend the washed library beads for PCR allocation',
            S.GENERIC, ((washed, R.TEMPLATE), (suspension, R.CONDITION)), (suspended,),
            changes_molecule=False, source=wash_source)
    g.declare_reviewed_scope((
        transfer_buffer.id, 'transfer_library_beads', 'adapter_bb_wash_condition',
        'adapter_bb_wash_step', 'adapter_neb_wash_condition', 'adapter_neb_wash_step',
        suspension.id, 'resuspend_library_beads',
    ), wash_source)
    washed = suspended
    trials = tuple(g.product(f'trial_template_{cycles}', f'Bead-bound aliquot for the {cycles}-cycle trial',
                             K.MOLECULAR, state=washed.state) for cycles in (9, 12, 15, 18))
    bulk = g.product('production_template', 'Remaining bead-bound adaptor-ligated library',
                     K.MOLECULAR, state=washed.state)
    g.react('split_pcr', 'Allocate four trial PCR aliquots and retain the rest for production',
            S.SPLIT, ((washed, R.TEMPLATE),), (*trials, bulk))
    forward = g.input('pe1', 'Illumina PE PCR Primer 1.0', K.OLIGO,
                      state=Construct([Segment('PE1.0', TRUSEQ_P5_FULL)]), source=PE_SOURCE)
    reverse = g.input('pe2', 'Illumina PE PCR Primer 2.0', K.OLIGO,
                      state=Construct([Segment('PE2.0', PE_PCR_PRIMER_2)]), source=PE_SOURCE)
    pol = g.input('phusion', 'Phusion High-Fidelity master mix', K.CATALYST)
    selected = washed.state.strands['bottom'].segs
    local_template = Construct(selected, name='Selected retained PE adapter end on beads')
    first = PrimerExtension(
        local_template, reverse.state, sum(len(part.top) for part in selected[-3:]),
        'In the period PE reference, PE2.0 pairs to the retained adapter arm and adjoining dA. '
        'The local projection does not establish traversal to the opposite end or PE1.0 '
        'availability on the first daughter.',
    )
    g.annotate(DetailView(washed.id, 'INFERRED — PE2.0 on the retained one-end reference',
                          first.statement, state=first.rows()))
    distal = adapter.strands['PE top'].segs
    two_ended = Construct([*distal, *selected], name='Conditional retained DNA with both PE ends sealed')
    distal_copy = PrimerExtension(two_ended, reverse.state, first.anneal_nt,
                                    'The PE2.0 copy reaches an intact distal PE arm in this reference.')
    reciprocal = PrimerExtension(
        distal_copy.product('Conditional PE2.0 copy traversing the distal PE arm'), forward.state,
        len(TRUSEQ_READ1), 'The PE1.0 suffix pairs to the copied distal adapter arm. '
        'The original library’s opposite seal and complete first-copy products remain unassigned.',
    )
    g.annotate(DetailView(washed.id, 'INFERRED — PE1.0 on a conditional two-ended copy',
                          reciprocal.statement, state=reciprocal.rows()))
    pcr_source = 'Lieberman-Aiden et al., Supporting Online Material, Biotin pull-down and Paired End sequencing'
    extension_profile = g.input('trial_thermal_profile', 'Source trial PCR thermal profile',
                                K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope((extension_profile.id,), pcr_source)
    geometry = StrandPCRGeometry(
        washed.state,
        (PCRStrandContact('bottom', reverse.id, reverse.state, first.anneal_nt),),
        'PE2.0 matches the adapter and adjoining dA in the retained period-reference end. '
        'The reciprocal contact, complete copied product and actual occupied study geometry remain open.',
    )
    trial_products = []
    for cycles, aliquot in zip((9, 12, 15, 18), trials, strict=True):
        trial = g.product(f'trial_pcr_{cycles}_product', f'{cycles}-cycle diagnostic PCR product', K.QC)
        g.react(f'trial_pcr_{cycles}', f'Amplify the independent {cycles}-cycle test aliquot',
                S.PCR, ((aliquot, R.TEMPLATE), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL), (pol, R.CATALYST),
                        (extension_profile, R.CONDITION)), (trial,), geometry=geometry, source=pcr_source)
        trial_products.append(trial)
    trial_gel = g.input('trial_page', 'Diagnostic polyacrylamide gel', K.SELECTION)
    analysed = g.product('trial_gel_material', 'Analysed DNA from separate diagnostic lanes', K.QC)
    programme = g.product('production_cycles', 'Production cycle count selected by trial PAGE',
                          K.CONDITION)
    g.react('compare_trial_gel', 'Compare the four independent trial PCRs by PAGE',
            S.SELECTION, (*((trial, R.TEMPLATE) for trial in trial_products),
                          (trial_gel, R.SELECTION)), (analysed, programme))
    g.mark_terminal(Terminal(analysed.id, Disposition.QC, 'Analytical material stays on the trial gel.'))
    local_copy = first.product('Conditional PE2.0 daughter')
    g.annotate(DetailView(washed.id, 'INFERRED — local PE2.0 daughter',
                          'The retained one-end precursor establishes this copied interval.',
                          state=Scene.duplex(list(local_copy))))
    copied_interval = reciprocal.product('Conditional two-ended Hi-C library copy')
    amplified_duplex = Scene.duplex(
        list(copied_interval),
        label='INFERRED — two-ended Hi-C library copy',
    )
    amplified_duplex.note('top', 'The copied junction retains its bases. The internal '
                                  'biotin substituent of the original is outside the daughter DNA.')
    amplified = g.product('production_pcr_product', 'Production Hi-C PCR preparation',
                          K.MOLECULAR, state=amplified_duplex)
    g.react('production_pcr', 'Amplify the retained on-bead DNA at the selected cycle count',
            S.PCR, ((bulk, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (pol, R.CATALYST), (programme, R.CONDITION)), (amplified,), geometry=geometry, source=pcr_source)
    retained = g.product('production_retained', 'Production library retained for purification',
                         K.MOLECULAR, state=amplified.state)
    qc = g.product('before_ampure_qc', 'Separate 1% pre-cleanup production PCR gel aliquot',
                   K.QC, state=amplified.state)
    g.react('pre_cleanup_qc', 'Allocate the pre-cleanup PCR gel aliquot', S.SPLIT,
            ((amplified, R.TEMPLATE),), (retained, qc), source=pcr_source)
    pre_cleanup_qc = qc
    bead_bound = cleanup(g, 'ampure_bound_library', 'Bind production PCR DNA to AMPure beads and remove the supernatant',
                         retained, retained.state)
    cleaned = cleanup(g, 'ampure_library', 'Wash the retained beads and transfer the purified DNA eluate',
                      bead_bound, bead_bound.state)
    library = g.product('paired_library', 'Purified Hi-C library after the analytical split',
                        K.MOLECULAR, state=cleaned.state)
    qc = g.product('after_ampure_qc', 'Separate 1% post-cleanup library gel aliquot',
                   K.QC, state=cleaned.state)
    g.react('post_cleanup_qc', 'Allocate the post-cleanup library gel aliquot', S.SPLIT,
            ((cleaned, R.TEMPLATE),), (library, qc), source=pcr_source)
    comparison_gel = g.input('comparison_gel', '5% polyacrylamide comparison gel', K.CONDITION)
    comparison = g.product('production_cleanup_comparison', 'Before and after cleanup samples on the comparison gel',
                           K.QC)
    g.react('compare_production_gel', 'Compare the two 1% production aliquots on one gel',
            S.GENERIC, ((pre_cleanup_qc, R.TEMPLATE), (qc, R.TEMPLATE),
                        (comparison_gel, R.CONDITION)), (comparison,), changes_molecule=False)
    g.mark_terminal(Terminal(comparison.id, Disposition.QC, 'Analytical material stays on the comparison gel.'))
    g.declare_reviewed_scope(('pe_adapter', 'pe1', 'pe2'), PE_SOURCE)
    g.declare_reviewed_scope((
        'pe_ligase', 'pe_ligation_atp', 'ligate_pe', 'adapter_wash_condition', 'adapter_wash_step',
        'split_pcr', 'phusion', 'trial_pcr_9', 'trial_pcr_12', 'trial_pcr_15', 'trial_pcr_18',
        'trial_page', 'compare_trial_gel', 'production_pcr', 'pre_cleanup_qc',
        'ampure_bound_library_condition', 'ampure_bound_library_step',
        'ampure_library_condition', 'ampure_library_step', 'post_cleanup_qc', 'comparison_gel',
        'compare_production_gel', 'paired_library',
    ), SOM_SOURCE)
    acquisition_source = 'Lieberman-Aiden et al. 2009, Science p. 290 and SOM Sections I–II'
    sequencer = g.input('genome_analyzer', 'Illumina Genome Analyzer', K.CONDITION,
                        source=acquisition_source)
    allocations = tuple(
        g.product(f'lane_{i}_allocation', f'Purified Hi-C library allocated to lane {i}',
                  K.LIBRARY, state=library.state)
        for i in (1, 2)
    )
    g.react('allocate_lanes', 'Allocate the purified GM06990 library to its two reported lanes',
            S.SPLIT, ((library, R.TEMPLATE),), allocations, changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope((sequencer.id, 'allocate_lanes', *(part.id for part in allocations)),
                             acquisition_source)
    from seqprimers import custom

    read_primers = (custom('Read 1', 'Period PE Read 1 Sequencing Primer', TRUSEQ_READ1, PE_SOURCE),
                    custom('Read 2', 'Period PE Read 2 Sequencing Primer', PE_READ2_PRIMER, PE_SOURCE))
    for i, allocation in enumerate(allocations, 1):
        suffix = '' if i == 1 else '_lane_2'
        loaded = g.product('sequencing_library' + suffix,
                           f'Purified Hi-C library submitted on lane {i}',
                           K.LIBRARY, state=allocation.state)
        load_step = 'load_paired_library' + suffix
        g.react(load_step, f'Load the selected Hi-C allocation on lane {i}',
                S.GENERIC, ((allocation, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((load_step, loaded.id), acquisition_source)
        g.sequence(loaded, SequencingPlan(
            library=copied_interval, primers=read_primers,
            acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 76, 'Read 2': 76},
            limitation='SOM Section II aligns paired 76-base reads. The archive is linked at the sample level. '
                       'Exact lane mapping, instrument cycle mask, occupied primer contacts and production PCR '
                       'cycle selection remain open.',
        ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    current=g.input('dna','source genomic DNA/chromatin; genomic bases unassigned',K.MOLECULAR,state=molecule('source DNA',(role('genomic DNA; coordinates and sequence unassigned'),)),primary=True)
    reagent=g.input('fix_reagent','Formaldehyde crosslink spatially adjacent chromatin: actual molecular reagent',K.MOLECULAR)
    product=g.product('fix_product','Formaldehyde crosslink spatially adjacent chromatin',K.MOLECULAR,state=molecule('source product classes',(role('crosslinked DNA and associated protein complexes; no fixed genomic coordinates'),)))
    fix_conditions=g.input('fix_conditions','Formaldehyde fixation under the original supplementary methods',K.CONDITION)
    g.react('fix','Formaldehyde crosslink spatially adjacent chromatin',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(reagent,R.STRUCTURAL),(fix_conditions,R.CONDITION)),(product,))
    current=product
    reagent=g.input('digest_reagent','HindIII digestion; source five-prime-overhang class',K.CATALYST)
    product=g.product('digest_product','HindIII digestion; source five-prime-overhang class',K.MOLECULAR,state=hindiii_end())
    g.react('digest','HindIII digestion; source five-prime-overhang class',S.DIGESTION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    reagent=g.input('fill_reagent','dATP, dGTP, dTTP and biotin-14-dCTP',K.MOLECULAR)
    product=g.product('fill_product','Fill overhangs with biotin-14-dC at the newly copied cytosines',K.MOLECULAR,state=hindiii_end(filled=True))
    polymerase = g.input('fill_polymerase', 'Klenow fragment (NEB)', K.CATALYST)
    g.react('fill','Fill recessed 3′ ends with biotin-containing nucleotides',S.EXTENSION,
            ((current,R.TEMPLATE),(reagent,R.NUCLEOTIDES),(polymerase,R.CATALYST)),(product,))
    current=product
    reagent=g.input('join_reagent','Source dilute blunt-end ligation',K.CATALYST)
    product=g.product('join_product','Source dilute blunt-end ligation',K.MOLECULAR,state=hindiii_junction())
    g.react('join','Source dilute blunt-end ligation',S.PROXIMITY_LIGATION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'purify_product','Reverse crosslinks and purify DNA with the source proteinase K, organic extraction and precipitation workup',current,current.state)
    strip_enzyme = g.input('strip_enzyme', 'T4 DNA polymerase exonuclease activity', K.CATALYST)
    strip_nts = g.input('strip_nts', 'dATP and dGTP in the terminal biotin removal reaction', K.MOLECULAR)
    strip_view = deepcopy(current.state)
    strip_view.strand('Unligated DNA', [role('DNA with terminal biotin removed in the selected class')])
    stripped = g.product('stripped', 'Hi-C DNA after terminal-biotin removal', K.MOLECULAR,
                         state=strip_view, inferred=True)
    strip_source = 'Original Science Supporting Online Material, Section I, Removal of biotin from unligated ends'
    strip_buffer = g.input('strip_buffer', 'NEBuffer 2 with BSA', K.CONDITION, source=strip_source)
    g.react('strip_terminal_biotin', 'Remove biotin-14-dC at unligated DNA ends', S.DIGESTION,
            ((current, R.TEMPLATE), (strip_enzyme, R.CATALYST), (strip_nts, R.NUCLEOTIDES),
             (strip_buffer, R.CONDITION)), (stripped,), source=strip_source)
    stop = g.input('strip_stop', 'EDTA for the terminal biotin removal reaction',
                   K.CONDITION, source=strip_source)
    quenched = g.product('stripped_quenched', 'DNA preparation after stopping terminal biotin removal',
                          K.MOLECULAR, state=stripped.state)
    g.react('quench_terminal_biotin_removal', 'Stop terminal biotin removal with EDTA',
            S.QUENCHING, ((stripped, R.TEMPLATE), (stop, R.CONDITION)), (quenched,),
            source=strip_source, changes_molecule=False)
    g.declare_reviewed_scope((strip_buffer.id, stop.id, 'quench_terminal_biotin_removal'), strip_source)
    current = cleanup(g, 'strip_cleanup', 'Phenol–chloroform extraction and ethanol precipitation',
                      quenched, quenched.state)
    reagent=g.input('shear_reagent','Shear purified DNA',K.CONDITION)
    product=g.product('shear_product','Shear purified DNA',K.MOLECULAR,state=mark_contact(Scene.duplex(
                          list(current.state.strands['top'].segs))), inferred=True)
    g.react('shear','Shear purified DNA',S.FRAGMENTATION,((current,R.TEMPLATE),(reagent,R.CONDITION)),(product,))
    current=product
    repair = g.input('repair_enzymes', 'T4 DNA polymerase, T4 polynucleotide kinase and Klenow', K.CATALYST)
    repair_nts = g.input('repair_nts', 'Source end-repair dNTP mix', K.MOLECULAR)
    insert = Construct(current.state.strands['top'].segs,
                       name='Internal contact of the retained sheared fragment')
    blunt = g.product('blunt', 'Blunt end-repaired Hi-C DNA', K.MOLECULAR,
                     state=mark_contact(Scene.duplex(list(insert), mod5='p')))
    g.react('repair', 'Repair and phosphorylate the sheared fragment ends', S.END_REPAIR,
            ((current, R.TEMPLATE), (repair, R.CATALYST), (repair_nts, R.NUCLEOTIDES)), (blunt,))
    current = cleanup(g, 'repair_cleanup', 'MinElute cleanup after end repair', blunt, blunt.state)
    tail_polymerase = g.input('tail_polymerase', 'Klenow exo-minus', K.CATALYST)
    datp = g.input('datp', 'dATP for 3′ end tailing', K.MOLECULAR)
    duplex = EndPreparedDuplex(insert)
    tailed = g.product('tailed', 'Hi-C DNA with opposed 3′ dA overhangs', K.MOLECULAR,
                       state=mark_contact(dA_tailed_scene(duplex)), chemical_state=duplex)
    g.react('tail', 'Add a 3′ dA to each end of the end-repaired duplex', S.TAILING,
            ((current, R.TEMPLATE), (tail_polymerase, R.CATALYST), (datp, R.NUCLEOTIDES)), (tailed,))
    current = cleanup(g, 'gel_selection', 'Recover 300–500 bp Hi-C DNA from agarose',
                      tailed, tailed.state)
    reagent=g.input('capture_reagent','Source streptavidin selection',K.SELECTION)
    product=g.product('output','Source streptavidin-selected biotin-containing DNA',
                      K.MOLECULAR,state=current.state)
    other=g.product('capture_other','physically separated source flowthrough/washes; partition unquantified',K.WASTE)
    g.react('capture','Source streptavidin selection',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(reagent,R.SELECTION)),(product,other))
    g.discard(other,'Actual source isolation/washes; no perfect specificity asserted.')
    finish_library(g, product)
    # Reviewed original methods inventory for the represented portion of the route.
    g.declare_reviewed_scope(('dna','fix_reagent','fix_conditions','fix','digest_reagent','digest','fill_reagent','fill_polymerase','fill','join_reagent','join','purify_product_condition','purify_product_step','strip_enzyme','strip_nts','strip_terminal_biotin','strip_cleanup_condition','strip_cleanup_step','shear_reagent','shear','repair_enzymes','repair_nts','repair','repair_cleanup_condition','repair_cleanup_step','tail_polymerase','datp','tail','gel_selection_condition','gel_selection_step','capture_reagent','capture'),g.authority)
    g.add_source_item(SourceItem(
        'native_paired_end_assembly', 'Native adapter seals and occupied production PCR',
        'Science SOM Section I (author-hosted original, lines 147–187) names unmodified Illumina '
        'Paired End adapters ligated on the streptavidin beads, Illumina PE1.0 and PE2.0 PCR primers '
        'and cycle-choice PCR on separate trial aliquots. No study modification of the kit oligos is '
        'reported. Under the 2026-12-20 standard-vendor-chemistry rule the adapter duplex and PCR '
        'primers are drawn, marked inferred, from Illumina Adapter Sequences v16 (obsolete Paired End '
        'DNA oligos). Which ligated end a molecule occupies is a population property, shown as one '
        'representative selected end.'))
    g.cover_source_item(SourceCoverage('native_paired_end_assembly', 'modelled', 'production_pcr'))
    g.add_source_item(SourceItem(
        'native_paired_end_acquisition', 'Native paired sequencing primer and lane programming',
        'The Science article and SOM Section II establish two GM06990 lanes and paired '
        '76-base alignment inputs. GSM455133 links to SRR027956 (Illumina Genome Analyzer), whose '
        'run record reports two fixed 76-base reads. SOM line 187 states standard Illumina paired-end '
        'sequencing; the period PE Read 1 and Read 2 sequencing primers are drawn, marked inferred, '
        'from Illumina Adapter Sequences v16 under the standard-vendor-chemistry rule.'))
    g.cover_source_item(SourceCoverage('native_paired_end_acquisition', 'modelled', 'sequencing_library'))
    return g
