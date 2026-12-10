"""Private selected HEK293T m6A-SEAL preparation and matched input."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from illumina import NEBNEXT_ARM_READ2
from protocol_graph import (DepositedReadLayout, DetailView, InputRole as R, MaterialKind as K, ProtocolGraph,
                            SequencingPlan, SourceItem, StepKind as S, Terminal, Disposition)
from protocol_model import role

PAGE_FILE = 'm6a-seal.html'
TITLE = 'm6A-SEAL — human poly(A) RNA and matched input'
SOURCE = ('Wang et al. 2020, Supplementary Fig. 1 and Table 1, and authors’ '
          'matched HEK293T replicate-1 GEO records GSM4487614 and GSM4487610')
KIT_SOURCE = ('NEBNext Ultra II Directional RNA Library Prep manual E7760/E7765, '
              'revision 4.0 (April 2021), §4, as a directional kit comparison')
HEK_RUNS = {'input': 'SRR11581703', 'enriched': 'SRR11581699'}


def selected_site_state(label, modification):
    scene = Scene()
    site = Segment('Selected adenosine', 'A', note=modification)
    scene.strand('RNA', [role('RNA before site'), site, role('RNA after site')],
                 label=label)
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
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
    methods = ('Published Nature Chemical Biology m6A-SEAL Methods, '
               'Affinity enrichment of biotin-labeled RNA and sequencing')
    fto = graph.input('fto', 'Source FTO', K.CATALYST)
    hydroxymethyl = graph.product('hydroxymethyl_rna', 'Selected hm6A RNA after FTO oxidation',
                                  K.MOLECULAR, state=selected_site_state('Selected oxidized site', 'hm6A'))
    graph.react('fto_oxidation', 'Oxidize the selected m6A site to hm6A', S.CHEMICAL_CONVERSION,
                ((fragmented, R.TEMPLATE), (fto, R.CATALYST)), (hydroxymethyl,))
    dtt = graph.input('dtt_labeling', 'DTT contribution to the selected labeling reaction',
                      K.MOLECULAR)
    acidic = graph.input('acidic_labeling', 'Reported acidic labeling environment', K.CONDITION)
    dithiolated = graph.product('dithiolated_rna', 'Selected dm6A RNA with a free sulfhydryl group',
                                K.MOLECULAR, state=selected_site_state('Selected labeling intermediate', 'dm6A'))
    graph.react('add_dtt', 'Convert the hm6A site to the sulfhydryl-bearing dm6A intermediate',
                S.CHEMICAL_CONVERSION, ((hydroxymethyl, R.TEMPLATE), (dtt, R.STRUCTURAL), (acidic, R.CONDITION)),
                (dithiolated,))
    mtsea = graph.input('mtsea_biotin', 'MTSEA–biotin tag', K.MOLECULAR)
    label_conditions = graph.input('biotin_conditions', 'MTSEA coupling conditions unresolved', K.CONDITION)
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
    beads = graph.input('streptavidin', 'Streptavidin affinity beads', K.SELECTION)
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
        ('poly_a_rna', 'fragmentation_mix', 'fragment_rna', 'fto',
         'fto_oxidation', 'dtt_labeling', 'acidic_labeling', 'add_dtt', 'mtsea_biotin',
         'biotin_conditions', 'add_biotin',
         'streptavidin', 'capture_rna'), SOURCE)
    graph.declare_reviewed_scope(('reserve_input',), methods)
    for prefix, preparation in (('input', control), ('enriched', recovered)):
        add_library(graph, prefix, preparation)
    graph.add_source_item(SourceItem(
        'full_methods', 'Resolve the matched input discrepancy and the historical library mixture',
        'Published Methods reserve labeled input, while the GEO sample description saves '
        'fragmented RNA before labeling. The sources also differ in kit specificity. '
        'Exact kit edition, USER requirement, occupied primers and index assignment remain open.'))
    return graph


def add_library(graph, prefix, preparation):
    rt = graph.input(prefix + '_rt', 'Directional kit first-strand synthesis enzyme mix',
                     K.CATALYST, inferred=True)
    primer = graph.input(prefix + '_rt_primer', 'Directional kit priming oligo class',
                         K.OLIGO, inferred=True)
    rna_region = Segment('RNA template interval', 'N' * 24, placeholder=True)
    copy = Segment('First-strand cDNA interval', 'n' * 24, placeholder=True)
    hybrid = Scene()
    hybrid.strand('RNA', [rna_region], label='Selected RNA template interval')
    hybrid.anneal('cDNA', [copy], to='RNA', pair=(copy.name, rna_region.name),
                  label='Inferred first-strand cDNA interval')
    first = graph.product(prefix + '_first', 'First-strand cDNA synthesis preparation',
                          K.MOLECULAR, state=hybrid, inferred=True)
    graph.react(prefix + '_make_first', 'INFERRED — synthesize the first-strand cDNA',
                S.REVERSE_TRANSCRIPTION, ((preparation, R.TEMPLATE), (primer, R.STRUCTURAL),
                                          (rt, R.CATALYST)), (first,), source=KIT_SOURCE)
    polymerase = graph.input(prefix + '_ds_mix', 'Directional kit second-strand enzyme mix',
                             K.CATALYST, inferred=True)
    nucleotide = graph.input(prefix + '_dutp', 'Kit nucleotide mixture including dUTP',
                              K.MOLECULAR, inferred=True)
    view = Scene.duplex([copy], label='Regional cDNA duplex retaining the first-strand interval')
    view.note('bottom', 'Second DNA strand made with dUTP. Exact U positions and duplex ends are unresolved.')
    duplex = graph.product(prefix + '_duplex', 'cDNA duplex containing a dUTP-marked second strand',
                           K.MOLECULAR, state=view, inferred=True)
    graph.react(prefix + '_make_duplex', 'INFERRED — synthesize the marked second strand',
                S.EXTENSION, ((first, R.TEMPLATE), (polymerase, R.CATALYST),
                              (nucleotide, R.STRUCTURAL)), (duplex,), source=KIT_SOURCE)
    def recover_input(key, material, label, kind, source, state=None):
        beads = graph.input(prefix + key + '_beads', 'Kit-compatible purification beads',
                            K.SELECTION, inferred=True, source=source)
        recovered = graph.product(prefix + key, label, kind, state=state, inferred=True)
        removed = graph.product(prefix + key + '_removed', 'Separated workup fraction', K.WASTE,
                                inferred=True)
        graph.react(prefix + key + '_cleanup', 'INFERRED — recover the library preparation',
                    S.CLEANUP, ((material, R.TEMPLATE), (beads, R.SELECTION)),
                    (recovered, removed), source=source)
        graph.discard(removed, 'Physical separation in the kit reference.')
        graph.declare_reviewed_scope((beads.id, prefix + key + '_cleanup'), source)
        return recovered

    purified_cdna = recover_input('_clean_cdna', duplex, 'Recovered cDNA duplex',
                         K.MOLECULAR, KIT_SOURCE + ' §4.4', state=duplex.state)
    finish_source = KIT_SOURCE + ' §§4.5–4.6'
    end_mix = graph.input(prefix + '_end_mix', 'Kit end-prep enzyme mix', K.CATALYST, inferred=True)
    end_buffer = graph.input(prefix + '_end_buffer', 'Kit end-prep reaction buffer',
                             K.CONDITION, inferred=True, source=finish_source)
    graph.declare_reviewed_scope((end_buffer.id,), finish_source)
    end_view = dA_tailed_scene(
        EndPreparedDuplex(Construct(view.strands['top'].segs), five_prime_phosphate=None,
                          overhang_inferred=True),
        label='INFERRED — kit-family cDNA duplex with opposed 3′ dA',
    )
    end_view.note('bottom', 'The second cDNA strand carries dUTP; individual positions remain open.')
    repaired = graph.product(prefix + '_end_prepared', 'End-prepared cDNA duplex',
                             K.MOLECULAR, state=end_view, inferred=True)
    graph.react(prefix + '_end_prep', 'INFERRED — prepare duplex ends', S.END_REPAIR,
                ((purified_cdna, R.TEMPLATE), (end_mix, R.CATALYST), (end_buffer, R.CONDITION)),
                (repaired,), source=finish_source + '; NEBNext Multiplex Oligos Workflow Overview')

    adapter_view = Scene()
    adapter_view.strand('Kit adapter stock', [
        Segment('Adapter order and ends', '[historical composition unassigned]', placeholder=True),
    ])
    adapter = graph.input(prefix + '_adapter', 'Kit-compatible adapter, study order open',
                          K.ADAPTER, state=adapter_view, inferred=True)
    ligase = graph.input(prefix + '_ligase', 'Kit ligation master mix', K.CATALYST, inferred=True)
    enhancer = graph.input(prefix + '_ligation_enhancer', 'Reference NEBNext Ligation Enhancer',
                           K.CONDITION, inferred=True, source=finish_source)
    graph.declare_reviewed_scope((enhancer.id,), finish_source)
    precursor = Scene.duplex([copy], label='Selected cDNA duplex interval')
    precursor.note('top', 'Both adapter regions and their exact strand contacts are unresolved.')
    precursor.note('bottom', 'The second-strand interval contains dUTP; exact positions remain open.')
    adapted = graph.product(prefix + '_adapted', 'Adapter-bearing cDNA and ligation companions',
                            K.MOLECULAR, state=precursor, inferred=True)
    graph.react(prefix + '_ligate', 'INFERRED — attach library adapters', S.LIGATION,
                ((repaired, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
                 (enhancer, R.CONDITION)),
                (adapted,), geometry=AdapterLigationGeometry.unavailable(
                    'The dUTP-marked duplex carries through end preparation. Both 3′ dA termini '
                    'come from the kit-family reference. Native terminal chemistry, adapter '
                    'ends and junctions remain open.',
                    repaired.state, adapter.state),
                source=finish_source)

    user = graph.input(prefix + '_adapter_user', 'USER enzyme in the NEB adapter reference route',
                       K.CATALYST, inferred=True)
    opened = graph.product(prefix + '_opened_adapter', 'Representative opened adapters on ligated cDNA',
                           K.MOLECULAR, state=precursor, inferred=True)
    graph.react(prefix + '_open_adapter', 'INFERRED — open ligated NEB reference adapters before bead recovery',
                S.DIGESTION, ((adapted, R.TEMPLATE), (user, R.CATALYST)), (opened,),
                source=finish_source)
    graph.declare_reviewed_scope((user.id, prefix + '_open_adapter'),
                                 KIT_SOURCE + ' §§4.6.5–4.6.7')
    pcr_source = KIT_SOURCE + ' §§4.7.8–4.8.1'
    recovered = recover_input('_pcr_template', opened, 'Recovered adapter-ligated DNA',
                              K.MOLECULAR, KIT_SOURCE + ' §4.7', state=precursor)
    template = graph.product(prefix + '_pcr_aliquot', 'Reference 15 µL transferred for library PCR',
                             K.MOLECULAR, state=recovered.state, inferred=True)
    remainder = graph.product(prefix + '_pcr_remainder', 'Untransferred reference eluate',
                              K.MOLECULAR, state=recovered.state, inferred=True)
    graph.react(prefix + '_allocate_pcr', 'INFERRED — transfer 15 µL of the recovered 17 µL eluate',
                S.SPLIT, ((recovered, R.TEMPLATE),), (template, remainder), source=pcr_source,
                changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The reference specifies only the transferred volume.'))
    graph.declare_reviewed_scope((template.id, remainder.id, prefix + '_allocate_pcr'), pcr_source)
    forward = graph.input(prefix + '_pcr_forward', 'Universal or i5 primer', K.OLIGO, inferred=True)
    reverse = graph.input(prefix + '_pcr_reverse', 'Indexed i7 primer', K.OLIGO, inferred=True)
    pcr_mix = graph.input(prefix + '_pcr_mix', 'Reference NEBNext Ultra II Q5 Master Mix',
                          K.CATALYST, inferred=True, source=pcr_source)
    indexed_view = Scene.duplex([copy], label='Selected amplified library duplex interior')
    indexed_view.note('top', 'The retained first-strand-derived interval persists through amplification. '
                      'The study outer ends, index and dUTP-marked strand fate remain open.')
    amplified = graph.product(prefix + '_amplified', 'Amplified directional library mixture',
                              K.MOLECULAR, state=indexed_view, inferred=True)
    graph.react(prefix + '_pcr', 'INFERRED — amplify and index the library', S.PCR,
                ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (pcr_mix, R.CATALYST)), (amplified,), geometry=PCRGeometry.unavailable(
                     template.state, reason='The first-strand cDNA interval is carried into the recovered '
                     'PCR precursor. The second-strand fate, opened adapter arms and actual '
                     'index-primer pair remain unassigned.'),
                source=pcr_source)
    graph.declare_reviewed_scope((end_mix.id, prefix + '_end_prep', adapter.id,
                                 ligase.id, prefix + '_ligate'), finish_source)
    graph.declare_reviewed_scope((forward.id, reverse.id, pcr_mix.id, prefix + '_pcr'),
                                 pcr_source)
    reference_source = 'NEB E7335/E7500 et al. manual, Set 1 table and NEBNext adaptor diagram'
    index1 = [
        Segment('Reference Index 1 outer region', 'CAAGCAGAAGACGGCATACGAGAT', inferred=True),
        Segment('Reference Index 1', 'CGTGAT', inferred=True, feature=feature('neb_reference_index1', 'sample_index', 'fixed')),
        Segment('Reference Index 1 paired region', 'GACTGGAGTTCAGACGTGTGCTCTTCCGATC', inferred=True),
        Segment('Reference Index 1 terminal base', 'T', inferred=True,
                note='Terminal C–T phosphorothioate linkage in the vendor order.'),
    ]
    contact = Scene()
    footprint = Segment('Reference opened adapter arm', NEBNEXT_ARM_READ2, inferred=True)
    contact.strand('adapter', [footprint])
    contact.anneal('NEBNext Index 1', index1, 'adapter', pair=(index1[2].name, footprint.name))
    graph.annotate(DetailView(prefix + '_pcr', 'INFERRED — reference i7 primer contact',
                              'The E7335 Set 1 Index 1 primer pairs with the reference NEB opened '
                              'adapter arm. The study index, adapter and binding site remain open. '
                              + reference_source, state=contact))
    library = recover_input('_library', amplified, 'Human library, directional reference conditional',
                            K.LIBRARY, KIT_SOURCE + ' §4.9', state=amplified.state)
    acquisition_source = 'Wang et al. 2020, Supplementary Table 1, human HEK293T runs'
    hiseq = graph.input(prefix + '_hiseq_xten', 'Illumina HiSeq X Ten',
                        K.CONDITION, source=acquisition_source)
    submitted = graph.product(prefix + '_submitted_library',
                              'Recovered human library submitted for sequencing',
                              K.LIBRARY, state=library.state, source=acquisition_source)
    graph.react(prefix + '_submit_library', 'Submit the recovered human library stock',
                S.GENERIC, ((library, R.TEMPLATE), (hiseq, R.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((hiseq.id, prefix + '_submit_library', submitted.id),
                                 acquisition_source)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(DepositedReadLayout(HEK_RUNS[prefix], (('Read 1', 150), ('Read 2', 150)),
                         f'https://www.ncbi.nlm.nih.gov/sra/{HEK_RUNS[prefix]}'),),
        read_uses={
            'Read 1': 'Map one end of the RNA-derived cDNA fragment for IP/input comparison.',
            'Read 2': 'Map the opposite end of the same fragment for the paired comparison.',
        },
        limitation='Published Table 1, human HiSeq X Ten runs. Physical read-primer sites '
                   'and sample index geometry remain open.'))
    graph.declare_reviewed_scope((prefix + '_rt', prefix + '_rt_primer', prefix + '_make_first',
                                 prefix + '_ds_mix', prefix + '_dutp',
                                 prefix + '_make_duplex'), SOURCE + '; ' + KIT_SOURCE)


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['poly_a_rna']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('fragmented_rna', 'Select a fragment of the recovered poly(A) RNA',
         'The drawn fragment shows a selected site. The initial RNA view shows only a short poly(A) segment.'),
        ('tagged_rna', 'Tag a selected methylated RNA site',
         'The selected adenosine proceeds through hydroxymethyl and sulfhydryl-bearing states before biotin coupling.'),
        ('recovered_rna', 'Recover the affinity-enriched RNA',
         'Capture and elution separate the enriched material from its reserved input. The post-elution tag chemistry remains open.'),
        ('enriched_duplex', 'INFERRED — make a directional cDNA duplex',
         'The directional kit comparison supplies dUTP in the second strand. Actual kit use remains open.'),
        ('enriched_adapted', 'INFERRED — prepare ends and attach library adapters',
         'The selected cDNA interval persists. The historical adapter variant and occupied junctions remain open.'),
        ('enriched_submitted_library', 'INFERRED — amplify and recover the sequencing library',
         'The retained cDNA interval supplies two mate alignments. Actual outer ends and the index member remain open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    ip_plan = graph.sequencing['enriched_submitted_library']
    input_plan = graph.sequencing['input_submitted_library']
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_m6a-seal.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info('The two reported 150-base mates identify the RNA-derived fragment. '
             'Its enrichment in IP relative to input supplies the methylation signal. '
             'The site’s methyl group and biotin tag are represented in the RNA workflow. '
             'The readout measures enrichment across the fragment interval.'),
        read_spec_table((read_spec(read, ip_plan.read_lengths[read], ip_plan.read_uses[read], 'include')
                         for read in ip_plan.acquired_roles), ip_plan.limitation),
        info('The article names NEBNext Ultra II RNA Library Prep. The matched GEO records '
             'specify the Directional kit. The cDNA and adapter steps show the directional '
             'comparison. The article reserves labeled RNA for input, while the deposited '
             'input record describes fragmented RNA collected before labeling.'),
        '<h2>From recovered poly(A) RNA to the affinity-enriched library</h2>',
        workflow_panel(retained),
        '<details><summary>Full affinity-enrichment route</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'enriched_submitted_library')),
        '</details>',
        '<details><summary>Independent matched-input library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'input_submitted_library')),
        '</details>',
        '<details><summary>Directional kit contacts and matched archives</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        deposited_read_layouts(ip_plan, 'HEK293T replicate 1 IP'),
        deposited_read_layouts(input_plan, 'HEK293T replicate 1 input'),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check('Matched input is allocated from biotin-labeled RNA',
          graph.steps['reserve_input'].inputs[0].material, 'tagged_rna')
    check('Directional reference end preparation receives purified cDNA on both routes',
          tuple(graph.steps[prefix + '_end_prep'].inputs[0].material
                for prefix in ('input', 'enriched')),
          ('input_clean_cdna', 'enriched_clean_cdna'))
    check('Enriched cDNA uses the actual recovered affinity fraction',
          graph.steps['enriched_make_first'].inputs[0].material, 'recovered_rna')
    check('The selected first-strand interval is preserved in both submitted libraries',
          tuple(graph.materials[arm + '_first'].state.strands['cDNA'].segs ==
                graph.materials[arm + '_submitted_library'].state.strands['top'].segs
                for arm in ('input', 'enriched')), (True, True))
    check('Outstanding Methods keep the preview private', bool(graph.publication_problems()), True)
    check.report()
