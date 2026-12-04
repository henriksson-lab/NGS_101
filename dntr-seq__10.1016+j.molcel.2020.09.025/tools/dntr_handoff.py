"""Private DNTR-seq model of the paired mammalian library inputs."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Scene, Segment, complement_segments, panel, workflow_from_protocol_graph, workflow_panel
from nextera import ADAPTOR_S5, ADAPTOR_S7, ME, ME_RC, TAGMENTATION_GAP
from protocol_graph import (
    Disposition,
    InputRole,
    MaterialKind,
    ProtocolGraph,
    SourceItem,
    StepKind,
    Terminal,
)

SOURCE = 'Zachariadis et al. Molecular Cell (2020), STAR Methods pp. e2–e3'
PAPER = "https://www.researchgate.net/publication/346252820_A_Highly_Scalable_Method_for_Joint_Whole-Genome_Sequencing_and_Gene-Expression_Profiling_of_Single_Cells"
PAGE_FILE = 'dntr-seq.html'


def adapter_loading_view():
    scene = Scene()
    for label, sequence in (('ME-A', ADAPTOR_S5), ('ME-B', ADAPTOR_S7)):
        handle = Segment(label + ' handle', sequence[:-len(ME)])
        end = Segment(label + ' mosaic end', ME)
        partner = Segment(label + ' ME-Rev partner', ME_RC)
        scene.strand(label, [handle, end])
        scene.anneal(label + ' loaded duplex', [partner], to=label,
                     pair=(partner.name, end.name), mod5='phosphate')
    scene.note('ME-A loaded duplex', 'Separate ME-A and ME-B adapter duplexes')
    scene.blank('ME-B')
    return scene


def nuclear_tagmentation_view():
    core = Segment('Shared genomic interval', 'X' * 24, placeholder=True)
    other, = complement_segments([core])
    left = Segment('Left target stagger', 'X' * TAGMENTATION_GAP, placeholder=True)
    right = Segment('Right target stagger', 'X' * TAGMENTATION_GAP, placeholder=True)
    me_a = Segment('Transferred ME-A', ADAPTOR_S5, inferred=True)
    me_b = Segment('Transferred ME-B', ADAPTOR_S7, inferred=True)
    scene = Scene()
    scene.strand('left-tagged strand', [me_a, left, core], label='Selected ME-A/ME-B product')
    scene.anneal('right-tagged strand', [me_b, right, other], to='left-tagged strand',
                 pair=(other.name, core.name), label='Complementary genomic strand')
    scene.junction('left-tagged strand', me_a.name, left.name, 'Inferred genomic junction')
    scene.junction('right-tagged strand', me_b.name, right.name, 'Inferred genomic junction')
    scene.note('left-tagged strand', 'Opposing 9-nt target staggers precede PCR. The drawn '
               'end combination is one representative fragment.')
    return scene


def protocol_graph():
    graph = ProtocolGraph('DNTR-seq host DNA and mRNA library inputs', authority=SOURCE,
                          representation='published_instance')
    cell = graph.input('cell', 'One sorted mammalian cell in its original well',
                       MaterialKind.BIOLOGICAL, primary=True)
    lysis = graph.input('lysis_buffer', 'Cell lysis buffer', MaterialKind.CONDITION)
    primer = graph.input('oligo_dt', 'Oligo-dT primer present in the initial lysis mix',
                         MaterialKind.OLIGO)
    ercc = graph.input('ercc', 'Independent ERCC RNA spike-in in the lysis mix',
                       MaterialKind.MOLECULAR)
    lysate = graph.product('lysed_cell', 'Cytosolic lysate and intact nucleus in one well',
                           MaterialKind.BIOLOGICAL)
    graph.react('lyse', 'Release cytosol while preserving the nucleus', StepKind.EXTRACTION,
                ((cell, InputRole.TEMPLATE), (lysis, InputRole.CONDITION),
                 (primer, InputRole.STRUCTURAL), (ercc, InputRole.STRUCTURAL)),
                (lysate,), source=SOURCE)

    transfer = graph.input('transfer', 'Centrifugation and aspiration above the well bottom',
                           MaterialKind.CONDITION)
    cytosol = graph.product('cytosol', 'Cytosolic aliquot in the receiving well plate',
                            MaterialKind.MOLECULAR)
    nucleus = graph.product('nuclear_fraction', 'Retained nucleus and residual material in the original well',
                            MaterialKind.BIOLOGICAL)
    graph.react('fractionate', 'Transfer cytosolic lysate; retain the nucleus in the original well',
                StepKind.SPLIT, ((lysate, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)),
                (cytosol, nucleus), changes_molecule=False, source=SOURCE)

    proteinase = graph.input('proteinase_k', 'Proteinase K for nuclear lysis',
                             MaterialKind.CATALYST)
    released_dna = graph.product('released_dna', 'Accessible genomic DNA with proteolysis products',
                                 MaterialKind.MOLECULAR)
    graph.react('release_dna', 'Release genomic DNA from the retained nuclear fraction',
                StepKind.DEPROTEINIZATION,
                ((nucleus, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)),
                (released_dna,), source=SOURCE)
    heat = graph.input('proteinase_heat', 'Reported Proteinase K heat inactivation',
                       MaterialKind.CONDITION)
    accessible = graph.product('accessible_dna', 'Genomic DNA retained after protease inactivation',
                               MaterialKind.MOLECULAR)
    graph.react('inactivate_proteinase', 'Heat-inactivate Proteinase K in the same well',
                StepKind.THERMAL_TREATMENT,
                ((released_dna, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (accessible,), source=SOURCE)
    loaded = graph.input('loaded_tn5', 'Preloaded Tn5 stock with the published mosaic-end oligos',
                         MaterialKind.MOLECULAR)
    transposase = graph.product('tn5_catalyst', 'Transposase component of the loaded stock',
                                MaterialKind.CATALYST)
    adapters = graph.product('loaded_adapters', 'Published ME-A/ME-B and ME-Rev oligos',
                             MaterialKind.ADAPTER, state=adapter_loading_view(),
                             source=SOURCE + ', Key Resources Table p. e2')
    graph.react('identify_loaded_components', 'Identify the co-present components of the loaded Tn5',
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE),), (transposase, adapters),
                source=SOURCE, changes_molecule=False)
    buffer = graph.input('tagmentation_buffer', 'Reported nuclear tagmentation buffer',
                         MaterialKind.CONDITION)
    product = graph.product('tagged_dna', 'Selected tagmented genomic DNA with adapter arms',
                            MaterialKind.MOLECULAR, state=nuclear_tagmentation_view(), inferred=True)
    graph.react('tagment', 'INFERRED — attach the mosaic-end adapters while fragmenting genomic DNA',
                StepKind.TAGMENTATION,
                ((accessible, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (transposase, InputRole.CATALYST),
                 (buffer, InputRole.CONDITION)), (product,), source=SOURCE)
    quench = graph.input('tn5_quench', 'Reported SDS inactivation treatment', MaterialKind.CONDITION)
    quenched = graph.product('quenched_genomic_input', 'Tagmented genomic preparation for same-well PCR',
                             MaterialKind.MOLECULAR, state=product.state, inferred=True)
    graph.react('quench_tn5', 'Inactivate Tn5 with SDS before same-well barcoding',
                StepKind.QUENCHING, ((product, InputRole.TEMPLATE), (quench, InputRole.CONDITION)),
                (quenched,), source=SOURCE, changes_molecule=False)
    graph.mark_terminal(Terminal(cytosol.id, Disposition.UNRESOLVED,
                                 'Cytosolic input to the mRNA preparation.'))
    graph.mark_terminal(Terminal(quenched.id, Disposition.UNRESOLVED,
                                 'Table S4 orders and indexed nuclear-library assembly remain open.'))
    graph.add_source_item(SourceItem(
        'pending_library_sources', 'Published Table S4, study-era detailed protocol and cited Smart-Seq2 procedure',
        'The nuclear tagmentation is drawn through quenching. The study index orders and '
        'the complete independent mRNA preparation remain open.',
    ))
    return graph


def render_page():
    from page import head, info

    graph = protocol_graph()
    return '\n'.join((
        head('DNTR-seq'), '<main class="wrap"><h1>DNTR-seq</h1>',
        f'<p><a href="{PAPER}">Published Key Resources and Methods</a> · '
        '<a href="01_dntr_seq.html">Research notes</a></p>',
        info('Private preparation view. INFERRED — the tagmented duplex represents one '
             'selected ME-A/ME-B product. The independently transferred cytosolic fraction '
             'and the native genomic PCR geometry remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'quenched_genomic_input')),
        panel(graph.materials['loaded_adapters'].state.rows(),
              caption='Published ME-A and ME-B paired to the phosphorylated ME-Rev'),
        '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    checks = Check()
    checks('Both fractions derive from the same pre-transfer well',
           graph.steps['fractionate'].outputs, ('cytosol', 'nuclear_fraction'))
    checks('DNA preparation uses the retained nucleus',
           graph.steps['release_dna'].inputs[0].material, 'nuclear_fraction')
    checks('The transferred cytosol stays separate from nuclear proteolysis',
           graph._consumers['cytosol'], [])
    checks('Partial graph remains private', bool(graph.publication_problems()), True)
    checks.report()


if __name__ == '__main__':
    selftest()
