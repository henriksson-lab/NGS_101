"""Private source model of the HT-SELEX sequencing preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Scene, Segment, complement_segments, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind
from protocol_model import role

PAGE_FILE = 'chem.html'
TITLE = 'Multiplexed HT-SELEX — sequencing preparation'
DOI = 'https://doi.org/10.1101/gr.100552.109'
SUPPLEMENT = 'https://genome.cshlp.org/content/suppl/2010/04/01/gr.100552.109.DC1'
SOURCE = 'Jolma et al. Genome Research 20:861–873 (2010), Fig. 1B–C and pp. 870–871'
BARCODES = ('AAACA', 'AAAGC')


def pool_scene(barcodes):
    scene = Scene()
    for number, barcode in enumerate(barcodes, start=1):
        identifier = feature(f'barcode_{barcode.lower()}', 'sample_index', 'fixed',
                             note='In-read sample barcode including its checksum; Figure 1B example')
        parts = [role('Left primer-binding and bridge flank'),
                 Segment('Example 4-base barcode and 1-base checksum', barcode, feature=identifier),
                 Segment('Variable 14-base ligand', 'N' * 14, placeholder=True),
                 role('Common and right bridge-primer flank')]
        label = f'Illustrative barcoded PCR product {barcode}'
        scene.strand(f'top{number}', parts, label=label)
        bottom = complement_segments(parts)
        scene.anneal(f'bottom{number}', bottom, to=f'top{number}',
                     pair=(parts[1].name + "'", parts[1].name),
                     unpaired=tuple(part.name for part in bottom if part.is_role_token()), label=label)
    return scene


def protocol_graph(*, gel_extract=False):
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    examples = tuple(graph.input(f'well_{number}', 'PCR product from one selection well',
                                 MaterialKind.LIBRARY, state=pool_scene((barcode,)),
                                 primary=number == 1)
                     for number, barcode in enumerate(BARCODES, start=1))
    population = pool_scene(BARCODES)
    pooled = graph.product('pooled', 'Multiplexed PCR-product pool', MaterialKind.LIBRARY,
                           state=population)
    graph.react('pool', 'Pool products from separate wells after estimating concentrations',
                StepKind.POOL, tuple((well, InputRole.TEMPLATE) for well in examples),
                (pooled,), changes_molecule=False)
    if gel_extract:
        method = 'QIAGEN MinElute gel-extraction path: recover expected 105-bp band'
        reject_label = 'Uncollected gel regions and extraction rejects'
    else:
        method = 'QIAGEN MinElute PCR purification when the expected band is the only band seen'
        reject_label = 'Physically separated purification rejects'
    cleaner = graph.input('cleanup_reagent', method, MaterialKind.SELECTION)
    cleaned = graph.product('cleaned', 'Purified, in-read barcoded pool', MaterialKind.LIBRARY,
                             state=population)
    reject = graph.product('cleanup_reject', reject_label, MaterialKind.WASTE)
    graph.react('cleanup', method, StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (cleaner, InputRole.SELECTION)), (cleaned, reject))
    graph.discard(reject, 'Physical cleanup rejects; composition and yield are unassigned.')
    platform = graph.input('instrument', 'Illumina Genome Analyzer mk.2', MaterialKind.CONDITION,
                           source=SOURCE)
    qc = graph.product('concentration_qc', 'Analytical material for NanoDrop concentration',
                       MaterialKind.QC)
    retained = graph.product('measured_pool', 'Multiplexed pool retained after analytical allocation',
                             MaterialKind.LIBRARY, state=cleaned.state)
    graph.react('analysis_allocation', 'Separate the analytical contribution from the sequencing pool',
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (qc, retained), changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, 'Source concentration measurement.'))
    submitted = graph.product('submitted_pool', 'Pool supplied at the reported 3 pM',
                              MaterialKind.LIBRARY, state=retained.state)
    graph.react('submit', 'Submit the retained barcoded pool for sequencing',
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False)
    graph.sequence(submitted, SequencingPlan(acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Read the inline sample barcode and checksum, then the ligand and common-sequence check.'}, limitation='Illumina Genome Analyzer mk.2 with a custom '
        'SELEX sequencing primer. The insert read carries the barcode/checksum, ligand and '
        'a common-sequence check. Primer sequence and total acquired cycles remain open.'))
    graph.declare_reviewed_scope(('well_1', 'well_2', 'pooled', 'pool', 'cleanup_reagent',
                                  'cleaned', 'cleanup_reject', 'cleanup', 'analysis_allocation', 'instrument',
                                  'submit', 'submitted_pool'), SOURCE)
    graph.add_source_item(SourceItem('table_s3', 'Native ligand, partially nested primer series and sequencing primer',
                                     SUPPLEMENT))
    graph.add_source_item(SourceItem('cleanup_manual', 'Historical MinElute procedure for the selected cleanup route',
                                     SOURCE + ', Sequencing sample preparation and sequencing'))
    return graph


def render_page():
    return '\n'.join((head(TITLE), '<main class="wrap">', f'<h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        info(f'<a href="{DOI}">Jolma et al. (2010)</a> describe a direct sequencing path '
             'for amplified ligand DNA. The diagrams begin at the per-well PCR products. '
             'The barcode examples illustrate in-read multiplexing; the study’s actual lane '
             'assignments, ligand flanks and native primer sequences remain open.'),
        '<h2>Direct PCR-product purification</h2>',
        workflow_panel(workflow_from_protocol_graph(protocol_graph(), 'submitted_pool')),
        '<h2>Gel extraction if additional bands are present</h2>',
        workflow_panel(workflow_from_protocol_graph(protocol_graph(gel_extract=True), 'submitted_pool')),
        '</main>'))


def selftest():
    from checks import Check
    c = Check()
    direct, gel = protocol_graph(), protocol_graph(gel_extract=True)
    for label, graph in (('direct', direct), ('gel', gel)):
        c(f'{label} preparation preserves independent input libraries',
          tuple(port.material for port in graph.steps['pool'].inputs), ('well_1', 'well_2'))
        c(f'{label} workflow is blocked on the named supplement and cleanup original',
          set(graph.publication_problems()), {
            "authoritative source item 'table_s3' is not accounted for",
            "authoritative source item 'cleanup_manual' is not accounted for"})
    c('Each conditional cleanup uses its own source reagent',
      direct.materials['cleanup_reagent'].label != gel.materials['cleanup_reagent'].label, True)
    c('Private page has no completion marker', 'data-protocol-complete=' in render_page(), False)
    c.report()
