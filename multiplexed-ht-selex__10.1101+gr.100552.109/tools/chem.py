"""Private source model of the HT-SELEX sequencing preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from chemdraw import Scene, Segment, complement_segments, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceCoverage, SourceItem, StepKind)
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
                 Segment('Five bases of the common-sequence check', 'N' * 5, placeholder=True),
                 role('Remaining common and right bridge-primer flank')]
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
    graph.react('pool', 'Combine independently barcoded ligand amplicons from separate wells',
                StepKind.POOL, tuple((well, InputRole.TEMPLATE) for well in examples),
                (pooled,), changes_molecule=False)
    if gel_extract:
        method = 'Retain the expected 105-bp DNA band by MinElute gel extraction'
        reject_label = 'Uncollected gel regions and extraction rejects'
    else:
        method = 'Retain the pooled amplicons by MinElute PCR purification'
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
    graph.cover_source_item(SourceCoverage(
        'cleanup_manual', 'not applicable', reason=
        'QIAGEN MinElute PCR purification and gel extraction are standard silica-column cleanups. '
        'They retain the pooled duplex without changing its sequence or ends, so no historical '
        'kit revision is needed (user rule 2026-12-20). The Methods state which route applies.'))
    return graph


def render_page():
    graph = protocol_graph()
    alternate = protocol_graph(gel_extract=True)
    return '\n'.join((head(TITLE), '<main class="wrap">', f'<h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        info('Amplified ligand DNAs from separate human transcription-factor selection wells '
             'are sequenced together. The barcode examples are illustrative.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', 'unassigned',
                                   'Four-base sample identifier and one checksum base, '
                                   '14-base ligand, then a five-base common-sequence check.',
                                   'extract_then_include'),),
                        'Reported for the Genome Analyzer mk.2. The custom primer sequence, '
                        'total acquired cycles and exact well-to-barcode assignments remain open.'),
        '<h2>From per-well ligand amplicons to a purified sequencing pool</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'cleaned')),
        '<details><summary>Alternate 105-bp gel recovery if other bands are present</summary>',
        workflow_panel(workflow_from_protocol_graph(alternate, 'cleaned', stop_steps={'pool'})),
        '</details>',
        '<details><summary>Concentration check and sequencing submission</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_pool', stop_steps={'cleanup'})),
        '</details>',
        f'<p><a href="{DOI}">Jolma et al. (2010), Fig. 1 and Methods</a></p>', '</main>'))


def selftest():
    from checks import Check
    c = Check()
    direct, gel = protocol_graph(), protocol_graph(gel_extract=True)
    for label, graph in (('direct', direct), ('gel', gel)):
        c(f'{label} preparation preserves independent input libraries',
          tuple(port.material for port in graph.steps['pool'].inputs), ('well_1', 'well_2'))
        c(f'{label} workflow is blocked on the named supplement',
          set(graph.publication_problems()), {
            "authoritative source item 'table_s3' is not accounted for"})
    c('Each conditional cleanup uses its own source reagent',
      direct.materials['cleanup_reagent'].label != gel.materials['cleanup_reagent'].label, True)
    c('Private page has no completion marker', 'data-protocol-complete=' in render_page(), False)
    c.report()
