"""Source-qualified NICHE-seq naive lymph-node frontend; private partial graph.

Defining Results identify the original MARS-seq route. The delegated
first-strand transition is represented at material level.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SequencingPlan, SourceItem,
                            Terminal, Disposition, DetailView, AnnotationSlot)
from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from protocol_model import molecule, role
PHOTOACTIVATION_NM = 820
IMAGING_NM = 940
AUTHORITY = ('Associated author manuscript PMC7234837/EMS86422, main47/49/51, '
             'reference7 and reference17; detailed supplementary Methods gated. '
             'The final published Results corroborate the naive lymph-node MARS-seq handoff.')
MARS_SOURCE = ('Jaitin et al. 2014, doi:10.1126/science.1247651, Results and supplementary Table S7; '
               'the NICHE-seq Results identify this delegate for sorted cells.')

PAGE_FILE = 'niche-seq.html'


def render_page():
    from page import head, info
    from protocol_views import render_annotations

    graph = protocol_graph()
    title = 'NICHE-seq — private naive lymph-node schematic'
    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="01_niche-seq.html">Research notes</a></p>',
        info('The first-strand view follows the cited 2014 MARS-seq architecture. '
             'The local supplement, oligo assignments and downstream geometry remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library_at_acquisition')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</main>',
    ))


def mars_reference_contact():
    """Representative subinterval of the cited MARS-seq poly(A) contact."""
    poly_a = Segment('mRNA poly(A) contact interval', 'A' * 8)
    poly_t = Segment('oligo(dT) contact interval', 'T' * 8)
    scene = Scene()
    scene.strand('mRNA', [poly_a])
    scene.anneal('reference MARS-seq RT primer', [poly_t],
                 to='mRNA', pair=(poly_t.name, poly_a.name))
    return scene


def protocol_graph():
    g = ProtocolGraph('NICHE-seq: naive inguinal lymph-node niche selection',
                      authority=AUTHORITY, representation='published_instance')
    tissue = g.input('prepared_ln', 'Naive inguinal lymph node in prepared PA-GFP host mouse, '
                     'with transferred TdTomato+ T-cell and CFP+ B-cell landmarks; '
                     'upstream transfers/imaging preparation outside selected boundary',
                     K.BIOLOGICAL, primary=True)
    laser = g.input('activation_condition', f'Source two-photon irradiation at {PHOTOACTIVATION_NM}nm '
                    'of selected B-cell follicle or T-cell region; duration/dose unassembled', K.CONDITION)
    activated = g.product('activated_tissue', 'Source spatially activated PA-GFP protein '
                          'reporter population in tissue; no nucleotide barcode or perfect ROI confinement asserted', K.MOLECULAR)
    g.react('photoactivate', 'Source local protein-reporter photoactivation', S.CHEMICAL_CONVERSION,
            ((tissue, R.TEMPLATE), (laser, R.CONDITION)), (activated,))
    imaging = g.input('imaging_condition', f'Source subsequent imaging at {IMAGING_NM}nm; '
                      'optical readout of reporter, no sequencing cycles', K.CONDITION)
    imaged = g.product('imaged_tissue', 'Same prepared tissue after optical inspection', K.MOLECULAR)
    g.react('image', 'Source confirm activated fluorescence', S.GENERIC,
            ((activated, R.TEMPLATE), (imaging, R.CONDITION)), (imaged,), changes_molecule=False)
    dissociation = g.input('dissociation_condition', 'Source tissue dissociation; exact historical '
                           'enzymes, doses, fractions and viability gate unassembled from unread supplementary Methods', K.CONDITION)
    cells = g.product('cell_suspension', 'Source dissociated tissue cell suspension; '
                      'recovery and remaining tissue fractions unassembled', K.MOLECULAR)
    g.react('dissociate', 'Opaque source tissue dissociation boundary', S.MAGIC,
            ((imaged, R.TEMPLATE), (dissociation, R.CONDITION)), (cells,),
            reason='Main47 confirms dissociation before FACS, but detailed supplementary Methods are gated; no invented recovery or physical fractions.')
    gate = g.input('facs_condition', 'Source fluorescence-based FACS of photoactivated PA-GFP+ '
                   'single cells; full gates/plate stocks unassembled', K.CONDITION)
    selected = g.product('sorted_cells', 'Physically sorted photoactivated single-cell preparation; '
                         'not a computational subset of total-tissue reads', K.MOLECULAR)
    excluded = g.product('other_cells', 'Unselected cells outside chosen FACS collection; '
                         'amount and later fate unassigned', K.MOLECULAR)
    g.react('facs', 'Source physical single-cell FACS collection', S.SAMPLING,
            ((cells, R.TEMPLATE), (gate, R.CONDITION)), (selected, excluded))
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                            'Source selection does not establish the later fate of uncollected cells.'))
    reference_primer = mars_reference_contact().strands['reference MARS-seq RT primer']
    primer = g.input('mars_rt_primer', 'Barcoded oligo(dT) first-strand primer of the cited MARS-seq method',
                     K.OLIGO, source=MARS_SOURCE, inferred=True,
                     state=molecule('Reference MARS-seq RT primer interval', reference_primer.segs))
    rt = g.input('mars_rt_enzyme', 'Reverse transcriptase for the delegated first-strand step',
                 K.CATALYST, source=MARS_SOURCE)
    cdna = g.product('first_strand_cdna', 'Barcoded first-strand cDNA from sorted niche-cell mRNA',
                     K.MOLECULAR,
                     state=molecule('Delegated first-strand precursor', (
                         Segment('T7 promoter in cited MARS-seq primer', 'TAATACGACTCACTATAGGG',
                                 inferred=True),
                         role('other fixed primer-arm bases; local sequence unassigned'),
                         Segment('cell barcode', '[cell barcode]', placeholder=True,
                                 feature=feature('niche.mars_cell', 'cell_barcode', 'unknown')),
                         Segment('molecular tag', '[molecular tag]', placeholder=True,
                                 feature=feature('niche.mars_umi', 'umi', 'unknown')),
                         role('transcript-derived cDNA'),
                     )))
    g.react('mars_first_strand', 'INFERRED — copy sorted-cell mRNA with the cited barcoded RT primer',
            S.REVERSE_TRANSCRIPTION,
            ((selected, R.TEMPLATE), (primer, R.STRUCTURAL), (rt, R.CATALYST)), (cdna,))
    g.annotate(DetailView(
        'mars_first_strand', 'INFERRED — cited MARS-seq poly(A) contact',
        'Jaitin et al. Table S7 supplies the reference oligo(dT) geometry. '
        'The drawing shows a subinterval, with exact NICHE-seq oligo lengths and identities open.',
        state=mars_reference_contact()))
    stocks = g.input('mars_stocks', 'Downstream MARS-seq library-preparation stocks; exact local implementation open',
                     K.MOLECULAR)
    library = g.product('library', 'Source MARS-seq library from physically selected niche cells',
                        K.LIBRARY)
    g.react('mars', 'Continue from the barcoded cDNA through delegated MARS-seq library preparation', S.MAGIC,
            ((cdna, R.TEMPLATE), (stocks, R.STRUCTURAL)), (library,),
            reason='Jaitin2014 supplies the first-strand precursor type. Local collection and workup details, '
                   'the exact reaction oligos, pooling and downstream library geometry remain open.')
    run_source = 'GEO GSM2788364, SRA SRX3200876 and SRR6053937, uninfected sample AB1655.'
    sequencer = g.input('nextseq_500', 'Illumina NextSeq 500', K.CONDITION, source=run_source)
    submitted = g.product('library_at_acquisition', 'Selected niche-cell library at acquisition',
                          K.LIBRARY, state=library.state)
    g.react('load_library', 'Submit the niche-cell library to the NextSeq 500',
            S.GENERIC, ((library, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'load_library', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        limitation='GEO GSM2788364 identifies uninfected PA-GFP-positive lymph-node T-zone sample '
                   'AB1655 and links SRX3200876. Its NextSeq 500 run SRR6053937 is listed as '
                   'single-end, averaging 66 bases per deposited spot. The archive leaves the instrument '
                   'cycle mask, index handling and primer landing unresolved. PA-GFP is a fluorescence label.'))
    g.declare_reviewed_scope(('prepared_ln','activation_condition','photoactivate','imaging_condition','image','dissociation_condition','dissociate','facs_condition','facs'),AUTHORITY)
    g.declare_reviewed_scope(('mars_rt_primer','mars_rt_enzyme','mars_first_strand'), MARS_SOURCE)
    g.add_source_item(SourceItem('pending', AUTHORITY,
                      'Local supplementary Methods, exact landing and pooling, and whole library remain open.'))
    return g

def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('FACS collection uses dissociated tissue', g.steps['facs'].inputs[0].material, 'cell_suspension')
    c('Delegated first-strand synthesis uses the physically collected cells',
      g.steps['mars_first_strand'].inputs[0].material, 'sorted_cells')
    c('The later MARS library route consumes the barcoded cDNA',
      g.steps['mars'].inputs[0].material, 'first_strand_cdna')
    c('Unselected cells are not silently discarded reads', g.terminals['other_cells'].disposition, Disposition.UNRESOLVED)
    source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                    'science.aao4277_PMC7234837.xml.txt', 'https://doi.org/10.1126/science.aao4277')
    if have(c, source):
        text = source.path.read_text()
        c('Whole source activation wavelength', f'at {PHOTOACTIVATION_NM} nm' in text, True)
        c('Whole source imaging wavelength', f'at {IMAGING_NM} nm' in text, True)
        c('Inspected original is author manuscript', 'Funders Author Manuscripts' in text, True)
    c('Partial frontend cannot claim full sequencing readiness', bool(g.publication_problems()), True)
    c.report()

if __name__ == '__main__':
    selftest()
