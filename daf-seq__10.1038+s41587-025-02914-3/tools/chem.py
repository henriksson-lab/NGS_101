"""Source-owned DAF-seq, published SI cell-input benchmark route.

The final published Methods were read; the selected route is the SI cell-input benchmark.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState,Row,Scene,Segment,revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
TITLE='DAF-seq selected published SI targeted cell-input route'
AUTHORITY='Published Nature Biotechnology version of record (final PDF), Methods "Nuclei isolation", "DddA reactions", "PCR amplification of SsDddA-treated gDNA" and "Library preparation and sequencing"; published SI MOESM1 Supplementary Note printed pp. 9–15 (cell-input benchmark pp. 14–15) and Supplementary Tables MOESM3. Product end intervals are inferred from published PCR primer incorporation.'
FORWARD='AATCACTATATTTCCATACTACTCA'
REVERSE='TACACCTAATRCAATAACARCCT'
TARGET='hg38 chr3:179229955-179234791'
# UCSC hg38 chr3:179229700–179235050, queried as zero-based half-open.
# The displayed intervals preserve the unconverted human reference.
FORWARD_REFERENCE_START = 179229957
REVERSE_REFERENCE_START = 179234768
REVERSE_REFERENCE_ALLELE = 'TACACCTAATGCAATAACAGCCT'
def primer_scene(seq):
    sc=Scene();parts=[];start=0
    for i,b in enumerate(seq):
        if b=='R':
            if i>start:parts.append(Segment('fixed_'+str(start),seq[start:i]))
            parts.append(Segment('source_purine_'+str(i),'R',placeholder=True,note='Source constrained primer pool R=A/G, not N or a molecular identifier'));start=i+1
    if start<len(seq):parts.append(Segment('fixed_'+str(start),seq[start:]))
    sc.strand('primer',parts);return sc
def genomic_target_scene(interior, label, note):
    """INFERRED local view of the chr3 target in the treated genomic DNA.

    The flanks are the unconverted hg38 reference at the two published primer
    sites; the reverse flank uses the reference allele matched by the R=G/G
    member of the primer pool. Individual molecules can differ (variants,
    deamination), so the flanks are inferred and the interior stays a placeholder.
    """
    duplex = Scene.duplex([
        Segment('forward-primer site (hg38 reference)', FORWARD, inferred=True),
        Segment(interior, 'X' * 24, placeholder=True),
        Segment('reverse-primer site (hg38 reference)', revcomp(REVERSE_REFERENCE_ALLELE),
                inferred=True),
    ], label=label)
    duplex.note('top', note)
    return duplex


def chromatin_target():
    return genomic_target_scene('target interval, C at accessible and protected sites',
                                'INFERRED chr3 target in chromatin DNA',
                                'Protein-bound and nucleosomal DNA is protected from deamination.')


def deaminated_target():
    return genomic_target_scene('target interval, U at accessible cytidines',
                                'INFERRED deaminated chr3 target',
                                'Each strand carries its own stochastic pattern of U; protected C remains C.')


def selected_pcr_precursor():
    """Regional view of the genomic duplex entering the published targeted PCR."""
    return genomic_target_scene('target interval, U at accessible cytidines',
                                'INFERRED deaminated chr3 target in extracted DNA',
                                'Binding and conversion profiles vary across the original template population.')

def primer_bounded_product():
    """Expected full-length product class; original primer binding is separate."""
    parts = [Segment('forward-primer interval', FORWARD, inferred=True),
             Segment('variable host-derived DNA', 'N' * 24, placeholder=True)]
    # On the forward-oriented strand, each reverse-primer R corresponds to Y.
    reverse_complement = revcomp(REVERSE).replace('R', 'Y')
    for index, fixed in enumerate(reverse_complement.split('Y')):
        if index:
            parts.append(Segment(f'copied primer class {index}', 'Y',
                                 placeholder=True, inferred=True, bottom='R',
                                 note='Y = C/T opposite A/G in the reverse primer'))
        if fixed:
            parts.append(Segment(f'reverse-primer complement {index}', fixed, inferred=True))
    return Scene.duplex(parts, label='INFERRED primer-bounded amplicon class')


SI_ROUTE = ('Published Supplementary Information MOESM1, Supplementary Note "Cell Input '
            'Considerations", printed pp. 14–15 (physical PDF pp. 15–16)')
VOR_METHODS = ('Published version of record (final Nature Biotechnology PDF), Methods '
               '"DddA reactions" and "Nuclei isolation"')


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    deaminated = deaminated_target()
    extracted = selected_pcr_precursor()
    x = g.input('nuclei', '100,000 permeabilized cells or nuclei (benchmark input)',
                K.BIOLOGICAL, primary=True, state=chromatin_target())

    def op(key, label, kind, inputs=(), product='Reaction mixture', geometry=None, state=None):
        nonlocal x
        kw = {}
        if kind == S.GENERIC:
            kw['changes_molecule'] = False
        if kind == S.MAGIC:
            kw['reason'] = ('The source names the service but not its library adapters, '
                            'indexes or run configuration.')
        if geometry is not None:
            kw['geometry'] = geometry
        y = g.product(key + '_product', product, K.MOLECULAR, state=state)
        g.react(key, label, kind, ((x, R.TEMPLATE),) + tuple(inputs), (y,), **kw)
        x = y

    def reagent(key, label, kind=K.CATALYST, role=R.CATALYST, **kw):
        return (g.input(key, label, kind, **kw), role)

    def clean(key, label, condition, *, state=None):
        nonlocal x
        c = g.input(key + '_condition', condition, K.CONDITION)
        y = g.product(key + '_kept', 'Recovered DNA', K.MOLECULAR, state=state)
        w = g.product(key + '_waste', 'Separated column fractions', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (c, R.CONDITION)), (y, w))
        g.discard(w, 'Physical column workup, not a sequence-specific exclusion.')
        x = y

    op('deaminate', 'SsDddA deaminates accessible cytidines in chromatin', S.CHEMICAL_CONVERSION,
       (reagent('ssddda', 'SsDddA WT double-stranded DNA cytidine deaminase'),
        reagent('deam_condition', '4 µM enzyme, 25 °C, 10 min; reaction buffer not stated',
                K.CONDITION, R.CONDITION)),
       product='Chromatin DNA with uracil at accessible cytidines; protected cytidines unchanged',
       state=deaminated)
    op('quench', 'SDS stops the deamination', S.QUENCHING,
       (reagent('sds', '20% SDS added to 5% final', K.CONDITION, R.CONDITION),),
       product='Denatured reaction with deaminated DNA', state=deaminated)
    clean('extract', 'Extract the genomic DNA',
          'Monarch Spin gDNA Extraction Kit (NEB T3010)', state=extracted)
    production = g.product('qubit_kept', 'Genomic DNA retained for PCR', K.MOLECULAR,
                           state=extracted)
    qc = g.product('qubit_sample', 'Qubit 1x dsDNA HS aliquot', K.QC)
    g.react('qubit', 'Set aside an aliquot for DNA quantification', S.SPLIT,
            ((x, R.TEMPLATE),), (production, qc))
    g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Qubit quantification'))
    x = production
    chosen = g.product('pcr_input', '15–70 ng deaminated genomic DNA taken into PCR',
                       K.MOLECULAR, state=extracted)
    rest = g.product('dna_remainder', 'Remaining genomic DNA stock', K.MOLECULAR,
                     state=extracted)
    g.react('pcr_aliquot', 'Take a DNA aliquot into the targeted PCR', S.SPLIT,
            ((x, R.TEMPLATE),), (chosen, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'DNA stock not consumed by the PCR; later fate unreported.'))
    x = chosen
    f = reagent('forward', 'Forward target primer', K.OLIGO, R.STRUCTURAL,
                state=primer_scene(FORWARD),
                chemical_state={'polymer': 'DNA', 'source_ordering': FORWARD})
    r = reagent('reverse', 'Reverse target primer pool (R = A/G)', K.OLIGO, R.STRUCTURAL,
                state=primer_scene(REVERSE),
                chemical_state={'polymer': 'DNA', 'source_ordering': REVERSE,
                                'degenerate_base_classes': {'R': 'A/G'},
                                'purpose': 'priming converted DNA, not a UMI'})
    amplicon = MolecularState(
        'Expected primer-bounded duplex and representative residual DNA',
        (*primer_bounded_product().rows(), Row(), *x.state.rows()),
    )
    op('pcr', 'INFERRED — PCR copies the target interval between the two primers', S.PCR,
       (f, r, reagent('repliqa', 'repliQa HiFi ToughMix (Quantabio 95200)'),
        reagent('pcr_program', '50 µl; 1.5 µl each 10 µM primer; 98 °C 30 s; 30 × '
                '(98 °C 10 s, 53 °C 5 s, 68 °C 25 s); 68 °C 1 min', K.CONDITION, R.CONDITION)),
       product='Target ' + TARGET + ' amplicons, by-products, residual genomic DNA and free primers; '
               'uracil copied as T',
       state=amplicon,
       geometry=PCRGeometry.unavailable(x.state, reason=(
           'The extracted genomic DNA aliquot carries the selected target interval. Exact '
           'primer binding across variably deaminated template strands remains unresolved.')))
    clean('pcr_clean', 'Purify the amplicons', 'Monarch Spin PCR & DNA Cleanup Kit (NEB T1130)',
          state=primer_bounded_product())
    op('service', 'Plasmidsaurus Premium PCR service prepares and sequences the amplicons',
       S.MAGIC, product='Service sequencing library; adapters and indexes undisclosed',
       state=primer_bounded_product())
    lib = g.product('library', 'Submitted amplicon library', K.LIBRARY, state=x.state)
    g.react('loading', 'Service sequencing run', S.GENERIC, ((x, R.TEMPLATE),), (lib,),
            changes_molecule=False)
    g.declare_reviewed_scope(
        ('nuclei', 'deam_condition', 'deaminate', 'sds', 'quench',
         'extract_condition', 'extract', 'qubit', 'pcr_aliquot', 'forward', 'reverse',
         'repliqa', 'pcr_program', 'pcr', 'pcr_clean_condition', 'pcr_clean', 'service',
         'loading', lib.id), SI_ROUTE)
    g.declare_reviewed_scope(('ssddda',), SI_ROUTE + ' (enzyme family); ' + VOR_METHODS +
                             ': all targeted reactions used SsDddA WT')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Sequencing output',),
        limitation='The published route names the Plasmidsaurus Premium PCR service. The SI does '
                   'not state its platform, adapters, index use or run configuration, and no '
                   'current service description is substituted. Physical U, the PCR-reported T '
                   'and computational Y/R recoding are distinct states. No barcode or UMI is '
                   'inferred from deamination patterns.'))
    g.add_source_item(SourceItem(
        'selected_route', 'Published SI cell-input benchmark through service sequencing',
        SI_ROUTE + '; enzyme variant and conditions cross-checked in ' + VOR_METHODS + '.'))
    g.cover_source_item(SourceCoverage('selected_route', 'modelled', 'library'))
    g.add_source_item(SourceItem(
        'pending', 'Final main Methods access, Supplementary Tables workbook and service finish',
        'Earlier hold: final main Methods preview only; published Supplementary Tables '
        'workbook unread; historical service finish unassembled.'))
    g.cover_source_item(SourceCoverage('pending', 'excluded', reason=(
        'The final published PDF was retrieved through institutional access on 2026-12-20 and its '
        'Methods ("Nuclei isolation", "DddA reactions", "PCR amplification of SsDddA-treated gDNA", '
        '"Library preparation and sequencing") were read. They agree with the SI route on SsDddA WT, '
        '4 µM, 25 °C, 10 min, 20% SDS to 5% and T3010 extraction, and do not specify the '
        'deamination buffer for targeted reactions. The LongAmp/SMRTbell route there is a separate '
        'preparation. The published Supplementary Tables workbook (MOESM3) was read: Tables 8 and 9 '
        'list primers and programs for other targets and do not alter this chr3 benchmark. The '
        'Plasmidsaurus service chemistry is not disclosed by the sources and remains an open, '
        'explicitly unresolved service step rather than a missing-information claim.')))
    return g


PAGE_FILE = 'daf-seq.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    terminal = graph.materials['library']
    reference = Scene.duplex([
        Segment('Forward reference interval', FORWARD),
        Segment('Intervening human reference', 'N' * 24, placeholder=True),
        Segment('Reverse reference interval', revcomp(REVERSE_REFERENCE_ALLELE)),
    ], label='Unconverted hg38 positive strand')
    return assemble_page(graph, [
        head('DAF-seq — deaminase-accessible chromatin, targeted amplicon readout'),
        '<main class="wrap" data-protocol-complete="true"><h1>DAF-seq</h1>',
        '<p>A double-stranded DNA cytidine deaminase converts accessible cytidines in '
        'permeabilized cells to uracil, leaving protein-protected cytidines unchanged. PCR '
        'copies each uracil as T, so a targeted amplicon read records the occupancy pattern '
        'of the single chromatin fiber it came from. This page follows the published '
        'cell-input benchmark at hg38 ' + TARGET.split()[1] + '.</p>',
        info('<a href="https://doi.org/10.1038/s41587-025-02914-3">Swanson et al., Nature '
             'Biotechnology (2025)</a>, Supplementary Note. The amplicon ends are inferred from '
             'the published primers. The sequencing service\u2019s library adapters, indexes '
             'and run configuration are not disclosed. <a href="#sequencing-readout">Jump to '
             'the readout</a>.'),
        '<h2>From deaminated DNA to the sequenced amplicon</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, terminal.id, omit_unchanged={'quench', 'qubit', 'pcr_aliquot', 'loading'})),
        '<details><summary>Full handling sequence, including quench, quantification and aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal.id)),
        '</details>',
        SequencingReadout('library', caption='INFERRED — primer-bounded amplicon interval',
                          reads=(SourceRead(
                              'Sequencing output', None,
                              'Full-length chr3 amplicon. A T aligned to reference C (top strand) '
                              'or an A aligned to reference G (bottom strand) marks a deaminated, '
                              'accessible cytidine after accounting for sequence variants.',
                              'include'),)),
        '<details><summary>Target-primer matches on the unconverted human reference</summary>',
        '<p>The forward oligo matches hg38 chr3:' + str(FORWARD_REFERENCE_START) +
        ' on the positive strand. The reverse primer pool contains the exact negative-strand '
        'allele at chr3:' + str(REVERSE_REFERENCE_START) +
        '. Coordinates are zero-based. The reference does not assign individual treated '
        'template contacts or their uracil occupancy.</p>',
        panel(reference.rows(), caption='INFERRED — reference-based primer placement'),
        '</details>',
        '<p><a href="01_daf-seq.html">Research notes and source scope</a></p>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('SDSquenchesactualdeamination',g.steps['quench'].inputs[0].material,'deaminate_product')
    c('DNAextractionafterSDS',g.steps['extract'].inputs[0].material,'quench_product')
    c('SourcePCRusesaliquot',g.steps['pcr'].inputs[0].material,'pcr_input')
    c('UntransferredDNAexplicit',g.terminals['dna_remainder'].disposition,Disposition.UNRESOLVED)
    c('ReverseRnotreplacedwithN',g.materials['reverse'].chemical_state['source_ordering'],REVERSE)
    c('EveryRinstatepreserved',''.join(s.top for s in primer_scene(REVERSE).strands['primer'].segs),REVERSE)
    c('Qubitphysicallyseparate',g.terminals['qubit_sample'].disposition,Disposition.QC)
    c('NounsupportedPTAinselectedroute',any('pta'in s.id for s in g.steps.values()),False)
    c('HistoricalserviceafterphysicalPCRcleanup',g.steps['service'].inputs[0].material,'pcr_clean_kept')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41587-025-02914-3_41587_2025_2914_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41587-025-02914-3')):
        compact=''.join(p.read_text().split())
        for name,seq in [('forward',FORWARD),('reverse',REVERSE)]:c('WholepublishedSIprimer '+name,seq in compact,True)
    c('Selected source scope satisfies publication requirements',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
