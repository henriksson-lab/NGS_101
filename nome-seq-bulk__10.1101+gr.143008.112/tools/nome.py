"""Source-owned bulk NOMe-seq: explicit methylation calls, physical U, readout T.

No accessibility, enzyme specificity, efficiency or methylation population is
predicted. The reference helper is conditional on caller-supplied methylations.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      panel, workflow_from_protocol_graph, workflow_panel)
from illumina import TRUSEQ_READ1
from endprep import EndPreparedDuplex, dA_tailed_scene
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, DetailView, Disposition, SequencingPlan, SourceCoverage, SourceItem, Terminal)

PAGE_FILE = 'nome-seq.html'
SOURCE = ('Kelly et al.2012 DOI10.1101/gr.143008.112; published PMC3514679 '
          'Results JATS63/75 and Methods119–135; selected IMR90 branch')
REPORTED_READ1_BASES = 76
IMR90_ARCHIVE_SOURCE = (
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX186031&rettype=full&retmode=xml'
)
IMR90_DEPOSITED_READS = tuple(
    DepositedReadLayout(f'SRR{run}', (('Read 1', length),), IMR90_ARCHIVE_SOURCE)
    for length, runs in (
        (95, (567398, *range(567403, 567408))),
        (105, (*range(567399, 567403), *range(567408, 567411))),
    )
    for run in runs
)
ZYMO_WORKUP = "Zymo EZ DNA Methylation Kit D5001/D5002 manual v1.2.2, Protocol steps 6–12"
ZYMO_CHEMISTRY = "Zymo bisulfite chemistry poster, Figure 2"
LISTER_TAIL_REFERENCE = ('Ecker lab MethylC-seq library preparation v1, citing Lister et al. 2009, '
                         'Add “A” bases to 3′ end')
FOOTPRINT_CONTEXT = 'Illustrative GCA accessibility context'


@dataclass(frozen=True)
class MethylatedReference:
    """A selected strand with explicit m5C calls, not a methylation predictor.

    Origins are recorded independently: GCG can have either or both origins.
    Source-described CCG off-target events may also be supplied explicitly.
    """
    dna: str
    endogenous: frozenset[int] = frozenset()
    added: frozenset[int] = frozenset()

    def __post_init__(self):
        if not self.dna or set(self.dna) - set('ACGT'):
            raise ValueError('A reference must be explicit DNA')
        if not isinstance(self.endogenous, frozenset) or not isinstance(self.added, frozenset):
            raise ValueError('Methylation positions must be immutable explicit sets')
        for position in self.endogenous | self.added:
            if type(position) is not int or not 0 <= position < len(self.dna) or self.dna[position] != 'C':
                raise ValueError('Every selected m5C call must identify a reference cytosine')
        for position in self.added:
            if not (position > 0 and self.dna[position - 1] == 'G') and self.context(position) != 'CCG off-target caveat':
                raise ValueError('Only selected source GpC or CCG off-target events are represented')

    def context(self, position):
        if not 0 < position < len(self.dna) - 1 or self.dna[position] != 'C':
            return 'unassigned boundary/context'
        before, after = self.dna[position - 1], self.dna[position + 1]
        if before == 'G':
            return 'GCG ambiguous origin' if after == 'G' else 'GCH'
        if after == 'G':
            return 'CCG off-target caveat' if before == 'C' else 'WCG'
        return 'other context'

    def bisulfite_reference(self):
        protected = self.endogenous | self.added
        return ''.join('U' if base == 'C' and i not in protected else base
                       for i, base in enumerate(self.dna))

    def copied_reference(self):
        """New DNA's reference orientation; not a polymerase-strand orientation claim."""
        return self.bisulfite_reference().replace('U', 'T')


def reference_scene(stage, *, adapted=False, repaired=False, precursor=None):
    unmarked = {
        'marked': ('selected unmodified C class', 'C'),
        'sulphonated': ('selected deaminated base bearing sulphonate', 'U'),
        'converted': ('selected desulphonated DNA uracil', 'U'),
        'copied': ('selected U-derived thymine in copied DNA', 'T'),
    }
    label, base = unmarked[stage]
    sc = Scene()
    for ident, label, value in [
        ('unmarked', label, base),
        ('marked', 'selected GpC-marked class', 'C')]:
        if precursor is None:
            parts = [Segment('genomic flank', 'XXXX', placeholder=True),
                     Segment(FOOTPRINT_CONTEXT, 'G' + value + 'A', inferred=True),
                     Segment('genomic flank', 'XXXX', placeholder=True)]
        else:
            parts = list(precursor.strands[ident].segs)
            context = next(i for i, part in enumerate(parts) if part.name == FOOTPRINT_CONTEXT)
            old_context = parts[context]
            parts[context] = replace(old_context, top=old_context.top[:1] + value + old_context.top[2:])
        if adapted and stage in {'marked', 'copied'}:
            adapter = 'Adapter-derived segment' if stage == 'copied' else 'Methylated adapter segment'
            if stage == 'copied':
                parts = parts[1:-1]
            parts = [Segment('5′ ' + adapter, '[adapter end]', placeholder=True), *parts,
                     Segment('3′ ' + adapter, '[opposite adapter end]', placeholder=True)]
        end_scope = '; representative blunt-end class' if repaired else ''
        sc.strand(ident, parts, label='INFERRED — ' + label + end_scope)
        if stage in {"marked", "copied"}:
            complementary = complement_segments(parts)
            paired_base = next(seg for seg in complementary if seg.name == FOOTPRINT_CONTEXT + "'")
            unknown_ends = (complementary[0].name, complementary[-1].name) if adapted else ()
            sc.anneal(ident + "_opposite", complementary, to=ident,
                      pair=(paired_base.name, FOOTPRINT_CONTEXT), unpaired=unknown_ends,
                      label="Complementary genomic strand" if stage == "marked" else "Complementary PCR copy")
        if ident == 'marked':
            sc.note(ident, 'Central base in the illustrative context is ' + ('newly copied C' if stage == 'copied' else '5mC') + '; selected idealized relation, not conversion yield.')
        elif stage == 'sulphonated':
            sc.mark(ident, FOOTPRINT_CONTEXT, 'The central base carries the uracil sulphonate')
    sc.strand('carryover', [Segment('other material', '[reaction mixture]', placeholder=True)],
              label='other molecules remain until source workup; composition unquantified')
    return sc



def illumina_read1_reference():
    primer = Segment('2011 Illumina genomic DNA sequencing primer', TRUSEQ_READ1,
                     inferred=True)
    target = complement_segments((primer,))[0]
    scene = Scene()
    scene.strand('reference template', [target], label='Conditional matching template region')
    scene.anneal('reference primer', [primer], to='reference template',
                 pair=(primer.name, target.name), label='Illumina genomic DNA Read 1 primer')
    return scene


def protocol_graph():
    g = ProtocolGraph('Bulk NOMe-seq — IMR90 source route', authority=SOURCE,
                      representation='published_instance')
    cells = g.input('cells', 'IMR90 cells', K.BIOLOGICAL, primary=True)
    geo_methods = 'GEO GSM1001125, NOMe-seq IMR90 extraction protocol'
    wash_buffer = g.input('cells_pbs', '1× PBS for the post-trypsinization cell wash',
                          K.CONDITION, source=geo_methods)
    washed_cells = g.product('washed_cells', 'Washed IMR90 cells before nuclei extraction',
                             K.BIOLOGICAL)
    wash_waste = g.product('cells_wash_waste', 'Separated cell wash', K.WASTE)
    g.react('wash_cells', 'Wash the harvested IMR90 cells before nuclei extraction',
            S.CLEANUP, ((cells, R.TEMPLATE), (wash_buffer, R.CONDITION)),
            (washed_cells, wash_waste), changes_molecule=False, source=geo_methods)
    g.discard(wash_waste, 'The wash is separated from the cell input before extraction.')
    isolation = g.input('isolation_conditions', 'Source NP-40 nuclei extraction buffer',
                        K.CONDITION, source=geo_methods)
    lysate = g.product('cell_extract', 'Cell extract retaining the nuclei before centrifugation',
                       K.BIOLOGICAL)
    g.react('extract_nuclei', 'Extract nuclei into the reported NP-40 buffer', S.EXTRACTION,
            ((washed_cells, R.TEMPLATE), (isolation, R.CONDITION)), (lysate,), source=geo_methods)
    pellet_conditions = g.input('nuclei_pellet_conditions', 'Source cold centrifugation',
                                K.SELECTION, source=geo_methods)
    nuclei_view = Scene.duplex([
        Segment('genomic flank', 'XXXX', placeholder=True),
        Segment(FOOTPRINT_CONTEXT, 'GCA', inferred=True),
        Segment('opposite genomic flank', 'XXXX', placeholder=True),
    ], on=FOOTPRINT_CONTEXT, label='Reference genomic duplex before accessibility marking')
    nuclei = g.product('nuclei', 'Recovered IMR90 nuclei pellet', K.BIOLOGICAL,
                       state=nuclei_view)
    residual = g.product('isolation_remainder', 'Separated extract outside the nuclei pellet', K.MOLECULAR)
    g.react('isolate_nuclei', 'Recover nuclei by centrifugation for the M.CviPI reaction', S.CLEANUP,
            ((lysate, R.TEMPLATE), (pellet_conditions, R.SELECTION)), (nuclei, residual),
            changes_molecule=False, source=geo_methods)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'The separated material has no assigned downstream role.'))
    g.declare_reviewed_scope(('cells_pbs', 'wash_cells', 'extract_nuclei', 'nuclei_pellet_conditions'), geo_methods)
    enzyme1 = g.input('enzyme_first', '200 U M.CviPI in the first source dose', K.CATALYST)
    incubation = g.input('footprint_incubation', '37 °C for 7.5 min in each of the two incubations',
                         K.CONDITION, source=SOURCE)
    sam1 = g.input('sam_first', 'SAM methyl donor, first source dose; concentration unreviewed', K.MOLECULAR)
    first = g.product('first', 'First-dose chromatin mixture; accessibility/methylation fractions unassigned', K.MOLECULAR)
    g.react('mark_first', 'First methyltransferase incubation', S.CHEMICAL_CONVERSION,
            ((nuclei, R.TEMPLATE), (enzyme1, R.CATALYST), (sam1, R.STRUCTURAL), (incubation, R.CONDITION)), (first,))
    enzyme2 = g.input('enzyme_boost', 'Additional 100 U M.CviPI in the source boost', K.CATALYST)
    sam2 = g.input('sam_boost', 'Fresh SAM methyl donor at boost; concentration unreviewed', K.MOLECULAR)
    marked = g.product('marked', 'Boosted chromatin mixture; both newly marked and unmarked classes persist', K.MOLECULAR,
                       state=reference_scene('marked'))
    g.react('mark_boost', 'Source fresh enzyme/SAM boost', S.CHEMICAL_CONVERSION,
            ((first, R.TEMPLATE), (enzyme2, R.CATALYST), (sam2, R.STRUCTURAL), (incubation, R.CONDITION)), (marked,))
    quench = g.input('stop_reagent', 'Source reaction stop; exact reagent/procedure unreviewed', K.CONDITION)
    stopped = g.product('stopped', 'Stopped source nuclear methylation reaction', K.MOLECULAR, state=marked.state)
    g.react('stop', 'Stop reaction before extracting DNA', S.QUENCHING,
            ((marked, R.TEMPLATE), (quench, R.CONDITION)), (stopped,))
    extraction = g.input('extraction', 'Source DNA extraction; exact historical procedure unreviewed', K.SELECTION)
    dna = g.product('dna', 'Extracted marked DNA stock', K.MOLECULAR, state=marked.state)
    waste = g.product('extraction_waste', 'Physically rejected extraction fractions; exact composition unassigned', K.WASTE)
    g.react('extract', 'Extract source marked genomic DNA', S.EXTRACTION,
            ((stopped, R.TEMPLATE), (extraction, R.SELECTION)), (dna, waste))
    g.discard(waste, 'Physical extraction fractions; no specific quantitative depletion claim')
    input_mass = g.input('library_input_mass', '5 µg extracted DNA for library preparation',
                         K.CONDITION, source=SOURCE)
    allocated = g.product('allocated_dna', '5 µg marked DNA for fragmentation',
                          K.MOLECULAR, state=dna.state)
    residual_dna = g.product('unallocated_dna', 'Any unallocated extracted stock',
                             K.MOLECULAR, state=dna.state)
    g.react('allocate_library_input', 'Take 5 µg of extracted marked DNA for library preparation',
            S.SAMPLING, ((dna, R.TEMPLATE), (input_mass, R.CONDITION)),
            (allocated, residual_dna), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(residual_dna.id, Disposition.UNRESOLVED,
                             'The study does not give the total recovered mass or any remaining stock fate.'))
    fragmenter = g.input('fragmentation', 'Published target about 200 bp; IMR90 GEO records Covaris and about 150 bp', K.CONDITION)
    fragments = g.product('fragments', 'Genomic fragment mixture; no selection inferred from target size', K.MOLECULAR, state=allocated.state)
    g.react('fragment', 'Fragment extracted DNA before library end processing', S.FRAGMENTATION,
            ((allocated, R.TEMPLATE), (fragmenter, R.CONDITION)), (fragments,))
    end_repair_reference = 'Epicentre End-It DNA End-Repair Kit EPILIT153 Rev. A, p. 1, conditional comparison'
    repair = g.input('repair_enzyme', 'Epicentre end-repair reagent; exact historical stock unassigned', K.CATALYST)
    repaired_view = reference_scene('marked', repaired=True, precursor=fragments.state)
    repaired = g.product('repaired', 'End-repaired DNA with reference blunt geometry',
                         K.MOLECULAR, state=repaired_view, inferred=True)
    g.react('repair', 'INFERRED ends — repair the genomic fragments', S.END_REPAIR,
            ((fragments, R.TEMPLATE), (repair, R.CATALYST)), (repaired,),
            source=SOURCE + '; ' + end_repair_reference)
    adapter_stock = Scene()
    adapter_stock.strand('methylated adapter stock', [
        Segment('historical adapter end', '[unreviewed methylated adapter end]', placeholder=True),
    ])
    adapters = g.input('adapters', 'Illumina ME-100-0010 methylated adapters named in GSM1001125; oligo orders unassembled',
                       K.ADAPTER, state=adapter_stock)
    ligase = g.input('ligation_reagents', 'Source ligation formulation; historical linked-original details unreviewed', K.CONDITION)
    ligated = g.product('ligated', 'Methylated adapter-bearing genomic DNA; possible other molecular classes unquantified',
                        K.MOLECULAR, state=reference_scene('marked', adapted=True, precursor=repaired.state))
    ligation_source = SOURCE + '; Library construction and sequencing, lines 121–123'
    g.react('ligate', 'Ligate methylated adapters BEFORE bisulfite conversion', S.LIGATION,
            ((repaired, R.TEMPLATE), (adapters, R.STRUCTURAL), (ligase, R.CONDITION)), (ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                'The repaired duplex is a kit reference. The study ligating end and both native adapter strands remain open.',
                repaired.state, adapters.state), source=ligation_source)
    flank_5, context, flank_3 = repaired.state.strands['marked'].segs
    marked_template = Construct((replace(flank_5, name='Unassigned 5′ genomic flank'),
                                 context, replace(flank_3, name='Unassigned 3′ genomic flank')),
                                name='Selected marked genomic interval')
    g.annotate(DetailView(
        'ligate', 'INFERRED — reference dA-tail route',
        LISTER_TAIL_REFERENCE + '. Whether the selected NOMe-seq preparation used this tailing '
        'step and a compatible adapter end remains open.',
        dA_tailed_scene(EndPreparedDuplex(marked_template, overhang_inferred=True),
                        label='INFERRED — same marked interval with legacy MethylC-seq ends')))
    bisulfite = g.input('bisulfite', 'Zymo EZ DNA Methylation conversion reagent named for NOMe-seq',
                       K.CONDITION, source=ligation_source)
    g.add_source_item(SourceItem(
        'conversion_version_reference', 'Published Methods and cited Lister et al. 2009',
        'The cited single-end MethylC-seq guide uses a different conversion kit. The NOMe-seq '
        'Zymo conversion therefore retains its own source boundary and cannot inherit the guide recipe.'))
    treated = g.product('sulphonated', 'Selected DNA bearing uracil sulphonate before workup',
                        K.MOLECULAR, state=reference_scene('sulphonated', adapted=True, precursor=ligated.state), inferred=True)
    g.react('convert', 'INFERRED — sulphonate and deaminate unmodified cytosine',
            S.CHEMICAL_CONVERSION,
            ((ligated, R.TEMPLATE), (bisulfite, R.CONDITION)), (treated,),
            source=SOURCE + '; ' + ZYMO_CHEMISTRY)
    column = g.input('kit_column', 'EZ DNA Methylation reference binding and wash supplies',
                     K.SELECTION, source=ZYMO_WORKUP, inferred=True)
    g.cover_source_item(SourceCoverage('conversion_version_reference', 'modelled', 'convert'))
    bound = g.product('kit_bound', 'Column-retained bisulfite-treated DNA',
                      K.MOLECULAR, state=treated.state, inferred=True)
    flowthrough = g.product('kit_flowthrough', 'Reference binding and first-wash fractions', K.WASTE)
    g.react('kit_bind', 'INFERRED — retain treated DNA through the first column wash',
            S.CLEANUP, ((treated, R.TEMPLATE), (column, R.SELECTION)), (bound, flowthrough),
            source=ZYMO_WORKUP)
    g.discard(flowthrough, 'The reference procedure separates these fractions before desulphonation.')
    desulphonation = g.input('kit_desulphonation', 'Reference M-Desulphonation Buffer',
                             K.CONDITION, source=ZYMO_WORKUP, inferred=True)
    converted = g.product('converted', 'Selected DNA with desulphonated uracil',
                          K.MOLECULAR, state=reference_scene('converted', adapted=True, precursor=bound.state), inferred=True)
    g.react('desulphonate', 'INFERRED — remove the sulphonate from selected deaminated DNA',
            S.CHEMICAL_CONVERSION, ((bound, R.TEMPLATE), (desulphonation, R.CONDITION)),
            (converted,), source=ZYMO_WORKUP + '; ' + ZYMO_CHEMISTRY)
    wash_buffer = g.input('kit_wash_buffer', 'Reference M-Wash Buffer',
                          K.CONDITION, source=ZYMO_WORKUP, inferred=True)
    retained = converted
    wash_steps = []
    for number in (1, 2):
        washed = g.product(f'kit_washed_{number}', 'Desulphonated DNA retained on the column',
                           K.MOLECULAR, state=retained.state, inferred=True)
        wash_waste = g.product(f'kit_wash_waste_{number}', 'Separated M-Wash eluate',
                               K.WASTE, inferred=True)
        step = f'kit_final_wash_{number}'
        g.react(step, f'INFERRED — wash the retained DNA after desulphonation ({number} of 2)',
                S.CLEANUP, ((retained, R.TEMPLATE), (wash_buffer, R.CONDITION)),
                (washed, wash_waste), source=ZYMO_WORKUP)
        g.discard(wash_waste, 'The reference wash solution is excluded before DNA recovery.')
        retained = washed
        wash_steps.append(step)
    eluent = g.input('kit_eluent', 'Reference M-Elution Buffer',
                     K.CONDITION, source=ZYMO_WORKUP, inferred=True)
    ready = g.product('ready', 'Recovered bisulfite DNA supplied to PCR',
                      K.MOLECULAR, state=retained.state, inferred=True)
    residual = g.product('kit_column_residual', 'Used column with possible DNA carryover',
                         K.MOLECULAR, inferred=True)
    g.react('workup', 'INFERRED — recover converted DNA in the eluate for PCR',
            S.EXTRACTION, ((retained, R.TEMPLATE), (eluent, R.CONDITION)), (ready, residual),
            source=ZYMO_WORKUP, reason='The study names this kit family. Exact edition, '
                                       'format, conditions and recovery are unassigned.')
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'The used column lies outside the recovered PCR input.'))
    g.declare_reviewed_scope(('kit_column', 'kit_bind', 'kit_desulphonation', 'desulphonate',
                              'kit_wash_buffer', *wash_steps, 'kit_eluent', 'workup'), ZYMO_WORKUP)
    f = g.input('forward', 'Historical source PCR forward primer; polymer unreviewed', K.OLIGO)
    r = g.input('reverse', 'Historical source PCR reverse primer; polymer unreviewed', K.OLIGO)
    pcr = g.input('pcr_condition', 'GSM1001125 reports up to six PCR cycles; exact formulation and program remain open', K.CONDITION)
    library = g.product('library', 'PCR-amplified NOMe library; copies and original template/carryover not quantitatively resolved', K.LIBRARY,
                        state=reference_scene('copied', adapted=True, precursor=ready.state))
    g.react('pcr', 'PCR copies U-derived sequence as T; methylated-origin bases copy as C', S.PCR,
            ((ready, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (pcr, R.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(
                ready.state,
                reason='The incoming view shows representative bisulfite base classes with source adapter regions. '
                       'The defining NOMe-seq Methods name Illumina methylated adapters and cite '
                       'Lister, Kelly and Berman for library preparation. Those sources establish the delegated '
                       'library scope. The historical adapter variant, exact ordered PCR primers and '
                       'their contacts on this converted precursor remain open.'))
    gel = g.input('library_size_gel', '2% agarose for selection of the reported 200–500 bp fraction',
                  K.SELECTION, source=geo_methods)
    band = g.product('selected_library_gel', 'Excised region containing the 200–500 bp library fraction',
                     K.MOLECULAR, state=library.state)
    excluded = g.product('outside_library_window', 'Material outside the retained gel fraction', K.WASTE)
    g.react('select_library_size', 'Select the reported library fraction after PCR', S.SELECTION,
            ((library, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
            changes_molecule=False, source=geo_methods)
    g.discard(excluded, 'Gel regions outside the selected band.')
    selected = g.product('selected_library', 'Purified 200–500 bp library input to clustering',
                         K.LIBRARY, state=band.state)
    spent = g.product('selected_library_gel_waste', 'Gel matrix and material outside the recovered DNA',
                      K.WASTE)
    g.react('recover_selected_library', 'Recover DNA from the selected gel fraction', S.CLEANUP,
            ((band, R.TEMPLATE),), (selected, spent), changes_molecule=False, source=geo_methods,
            reason='The sample describes recovered size-selected DNA. The exact gel extraction chemistry remains open.')
    g.discard(spent, 'Separated from the retained library; exact losses remain unassigned.')
    g.declare_reviewed_scope(('library_size_gel', 'select_library_size', 'recover_selected_library',
                              'selected_library'), geo_methods)
    cluster_reference = ('Illumina cBot User Guide, 15006165 Rev C (May 2010), '
                         'Appendix A, Cluster Generation, pp. 71–72; period comparator')
    denaturant = g.input('cluster_denaturant', 'Reference library denaturation condition',
                         K.CONDITION, inferred=True, source=cluster_reference)
    strands = []
    for index, suffix in enumerate(('', '_opposite'), start=1):
        separated = Scene()
        for lineage in ('unmarked', 'marked'):
            original = selected.state.strands[lineage + suffix]
            separated.strand(lineage, original.segs, rev=original.rev,
                             label='INFERRED single-stranded product from ' + lineage + ' DNA')
        strands.append(g.product(f'cluster_input_strand_{index}',
                                 f'Single-stranded library class {index}',
                                 K.MOLECULAR, state=separated, inferred=True))
    g.react('denature_cluster_input', 'INFERRED — denature the library for flow-cell loading',
            S.STRAND_SEPARATION, ((selected, R.TEMPLATE), (denaturant, R.CONDITION)),
            strands, source=cluster_reference)
    flow_cell = g.input('cluster_flow_cell', 'Oligonucleotide-bearing flow-cell surface',
                        K.OLIGO, inferred=True, source=cluster_reference)
    capture = g.product('flow_cell_templates', 'Library strands captured on surface oligos',
                        K.MOLECULAR, inferred=True)
    g.react('capture_library', 'INFERRED — capture denatured library strands on the flow cell',
            S.HYBRIDIZATION, (*((strand, R.TEMPLATE) for strand in strands), (flow_cell, R.STRUCTURAL)),
            (capture,), source=cluster_reference)
    clustering = g.input('cluster_conditions', 'Bridge amplification polymerase contribution',
                         K.CATALYST, inferred=True, source=cluster_reference)
    clustered = g.product('clustered_library', 'IMR90 library represented as surface-bound clusters',
                          K.LIBRARY, inferred=True)
    g.react('generate_clusters', 'INFERRED — amplify surface-bound templates by bridge extension',
            S.EXTENSION, ((capture, R.TEMPLATE), (clustering, R.CATALYST)), (clustered,),
            source=cluster_reference,
            reason='Aggregate cluster-generation view. Daughter-strand removal, blocking, '
                   'and primer loading are outside the resolved study handoff.')
    g.declare_reviewed_scope(('cluster_denaturant', 'denature_cluster_input', 'cluster_flow_cell', 'capture_library', 'cluster_conditions',
                              'generate_clusters'), cluster_reference)
    acquisition_source = 'Kelly et al., NOMe-seq Methods and IMR90 GSM1001125 / SRX186031'
    hiseq = g.input('imr90_hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION,
                    source=acquisition_source)
    loaded = g.product('imr90_acquisition_library', 'Library in the reported HiSeq 2000 sequencing context',
                       K.LIBRARY, state=clustered.state, inferred=True, source=acquisition_source)
    g.react('imr90_acquisition', 'Submit the recovered library for HiSeq 2000 sequencing',
            S.GENERIC, ((clustered, R.TEMPLATE), (hiseq, R.CONDITION)), (loaded,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((hiseq.id, 'imr90_acquisition', loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(acquired_roles=('Read 1',), read_uses={'Read 1': 'include'},
                                     deposited_reads=IMR90_DEPOSITED_READS,
                                     limitation=f'The defining Methods report {REPORTED_READ1_BASES} bases '
                                     'for single-end IMR90 sequencing on the HiSeq 2000. '
                                     'SRA read statistics for GSM1001125 / SRX186031 '
                                     'show a fixed deposited length of 95 bases in six runs and '
                                     '105 bases in seven. The original acquisition mask and '
                                     'occupied primer remain unresolved.'))
    g.declare_reviewed_scope(('cells','isolation_conditions','isolate_nuclei','nuclei','enzyme_first','footprint_incubation','sam_first','mark_first','enzyme_boost','sam_boost','mark_boost','stop_reagent','stop',
                             'extraction','extract','library_input_mass','allocate_library_input','fragmentation','fragment','repair_enzyme','repair','adapters','ligation_reagents',
                             'ligate','bisulfite','convert','forward','reverse','pcr_condition','pcr','library',
                             'clustered_library'), SOURCE)
    g.add_source_item(SourceItem(
        'miranda_nuclear_isolation', 'Delegated IMR90 nuclear isolation procedure',
        'Kelly et al. Methods cite Miranda 2010. Basic Protocol 1 materials and Fig. 21.17.3 '
        'were located. Wiley did not return the full procedure in the follow-up retrieval. '
        'GSM1001125 independently describes the preceding PBS cell wash and cold NP-40 '
        'extraction. The delegated isolation instructions still require verification.'))
    g.add_source_item(SourceItem(
        'native_library_interfaces', 'Historical methylated adapters, end preparation and PCR contacts',
        'Kelly et al. cite Lister 2009, Kelly 2010 and Berman 2012. Lister Methods Summary '
        'and Berman support ligation of methylated adapters before conversion. Exact study '
        'oligos, junctions and precursor-specific PCR contacts remain open.'))
    g.add_source_item(SourceItem(
        'original_supplement_and_run_mask', 'Publisher supplement and original IMR90 run acquisition',
        'The publisher supplement endpoint remains inaccessible. The defining Methods report '
        '76-base SE and the matching SRA SRX186031 archive stores longer reads. '
        'The original cycle mask and occupied sequencing primer remain open.'))
    return g


def render_page():
    import seqprimers as sp
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['imr90_acquisition_library']
    nuclei = graph.materials['nuclei']
    retained = Workflow(MolecularState(nuclei.label, tuple(nuclei.state.rows())), track_graph=False)
    for key, title, note in (
        ('marked', 'Mark accessible GpC sites in recovered nuclei',
         'The two reference GCA molecules show possible marked and unmarked outcomes.'),
        ('repaired', 'Extract and fragment the DNA and repair its ends',
         'The selected interval retains its original methylation state.'),
        ('ligated', 'Attach methylated adapters before bisulfite treatment',
         'The study-specific adapter ends remain unresolved.'),
        ('sulphonated', 'Convert an unprotected cytosine to uracil sulphonate',
         'The strand with the illustrative GpC mark retains its cytosine.'),
        ('ready', 'Recover desulphonated single-stranded DNA',
         'The selected unprotected base is now physical uracil in DNA.'),
        ('selected_library', 'Copy the converted bases by PCR and select the library fraction',
         'The illustrated copies record C after protection and T after conversion.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return '\n'.join((
        head('NOMe-seq — bulk IMR90 branch'),
        '<main class="wrap"><h1>NOMe-seq — bulk IMR90 branch</h1>',
        '<p><a href="01_nome-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info('A single read reports bisulfite-converted genomic DNA. C and T calls at GCH '
             'sites report accessibility, and HCG sites report endogenous methylation '
             'on the same strand. GCG has ambiguous origin, and CCG can also carry '
             'off-target marks. The paper reports 76 bases for Read 1. The matched '
             'IMR90 deposit contains 95- or 105-base reads.'),
        panel(graph.materials['selected_library'].state.rows(),
              caption='INFERRED — alternative copied outcomes for the illustrated GCA site. '
                      'Exact adapter ends and sequencing primer placement remain open.'),
        '<h2>From the chromatin footprint to the copied library</h2>',
        workflow_panel(retained),
        '<details><summary>Read assignments, archive lengths and alignment</summary>',
        sp.read_spec_table(
            (sp.read_spec('Read 1', f'{REPORTED_READ1_BASES} reported',
                          'Bisulfite-treated genomic insert. The C/T strand supports '
                          'accessibility and methylation calls, and the G strand supports '
                          'genotype checks.', plan.read_uses['Read 1']),), plan.limitation),
        info('IMR90 reads undergo MAQ bisulfite alignment to hg18, mapping-quality filtering and '
             'duplicate-start exclusion. The C/T strand supplies conversion states. '
             'The genotype G strand supplies variant checks.'),
        '</details>',
        '<details><summary>Full IMR90 preparation and conditional cluster generation</summary>',
        info('Published Methods give approximately 200 bp for fragmentation. The matching '
             'GSM1001125 sample describes approximately 150 bp. The model uses a symbolic length.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'imr90_acquisition_library')), '</details>',
        '<details><summary>Conditional legacy sequencing primer footprint</summary>',
        panel(illumina_read1_reference().rows(),
              caption='INFERRED — conditional Illumina genomic DNA sequencing contact'),
        info('The 2011 Illumina genomic DNA oligo letter specifies the Read 1 primer body. '
             'The local reference uses its complementary footprint. The study stock and '
             'exact landing remain open.'), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def selftest():
    from checks import Check
    c = Check()
    # Synthetic calculation fixtures, not study molecules or source oligos.
    reference = MethylatedReference('AGCAGCGACGACCG', frozenset({8}), frozenset({2,5,12}))
    c('context distinctions retain GCG ambiguity and CCG off-target caveat',
      tuple(reference.context(i) for i in (2,5,8,12)),
      ('GCH','GCG ambiguous origin','WCG','CCG off-target caveat'))
    c('physical bisulfite product has U before new DNA reports T',
      (reference.bisulfite_reference()[11], reference.copied_reference()[11]), ('U','T'))
    c('new DNA sequence preserves length and records supplied protected positions',
      (len(reference.copied_reference()), tuple(reference.copied_reference()[i] for i in (2,5,8,12))),
      (len(reference.dna), ('C','C','C','C')))
    edge = MethylatedReference('GC', added=frozenset({1}))
    c('a supplied terminal GpC mark does not invent its unavailable third context base',
      (edge.copied_reference(), edge.context(1)), ('GC','unassigned boundary/context'))
    for label, args in [('non-C methylation', ('ACG',frozenset({0}),frozenset())),
                        ('unsupported added site', ('ACA',frozenset(),frozenset({1}))),
                        ('out-of-range site', ('GCA',frozenset({9}),frozenset()))]:
        try:
            MethylatedReference(*args)
        except ValueError:
            rejected=True
        else:
            rejected=False
        c('selected-call boundary rejects '+label,rejected,True)
    graph = protocol_graph()
    plan = graph.sequencing['imr90_acquisition_library']
    states = graph.materials
    c('The illustrated GCA site follows the unmarked and GpC-marked branches through copying',
      tuple(next(part.top for part in states[key].state.strands[lineage].segs
                 if part.name == FOOTPRINT_CONTEXT)
            for key in ('ready', 'library') for lineage in ('unmarked', 'marked')),
      ('GUA', 'GCA', 'GTA', 'GCA'))
    c('Archive lengths remain separate from the reported IMR90 sequencing schedule',
      (plan.read_lengths, sorted(item.reads[0][1] for item in plan.deposited_reads)),
      ({}, [95] * 6 + [105] * 7))
    c('unreviewed originals prevent finished publication',graph.publishable,False)
    c.report()


if __name__ == '__main__':
    selftest()
