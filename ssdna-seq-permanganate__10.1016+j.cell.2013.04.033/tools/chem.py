"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem
from pcr import PCRGeometry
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
    from protocol_views import PlanLimitationSection

    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>',
             '<p>Read 1 maps enriched genomic fragments. Their distribution supports the '
             'analysis of exposed DNA regions.</p>',
             PlanLimitationSection('ssdna_acquisition').render(g),
             info('Private incomplete model. ' + CAVEAT)]
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.append('</main>')
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues or has explicit terminal fate',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    order=list(g.steps)
    c('Pre-existing end blocking precedes nuclease and new-end biotin tailing',order.index('block_original_ends')<order.index('mungbean')<order.index('biotin_tail'))
    c('Nuclease action retains physical DNA products',all(g.materials[mid].kind is not K.WASTE for mid in g.steps['mungbean'].outputs))
    c('Fragmentation retains both labelled and unlabelled source classes',all(g.materials[mid].kind is not K.WASTE for mid in g.steps['sonicate'].outputs))
    c('Capture companion fractions have unresolved source fate rather than invented disposal',g.terminals['nonselected'].disposition,Disposition.UNRESOLVED)
    c.report()

def population(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other template strands, RNA/protein or reaction fragments; actual molecular recovery unquantified'),)))

def op(g,ident,label,kind,current,new_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,*,additional=()):
    reagent=g.input(ident+'_reagent',reagent_label,reagent_kind)
    product=g.product(ident+'_product',label,K.MOLECULAR,state=new_state)
    kw={'reason':'Source operation established; exact molecular reaction geometry and population fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((current,R.TEMPLATE),(reagent,reagent_role))+tuple(additional),(product,),**kw)
    return product

PAGE_FILE='ssdna-seq.html'
TITLE='ssDNA-Seq (permanganate)'
NOTES='01_ssdna-seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.cell.2013.04.033">Defining article</a>; Associated accepted manuscript PMC3684982 Results104–110/Fig3 and Methods146–148; detailed originalSI gated'
CAVEAT='Selected original2013 permanganate/mung-bean/TdT route. Oxidation, blocked original3′ends and new nuclease-associated/TdT-accepted ends are separate source classes; exact lesion constitution,5′geometry, quantities and workups require originalSI. Later2017S1/detailed library recipe is not silently substituted. Molecular digestion products remain until actual source separation. INFERRED — TdT-accepted3′OH is a selected end interpretation from source tailing; exact nuclease end geometry remains unreviewed.'
PREVIEWS=(("Source-qualified molecular operation route","ssdna_acquisition"),)

@dataclass(frozen=True)
class EndHistory:
    stage:str
    def __post_init__(self):
        if self.stage not in {'native','oxidized','blocked','cleaved','tagged','sheared','captured','library'}:raise ValueError('unsupported original permanganate ssDNA-seq stage')
    def rows(self):
        sc=Scene()
        if self.stage=='library':
            sc.strand('library',[role('unassembled source Illumina library end'),role('genomic end-associated DNA fragment'),role('opposite source end; biotin-tail processing unreviewed')],label='library roles, no complete sequence claim')
        else:
            label='source genomic DNA; no oxidation assigned' if self.stage=='native' else 'source oxidized pyrimidine class, preferentially exposedT; exact adduct constitution unassembled'
            sc.strand('genomic',[role(label)],label='original genomic DNA class')
            if self.stage in {'blocked','cleaved','tagged','sheared','captured'}:
                old_dna = role('original DNA flank')
                terminator = Segment('incorporated cordycepin','A',inferred=True,
                                     note='Cordycepin lacks the 3′ hydroxyl used for extension')
                sc.strand('old_end',[old_dna,terminator],
                          label='INFERRED representative blocked original end',mod3='no 3′ OH')
                sc.junction('old_end',old_dna.name,terminator.name,'TdT addition')
            if self.stage in {'cleaved','tagged','sheared','captured'}:
                interior = Segment('locally paired genomic interval', 'NNNN', placeholder=True)
                partner = Segment('paired genomic complement', 'nnnn', placeholder=True)
                strand = [interior]
                if self.stage != 'cleaved':
                    tail = role('3′ tail with biotinylated nucleotide residues')
                    strand.append(tail)
                sc.strand('new_end', strand, label='Regional view of a nuclease-generated duplex',
                          mod3='inferred TdT-accepted OH' if self.stage == 'cleaved' else '')
                sc.anneal('new_end_partner', [partner], to='new_end',
                          pair=(partner.name, interior.name), label='complementary DNA interval')
                sc.note('new_end_partner', 'Only a paired interior is aligned. The opposing 5′ end and '
                        'its position relative to the selected 3′ end are unresolved.')
                if self.stage != 'cleaved':
                    sc.junction('new_end', interior.name, tail.name, 'TdT addition at the new 3′ end')
                sc.strand('digestion_products',[role('other genomic fragments and possible cleavage products; no disposal at nuclease action')],label='other physical DNA')
        sc.strand('carryover',[role('possible unblocked/unlabelled/backgroundDNA, RNA/protein and reaction remnants; fractions unquantified')],label='possible other material, no perfect specificity')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    sample_source = 'Associated PMC3684982 Experimental Procedures, Raji cell synchronization'
    cells = g.input('cells', 'Raji cells for the selected human ssDNA-seq experiment',
                    K.MOLECULAR, state=EndHistory('native'), primary=True, source=sample_source)
    arrest = g.input('raji_arrest_condition', '1.5% DMSO for 96 hours for G1 synchronization',
                     K.CONDITION, source=sample_source)
    arrested = g.product('raji_arrested', 'Raji preparation after DMSO treatment',
                         K.MOLECULAR, state=cells.state)
    g.react('raji_arrest', 'Synchronize the Raji culture before footprinting',
            S.GENERIC, ((cells, R.TEMPLATE), (arrest, R.CONDITION)), (arrested,),
            changes_molecule=False, source=sample_source)
    medium = g.input('raji_fresh_medium', 'Fresh medium after centrifugation at 600 × g for 5 minutes',
                     K.CONDITION, source=sample_source)
    recovered = g.product('raji_resuspended', 'Raji cells resuspended after removal of DMSO',
                          K.MOLECULAR, state=arrested.state)
    spent = g.product('raji_spent_medium', 'Separated DMSO-containing medium', K.WASTE)
    g.react('raji_exchange_medium', 'Pellet the cells and resuspend them in fresh medium',
            S.CLEANUP, ((arrested, R.TEMPLATE), (medium, R.CONDITION)), (recovered, spent),
            changes_molecule=False, source=sample_source)
    g.discard(spent, 'Removed before the footprinting preparation.')
    hold = g.input('raji_preoxidation_hold', 'Six hours after resuspension',
                   K.CONDITION, source=sample_source)
    current = g.product('raji_ready', 'Synchronized cells entering the oxidation reaction',
                        K.MOLECULAR, state=recovered.state)
    g.react('raji_hold', 'Wait until the reported sample-processing time',
            S.GENERIC, ((recovered, R.TEMPLATE), (hold, R.CONDITION)), (current,),
            changes_molecule=False, source=sample_source)
    g.declare_reviewed_scope(('raji_arrest_condition', 'raji_arrest', 'raji_fresh_medium',
                              'raji_exchange_medium', 'raji_preoxidation_hold', 'raji_hold'),
                             sample_source)
    exposure=g.input('permanganate_environment','Source living-cell oxidation environment; actual concentration, time and temperature unreviewed in original SI',K.CONDITION)
    current=op(g,'permanganate','Source living-cell KMnO4 oxidation, preferential exposed pyrimidines/T; no arbitrary genomic coordinate assigned',S.CHEMICAL_CONVERSION,current,EndHistory('oxidized'),'Actual source KMnO4 molecular oxidant; dose/workup and exact originalSI recipe uninspected',K.MOLECULAR,R.STRUCTURAL,additional=((exposure,R.CONDITION),))
    current=op(g,'recovery_boundary','Original genomicDNA isolation/quenches/workups before end processing; detailedSI uninspected',S.MAGIC,current,current.state,'source original preparation boundary, not2017S1recipe; physical partition and RNase/protease details unreviewed')
    tdt=g.input('blocking_tdt','source TdT for original-end chain termination',K.CATALYST)
    cord=g.input('cordycepin','source chain-terminating cordycepin5′triphosphate',K.MOLECULAR,state=molecule('source blocking nucleotide', (
        Segment('Cordycepin base', 'A', note='3′-deoxyadenosine supplied as the 5′ triphosphate'),
    )))
    blocked=g.product('blocked','Selected blocked original DNA ends plus background material',
                      K.MOLECULAR,state=EndHistory('blocked'),inferred=True)
    g.react('block_original_ends','Add a cordycepin terminator to selected original 3′ ends',
            S.TAILING,((current,R.TEMPLATE),(tdt,R.CATALYST),(cord,R.STRUCTURAL)),(blocked,),
            source='Associated PMC3684982 Results text 104 and Fig. 3A caption text 474.')
    current=op(g,'mungbean','INFERRED — selected TdT-accepted3OH class after source mungbean cleavage; exact complete termini unreviewed',S.DIGESTION,blocked,EndHistory('cleaved'),'source mungbean nuclease; exact5′end polarity/bases/conditions unreviewed',K.CATALYST,R.CATALYST)
    tdt=g.input('tagging_tdt','source TdT for newly exposed3′end tailing',K.CATALYST)
    nucleotides=g.input('biotin_nucleotides','source biotinylated nucleotide tailing pool; exact original nucleotides/ratios unreviewed',K.MOLECULAR,state=molecule('source tailing nucleotides',(role('biotinylated nucleotides; no index or UMI meaning assigned'),)))
    tagged=g.product('tagged','source3′biotin-tailed end-associated DNA plus unlabelled/other fragments',K.MOLECULAR,state=EndHistory('tagged'))
    g.react('biotin_tail','Source TdT3′tailing of nuclease-associated ends, not covalent tag transfer to every genomic molecule',S.TAILING,((current,R.TEMPLATE),(tdt,R.CATALYST),(nucleotides,R.STRUCTURAL)),(tagged,))
    current=op(g,'sonicate','Source sonication near200bp; labelled and unlabelled DNA remain',S.FRAGMENTATION,tagged,EndHistory('sheared'),'source sonication; exact conditions requireSI')
    beads=g.input('streptavidin','source streptavidin selection of biotinylated DNA',K.SELECTION)
    selected=g.product('captured','source biotin-selected DNA class; capture/recovery and background unquantified',K.MOLECULAR,state=EndHistory('captured'))
    other=g.product('nonselected','source nonselected companion fractions; exact physical fate/workup unassembled',K.MOLECULAR,state=population('unlabelled/other genomic fragments and preparation material'))
    g.react('capture','Source physical streptavidin selection after sonication',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(beads,R.SELECTION)),(selected,other))
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Do not assign uninspected original wash/disposal recipe.'))
    prep=g.input('illumina_prep','Actual source-delegated Illumina library molecular supplies; stock packaging, tail removal/end repair/adapters/PCR unreviewed',K.MOLECULAR)
    library=g.product('library','source Illumina end-associated genomic library roles',K.LIBRARY,state=EndHistory('library'))
    g.react('library_boundary','Original genomic Illumina library boundary; no2017S1/tail-removal/adapter recipe inherited',S.MAGIC,((selected,R.TEMPLATE),(prep,R.STRUCTURAL)),(library,),reason='Source main/Fig3 establishes Illumina endpoint; gated2013SI determines actual molecular construction and biotin-tail fate.')
    acquisition_source = ('Associated PMC3684982 Results lines 104–106 and Figure 3A, '
                          'and Raji archive experiments SRX263006 and SRX263007')
    instrument = g.input('illumina_instrument', 'Genome Analyzer II or HiSeq 2000, depending on replicate',
                         K.CONDITION, source=acquisition_source)
    submitted = g.product('ssdna_acquisition', 'Selected ssDNA-seq library at acquisition',
                          K.LIBRARY, state=library.state)
    g.react('submit_ssdna_library', 'Send the selected genomic library for sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'submit_ssdna_library', submitted.id), acquisition_source)
    g.declare_reviewed_scope(
        (prep.id, 'library_boundary'),
        acquisition_source + '; the original shows Illumina library preparation after '
        'streptavidin selection. Coverage is limited to this transfer and preparation boundary. '
        'The delegated library reagent identity, chemistry and biotin-tail fate remain open.')
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Map the sequenced genomic fragment to the selected Raji DNA reference.'},
        limitation='Raji replicates SRX263006 and SRX263007 use single-end Illumina sequencing. '
                   'Replicate 1 has Genome Analyzer II deposits with mean lengths of 26 or 36 bases. '
                   'Replicate 2 has a HiSeq 2000 deposit with a 50-base mean. ENA sample titles '
                   'say Mus musculus, while the submitter descriptions, organism fields and cell-line '
                   'attributes identify human Raji. Exact run cycles, index acquisition and primer '
                   'sites remain open.'))
    # Literal main-supported inputs and operations. The exact workup and native library chemistry remain open.
    g.declare_reviewed_scope(('cells','permanganate_reagent','permanganate_environment','permanganate','blocking_tdt','cordycepin','block_original_ends','mungbean_reagent','mungbean','tagging_tdt','biotin_nucleotides','biotin_tail','sonicate_reagent','sonicate','streptavidin','capture'),'Associated manuscript PMC3684982 Results104–106. Selected operational classes only; exact molecular ends, doses, recovery and Illumina producer remain unreviewed.')
    g.add_source_item(SourceItem('gated_original_si','Original2013ExtendedExperimentalProcedures/figures and tables','https://pmc.ncbi.nlm.nih.gov/articles/instance/3684982/bin/NIHMS472536-supplement-01.pdf ; actual preparing-download gate. Companion02.xls also gated.'))
    return g
