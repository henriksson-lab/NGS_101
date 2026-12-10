"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import DepositedReadLayout, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem
from pcr import PCRGeometry
from page import head, info
from seqprimers import read_spec, read_spec_table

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
    g = protocol_graph()
    plan = g.sequencing['ssdna_acquisition']
    start = g.materials['blocked'].state
    route = Workflow(MolecularState('Oxidized genomic DNA with blocked original 3′ ends',
                                    tuple(start.rows(selected_only=True))), track_graph=False)
    for key, title, caption in (
        ('mungbean_product', 'Expose new 3′ ends at nuclease-sensitive regions',
         'Mung bean nuclease cuts susceptible DNA. An end that accepts the next TdT '
         'reaction is drawn with a representative 3′ hydroxyl.'),
        ('tagged', 'Tail the new 3′ ends with biotin-containing DNA',
         'The matched Raji record specifies dCTP and biotin-16-dUTP. The tail’s order '
         'and length are open.'),
        ('captured', 'Recover biotin-bearing genomic fragments from the sheared DNA',
         'Streptavidin selection retains fragments extending from the labelled ends.'),
        ('tails_removed_product', 'Remove the biotinylated tails from the recovered fragments',
         'The selected archive names S1 for tail removal. The remaining genomic DNA '
         'is the library insert class; the exact post-cleavage ends remain open.'),
    ):
        output = g.materials[key]
        route.react(title, output.state.rows(selected_only=True), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="' + NOTES + '">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', '50 deposited', plan.read_uses['Read 1'], 'include'),),
                        'Where the mapped genomic fragments accumulate supports inference of '
                        'exposed regions. The Raji replicate 2 library is made after biotin-tail '
                        'removal. The published mapping procedure describes approximately 36-base reads. '
                        'The mapping length for this 50-base deposit, read orientation at the tagged end, '
                        'instrument cycles and index acquisition remain open.'),
        '<p>HiSeq 2000 run SRR823514 stores one fixed 50-base read per spot. '
        'The experiment, run and organism fields identify human Raji replicate 2. '
        'The linked sample title names mouse, a discrepancy in the archive metadata. '
        '<a href="' + RAJI_DEPOSIT.source_url + '">Matched archive</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/biosample/SAMN01998280">BioSample record</a></p>',
        '<h2>From the blocked original ends to the library input</h2>',
        workflow_panel(route),
        '<details><summary>Full human Raji preparation and source discrepancies</summary>',
        info(plan.limitation),
        workflow_panel(workflow_from_protocol_graph(g, 'ssdna_acquisition')), '</details>',
        '</main>',
    ))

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
    c('S1 tail removal follows bead release and precedes the final library',
      (g.steps['tails_removed'].inputs[0].material, g.steps['library_boundary'].inputs[0].material),
      ('recover_captured', 'recover_detagged'))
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
SOURCE = ('Published Cell 153, 988–999, Figure 3 and Experimental Procedures, '
          'with Extended Experimental Procedures pp. S1–S2')
RAJI_SOURCE = 'Author-deposited SRX263007, DESIGN_DESCRIPTION and run SRR823514 Statistics'
RAJI_DEPOSIT = DepositedReadLayout('SRR823514', (('Read 1', 50),),
                                   'https://www.ncbi.nlm.nih.gov/sra/SRR823514')
GENOMIC_INTERVAL = Segment('locally paired genomic interval', 'NNNN', placeholder=True)

@dataclass(frozen=True)
class EndHistory:
    stage:str
    def __post_init__(self):
        if self.stage not in {'native','oxidized','blocked','cleaved','tagged','sheared','captured','detagged','library_input','library'}:raise ValueError('unsupported original permanganate ssDNA-seq stage')
    def rows(self, *, selected_only=False):
        sc=Scene()
        if self.stage=='library':
            sc.strand('library',[role('unassembled Illumina library end'), GENOMIC_INTERVAL,
                                 role('opposite unresolved library end')],label='Read-bearing retained genomic interval')
        else:
            label='source genomic DNA; no oxidation assigned' if self.stage=='native' else 'source oxidized pyrimidine class, preferentially exposedT; exact adduct constitution unassembled'
            if not selected_only or self.stage in {'native', 'oxidized'}:
                sc.strand('genomic',[role(label)],label='original genomic DNA class')
            if self.stage == 'blocked' or (not selected_only and self.stage in {'cleaved','tagged','sheared','captured'}):
                old_dna = role('original DNA flank')
                terminator = Segment('incorporated cordycepin','A',inferred=True,
                                     note='Cordycepin lacks the 3′ hydroxyl used for extension')
                sc.strand('old_end',[old_dna,terminator],
                          label='INFERRED representative blocked original end',mod3='no 3′ OH')
                sc.junction('old_end',old_dna.name,terminator.name,'TdT addition')
            if self.stage in {'cleaved','tagged','sheared','captured','detagged','library_input'}:
                interior = GENOMIC_INTERVAL
                partner, = complement_segments([interior])
                strand = [interior]
                has_tail = self.stage in {'tagged', 'sheared', 'captured'}
                if has_tail:
                    tail = role('3′ tail containing dC and biotin-16-dU')
                    strand.append(tail)
                sc.strand('new_end', strand, label='Regional view of a nuclease-generated duplex',
                          mod3='inferred TdT-accepted OH' if self.stage == 'cleaved' else '')
                sc.anneal('new_end_partner', [partner], to='new_end',
                          pair=(partner.name, interior.name), label='complementary DNA interval')
                sc.note('new_end_partner', 'Only a paired interior is aligned. The opposing 5′ end and '
                        'its position relative to the selected 3′ end are unresolved.')
                if has_tail:
                    sc.junction('new_end', interior.name, tail.name, 'TdT addition at the new 3′ end')
                if not selected_only:
                    sc.strand('digestion_products',[role('other genomic fragments and possible cleavage products; no disposal at nuclease action')],label='other physical DNA')
                    if self.stage == 'detagged':
                        sc.strand('released tails', [role('released biotin-bearing DNA fragments')],
                                  label='S1 cleavage products before cleanup')
        if not selected_only:
            sc.strand('carryover',[role('possible background DNA, RNA, protein and reaction remnants')],label='other material')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    sample_source = 'Published Cell 153, p. 997, Experimental Procedures, Raji synchronization'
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
    current=cleanup(g, 'oxidized_dna', 'Quench oxidation, remove RNA and protein, then recover genomic DNA',
                    current, current.state)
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
    current=cleanup(g, 'recover_cleaved', 'Purify nuclease-treated DNA before tailing',
                    current, current.state)
    tdt=g.input('tagging_tdt','source TdT for newly exposed3′end tailing',K.CATALYST)
    nucleotides=g.input('biotin_nucleotides','dCTP and biotin-16-dUTP in the original Raji tailing mixture',
                        K.MOLECULAR,
                        state=mixture(('dCTP', (Segment('dCTP base', 'C'),)),
                                      ('Biotin-16-dUTP', (Segment('modified deoxyuridine', 'U'),))),
                        source=RAJI_SOURCE)
    tagged=g.product('tagged','source3′biotin-tailed end-associated DNA plus unlabelled/other fragments',K.MOLECULAR,state=EndHistory('tagged'))
    g.react('biotin_tail','Source TdT3′tailing of nuclease-associated ends, not covalent tag transfer to every genomic molecule',S.TAILING,((current,R.TEMPLATE),(tdt,R.CATALYST),(nucleotides,R.STRUCTURAL)),(tagged,))
    current=cleanup(g, 'recover_tagged', 'Recover DNA and remove free tailing nucleotides',
                    tagged, tagged.state)
    current=op(g,'sonicate','Shear the labelled DNA into the reported 150–450 bp fraction',
               S.FRAGMENTATION,current,EndHistory('sheared'),'Source sonication in the selected Raji archive')
    beads=g.input('streptavidin','Streptavidin-coated Dynabeads kilobaseBINDER',K.SELECTION,
                  source=SOURCE)
    selected=g.product('captured','source biotin-selected DNA class; capture/recovery and background unquantified',K.MOLECULAR,state=EndHistory('captured'))
    other=g.product('nonselected','source nonselected companion fractions; exact physical fate/workup unassembled',K.MOLECULAR,state=population('unlabelled/other genomic fragments and preparation material'))
    g.react('capture','Source physical streptavidin selection after sonication',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(beads,R.SELECTION)),(selected,other))
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Do not assign uninspected original wash/disposal recipe.'))
    selected = cleanup(g, 'recover_captured', 'Disrupt the biotin–streptavidin interaction and purify the free DNA',
                       selected, selected.state)
    trimmed = op(g, 'tails_removed', 'Remove biotinylated tails from the captured DNA',
                 S.DIGESTION, selected, EndHistory('detagged'), 'S1 nuclease for tail removal',
                 K.CATALYST, R.CATALYST)
    purified = cleanup(g, 'recover_detagged', 'Purify genomic fragments on a QIAquick PCR column after tail removal',
                       trimmed, EndHistory('library_input'))
    prep=g.input('illumina_prep','Illumina library preparation cited through Kuchen et al. 2010',
                 K.MOLECULAR, source=RAJI_SOURCE)
    library=g.product('library','source Illumina end-associated genomic library roles',K.LIBRARY,state=EndHistory('library'))
    g.react('library_boundary','Prepare the library from the recovered genomic fragments',
            S.MAGIC,((purified,R.TEMPLATE),(prep,R.STRUCTURAL)),(library,),
            reason='SRX263007 names Kuchen et al. 2010 for Illumina library construction. '
                   'Their epigenetic analysis delegates DNA preparation to Illumina without '
                   'specifying the historical instruction revision or oligo orders.')
    acquisition_source = ('Associated PMC3684982 Results lines 104–106 and Figure 3A, '
                          'and Raji archive experiments SRX263006 and SRX263007')
    instrument = g.input('illumina_instrument', 'HiSeq 2000 for matched Raji replicate 2',
                         K.CONDITION, source=acquisition_source)
    submitted = g.product('ssdna_acquisition', 'Selected ssDNA-seq library at acquisition',
                          K.LIBRARY, state=library.state)
    g.react('submit_ssdna_library', 'Send the selected genomic library for sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'submit_ssdna_library', submitted.id), acquisition_source)
    g.declare_reviewed_scope(
        (prep.id, 'library_boundary'),
        RAJI_SOURCE + '; selected fragments enter library preparation after the S1 tail '
        'removal and physical cleanup. Exact library chemistry remains open.')
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        deposited_reads=(RAJI_DEPOSIT,),
        read_uses={'Read 1': 'Map the sequenced genomic fragment to the human reference.'},
        limitation='Raji replicates SRX263006 and SRX263007 use single-end Illumina sequencing. '
                   'Replicate 1 has Genome Analyzer II deposits with mean lengths of 26 or 36 bases. '
                   'Replicate 2 SRR823514 has one fixed 50-base stored read per spot on HiSeq 2000. ENA sample titles '
                   'say Mus musculus, while the submitter descriptions, organism fields and cell-line '
                   'attributes identify human Raji. Exact run cycles, index acquisition and primer '
                   'sites remain open.'))
    # Literal main-supported inputs and operations. The exact workup and native library chemistry remain open.
    g.declare_reviewed_scope(('cells','permanganate_reagent','permanganate_environment','permanganate','blocking_tdt','cordycepin','block_original_ends','mungbean_reagent','mungbean','tagging_tdt','biotin_nucleotides','biotin_tail','sonicate_reagent','sonicate','streptavidin','capture'),'Associated manuscript PMC3684982 Results104–106. Selected operational classes only; exact molecular ends, doses, recovery and Illumina producer remain unreviewed.')
    g.declare_reviewed_scope(
        ('oxidized_dna_condition', 'oxidized_dna_step', 'recover_cleaved_condition',
         'recover_cleaved_step', 'recover_tagged_condition',
         'recover_tagged_step', 'recover_captured_condition', 'recover_captured_step',
         'tails_removed_reagent', 'tails_removed', 'recover_detagged_condition',
         'recover_detagged_step'), RAJI_SOURCE)
    g.add_source_item(SourceItem(
        'historical_illumina_workflow', 'Historical Illumina genomic DNA library instructions',
        'The matched Raji record refers to Kuchen et al. 2010 Epigenetic Analysis, which refers to '
        'Illumina instructions without assigning the library kit or instruction revision.'))
    g.add_source_item(SourceItem(
        'capture_protocol_originals', 'Delegated affinity capture and bead-release originals',
        'Published Capture of Nuclease-Digested DNA Ends names the Dynal kilobaseBINDER Kit '
        'instructions and Jenne and Famulok 1999. Exact procedural originals remain unread.'))
    return g
