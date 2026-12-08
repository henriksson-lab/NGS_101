"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.LIBRARY if template.kind is K.LIBRARY else K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>',
             '<p>Both mates are aligned to the fission yeast genome. The mapped 5′ end of '
             'Read 1 locates the downstream fragment from alkaline cleavage. The upstream '
             'ribonucleotide position and strand-specific polymerase usage are inferred from the alignment.</p>',
             info(READOUT),
             info('Private incomplete model. ' + CAVEAT),
             '<h2>From the recovered DNA strand to the sequencing library</h2>',
             workflow_panel(workflow_from_protocol_graph(
                 g, 'submitted_library', stop_steps=frozenset({'gel_extraction_step'})))]
    for label, terminal in PREVIEWS:
        parts.extend(['<details><summary>' + html.escape(label) + '</summary>',
                      workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>'])
    reference = reported_adapter_end(
        'NEBNext Ultra kit-family reference', kind='cohesive',
        polarity='3-prime', terminal_sequence='T',
        statement='E7370 v9.1 Figure 1 depicts the optional NEBNext adapter pairing '
                  'its terminal T to DNA dA. Exact historical stock is still unassigned.',
    )
    parts.extend(['<details><summary>Conditional adapter-end reference</summary>', info(reference.statement),
                  panel(reference.rows(), caption='E7370 adapter end reference'),
                  '</details>', '</main>'])
    return '\n'.join(parts)

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,additional=()):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role))+tuple(additional),(product,),**kw)
    return product


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))



PAGE_FILE='pu-seq.html'
TITLE='Pu-seq'
NOTES='01_pu-seq.html'
SOURCE='Associated manuscript EMS61634 Methods115 Libraryproductionandsequencing/Fig1d–e; publishedSI MOESM16 identity/captions scope; DOI10.1038/nsmb.2962.'
CAVEAT='Original Pu-seq alkali-fragmentation plus dUTP-complement/delayedUSER route. Full final-VOR applicability, Historical NEBNext Ultra adapter and primer strands remain unresolved. The E7370 manual supports the inferred ligation-ready DNA ends for the named kit family. The inferred BioPrime priming and enzyme follow the catalog-matched Invitrogen guide. Source native rNMP boundary differs from canonical readout; no perfect selection/strand erasure/copying or biological polymerase assignment guaranteed.'
READOUT = (
    'The associated Methods report 100-base paired HiSeq 2500 or 150-base paired NextSeq 500 reads. '
    'The <a href="https://www.ncbi.nlm.nih.gov/sra/SRR1605697">archived wild-type S-phase example</a> '
    'is paired on HiSeq 2000, with 102 submitted bases per spot on average. Its accession is '
    'scoped to the wild-type comparison, and individual mate lengths and cycle settings remain open.'
)
PREVIEWS=(('Original alkaline cleavage/dUTPcopy route','submitted_library'),)
@dataclass(frozen=True)
class RiboseCleavage:
    reference:str
    site:int
    def __post_init__(self):
        if not self.reference or set(self.reference)-set('ACGT') or type(self.site)is not int or not 0<=self.site<len(self.reference)-1:raise ValueError('explicit embeddedrNMP and downstreamfragment required')
    @property
    def upstream(self):return self.reference[:self.site+1]
    @property
    def downstream(self):return self.reference[self.site+1:]
    @property
    def upstream_end(self):return 'rNMP2′,3′cyclicphosphate class'
    @property
    def downstream_end(self):return '5′OH'
    def selected_complement(self):return revcomp(self.downstream).replace('T','U')

def select_source_input(g,key,current,label):
    selected=g.product(key+'_selected',label,K.MOLECULAR,state=current.state)
    rest=g.product(key+'_stock','Untransferred source material, if any; amount and later use unassigned',K.MOLECULAR,state=current.state)
    g.react(key,label,S.SPLIT,((current,R.TEMPLATE),),(selected,rest))
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source input allocation; no positive remaining amount or later use inferred.'))
    return selected

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Individual sourceearly-logS.pombe strains, rnh201 background/polymerasemutants not pooledbiologicaldefaults',K.MOLECULAR,state=pop('source genomicDNA with embeddedrNMP sites and othercellularmaterial'),primary=True)
    preparation = 'Published Pu-seq Methods, DNA preparation and sequencing (PMC4789492, line 115)'
    harvested = cleanup(g, 'harvest_cells', 'Harvest the early-log fission yeast by centrifugation',
                        cells, cells.state)
    x = op(g, 'extract', 'Extract genomic DNA using the QIAGEN 100/G Genomic-tip',
           S.EXTRACTION, harvested,
           pop('Recovered genomic DNA with unassigned native ends and embedded ribonucleotide sites'),
           'QIAGEN 100/G Genomic-tip. The exact study preparation and buffer stocks remain open.')
    g.declare_reviewed_scope(('cells', 'harvest_cells_condition', 'harvest_cells_step',
                              'extract_stock', 'extract'), preparation)
    x=select_source_input(g,'hydrolysis_input',x,'Actual20ug genomicDNA input to alkaline treatment')
    naoh=g.input('naoh','Actual0.23M NaOH molecular reagent',K.MOLECULAR)
    x=op(g,'alkali','Source20µgDNA/0.23MNaOH55C2h; cleavage3′ofembeddedrNMP',S.CHEMICAL_CONVERSION,x,pop('upstream rNMP2′,3′cyclicphosphate classes plusdownstreamDNA5′OH fragments and all other cleavage/background/remnant classes'),'Source55C2h reaction environment; molecular NaOH supplied separately',additional=((naoh,R.STRUCTURAL),))
    x=select_source_input(g,'gel_input',x,'Actual10ug source ssDNA loaded for gel separation')
    x = cleanup(g, 'gel', 'Run the 2% TBE gel at 100 V for 2 h, stain with 5 µg/mL acridine orange for 2 h, '
                'destain overnight, and excise the 300–500 bp interval',
                x, pop('Selected gel interval containing single-stranded DNA and gel matrix'))
    selected_ssdna = Scene()
    selected_ssdna.strand('recovered ssDNA', [role('Representative retained ssDNA fragment interval')],
                           label='Original DNA recovered from the 300–500 bp gel region; native ends open')
    selected_ssdna.strand('co-recovered species', [role('Additional recovered DNA and other carryover')])
    x = cleanup(g, 'gel_extraction', 'Recover selected single-stranded DNA with NucleoSpin',
                x, selected_ssdna)
    x=select_source_input(g,'copy_input',x,'Actual100ng purified source ssDNA for BioPrime duplex conversion')
    supplies=g.input('copy_supplies','Actual BioPrime/dNTP inventory; packaging, number of stocks and kit internals unassembled',K.MOLECULAR)
    copy_nt=g.product('copy_nt','Actual dATP,dCTP,dGTP,dUTP contribution; dTTP substituted by dUTP in source copy reaction',K.MOLECULAR)
    copy_enzyme=g.product('copy_enzyme','BioPrime Klenow fragment (DNA polymerase I large fragment)',K.CATALYST)
    octamer = Segment('random DNA octamer', 'NNNNNNNN', placeholder=True, inferred=True, length_bp=8)
    copy_priming=g.product('copy_priming','BioPrime random octamer pool; occupied priming sites unresolved',
                           K.OLIGO, state=mixture(('random primer pool', (octamer,))))
    copy_buffer=g.product('copy_buffer','Actual DNA-copy reaction-buffer class; recipe unreviewed',K.CONDITION)
    g.react('copy_components','Expose source DNA-copy supply classes; inventory grouping, not a documented premix',S.GENERIC,((supplies,R.STRUCTURAL),),(copy_nt,copy_enzyme,copy_priming,copy_buffer),changes_molecule=False)
    copy_body, = x.state.strands['recovered ssDNA'].segs
    copy_view = Scene.duplex((copy_body,), unpaired=(copy_body.name + "'",),
                             label='Representative original DNA paired with a dU-bearing copy')
    copy_view.note('bottom', 'For the representative pair, the copied strand incorporates dU instead of dT.')
    copy_view.strand('other species', [role('incomplete products, priming oligos and reaction remnants')])
    copied=g.product('copy_product','Original ssDNA with dU-bearing complementary DNA and incompletely copied/reagent classes; exact geometry unassembled',K.MOLECULAR,state=copy_view)
    g.react('copy', 'INFERRED — BioPrime random-octamer extension with Klenow and source dUTP substitution',
            S.EXTENSION, ((x, R.TEMPLATE), (copy_nt, R.STRUCTURAL), (copy_enzyme, R.CATALYST),
                          (copy_priming, R.STRUCTURAL), (copy_buffer, R.CONDITION)), (copied,))
    x=copied
    x=cleanup(g,'copy_cleanup','Source AMPureXP physical cleanup before separate analytical allocations',x,x.state)
    pico=g.product('picogreen','Source PicoGreen analytical allocation; amount/assay internals unassembled',K.QC)
    bio=g.product('bioanalyzer','Source Bioanalyzer analytical allocation; amount/assay internals unassembled',K.QC)
    all_dna=g.product('all_library_dna','ALL source20–60ng converted DNA after analytical allocations for library preparation',K.MOLECULAR,state=x.state)
    g.react('copy_qa_allocations','Separate source analytical material; ALL remaining20–60ngDNA enters NEBNext',S.SPLIT,((x,R.TEMPLATE),),(pico,bio,all_dna))
    g.mark_terminal(Terminal(pico.id,Disposition.QC,'Analytical material is not production library input.'))
    g.mark_terminal(Terminal(bio.id,Disposition.QC,'Analytical material is not production library input.'))
    x=all_dna
    prepared_view = dA_tailed_scene(
        EndPreparedDuplex(Construct([copy_body]), five_prime_phosphate=True,
                          overhang_inferred=True),
        label='Representative original DNA paired with a dU-bearing copy',
    )
    prepared_view.note('bottom', 'The copied strand contains dU at unassigned positions.')
    end_prep = g.input('end_prep_mix', 'NEBNext Ultra End Prep Enzyme Mix', K.CATALYST)
    end_buffer = g.input('end_repair_buffer', 'NEBNext Ultra End Repair Reaction Buffer', K.CONDITION)
    prepared = g.product('end_clean_product', 'Selected end-prepared duplex',
                         K.MOLECULAR, state=prepared_view)
    g.react('end_clean', 'INFERRED — polish, phosphorylate and dA-tail duplex DNA',
            S.END_REPAIR,
            ((x, R.TEMPLATE), (end_prep, R.CATALYST), (end_buffer, R.CONDITION)),
            (prepared,), source='Pu-seq Methods: Library production and sequencing; '
                                'NEBNext Ultra E7370 manual, Fig. 1 stage 2 and §1.')
    x = prepared
    donor = g.input('adapter', 'NEBNext Ultra adapter, exact historical oligo set unresolved',
                    K.ADAPTER, state=pop('Historical adapter strands and terminal modifications unassigned'))
    ligase = g.input('ligase', 'NEBNext Blunt/TA Ligase Master Mix (kit reference)', K.CATALYST)
    enhancer = g.input('ligation_enhancer', 'NEBNext Ligation Enhancer (kit reference)', K.CONDITION)
    ligation_view = deepcopy(x.state)
    ligation_view.strand('selected ligated DNA', [
        role('Adapter-bearing DNA; occupied seals unassigned'),
    ], label='Separately represented ligated product class')
    ligation_view.note('top', 'Possible original prepared duplex before insert selection. '
                       'Its dU-bearing copy and opposite dA ends are retained in this view.')
    ligated = g.product('ligated', 'Adapter-ligated duplex DNA preparation before USER',
                        K.MOLECULAR, state=ligation_view)
    g.react('ligate', 'INFERRED — NEBNext Ultra adapter ligation with USER deferred',
            S.LIGATION, ((x, R.TEMPLATE), (donor, R.STRUCTURAL), (ligase, R.CATALYST),
                         (enhancer, R.CONDITION)), (ligated,),
            source='Pu-seq Methods: Library production and sequencing; '
                   'NEBNext Ultra E7370 manual, Adaptor Ligation.',
            geometry=AdapterLigationGeometry.unavailable(
                'The source ligates the end-prepared dU-copy duplex before USER. The E7370 '
                'manual refers to a separately purchased oligo kit. The study stock and '
                'occupied junction remain open. The related E6000 vendor protocol names several '
                'compatible adapter stocks and documents E7335 lot-dependent PCR primers; neither '
                'assigns the historical Pu-seq stock.', x.state, donor.state))
    library_source = 'Associated PMC4789492, Library production and sequencing, line 115'
    beads = g.input('insert_selection_condition', 'AMPure XP for the 250–600 bp insert selection',
                    K.SELECTION, source=library_source)
    selected_view = deepcopy(ligated.state)
    selected_view.note('selected ligated DNA',
                       'The 250–600 bp insert class proceeds to USER after adapter ligation. '
                       'The bead selection does not assign individual adapter seals or '
                       'exclude all companion molecules.')
    x = g.product('insert_selection', 'Retained ligated duplex selected for USER',
                  K.MOLECULAR, state=selected_view)
    excluded = g.product('insert_selection_waste', 'Material outside the retained size selection', K.WASTE)
    g.react('insert_selection_step', 'Select the 250–600 bp insert interval before USER', S.SELECTION,
            ((ligated, R.TEMPLATE), (beads, R.SELECTION)), (x, excluded),
            changes_molecule=False, source=library_source)
    g.discard(excluded, 'Physical size selection workup outside the sequencing library.')
    user_view = mixture(
        ('selected original strand', (
            role('adapter-derived region'), copy_body, role('adapter-derived region at opposite end'),
        )),
        ('other molecular classes', (role('USER-cleaved dU-copy fragments and possible surviving molecules'),)),
    )
    user_view.note('s0', 'The copy-removal model preserves the original strand. The adapter bodies, '
                   'USER-created ends and any residual pairing remain unresolved.')
    x=op(g,'user','Source purifiedDNA thenUSERenzyme; dU-copy cleavage retains physical fragments',
         S.DIGESTION,x,user_view,
         'Actual source USER enzyme; exact kitdUadaptorversuscopy susceptibility unresolved',
         K.CATALYST,R.CATALYST)
    f=g.input('primer_forward','Source multiplexPCRforward primerbody/selectedmemberunreviewed',K.OLIGO)
    r=g.input('primer_reverse','Source multiplexPCRindexprimer, study member/wholepolymerunreviewed',K.OLIGO)
    pcr_supply=g.input('pcr_supply','Actual source PCR supply inventory; packaging and recipe unreviewed',K.MOLECULAR)
    cat=g.product('pcr_enzyme','Actual source PCR catalyst class; identity unreviewed',K.CATALYST)
    nts=g.product('pcr_nt','Actual PCR nucleotide class; composition unreviewed, no dUTP-copy recipe inherited',K.MOLECULAR)
    buffer=g.product('pcr_buffer','Actual PCR buffer class; composition unreviewed',K.CONDITION)
    g.react('pcr_components','Expose actual PCR functional supplies without inventing a premix',S.GENERIC,((pcr_supply,R.STRUCTURAL),),(cat,nts,buffer),changes_molecule=False)
    program = g.input('pcr_program', '13-cycle program after delayed USER treatment',
                      K.CONDITION, source='Pu-seq Methods: Library production and sequencing')
    recovered_view = Scene.duplex(
        [copy_body], unpaired=(copy_body.name + "'",),
        label='INFERRED — regional paired insert from the selected original strand',
    )
    recovered_view.note('top', 'Native adapter ends and index assignments lie outside this view.')
    amplified_view = deepcopy(recovered_view)
    amplified_view.strand('other species', [role('Remaining templates, USER fragments and other PCR material')])
    amp = g.product('amp', '13-cycle PCR product with templates and reaction companions',
                    K.LIBRARY, state=amplified_view, inferred=True)
    g.react('pcr','Amplify the selected USER-treated preparation',S.PCR,
            ((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),
             (nts,R.STRUCTURAL),(buffer,R.CONDITION),(program,R.CONDITION)),(amp,),
            geometry=PCRGeometry.unavailable(x.state,reason='The USER-treated preparation enters PCR. Native primer strands and occupied registers remain open.'))
    g.declare_reviewed_scope((
        beads.id, 'insert_selection_step', 'end_clean', 'adapter', 'ligate', 'user_stock', 'user',
        'primer_forward', 'primer_reverse',
    ), library_source + '; operation and reagent roles only, exact kit orders remain open.')
    x = cleanup(g, 'library', 'Recover the final library by AMPure XP purification',
                amp, recovered_view)
    acquisition_source = 'Associated EMS61634 Methods, Library production and sequencing, line 115'
    instruments = g.input('illumina_platform', 'Illumina HiSeq 2500 or NextSeq 500', K.CONDITION,
                          source=acquisition_source)
    submitted = g.product('submitted_library', 'Purified Pu-seq library at sequencing submission',
                          K.LIBRARY, state=x.state)
    g.react('submit_library', 'Submit the purified library for paired-end sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (instruments, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope(('copy_qa_allocations', program.id, 'pcr', 'library_condition',
                              'library_step', instruments.id, 'submit_library'), acquisition_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Mapped 5′ end locates the downstream hydrolysis product',
                   'Read 2': 'Mate for paired alignment'},
        limitation='The associated Methods report 100-base paired HiSeq 2500 and 150-base '
                   'paired NextSeq 500 routes. The graph does not assign one instrument '
                   'or cycle layout to the selected library. Exact sequencing contacts and '
                   'index acquisition remain open.'))
    g.add_source_item(SourceItem('historical_assembly','Historical NEBNext Ultra adapter and primer assembly and final publication applicability','The Nature Protocols nprot.2015.116 PDF redirects to the subscription preview. '
                          'The preview identifies Fig. 3 library preparation, but that image did not load. '
                          'The Daigaku Methods support the selected ligated fraction and delayed USER. '
                          'NEBNext edition, adapter order and occupied primer contacts remain unresolved.'))
    return g

def selftest():
    from checks import Check
    c=Check();x=RiboseCleavage('ACGATCA',2);g=protocol_graph()
    c('HydrolyzedrNMP belongsupstream,notfirstdownstreambase',(x.upstream,x.downstream),('ACG','ATCA'))
    c('Alkalineendclassesaredistinct',(x.upstream_end,x.downstream_end),('rNMP2′,3′cyclicphosphate class','5′OH'))
    c('SelecteddUTPcopyiscomplementaryandphysicalU-bearing',x.selected_complement(),'UGAU')
    c('USERconsumesphysicallysizeselectedligatedDNA',g.steps['user'].inputs[0].material,'insert_selection')
    c('USERremnantsretaineduntilPCR/physicalcleanup',g.steps['user'].outputs,('user_product',))
    c('PCRusespostUSERpreparation',g.steps['pcr'].inputs[0].material,'user_product')
    c('Hydrolysis feeds actual10ug gel allocation',g.steps['gel_input'].inputs[0].material,'alkali_product')
    c('DNA-copy reaction consumes selected100ng',g.steps['copy'].inputs[0].material,'copy_input_selected')
    c('ALL post-QA20–60ng DNA feeds NEBNext without another loading remainder',g.steps['end_clean'].inputs[0].material,'all_library_dna')
    c('USER is supplied as an actual enzyme catalyst',(g.materials['user_stock'].kind,g.steps['user'].inputs[1].role),(K.CATALYST,R.CATALYST))
    c('Analytical fractions have QC fates',(g.terminals['picogreen'].disposition,g.terminals['bioanalyzer'].disposition),(Disposition.QC,Disposition.QC))
    c('PCR supplies do not inherit copy dUTP composition',g.producer_of('pcr_nt').id,'pcr_components')
    c('Libraryassemblyboundarypreventspromotion',bool(g.publication_problems()))
    c('Privatepreviewhasnofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
