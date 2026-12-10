"""Source-owned private partial DAF-seq, published SI cell-input benchmark route.

Associated AM is separately scoped; no claim it equals inaccessible final Methods.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState,Row,Scene,Segment,revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
TITLE='DAF-seq selected published SI targeted cell-input route'
AUTHORITY='PublishedSI MOESM1 SupplementaryNote pp9–15, actualprimerrecipeprintedp14/physicalp15 andcontinuationphysicalp16; finalNaturemainpreview/maps only; associatedAM PMC13063407 main150–168/244–250 separatelyread, no final-equivalence claim. Three originals in the original bounded pass. Product end intervals are inferred from published PCR primer incorporation.'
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
def selected_pcr_precursor():
    """Regional view of the genomic duplex entering the published targeted PCR."""
    parts = [
        Segment('upstream target region', 'X' * 8, placeholder=True),
        Segment('selected genomic interval', 'X' * 24, placeholder=True),
        Segment('downstream target region', 'X' * 8, placeholder=True),
    ]
    duplex = Scene.duplex(parts, label='Representative paired genomic interval')
    duplex.note('top','Binding and conversion profiles vary across the original template population.')
    return duplex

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


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('nuclei','Selected source100000 permeabilized cells/nuclei; particularbenchmarkspecimen unassigned; upstreampermeabilization outside selected publishedSIrecipe',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,inputs=(),product='Source reaction mixture including incompletelyprocessed substrate andfree reagents',geometry=None,state=None):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Historicalsource-specific sequencer-service finish and whole library geometry unassembled.'
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def input(key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,label,kind,**kw),role)
    def clean(key,label,*,state=None):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source physically recovered DNA; exact recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_waste','Source separated extraction/workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical extraction/workup, not an assumed sequence-specific exclusion.');x=y
    op('deaminate','Source4uMSsDddA25C10min; selected100k input, higherinputs separatebenchmarkbranches',S.CHEMICAL_CONVERSION,(input('ssddda','SourceSsDddA family(namedinpublishedSInote),4uM;WTvsSsDddA5variantunassigned inselectedcell-inputparagraph'),input('deam_condition','Source stateddeaminationconditions; reactionbufferrecipe notassembled from inaccessiblefinalMethods',K.CONDITION,R.CONDITION)),product='Source chromatin-stenciled DNA carryingC-to-U lesions at accessiblecytidines plusprotected/unconvertedDNA; no100percentconversion or directbaseTclaim')
    op('quench','Source20percentSDSstockaddedto5percentfinal',S.QUENCHING,(input('sds','SourceSDS',K.CONDITION,R.CONDITION),))
    clean('extract','SourceMonarchSpinGenomicDNAExtractionT3010 afterquench; historicalinternalfractionrecipeunassembled')
    production=g.product('qubit_kept','ProductionDNAretained',K.MOLECULAR);qc=g.product('qubit_sample','SourceQubit1xdsDNAHS analyticalaliquot;allocationunassigned',K.QC);g.react('qubit','SourceDNAquantificationseparatefromproduction',S.SPLIT,((x,R.TEMPLATE),),(production,qc));g.mark_terminal(Terminal(qc.id,Disposition.QC,'SourceQubitQC'));x=production
    chosen=g.product('pcr_input','Source15–70ngDddA-treatedgDNAselectedforPCR',K.MOLECULAR,state=selected_pcr_precursor());rest=g.product('dna_remainder','UntransferredsourceDNAstock;amount/laterfateunassigned',K.MOLECULAR);g.react('pcr_aliquot','SourceDNAaliquotforselectedtargetedPCR',S.SPLIT,((x,R.TEMPLATE),),(chosen,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'SourceDNAstocknotentirelyconsumedbyPCR.'));x=chosen
    f=input('forward','Source1.5ul10uMforwardprimer',K.OLIGO,R.STRUCTURAL,state=primer_scene(FORWARD),chemical_state={'polymer':'DNA','source_ordering':FORWARD})
    r=input('reverse','Source1.5ul10uMreverseprimer;R=A/G',K.OLIGO,R.STRUCTURAL,state=primer_scene(REVERSE),chemical_state={'polymer':'DNA','source_ordering':REVERSE,'degenerate_base_classes':{'R':'A/G'},'purpose':'priming convertedDNA, not UMI'})
    amplicon = MolecularState(
        'Expected primer-bounded duplex and representative residual DNA',
        (*primer_bounded_product().rows(), Row(), *x.state.rows()),
    )
    op('pcr','INFERRED — PublishedSI50ul:25ulrepliQaHiFiToughMix95200,1.5uleach10uMprimer,15–70ngDNA;98C30s,30x98C10s53C5s68C25s,68C1min',S.PCR,(f,r,input('repliqa','SourcefreshrepliQaHiFiToughMix')),product='Source targeted '+TARGET+' ampliconpopulations plus off-target/truncated/chimericproducts and residualoriginalDNA/freeprimers; UreadasT aftercopying, not perfectchemicalconversion',state=amplicon,geometry=PCRGeometry.unavailable(x.state,reason='The actual extracted genomic DNA aliquot carries the selected target interval. Exact primer binding across variable original strands remains unresolved.'))
    clean('pcr_clean','SourceMonarchSpinPCRandDNACleanupT1130',
          state=primer_bounded_product())
    op('service','Source standardPremiumPCRservicePlasmidsaurus; historicallibraryadapters/indexes/runconditionsunassembled',S.MAGIC,
       state=primer_bounded_product())
    lib=g.product('library','Source long-readservice sequencing preparation',K.LIBRARY,state=x.state);g.react('loading','Source service loading',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.declare_reviewed_scope(('pcr_clean_condition', 'pcr_clean', 'service', 'loading', lib.id),
                             'Published DAF-seq Supplementary Information pp. 14–15, cell-input benchmark')
    g.sequence(lib,SequencingPlan(limitation='Selected publishedSIPlasmidsaurusPremiumPCRroute; no currentservicekit substitution. Other demonstrated routes include targetedONT/PacBio andsingle-cellcustomPTA; notimposedhere. C->U marking vsPCR-reportedT and computationalY/Rrecoding/deduplication are distinct; no barcode/UMI invented from deaminationpatterns.'))
    g.add_source_item(SourceItem('pending','FinalmainMethods subscriptionpreviewonly; associatedAM notclaimedfullyequivalent. PublishedSupplementaryTablesworkbook remainsunreadwithincap, historicalservicefinish/wholeproductsunassembled.','Source-positive publishedSIpreparation scope only; no fullsource/absenceaudit.'));return g
PAGE_FILE = 'daf-seq.html'


def render_page():
    from chemdraw import Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    import seqprimers as sp

    graph = protocol_graph()
    terminal = graph.materials['library']
    input_state = graph.materials['pcr_input'].state
    route = Workflow(MolecularState('Treated human genomic DNA', tuple(input_state.rows())),
                     track_graph=False)
    route.react('INFERRED — PCR defines the amplicon ends',
                graph.materials['pcr_product'].state.rows,
                name='Expected amplicon and original genomic DNA',
                note='The forward and reverse primers provide the copied ends. '
                     'Polymerase copies uracil as the sequence reported as T.')
    route.react('The long-read service sequences the recovered amplicon',
                tuple(terminal.state.rows()), name='Amplicon interval in the service submission',
                note='The diagram shows the retained insert interval. Service adapters, '
                     'index use and run-specific acquisition remain open.')
    reference = Scene.duplex([
        Segment('Forward reference interval', FORWARD),
        Segment('Intervening human reference', 'N' * 24, placeholder=True),
        Segment('Reverse reference interval', revcomp(REVERSE_REFERENCE_ALLELE)),
    ], label='Unconverted hg38 positive strand')
    return "\n".join((
        head('DAF-seq human targeted library readout'), '<main class="wrap"><h1>DAF-seq</h1>',
        info('This private preview follows the published targeted human amplicon from treated '
             'genomic DNA through long-read sequencing.'),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Sequencing output', None,
                         'Targeted chr3 amplicon. A T aligned to reference C supports C-to-U '
                         'marking after accounting for the original strand and sequence variation.',
                         'include'),
        ), 'Physical U, the PCR-reported T and computational Y/R recoding are three distinct states. '
           'The premium PCR service is named. Its instrument, adapters, index use and run layout '
           'remain open for this benchmark.'),
        panel(terminal.state.rows(), caption='INFERRED — primer-bounded read interval'),
        '<h2>From treated human DNA to targeted reads</h2>',
        workflow_panel(route),
        '<details><summary>Target-primer matches on the unconverted human reference</summary>',
        '<p>The forward oligo matches hg38 chr3:' + str(FORWARD_REFERENCE_START) +
        ' on the positive strand. The reverse primer pool contains the exact negative-strand '
        'allele at chr3:' + str(REVERSE_REFERENCE_START) +
        '. Coordinates are zero-based. The reference does not assign individual treated '
        'template contacts or their uracil occupancy.</p>',
        panel(reference.rows(), caption='INFERRED — reference-based primer placement'),
        '</details>',
        '<details><summary>Treated DNA workup, PCR and long-read submission</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal.id, stop_steps={'deaminate'})),
        '</details>',
        '</main>',
    ))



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
    c('Privatepartialsourcereview',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
