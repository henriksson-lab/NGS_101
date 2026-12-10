from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Row, Scene, Segment, Workflow, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, Disposition, Terminal, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head,info
from illumina import P5, P7, TRUSEQ_READ1
from nextera import READ2_PRIMER
from pcr import PCRGeometry, PCRPrimer
from protocol_views import deposited_read_layouts, render_annotations
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,output_kind=K.MOLECULAR):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',output_kind,state=state)
        reason = ('The paper names this kit operation. Its actual stock and molecular product '
                  'boundaries remain unassigned.' if kind is S.MAGIC else '')
        g.react(key,label,kind,inputs,(y,),reason=reason);return y
    def clean(key,x,label,*,output_kind=K.MOLECULAR):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,output_kind,state=x.state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label,*,deposited_reads=()):
    g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label,deposited_reads=deposited_reads))
def incomplete(g):
    g.declare_reviewed_scope(STAINING_SCOPE,SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g

from dataclasses import dataclass
TITLE='SUGAR-seq — lectin-linked glycan reporters with RNA, TCR and epitopes'
SOURCE='Published PMC7895430 Results78–90/Fig1A and Methods160–162; matched TIL feature metadata GSM5068564 and GSE166326'
LIMIT='Private source-limited operational graph. Glycans are detected via affinity-bound biotin-L-Pha/anti-biotin DNA reporter,not converted into DNA or covalently joined to RNA. Exact reporter/barcoding/library polymers,historical5prime kitversion and linked chemistrySI remain unassembled.'
GLYCAN_TAG = Segment('Anti-biotin antibody tag', 'CGGTATATCAACAGA', 'cbc',
                     feature=feature('sugar.glycan_reporter', 'feature_barcode', 'fixed'))
@dataclass(frozen=True)
class ReporterComplex:
    lectin_bound:bool=False
    reporter_bound:bool=False
    def rows(self):
        sc = Scene()
        if self.lectin_bound and not self.reporter_bound:
            sc.strand('stained cells', [Segment('Affinity-bound lectin', '[Cell glycan with bound L-Pha]',
                                                placeholder=True)])
            return sc.rows()
        for key, label, sequence, kind in (
            ('reporter', GLYCAN_TAG.name, GLYCAN_TAG.top, GLYCAN_TAG.feature.role),
            ('pd1', 'PD-1 antibody tag', 'GAAAGTCAAAGCACT', 'feature_barcode'),
            ('tim3', 'TIM3 antibody tag', 'ATTGGCACTCAGATG', 'feature_barcode'),
            ('hash1', 'B16-Ova TIL hashtag', 'ACCCACCAGTAAGAC', 'sample_index'),
            ('hash2', 'MC38-Ova TIL hashtag', 'GGTCGAGAGCATTCA', 'sample_index'),
        ):
            feature_key = 'glycan_reporter' if key == 'reporter' else key
            sc.strand(key, [Segment(label, sequence,
                                    feature=feature('sugar.' + feature_key, kind, 'fixed'))],
                      label=label + ' barcode interval (GSM5068564)')
        sc.note('reporter', 'Glycan binds L-Pha; biotin on L-Pha recruits the tagged anti-biotin '
                            'antibody. These are barcode intervals within longer tag polymers. '
                            'Their complete bodies and binding occupancy remain open.')
        return sc.rows()

STAINING_SCOPE=('cells','biotin_lpha','native_lpha','lectin_bind','lectin_wash_selection','lectin_wash','antibodies','conjugate_inventory','antibody_stain','antibody_wash_selection','antibody_wash','adjust_cell_loading')

FEATURE_GUIDE = '10x CG000186 Rev A, §7.1 and Appendix p. 87; same-named kit comparator'
STAINING_SOURCE = ('Kearney et al., SUGAR-seq Methods and ref. 1; Stoeckius et al., '
                   '10.1038/nmeth.4380, Supplementary Protocol, Cell staining for Drop-seq or 10X')


def feature_index_pcr(graph, feature_input):
    # The Appendix specifies a partial R1 primer over a longer R1 region.
    arm = TRUSEQ_READ1[:24]
    forward = P5[:-4] + arm
    reverse_arm = READ2_PRIMER[:15]
    reverse = P7 + 'N' * 8 + reverse_arm
    reference = Construct([Segment('Guide Read 1 region', TRUSEQ_READ1, inferred=True),
                           Segment('Unassigned intervening guide feature-library DNA', 'N',
                                   placeholder=True, inferred=True),
                           Segment('Guide Read 2N region', revcomp(READ2_PRIMER), inferred=True)])
    conditional = PCRGeometry.exact(
        reference, PCRPrimer('Rev A SI forward primer', forward, anneal_nt=len(arm)),
        PCRPrimer('Rev A Index N primer', reverse, anneal_nt=len(reverse_arm)),
        statement='Both Rev A appendix primer footprints fit the manufacturer feature-library '
                  'reference. This does not assign a study Index N well or the combined HTO/ADT precursor.')
    graph.annotate(DetailView(feature_input.id, 'INFERRED — Rev A feature indexing contacts',
                              conditional.statement, state=conditional.rows()))
    si = graph.input('feature_si_primers', 'Comparator SI Primer stock PN 2000095', K.OLIGO, source=FEATURE_GUIDE)
    indexed = graph.input('feature_index_member', 'Chromium i7 Multiplex Kit N, Set A; study well unassigned',
                          K.OLIGO, source=SOURCE + '; FACS and SUGAR-seq Methods')
    master = graph.input('feature_pcr_master', 'Comparator amplification master mix PN 220125',
                         K.CATALYST, source=FEATURE_GUIDE)
    programme = graph.input('feature_pcr_programme', 'Rev A comparator amplification programme',
                            K.CONDITION, source=FEATURE_GUIDE)
    indexed_view = Scene.duplex([
        Segment('Unassigned sequence at first library end', 'XXX...XXX', placeholder=True),
        *feature_input.state.strands['top'].segs,
        Segment('Selected i7 index sequence', 'N' * 8, 'cbc', placeholder=True,
                feature=feature('sugar.feature_index', 'sample_index', 'unknown')),
        Segment('Unassigned opposite library end', 'XXX...XXX', placeholder=True),
    ], label='INFERRED — example indexed anti-biotin reporter')
    product = graph.product('feature_library_product', 'Indexed combined HTO/ADT library preparation',
                            K.MOLECULAR, state=indexed_view, inferred=True)
    graph.react('feature_library', 'Index the combined 5′ HTO and ADT library by PCR', S.PCR,
                ((feature_input, R.TEMPLATE), (si, R.STRUCTURAL), (indexed, R.STRUCTURAL),
                 (master, R.CATALYST), (programme, R.CONDITION)), (product,), source=FEATURE_GUIDE,
                geometry=PCRGeometry.unavailable(feature_input.state,
                    reason='The study reports one combined HTO/ADT library and names Index N Set A. '
                           'The Rev A comparator footprints do not locate the contacts on the '
                           'retained reporter-derived precursor or assign the selected well.'))
    graph.declare_reviewed_scope((si.id, indexed.id, master.id, programme.id, 'feature_library'),
                                 FEATURE_GUIDE + '; comparator scope only')
    return product


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    cells=g.input('cells','Source FACS-sorted tumor-infiltrating Tcells',K.BIOLOGICAL,primary=True)
    biotin=g.input('biotin_lpha','Source biotinylatedL-Pha carbohydrate-binding protein;biotinlocation/stoichiometry unassembled',K.MOLECULAR)
    native=g.input('native_lpha','Source nonbiotinylatedL-Pha,1:5mixture withlabelledL-Pha',K.MOLECULAR)
    x=g.product('lectin_stained','Cells withglycan-boundlectin plusunboundlectin;affinitybinding notglycanDNAconversion',K.MOLECULAR,state=ReporterComplex(True,False))
    g.react('lectin_bind','Source1ug/mlL-Pha mixture;20minonice',S.BINDING,((cells,R.TEMPLATE),(biotin,R.STRUCTURAL),(native,R.STRUCTURAL)),(x,),changes_molecule=False)
    x=clean('lectin_wash',x,'ThreecoldPBSwashes;retaincells,removeactualwashfractions')
    adt=g.input('antibodies','Source anti-biotin/PD-1/TIM3 oligo-antibodies andcellhashingantibodies;wholepolymersunassembled',K.MOLECULAR,state=ReporterComplex(False,False))
    ab_component=g.product('antibody_component','Protein component classes ofsameactualoligo-antibody supplies; mixture membership/stoichiometry unassigned',K.MOLECULAR)
    dna_component=g.product('reporter_dna_component','Copresent DNA tag classes ofsameactualconjugate supplies, includingADT andhash tags; unknownwholepolymers, notoneassertedsingleoligo',K.OLIGO)
    g.react('conjugate_inventory','Component inventory ofactualsourceconjugates, notphysicaldissociation orfreshfreeDNAaddition',S.GENERIC,((adt,R.TEMPLATE),),(ab_component,dna_component),changes_molecule=False)
    tagged=g.product('tagged','Cells bearingglycan/epitope/hashreporters;unboundantibodiesstillpresent',K.MOLECULAR,state=ReporterComplex(True,True))
    g.react('antibody_stain', 'Apply antibody tags after the study’s lectin washes', S.BINDING,
            ((x,R.TEMPLATE),(ab_component,R.STRUCTURAL),(dna_component,R.STRUCTURAL)),
            (tagged,), changes_molecule=False, source=STAINING_SOURCE)
    washed = clean('antibody_wash', tagged, 'Wash cells after antibody staining')
    x = g.product('loading_suspension', 'Counted stained cells adjusted for Chromium loading',
                  K.MOLECULAR, state=washed.state)
    g.react('adjust_cell_loading', 'Count cells and adjust the suspension to about 1,000 cells/µL',
            S.GENERIC, ((washed, R.TEMPLATE),), (x,), changes_molecule=False)
    x=op('gem',x,'Chromium 5′ partition and capture handoff','Historical5prime VDJFeatureBarcodingkit;exactguide/revisionunreviewed',kind=S.MAGIC)
    x=op('capture_copy',x,'Copy the captured transcript and reporter populations','HistoricalRTandcapturecomponents unassembled',kind=S.MAGIC)
    amplification_source = '10x CG000186 Rev A, §3.1, pp. 41–42; same-named kit comparator'
    primer_stock = g.input('preamp_primer_stock', 'SC5′ Feature cDNA Primers PN 2000119',
                           K.OLIGO, inferred=True, source=amplification_source)
    first_role = g.product('preamp_priming_role_1', 'First priming role from the same comparator stock',
                           K.OLIGO, inferred=True)
    other_role = g.product('preamp_priming_role_2', 'Opposing priming role from the same comparator stock',
                           K.OLIGO, inferred=True)
    g.react('preamp_primer_inventory', 'Account for priming roles in one comparator stock',
            S.GENERIC, ((primer_stock, R.TEMPLATE),), (first_role, other_role),
            source=amplification_source, changes_molecule=False)
    amp_mix = g.input('preamp_master_mix', 'Comparator Amplification Master Mix PN 220125',
                      K.CATALYST, inferred=True, source=amplification_source)
    cdna_view = Scene.duplex(
        [Segment('Amplified transcript-derived insert', 'XXXXXXXX', placeholder=True, inferred=True,
                 note='Schematic span; adapter pairing and lengths remain unassigned.')],
        label='INFERRED — representative paired cDNA interval',
    )
    feature_view = Scene.duplex(
        [Segment('Unassigned copied reporter region', 'XXX...XXX', placeholder=True),
         GLYCAN_TAG,
         Segment('Unassigned opposite copied reporter region', 'XXX...XXX', placeholder=True)],
        label='INFERRED — representative paired anti-biotin reporter interval',
    )
    amplified = g.product('source_processing_product',
                          'Amplified cDNA and reporter products before separation', K.MOLECULAR,
                          state=(*cdna_view.rows(), Row(), *feature_view.rows()), inferred=True)
    g.react('source_processing', 'INFERRED — co-amplify cDNA and reporter products before separation',
            S.PCR, ((x, R.TEMPLATE), (first_role, R.STRUCTURAL), (other_role, R.STRUCTURAL),
                    (amp_mix, R.CATALYST)), (amplified,), source=amplification_source,
            geometry=PCRGeometry.unavailable(x.state,
                reason='The comparator gives one primer stock and shows both product classes. '
                       'The study-specific revision, cycle count, primer orders and contacts remain open.'))
    beads=g.input('fractionation_beads','SPRIselect cleanup, CG000186 Rev A §3.2 comparator',K.SELECTION)
    pellet=g.product('cdna_pellet','Pellet routed to cDNA cleanup',K.MOLECULAR,state=cdna_view,inferred=True)
    supernatant=g.product('feature_supernatant','Transferred supernatant routed to feature DNA cleanup',
                            K.MOLECULAR,state=feature_view,inferred=True)
    waste=g.product('fractionation_waste','Untransferred supernatant',K.WASTE)
    g.react('library_fractionation','INFERRED — retain pellet and transferred supernatant separately',
            S.CLEANUP,((amplified,R.TEMPLATE),(beads,R.SELECTION)),(pellet,supernatant,waste))
    g.discard(waste,'Guide §3.2 removes remaining supernatant after the separate transfer.')
    cdna=clean('cdna_branch',pellet,'Pellet cDNA cleanup, guide §3.2A comparator')
    feature_input=clean('feature_branch',supernatant,'Supernatant feature DNA cleanup, guide §3.2B comparator')
    gene=g.product('gene_input','cDNA allocated to the gene-expression library',K.MOLECULAR,state=cdna.state,inferred=True)
    tcr=g.product('tcr_input','cDNA allocated to mouse T-cell enrichment',K.MOLECULAR,state=cdna.state,inferred=True)
    unused=g.product('retained_cdna','Any remaining purified cDNA stock',K.MOLECULAR,state=cdna.state,inferred=True)
    g.react('library_allocation','Allocate purified cDNA to GEX and TCR preparations',
            S.SPLIT,((cdna,R.TEMPLATE),),(gene,tcr,unused),changes_molecule=False)
    g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Actual stock balance and fate unassigned.'))
    gene=op('gex_library',gene,'Prepare the gene-expression library','Historicalmanufacturerlibraryreagents;unknownmoleculargeometry',kind=S.MAGIC,output_kind=K.LIBRARY)
    tcr=op('tcr_enrichment',tcr,'Enrich and prepare the mouse T-cell receptor library','ChromiumSingleCellVDJEnrichmentKit,mouseTcell;exacthistoricalrecipeunreviewed',kind=S.MAGIC,output_kind=K.LIBRARY)
    indexed_feature = feature_index_pcr(g, feature_input)
    f = clean('feature_post_index', indexed_feature,
              'INFERRED — Rev A §7.2 feature library cleanup: 1.2× SPRIselect, two ethanol washes, '
              'then transfer the Buffer EB eluate', output_kind=K.LIBRARY)
    g.declare_reviewed_scope(('feature_post_index_selection', 'feature_post_index', 'feature_post_index_kept'),
                             '10x CG000186 Rev A §7.2; comparator scope only')
    g.declare_reviewed_scope(('preamp_primer_stock', 'preamp_primer_inventory', 'preamp_master_mix',
                              'source_processing'), amplification_source)
    g.declare_reviewed_scope(('fractionation_beads', 'library_fractionation', 'cdna_branch',
                              'cdna_branch_selection', 'feature_branch', 'feature_branch_selection',
                              'library_allocation'),
                             '10x CG000186 Rev A §3.2 and published SUGAR-seq preparation; the '
                             'fraction split uses the same-named comparator.')
    g.declare_reviewed_scope(('gem', 'gem_reagent', 'capture_copy', 'capture_copy_reagent',
                              'gex_library', 'gex_library_reagent', 'gex_library_product',
                              'tcr_enrichment', 'tcr_enrichment_reagent', 'tcr_enrichment_product'),
                             'Published SUGAR-seq Methods; named Chromium and enrichment steps only.')
    for terminal, limitation in (
        (gene, 'Gene-expression acquisition cycles and occupied primer sites remain open.'),
        (tcr, 'TCR acquisition cycles and occupied primer sites remain open.'),
    ):
        end(g,terminal,limitation)
    end(g,f,'Published combined feature-library acquisition cycles and primer sites remain open.',
        deposited_reads=(DepositedReadLayout(
            'SRR13649035', (('Block 1', 30), ('Block 2', 30)), 'https://www.ncbi.nlm.nih.gov/sra/SRR13649035',
        ),))
    return incomplete(g)
def render_page():
    graph = protocol_graph()
    start = graph.materials['lectin_wash_kept']
    retained = Workflow(MolecularState('Cells carrying affinity-bound L-Pha', tuple(start.state.rows())),
                        track_graph=False)
    for key, action, note in (
        ('tagged', 'Attach antibody reporters to the stained cells',
         'Anti-biotin binds tagged L-Pha and supplies the reporter for the glycan signal.'),
        ('source_processing_product', 'Copy and amplify separate transcript and reporter molecules',
         'A retained reporter copy carries the source anti-biotin barcode interval.'),
        ('feature_branch_kept', 'Recover the feature-DNA fraction',
         'The representative feature duplex is separated from the longer transcript-derived DNA.'),
        ('feature_post_index_kept', 'Index and recover the combined feature library',
         'The candidate retains the reporter barcode. The selected i7 member and occupied sites remain open.'),
    ):
        output = graph.materials[key]
        rows = output.state.rows() if hasattr(output.state, 'rows') else output.state
        retained.react(action, rows, name=output.label, note=note)
    feature_plan = graph.sequencing['feature_post_index_kept']
    discrepancy = info(
        'The published Methods specify 5′ library preparation and one combined HTO/ADT library. '
        'The matched GSM5068564 record starts with 5′ capture, then describes 3′ v3 cDNA processing '
        'and separate ADT and HTO PCRs. The preview follows the published route with the deposit’s '
        'reported tag intervals. Exact library preparation and PCR contacts remain open.'
    )
    return ''.join((
        head(TITLE), '<main class="wrap"><h1>', TITLE, '</h1>', info(LIMIT),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The gene-expression library reports transcripts. The TCR library reports '
        'receptor sequences. In the published combined feature library, antibody tags '
        'identify proteins and the glycan reporter, and hashtags identify samples.</p>',
        read_spec_table((read_spec(
            'Sequencing output', None,
            'Antibody and sample tags in the published combined feature preparation',
            'undetermined',
        ),), 'The published preparation gives the library contents. Physical read and index assignments remain open.'),
        deposited_read_layouts(feature_plan, 'matched feature sample'),
        discrepancy,
        '<p><a href="01_sugar.html">Research notes</a></p>',
        '<h2>From the stained cells to the feature library</h2>',
        workflow_panel(retained),
        '<details><summary>Full feature-library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'feature_post_index_kept')),
        '</details>',
        '<details><summary>Independent gene-expression and TCR preparations</summary>',
        *(workflow_panel(workflow_from_protocol_graph(graph, terminal))
          for terminal in ('gex_library_product', 'tcr_enrichment_product')),
        '</details>', render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))
def selftest():
    from checks import Check, Source, have
    import xml.etree.ElementTree as ET
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Lectinbinding precedes physicalwash',g.steps['lectin_wash'].inputs[0].material,'lectin_stained')
    c('Antibodystaining useswashedcells',g.steps['antibody_stain'].inputs[0].material,'lectin_wash_kept')
    c('Stainedstate retainsaffinityreporterclass',g.materials['tagged'].state.reporter_bound,True)
    c('Combined ADT and HTO enter one library from the feature fraction',g.steps['feature_library'].inputs[0].material,'feature_branch_kept')
    c('No RNA-onlyvalidationrunassignment',all(not plan.read_lengths for plan in g.sequencing.values()),True)
    c('ReporterDNA derives from same source conjugate inventory',g.steps['antibody_stain'].inputs[2].material in g.steps['conjugate_inventory'].outputs,True)
    c('Only the pellet-derived cDNA supplies the GEX and TCR allocation',g.steps['library_allocation'].inputs[0].material,'cdna_branch_kept')
    recovered = g.materials['feature_post_index_kept'].state.strands['top'].segs
    c('Glycan reporter remains on the same duplex as the inferred sample index',
      (GLYCAN_TAG in recovered, [part.feature.role for part in recovered if part.feature]),
      (True, ['feature_barcode', 'sample_index']))
    c('Partialprivategraph',g.publishable,False)
    archive, = g.sequencing['feature_post_index_kept'].deposited_reads
    archive_xml = Source(sources_root() / Path(__file__).resolve().parents[1].name
                         / 'sra-SRX10045989-full.xml', archive.source_url)
    if have(c, archive_xml):
        run = ET.parse(archive_xml.path).find(f".//RUN[@accession='{archive.accession}']")
        c('Matched archive has two fixed blocks with unassigned roles',
          [(int(read.get('average')), float(read.get('stdev')))
           for read in run.findall('./Statistics/Read')],
          [(length, 0) for _, length in archive.reads])

    p=sources_root()/Path(__file__).resolve().parents[1].name/'sciadv.abe3610_PMC7895430.xml.txt'
    if p.exists():
        t=p.read_text();c('Original explicitcombinedHTO/ADTlibrary','5′ hashtag oligos (HTO)/ADT (one library)' in t,True);c('Original5primeVDJkitratherthan3primeCITEdefault','10× Single Cell V(D)J Kit with Feature Barcoding' in t,True)
    else:c.skip('Originaloperationtranscription','Externaloriginalabsent')
    c.report()
