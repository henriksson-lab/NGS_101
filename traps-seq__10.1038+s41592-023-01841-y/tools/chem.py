from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from protocol_views import render_annotations
from illumina import P7
from page import head,info
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,));return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.declare_reviewed_scope(('detection_dna','coupling_conditions','antibody_sa_coupling','reporter_assembly','probe','droplet_primers','partition'),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g


from dataclasses import dataclass
from protocol_graph import Terminal,Disposition
TITLE='TRAPS-seq — source reporter interface and unresolved joint-library continuation'
SOURCE='Published Methods (version of record, read 2026-12-22), SI MOESM1 Fig3 caption, Supplementary Methods and Table 2 (printed p27); published Fig1e and GEO GSM6042328 library preparation'
LIMIT='Private partial source graph. PublishedSIprovidesreportersandvalidationassays;corelibraryorder/pulseassignment/captureattachmentfromdefiningmainremainunread. NoCITE-seq/SEC-seq/kitrecipefilledbyanalogy. ReporterDNA,proteinsecretionandcellRNAareseparatephysicalclasses.'
HANDLE='CCTTGGCACCCGAGAATTCCA'
IFNG1='ACGAGTAGCTCGAGAC'
IFNG2='AGATCAAGAAGCTTCG'
@dataclass(frozen=True)
class DetectionDNA:
    member:int=1
    def __post_init__(self):
        if self.member not in (1,2):raise ValueError('SourceIFNGbarcode1or2required')
    @property
    def core(self):return IFNG1 if self.member==1 else IFNG2
    def scene(self):
        sc=Scene();sc.strand('tag',[Segment('sourcePCRhandle',HANDLE),Segment('sourceIFNGreporteridentity',self.core,feature=feature('traps.ifng_'+str(self.member),'feature_barcode','fixed',note='Source namedbarcode1/2;exacttimepulseassignmentunreviewed,notUMI.')),Segment('sourcepolyA','A'*27)],label='Source5primeBiotin-TEG;'+HANDLE+self.core+'A'*25+'*A*A',mod5='Biotin-TEG')
        sc.note('tag','Two terminalphosphorothioatelinks onsourceDNA;27Aasprinted. Exactantibodyassociationgeometryunreviewed;notdirectprotein→DNAconversion.');sc.physical_reporter=self;return sc


def conditional_reporter_copy(reporter):
    source = reporter.strands['tag'].segs[1]
    return Construct([
        Segment('Unassigned bead-primer and tail-copy interval', 'XXX...XXX', placeholder=True),
        Segment('Copied IFN-γ reporter identity', revcomp(source.top), 'cbc', feature=source.feature, inferred=True),
        Segment('Copied reporter handle', revcomp(HANDLE), inferred=True),
    ], name='Conditional full traversal of the published IFN-γ tag')

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input('cells','Source secretingcellpopulation;stimulationconditions/sourceexperimentunassigned',K.BIOLOGICAL,primary=True)
    capture=g.input('capture_antibodies','Source cell-surfacecytokinecaptureantibodypreparation;fullattachmentgeometry/coreprocedureunread',K.MOLECULAR)
    trapped=g.product('surface_capture','Sourcecell-surfacecapturedsecretedproteinclasses;freeproteins/bufferpossiblyremain',K.MOLECULAR)
    g.react('capture','Reportedcell-surfacesecretiontrapping;exactcoreoperationsandphysicalseparationsunassembled',S.MAGIC,((cells,R.TEMPLATE),(capture,R.STRUCTURAL)),(trapped,),reason='Definingpublishedabstractsupportsinterface,butfullcoreMethodsunread;SIvalidationcontrolsnotpromotedintotheNGSrecipe.')
    antibody=g.input('detection_antibody','Source antiIFNGdetectionantibody;associationwithtagnotfullyassembled',K.MOLECULAR)
    dna=g.input('detection_dna','PublishedTable2antiIFNGbarcode1DNA',K.OLIGO,state=DetectionDNA().scene())
    sa=g.input('streptavidin','Source streptavidin for antibody coupling;exact reagent/sites unreviewed',K.MOLECULAR)
    absa=g.product('antibody_sa','Source covalent antibody–streptavidin preparation;unbound reactants may remain',K.MOLECULAR)
    coupling = g.input('coupling_conditions', 'Source conjugation procedure; reagent and sites unassigned',
                       K.CONDITION)
    g.react('antibody_sa_coupling', 'Covalently couple antibody to streptavidin',
            S.CHEMICAL_CONVERSION,
            ((antibody, R.TEMPLATE), (sa, R.STRUCTURAL), (coupling, R.CONDITION)),
            (absa,), source='Published Supplementary Figure 3.')
    reporter=g.product('reporter','Source antibody–streptavidin-associated biotinDNA detection preparation;whole complex geometry unassembled',K.MOLECULAR,state=DetectionDNA().scene())
    g.react('reporter_assembly','Source oligo-barcode association after antibody–streptavidin coupling',S.BINDING,((absa,R.TEMPLATE),(dna,R.STRUCTURAL)),(reporter,),changes_molecule=False)
    probed=g.product('probed','Reporter-probedcapturedsecretion oncells;unboundreporterandbackgroundnotdeclaredremoved',K.MOLECULAR,state=reporter.state)
    g.react('probe', 'Bind DNA-barcoded detection antibodies to captured surface proteins',
            S.BINDING, ((trapped, R.TEMPLATE), (reporter, R.STRUCTURAL)), (probed,))
    barcode_primers = g.input(
        "droplet_primers", "Unique barcoded primers in the source droplets", K.OLIGO)
    partitioned = g.product(
        "partitioned_cells", "Partitioned cells carrying antibody reporters and endogenous mRNA",
        K.MOLECULAR, state=probed.state)
    other_droplets = g.product(
        "other_droplets", "Other partitions; composition and downstream fate unassigned",
        K.MOLECULAR)
    g.react("partition", "Encapsulate reporter-stained cells with barcoded primers",
            S.PARTITION, ((probed, R.TEMPLATE), (barcode_primers, R.STRUCTURAL)),
            (partitioned, other_droplets), changes_molecule=False)
    g.mark_terminal(Terminal(other_droplets.id, Disposition.UNRESOLVED,
        "The inspected figure establishes partitioning without assigning other droplet fates."))
    libraries = library_preparation(g, partitioned, barcode_primers)
    mrna, hashtag, surface, cytokine = libraries
    run_source = 'Published TRAPS-seq Reporting Summary MOESM2, Data collection'
    hiseq = g.input('hiseq_x', 'Illumina HiSeq X', K.CONDITION, source=run_source)
    pool = g.product('hiseq_pool', 'Pool of cDNA and sample hashtag libraries', K.LIBRARY)
    g.react('pool_cdna_and_hashtag', 'Pool cDNA and hashtag libraries for HiSeq X',
            S.POOL, ((mrna, R.TEMPLATE), (hashtag, R.TEMPLATE), (hiseq, R.CONDITION)),
            (pool,), changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((hiseq.id, 'pool_cdna_and_hashtag', pool.id), run_source)
    g.sequence(pool, SequencingPlan(
        acquisition='unspecified',
        limitation='The Reporting Summary specifies a shared HiSeq X pool for cDNA and sample hashtags. '
                   'Library-specific adapter, primer and run geometry remain open.',
    ))
    miseq = g.input('miseq_v3', 'MiSeq with the Reagent Kit v3 and customized primers',
                    K.CONDITION, source=run_source)
    g.declare_reviewed_scope((miseq.id,), run_source)
    for library in (surface, cytokine):
        loaded = g.product(library.id + '_miseq', 'Protein library class at MiSeq acquisition',
                           K.LIBRARY, state=library.state, source=run_source)
        submission = 'submit_' + library.id
        g.react(submission, 'Present the retained protein library class for MiSeq sequencing',
                S.GENERIC, ((library, R.TEMPLATE), (miseq, R.CONDITION)), (loaded,),
                changes_molecule=False, source=run_source,
                reason='The Reporting Summary assigns the platform without resolving protein-library pooling.')
        g.declare_reviewed_scope((submission, loaded.id), run_source)
        archive_note = (' The primary T-cell cytokine deposit GSM6042329 '
                        'records a paired HiSeq X Ten run, SRR18735443. '
                        'Its first stored read field is fixed at 28 bases and the second averages '
                        '26.29 bases (SD 4.76). Physical cycle and read-feature assignments remain open.'
                        if library is cytokine else '')
        g.sequence(loaded, SequencingPlan(
            acquisition='unspecified',
            limitation='The Reporting Summary assigns protein libraries to MiSeq Reagent Kit v3 '
                       'with custom sequencing primers. Illumina MiSeq guide 15041638 v01 '
                       'distinguishes Read 1, index and Read 2 custom-primer settings. Which '
                       'settings the study used, the exact primer orders, pooling and run '
                       'geometry remain open.' + archive_note,
        ))
    g.declare_reviewed_scope(('detection_dna','coupling_conditions','antibody_sa_coupling','reporter_assembly','probe','droplet_primers','partition'),SOURCE)
    g.declare_reviewed_scope((
        'cells', 'gem_rt', 'rt_mix', 'silane', 'silane_beads', 'take_preamp',
        'preamp', 'preamp_kit_primers', 'preamp_protein_primer', 'preamp_hashtag_primer',
        'preamp_mix', 'preamp_program', 'preamp_cleanup', 'preamp_cleanup_beads',
        'fractionate', 'fractionation_beads', 'gex_finish', 'gex_guide_conditions',
        'allocate_tags', 'tag_kapa', 'finish_hashtag', 'finish_hashtag_p5',
        'finish_hashtag_p7', 'finish_protein', 'finish_protein_p5', 'finish_protein_p7',
        'mrna_qc_allocation',
    ), 'GEO GSM6042329, primary T-cell cytokine-derived cDNA Extraction protocol. '
       'Named downstream reagent classes and workflow only; exact kit edition, '
       'stock orders and occupied contacts remain open.')
    g.add_source_item(SourceItem('defining_methods_unread','Definingpublishedcorecapture/pulse/libraryMethods','Published Methods read 2026-12-22 (Miltenyi CapAb secretion capture at 37 °C for 45 min, Ab-streptavidin/biotin-oligo detection, hashtags, 10x 3′ v3.1 with two additive preamp primers, double SPRI split, KAPA tag PCRs, HiSeq for cDNA/hashtag, MiSeq v3 custom primers for protein tags). Not yet incorporated into the graph; the custom MiSeq sequencing primers are referenced but not printed in Supplementary Table 2.'))
    g.add_source_item(SourceItem('other_sources', 'Exact library ends and occupied primer contacts',
                                 'Supplementary Table 2 and the deposited protocol establish selected '
                                 'readout and oligo roles. Native stock identities and contacts remain open.'))
    return g


def bead_cleanup(graph, key, template, label):
    beads = graph.input(key + '_beads', label, K.SELECTION)
    eluate = graph.product(key + '_eluate', 'Recovered DNA preparation', K.MOLECULAR,
                           state=template.state)
    waste = graph.product(key + '_discard', 'Separated bead cleanup fractions', K.WASTE)
    graph.react(key, label, S.CLEANUP, ((template,R.TEMPLATE),(beads,R.SELECTION)),
                (eluate,waste))
    graph.discard(waste, 'Separated in the reported cleanup.')
    return eluate


def library_preparation(graph, partitioned, barcode_primers):
    from pcr import PCRGeometry, PrimerExtension
    from protocol_model import molecule, role

    reporter_copy = conditional_reporter_copy(partitioned.state)
    copied_view = Scene()
    copied_view.strand('ifng copy', reporter_copy.segments,
                       label='INFERRED — selected IFN-γ reporter copy')
    copied_view.strand('transcript-derived DNA',
                       [role('Independent transcript-derived interval, native ends open')])
    tag_view = Scene.duplex(list(reporter_copy), label='INFERRED — retained IFN-γ tag interval')
    tag_view.note('top', 'The copied reporter and handle are present in this conditional '
                         'product. Native end geometries remain open.')
    rt = graph.input('rt_mix', 'Chromium 3′ v3.1 RT preparation', K.CATALYST)
    copying = graph.product('copied_pool', 'cDNA and copied DNA tag preparation', K.MOLECULAR,
                            state=copied_view, inferred=True)
    graph.react('gem_rt', 'Copy RNA and reporter templates within the partitions',
                S.REVERSE_TRANSCRIPTION, ((partitioned,R.TEMPLATE),(barcode_primers,R.STRUCTURAL),
                                          (rt,R.CATALYST)), (copying,))
    recovered = bead_cleanup(graph, 'silane', copying, 'Recover barcoded DNA using Silane beads')
    aliquot = graph.product('preamp_aliquot', '35 µL of Silane eluate for preamplification',
                            K.MOLECULAR, state=recovered.state)
    remainder = graph.product('preamp_remainder', 'Untransferred Silane eluate, if any', K.MOLECULAR)
    graph.react('take_preamp', 'Use 35 µL of the recovered material',
                S.SPLIT, ((recovered,R.TEMPLATE),), (aliquot,remainder))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'Source gives the transferred volume only.'))
    primers = tuple(graph.input('preamp_' + key, label, K.OLIGO) for key, label in (
        ('kit_primers', 'Chromium v3.1 cDNA amplification primers'),
        ('protein_primer', 'Added surface protein primer'),
        ('hashtag_primer', 'Added hashtag primer'),
    ))
    mix = graph.input('preamp_mix', 'Preamplification enzyme mixture', K.CATALYST)
    program = graph.input('preamp_program', 'Twelve-cycle preamplification program',
                          K.CONDITION, source='GSM6042328 deposited extraction protocol')
    amplified = graph.product('preamp_product', 'Preamplified cDNA and reporter products', K.MOLECULAR,
                              state=copied_view, inferred=True)
    graph.react('preamp', 'Preamplify the joint preparation for 12 cycles', S.PCR,
                ((aliquot,R.TEMPLATE),(mix,R.CATALYST),(program,R.CONDITION),
                 *((p,R.STRUCTURAL) for p in primers)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    aliquot.state, reason='Native cDNA and reporter primer contacts remain unassigned.'))
    additive = Construct(
        [Segment('surface protein first additive primer', 'CCTTGGCACCCGAGAATTCC')],
        name='Table 2 surface protein first additive primer',
    )
    contact = PrimerExtension(
        reporter_copy, additive, len(additive),
        'Supplementary Table 2, printed p. 27. The primer has two terminal phosphorothioate bonds.',
    )
    guide_copy = contact.product('Conditional first additive primer extension')
    graph.annotate(DetailView(
        'preamp', 'INFERRED — conditional surface-protein primer contact',
        'The printed primer pairs if reporter copying reached the complete handle. '
        'Its extension copies the remaining handle base from the template. '
        'The opposite PCR contact remains open.',
        state=(*contact.rows(), *Scene.duplex(list(guide_copy), label=guide_copy.name).rows()),
    ))
    clean = bead_cleanup(graph, 'preamp_cleanup', amplified, 'Clean up the first-round PCR')
    spri = graph.input('fractionation_beads', 'Double SPRIselect size selection', K.SELECTION)
    cdna_state = molecule('Recovered transcript-derived DNA', (role('cDNA interval and unresolved ends'),))
    cdna = graph.product('cdna_fraction', 'Recovered transcript-derived fraction',
                         K.MOLECULAR, state=cdna_state)
    tags = graph.product('tag_fraction', 'Recovered oligo-tag library fraction',
                         K.MOLECULAR, state=tag_view, inferred=True)
    discarded = graph.product('spri_waste', 'Separated SPRI workup fractions', K.WASTE)
    graph.react('fractionate', 'Separate the transcript-derived and tag fractions',
                S.CLEANUP, ((clean,R.TEMPLATE),(spri,R.SELECTION)), (cdna,tags,discarded))
    graph.discard(discarded, 'Excluded physical workup fractions; exact partition remains open.')
    mrna_prepared = graph.product('mrna_prepared', 'Prepared mRNA-derived library', K.MOLECULAR)
    guide = graph.input('gex_guide_conditions', 'Chromium 3′ v3.1 production workflow',
                        K.CONDITION, source='GSE200690 SOFT, GSM6042328 extraction protocol')
    graph.react('gex_finish', 'Prepare the gene expression library from the recovered cDNA fraction',
                S.MAGIC, ((cdna,R.TEMPLATE),(guide,R.CONDITION)), (mrna_prepared,),
                reason='The sample identifies the kit family and the cDNA input. '
                       'The exact edition and resulting full stock and geometry remain open.')
    protein = graph.product('protein_aliquot', '5 µL for surface-marker and cytokine library',
                            K.MOLECULAR, state=tags.state)
    hashtag = graph.product('hashtag_aliquot', 'Separate 5 µL for hashtag library',
                            K.MOLECULAR, state=molecule('Hashtag fraction', (role('Unassigned hashtag template ends'),)))
    tag_remainder = graph.product('tag_remainder', 'Untransferred tag fraction, if any', K.MOLECULAR)
    graph.react('allocate_tags', 'Transfer two 5 µL tag aliquots to separate preparations',
                S.SPLIT, ((tags,R.TEMPLATE),), (protein,hashtag,tag_remainder))
    graph.mark_terminal(Terminal(tag_remainder.id, Disposition.UNRESOLVED,
                                 'Source gives the transferred volumes only.'))
    kapamix = graph.input('tag_kapa', 'KAPA HiFi Master Mix', K.CATALYST)
    hto = graph.product('hto_library', 'Hashtag-derived library', K.LIBRARY)
    surface = graph.product('surface_library', 'Surface-marker-derived library class', K.LIBRARY)
    cytokine = graph.product('cytokine_library', 'Cytokine-reporter-derived library class',
                             K.LIBRARY, state=protein.state, inferred=True)
    for key, aliquot, products in (
        ('finish_hashtag', hashtag, (hto,)), ('finish_protein', protein, (surface,cytokine)),
    ):
        library_primer_5 = graph.input(key + '_p5', 'P5-side tag library primer', K.OLIGO)
        library_primer_7 = graph.input(key + '_p7', 'Preparation-specific P7-side primer', K.OLIGO)
        graph.react(key, 'Amplify the allocated tag library fraction', S.PCR,
                    ((aliquot,R.TEMPLATE),(kapamix,R.CATALYST),
                     (library_primer_5,R.STRUCTURAL),(library_primer_7,R.STRUCTURAL)), products,
                    geometry=PCRGeometry.unavailable(
                        aliquot.state, reason='The matched deposit identifies the fraction and primer '
                                               'roles but leaves native structures unassigned.'))
    surface_index = feature('traps.surface_index_reference', 'sample_index', 'fixed',
                            note='Sequence printed in the Table 2 surface-protein order.')
    second_surface_primer = Construct([
        Segment('P7 arm', P7),
        Segment('Table 2 surface index', 'CGTGAT', feature=surface_index),
        Segment('Index-adjacent primer tract', 'GTGACTGGAGTTC'),
        Segment('Reporter-handle footprint', HANDLE, note='Two terminal phosphorothioate bonds'),
    ], name='Table 2 surface protein second amplification primer')
    second_contact = PrimerExtension(
        reporter_copy, second_surface_primer, len(HANDLE),
        'Supplementary Table 2 specifies this order for surface-protein library amplification.',
    )
    graph.annotate(DetailView(
        'finish_protein', 'INFERRED — second surface-protein primer contact',
        'The source primer can pair across the complete handle on a complementary '
        'reporter copy. Persistence of that copy and the opposite PCR contact in the '
        'actual tag aliquot remain open.',
        state=second_contact,
    ))
    assay = graph.product('mrna_bioanalyzer', 'mRNA library material for Bioanalyzer QC', K.QC)
    mrna = graph.product('mrna_library', 'Retained mRNA-derived library for sequencing pool',
                         K.LIBRARY)
    graph.react('mrna_qc_allocation', 'Reserve analytical material for size and concentration QC',
                S.SPLIT, ((mrna_prepared, R.TEMPLATE),), (assay, mrna),
                changes_molecule=False, source='GSM6042328 deposited extraction protocol')
    graph.mark_terminal(Terminal(assay.id, Disposition.QC, 'Bioanalyzer analytical material.'))
    return mrna, hto, surface, cytokine

def render_page():
    graph = protocol_graph()
    template = graph.materials['copied_pool'].state
    retained = Workflow(MolecularState('Recovered cDNA and copied IFN-γ reporter material',
                                       tuple(template.rows())), track_graph=False)
    for key, action, note in (
        ('tag_fraction', 'Recover the tag-DNA fraction',
         'The reporter-derived interval remains in the separated preparation.'),
        ('cytokine_library', 'Amplify the allocated protein-tag preparation',
         'The retained reporter sequence is shown. Complete indexed ends remain open.'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label, note=note)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>TRAPS-seq</h1>',
        '<p><a href="01_traps.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', 'Native mask unassigned',
                      'Reporter tags identify protein features. The cell barcode links '
                      'reporter and transcript counts, the UMI groups copies, and the sample '
                      'hashtag identifies sample of origin.', 'extract_then_include'),
        ), 'The Reporting Summary assigns the protein libraries to MiSeq with custom primers. '
           'The matched primary T-cell cytokine record lists a paired HiSeq X Ten run. '
           'Archive statistics give 28 fixed bases and a variable mate averaging 26.29 bases. '
           'Native cycle and feature placement remain open.'),
        '<h2>From the recovered reporter copy to the tag library</h2>',
        workflow_panel(retained),
        '<details><summary>Full cytokine reporter preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph,'cytokine_library_miseq')),
        '</details>',
        '<details><summary>Independent cDNA, hashtag and surface-marker library paths</summary>',
        *(workflow_panel(workflow_from_protocol_graph(graph, endpoint))
          for endpoint in ('hiseq_pool', 'surface_library_miseq')),
        '</details>',
        '<details><summary>Library platform evidence and conditional contacts</summary>',
        info('The matched <a href="https://www.ebi.ac.uk/ena/browser/view/SRR18735443">SRR18735443</a> '
             'record identifies the cytokine cDNA preparation. It reports stored read lengths, '
             'while native feature positions remain open.'),
        info(LIMIT), info(graph.sequencing['cytokine_library_miseq'].limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '</main>',
    ))
def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Two source namedIFNGreportersremaindistinct',DetectionDNA(1).core!=DetectionDNA(2).core,True)
    c('ReporterDNA association follows source antibody–streptavidin coupling',g.steps['reporter_assembly'].inputs[0].material,'antibody_sa')
    c('Actual source tag retains5biotinTEG',g.materials['detection_dna'].state.strands['tag'].mod5,'Biotin-TEG')
    c('Source tag identities notUMIs',g.materials['detection_dna'].state.strands['tag'].segs[1].feature.role,'feature_barcode')
    c('No qPCRvalidationstep inserted','q_pcr' in g.steps,False)
    c('BiotinDNA association is physical binding, not DNA copying',(g.steps['reporter_assembly'].kind,g.steps['reporter_assembly'].changes_molecule),(S.BINDING,False))
    c("Barcoding receives the source droplet partition",
      g.steps["gem_rt"].inputs[0].material, "partitioned_cells")
    c("Protein and hashtag amplification use separate transfers",
      tuple(g.steps[key].inputs[0].material for key in ("finish_protein", "finish_hashtag")),
      ("protein_aliquot", "hashtag_aliquot"))
    c("Only cDNA and sample hashtag stocks enter the HiSeq pool",
      tuple(port.material for port in g.steps['pool_cdna_and_hashtag'].inputs if port.role == R.TEMPLATE),
      ("mrna_library", "hto_library"))
    c("Protein library acquisition stays separate from the HiSeq pool",
      tuple(g.sequencing), ("hiseq_pool", "surface_library_miseq", "cytokine_library_miseq"))
    copied = g.materials['copied_pool'].state.strands['ifng copy'].segs[1]
    c('Selected cytokine tag identity remains on the copied strand through library production',
      (copied.top, copied in g.materials['cytokine_library'].state.strands['top'].segs),
      (revcomp(IFNG1), True))
    c('Mainunreadpreventsfinishedpublication',g.publishable,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41592-023-01841-y_41592_2023_1841_MOESM1_ESM.pdf.txt'
    if p.exists():
        t=p.read_text();c('Publishedfirstreporterfragmentsverbatim',HANDLE+IFNG1[:11] in t and IFNG1[11:]+'A'*25+'*A*A' in t,True);c('Publishedfirstreportermodificationlabels','5’-Biotin-TEG' in t and '3’-phosphorothioate' in t,True)
    else:c.skip('PublishedSITable2transcription','Externaloriginalabsent')
    c.report()
