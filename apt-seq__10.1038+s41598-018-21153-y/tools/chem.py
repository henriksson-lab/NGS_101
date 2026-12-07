from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, AnnotationSlot, DetailView, SourceItem, SequencingPlan
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from page import head,info
from protocol_views import render_annotations
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,changes_molecule=True):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=changes_molecule);return y
    def clean(key,x,label,kind=K.MOLECULAR):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,kind)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def incomplete(g):
    g.declare_reviewed_scope(REVIEWED_INPUT_STEPS,SOURCE)
    g.declare_reviewed_scope(('neutralize_reagent', 'neutralize', 'index_p5', 'index_n70x',
                              'index_mix', 'index_pcr', 'library_cleanup_selection',
                              'library_cleanup', 'library_cleanup_kept'), DROPSEQ_REFERENCE +
                             '; pp. 18–19, neutralization, PCR, and bead recovery.')
    g.add_source_item(SourceItem(
        'native_joint_library_occupancy', 'Native joint aptamer and transcript library contacts',
        'The defining joint processing and the scoped Drop-seq originals supply the '
        'distinct DNA aptamer and RNA paths, indexing and bead workup. Native occupied '
        'products and exact stock members for both families remain unresolved.'))
    g.add_source_item(SourceItem(
        'native_miseq_acquisition', 'Study-specific MiSeq v3 acquisition mask',
        'The Methods report paired-end MiSeq v3 sequencing. The cited Drop-seq run '
        'and its reagent examples do not assign this selected study cycles, exact '
        'run primers or sample-index acquisition.'))
    return g

from dataclasses import dataclass
import nextera as nx
TITLE='Apt-seq — original polyadenylated affinity aptamers and transcripts'
SOURCE='Published PMC5811598 Methods85–99 and Fig1; published SI MOESM1 Tables1–2 (original pp3–4)'
LIMIT='Private partial model. INFERRED — the bead geometry follows the cited Drop-seq v3.1 reference. Source DNA aptamer copying differs from RNA reverse transcription. Published B-before-A-tail notation remains a constrained nucleotide class; no biotin modification inferred. Complete occupied products and study-specific sequencing primer geometry remain open.'
APT_HANDLE='AAGGAGCAGCGTGGAGGATA'
TD05_CORE='AACACCGTGGAGGATAGTTCGGTGGCTGTTCAGGGTCTCCTCCCGGTG'
APT_RIGHT='TTAGGGTGTGTCGTCGTGGT'
SMART='AAGCAGTGGTATCAACGCAGAGT'
# Source-local printed extension is not replaced by a platform-wide recipe.
APT_EXTENSION=nx.S7
@dataclass(frozen=True)
class AptamerPopulation:
    folded:bool
    copied:bool=False
    def scene(self):
        sc=Scene()
        sc.strand('aptamer',[Segment('source left flank',APT_HANDLE),Segment('TD05 affinity sequence',TD05_CORE,feature=feature('aptseq.td05','feature_barcode','fixed')),Segment('source right flank',APT_RIGHT),Segment('printed B before A tail','B',placeholder=True,note='Source IUPAC B is C/G/T;not biotin.'),Segment('source polyA tail','A'*21)],label='DNA TD05 example;source folded population' if self.folded else 'DNA TD05 source strand;fold state no longer asserted')
        sc.note('aptamer','One published panel member;other source aptamers differ. No binding specificity/yield or predicted fold supplied.')
        if self.copied:
            sc.strand('aptamer copy', [
                Segment('Copied aptamer upstream interval', 'X' * 24, placeholder=True),
                Segment('Complement of the source left flank', revcomp(APT_HANDLE), inferred=True),
            ], label='INFERRED — selected DNA copy reaching the complete TD05 flank')
            sc.strand('transcript RNA', [Segment('transcript', '[mRNA]', placeholder=True)],
                      label='RNA retained in the transcript cDNA hybrid')
            sc.strand('transcript cDNA', [Segment('transcript copy', '[barcoded cDNA]', placeholder=True)],
                      label='DNA copy of the captured transcript')
        sc.aptamer_population=self;return sc


DROPSEQ_REFERENCE = 'Cited Drop-seq laboratory protocol v3.1, 28 December 2015, p. 3'


def mixed_amp_reference():
    """Show the source-qualified contributions before tagmentation."""
    scene = Scene()
    scene.strand('Aptamer amplicon', [
        Segment('Primer-derived Nextera tail', APT_EXTENSION, inferred=True),
        Segment('Primer-derived aptamer flank', APT_HANDLE, inferred=True),
        Segment('Continuing aptamer-derived DNA', '[aptamer-derived DNA]', placeholder=True),
    ], label='Selected aptamer PCR descendant; full duplex and opposite end open')
    scene.strand('Transcript-derived DNA', [
        Segment('Transcript-derived sequence', '[cDNA amplicon]', placeholder=True),
    ], label='Separate transcript cDNA amplicon class in the same preparation')
    return scene


def tagmented_reference(precursor):
    """Distinguish installed transcript and preinstalled short-aptamer handles."""
    scene = Scene()
    scene.strand('Aptamer amplicon', precursor.strands['Aptamer amplicon'].segs,
                 label='INFERRED — short descendant retaining the primer-derived Nextera tail')
    scene.note('Aptamer amplicon', 'The authors expect this class to escape tagmentation. Occupancy is unmeasured.')
    scene.strand('Transcript-derived DNA', [
        Segment('Source Nextera-installed transcript tract', nx.S7, inferred=True),
        Segment('Transcript-derived sequence', '[cDNA fragment]', placeholder=True),
    ], label='INFERRED — selected transcript fragment with a source-described 5′ tract')
    scene.note('Transcript-derived DNA', 'The Methods describe this fixed tract. The complete native junction and opposite end remain open.')
    return scene


def bead_reference_parts():
    return [
        Segment('Bead-side dT spacer', 'T' * 7, inferred=True),
        Segment('Bead SMART handle', SMART + 'AC', inferred=True),
        Segment('Cell barcode', 'J' * 12, placeholder=True,
                feature=feature('aptseq.cell', 'cell_barcode', 'unknown')),
        Segment('UMI', 'N' * 8, placeholder=True,
                feature=feature('aptseq.umi', 'umi', 'random')),
        Segment('Remaining dT region', 'T' * 9, inferred=True),
        Segment('Selected 3′ dT footprint', 'T' * 21, inferred=True),
    ]


def bead_reference():
    scene = Scene()
    scene.strand('Bead primer', bead_reference_parts(), mod5='bead tether')
    return scene


def captured_aptamer_reference():
    scene = AptamerPopulation(False).scene()
    scene.anneal('Bead primer', bead_reference_parts(), to='aptamer',
                 pair=('Selected 3′ dT footprint', 'source polyA tail'), mod5='bead tether')
    scene.note('Bead primer', 'Selected pairing register. The study does not report the '
                             'occupancy or distribution of registers in droplets.')
    return scene

REVIEWED_INPUT_STEPS=('aptamers','fold_reagent','fold','cells','stain','five_washes_selection','five_washes','dilute_reagent','dilute','bead_primer','encapsulate','capture','tso','maxima','copy_supplies','copy','aptamer_primer','smart','pcr_supplies','pcr_inventory','preamplify','nextera_reagent','nextera_enzyme','nextera')

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    apt=g.input('aptamers','Source synthetic DNA aptamer panel;TD05 sequence example',K.OLIGO,state=AptamerPopulation(False).scene())
    folded=op('fold',apt,'0.5uM aptamers inPBS/Mg/glucose:95C5min thenice10min','Source folding conditions',state=AptamerPopulation(True).scene(),kind=S.THERMAL_TREATMENT,changes_molecule=False)
    cells=g.input('cells','Source mixed Ramos/3T3 cell suspension',K.BIOLOGICAL,primary=True)
    stained=g.product('stained','Cells with affinity-bound aptamers plus unbound aptamers and buffer',K.MOLECULAR,state=AptamerPopulation(True).scene())
    g.react('stain','31.25nM each aptamer;30min onice',S.BINDING,((cells,R.TEMPLATE),(folded,R.STRUCTURAL)),(stained,),changes_molecule=False)
    x=clean('five_washes',stained,'Five cold binding-buffer centrifugation/resuspension washes;retain cell pellet')
    x = op('dilute', x, 'Dilute washed cells to the source single-cell concentration',
           'Ice-cold PBS containing 0.1% BSA', reagent_kind=K.MOLECULAR,
           reagent_role=R.STRUCTURAL, changes_molecule=False)
    bead=g.input('bead_primer', 'Drop-seq reference bead primer', K.OLIGO,
                 source=DROPSEQ_REFERENCE, state=bead_reference(), inferred=True)
    drops=g.product('droplets','Source cell/bead/lysis droplets;DNA aptamers andcellRNA coexist',K.MOLECULAR)
    retained_bead=g.product('retained_bead','Same-droplet bead primer component retained from one actual bead supply; not an isolated physical fraction',K.OLIGO,state=bead.state)
    g.react('encapsulate','Source Drop-seq encapsulation andcelllysis; componentsremaincopresent',S.GENERIC,((x,R.TEMPLATE),(bead,R.STRUCTURAL)),(drops,retained_bead),changes_molecule=False)
    x=g.product('capture_product','Co-present captured RNA and DNA aptamer classes; emulsion/bead workup geometry unassembled',K.MOLECULAR,state=captured_aptamer_reference())
    capture_bead=g.product('capture_bead','Same bead primer component retained in captured mixture, not a new stock',K.OLIGO,state=bead.state)
    g.react('capture','INFERRED — show the selected TD05 tail contact during poly(A) capture',S.BINDING,((drops,R.TEMPLATE),(retained_bead,R.STRUCTURAL)),(x,capture_bead),changes_molecule=False)
    tso=g.input('tso','Published mixed DNA/RNA template-switch oligo',K.OLIGO,state=tso_inventory())
    rt=g.input('maxima','MaximaHMinus RT;RNA-dependentandDNA-dependent copying classes distinct',K.CATALYST)
    copied=g.product('copied','Source barcoded cDNA–RNA hybrids AND double-strandedaptamerDNA;freeoligos/reagents remain',K.MOLECULAR,state=AptamerPopulation(False,True).scene())
    copy_supplies=g.input('copy_supplies','Actual source Maxima copying-reaction molecular supplies; nucleotide/primer geometry, dose and packaging unassembled',K.MOLECULAR)
    g.react('copy', 'Maxima synthesis on RNA and DNA templates in one preparation',
            S.EXTENSION, ((x,R.TEMPLATE), (capture_bead,R.STRUCTURAL), (tso,R.STRUCTURAL),
                          (rt,R.CATALYST), (copy_supplies,R.STRUCTURAL)), (copied,),
            source='Methods 99: template switching on transcript cDNA and DNA-dependent aptamer copying.')
    primer=g.input('aptamer_primer','Published TC/TD/TE Nextera-tailed aptamer primer',K.OLIGO,state=Construct([Segment('source Nextera overhang',APT_EXTENSION),Segment('source aptamer binding flank',APT_HANDLE)]))
    smart=g.input('smart','Published DropSeq smartPCRprimer',K.OLIGO,state=Construct([Segment('smartPCR',SMART)]))
    product=g.product('mixed_amp','Co-amplified transcript andaptamerDNA population;stillone physical mixture',K.MOLECULAR, state=mixed_amp_reference(), inferred=True)
    supplies=g.input('pcr_supplies','Actual source13cycle jointPCR supply inventory; enzyme identity/dose, thermal recipe and stock packaging unassembled',K.MOLECULAR)
    polymerase=g.product('pcr_polymerase','Polymerase functional component ofsameactualPCRsupplies; identity unassembled',K.CATALYST)
    nucleotides=g.product('pcr_nucleotides','Nucleotide functional component ofsameactualPCRsupplies; dose/packaging unassembled',K.MOLECULAR)
    g.react('pcr_inventory','Functional components of aggregateactualPCRsupplies; no extra fresh doses',S.GENERIC,((supplies,R.TEMPLATE),),(polymerase,nucleotides),changes_molecule=False)
    program = g.input('preamplification_program', '13 cycles for the joint library PCR',
                      K.CONDITION, source='Published Apt-seq Methods line 99')
    g.declare_reviewed_scope((program.id,), 'Published Apt-seq Methods line 99')
    ratio = g.input('aptamer_primer_ratio', 'Aptamer-specific primer at 1:20 relative to SMART PCR primer',
                    K.CONDITION, source='Published Apt-seq Methods line 99')
    g.declare_reviewed_scope((ratio.id,), 'Published Apt-seq Methods line 99')
    g.react('preamplify', 'INFERRED — joint PCR with the aptamer-specific and SMART primers',
            S.PCR, ((copied,R.TEMPLATE),(primer,R.STRUCTURAL),(smart,R.STRUCTURAL),
                    (polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),
                    (program,R.CONDITION),(ratio,R.CONDITION)), (product,),
            geometry=StrandPCRGeometry(
                copied.state, (PCRStrandContact('aptamer copy', primer.id, primer.state,
                                                 len(APT_HANDLE)),),
                'Tables 1 and 2 support the local TD05 contact if the copy reaches the full '
                'flank. The Nextera tail stays free at this contact. Opposing and transcript '
                'PCR contacts remain open.',
            ))
    tagmentation_source = 'Published PMC5811598 Methods, Single-cell experiments.'
    nextera_stock = g.input('nextera_stock', 'Supplied Nextera tagmentation reagent',
                            K.MOLECULAR, source=tagmentation_source)
    transposase = g.product('nextera_enzyme', 'Transposase in the supplied Nextera reagent',
                            K.CATALYST)
    adapter = g.product('nextera_reagent', 'Loaded adapter in the same Nextera reagent', K.ADAPTER)
    g.react('nextera_inventory', 'Identify the enzyme and loaded adapter in the Nextera reagent',
            S.GENERIC, ((nextera_stock, R.TEMPLATE),), (transposase, adapter),
            changes_molecule=False, source=tagmentation_source)
    x = g.product('nextera_product', 'Mixed preparation after Nextera treatment', K.MOLECULAR,
                  state=tagmented_reference(product.state), inferred=True)
    g.react('nextera', 'INFERRED — follow the expected short aptamer class through Nextera treatment', S.TAGMENTATION,
            ((product,R.TEMPLATE), (adapter,R.STRUCTURAL), (transposase,R.CATALYST)), (x,),
            source=tagmentation_source)
    g.declare_reviewed_scope((nextera_stock.id, 'nextera_inventory'), tagmentation_source)
    x = op('neutralize', x, 'INFERRED — neutralize tagmentation before downstream amplification',
           'Drop-seq v3.1 Nextera neutralization reagent', state=x.state, kind=S.QUENCHING,
           changes_molecule=False)
    p5_reference = Scene()
    p5_reference.strand('New-P5-SMART',
                        [Segment('Published Drop-seq New-P5-SMART order',
                                 'AATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC',
                                 inferred=True)],
                        label='INFERRED — Drop-seq v3.1 New-P5-SMART reference')
    p5_reference.note('New-P5-SMART', 'The printed order has phosphorothioate linkages T*A and A*C.')
    p5 = g.input('index_p5', 'Cited Drop-seq New-P5-SMART PCR hybrid oligo', K.OLIGO,
                 state=p5_reference, inferred=True, source=DROPSEQ_REFERENCE + '; oligo table')
    n70x = g.input('index_n70x', 'Cited Drop-seq Nextera N70X index oligo; member unassigned', K.OLIGO)
    index_mix = g.input('index_mix', 'Cited Drop-seq Nextera PCR mix', K.CATALYST)
    indexed_view = Scene()
    for name in ('Aptamer amplicon', 'Transcript-derived DNA'):
        native = x.state.strands[name].segs
        indexed_view.strand(name, [Segment('Unassigned outer library arm', '[outer arm]', placeholder=True),
                                   *native],
                            label='INFERRED — carried sequence intervals in a selected library class')
        indexed_view.note(name, 'Physical amplification and index contacts remain unresolved.')
    indexed = g.product('indexed_mixture', 'Indexed aptamer and transcript library classes in a shared preparation',
                        K.MOLECULAR, state=indexed_view, inferred=True)
    g.react('index_pcr', 'Continue with the cited Drop-seq indexing PCR',
            S.PCR, ((x,R.TEMPLATE), (p5,R.STRUCTURAL), (n70x,R.STRUCTURAL),
                    (index_mix,R.CATALYST)), (indexed,),
            geometry=PCRGeometry.unavailable(x.state, reason='The retained short aptamer class carries its PCR-installed tract; the transcript class carries its Nextera-installed tract. A complementary tract is required for N70X landing on either class. The occupied complementary strands, SMART-side junction, and selected index remain unresolved.'))
    aptamer_tail = x.state.strands['Aptamer amplicon'].segs[0]
    target = Segment('Complement of the source aptamer-primer tail',
                     revcomp(aptamer_tail.top), inferred=True)
    n70x_site = Segment('N70X terminal binding tract', nx.S7, inferred=True)
    contact = Scene()
    contact.strand('copied aptamer terminus', [target],
                   label='INFERRED — regional complementary aptamer strand')
    contact.anneal('N70X reference', [n70x_site], to='copied aptamer terminus',
                   pair=(n70x_site.name, target.name), label='Nextera N70X shared 3′ tract')
    g.annotate(DetailView(
        'index_pcr', 'INFERRED — potential N70X contact on the copied aptamer end',
        'The assay adds this Nextera tract with its aptamer PCR primer. The expected short '
        'class retains that interval through Nextera treatment and neutralization. N70X can land '
        'if the retained short molecule includes a complementary copy of the tract. The selected '
        'index and native SMART-side primer contact remain open.',
        state=contact))
    transcript_handle = x.state.strands['Transcript-derived DNA'].segs[0]
    transcript_target = Segment('Complement of the transcript class Nextera tract',
                                revcomp(transcript_handle.top), inferred=True)
    transcript_contact = Scene()
    transcript_contact.strand('copied transcript terminus', [transcript_target],
                              label='INFERRED — regional complementary transcript strand')
    transcript_contact.anneal('N70X reference', [n70x_site], to='copied transcript terminus',
                              pair=(n70x_site.name, transcript_target.name))
    g.annotate(DetailView(
        'index_pcr', 'INFERRED — potential N70X contact on the transcript class',
        'The source assigns the matching tract to Nextera treatment on transcript fragments. '
        'The view requires a complementary strand at that end. Its actual occupancy and '
        'the complete index order remain open.',
        state=transcript_contact))
    x = clean('library_cleanup', indexed, 'Recover indexed libraries with the cited AMPure XP cleanup',
              kind=K.LIBRARY)
    run_source = 'Published PMC5811598, Single-cell experiments and Sequencing and data analysis'
    device = g.input('miseq', 'Illumina MiSeq with MiSeq Reagent Kit v3',
                     K.CONDITION, source=run_source)
    submitted = g.product('submitted_library', 'Recovered joint library at paired-end acquisition',
                          K.LIBRARY, state=x.state)
    g.react('submit_library', 'Submit the recovered aptamer and transcript library to MiSeq',
            S.GENERIC, ((x, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'submit_library', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        limitation='The published paired-end MiSeq workflow sequences aptamers and '
                   'transcripts jointly. Aptamer matching and UMI collapse are computational. '
                   'Instrument cycle counts, exact index and sequencing-primer sites remain open.'))
    return incomplete(g)
@dataclass(frozen=True)
class MixedSugarTSO:
    dna:str=SMART+'GAAT'
    rna:str='GGG'
    def scene(self):
        sc=Scene();sc.strand('tso',[Segment('DNA template-switch part',self.dna),Segment('three terminal riboguanosines',self.rna,note='Source aswrittenrGrGrG;these areRNA sugars,notdeoxyG')],label=self.dna+'rGrGrG (mixedDNA/RNA oligo)')
        sc.physical_tso=self;return sc
def tso_inventory():return MixedSugarTSO().scene()

def render_page():
    graph = protocol_graph()
    return (head(TITLE) + '<main class="wrap"><h1>' + TITLE + '</h1>' + info(LIMIT)
            + '<p><a href="01_apt.html">Research notes</a></p>'
            + workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library'))
            + render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW) + '</main>')
def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Source aptamer is DNA before Maxima copying',g.materials['aptamers'].state.aptamer_population.copied,False)
    c('Fold assertion ends aftercopying',g.materials['copied'].state.aptamer_population.folded,False)
    c('Copied DNA aptamer retained as distinct class',g.materials['copied'].state.aptamer_population.copied,True)
    c('Actual TSO state retains terminal ribonucleotide polymer',g.materials['tso'].state.physical_tso.rna,'GGG')
    c('Joint PCR precedes mixedsample tagmentation',g.steps['nextera'].inputs[0].material,'mixed_amp')
    c('No invented physical aptamer/transcript split','split' in g.steps,False)
    c('Source-limited graph private',g.publishable,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41598-018-21153-y_supp_41598_2018_21153_MOESM1_ESM.pdf.txt'
    if p.exists():
        t=p.read_text();c('Published TD05core andNextera-tailedprimer',TD05_CORE in t and APT_EXTENSION+APT_HANDLE in t,True);c('Mixed-sugarTSOnotation',SMART+'GAATrGrGrG' in t,True)
    else:c.skip('PublishedSI transcription','Externaloriginalabsent')
    bead_input=next(p.material for p in g.steps['copy'].inputs if p.role is R.STRUCTURAL)
    c('Copying consumes retained bead component rather than a second stock addition',(bead_input in g.steps['capture'].outputs,g.steps['capture'].inputs[1].material in g.steps['encapsulate'].outputs),(True,True))
    c('One extension reaction represents both copied substrate classes',g.steps['copy'].kind,S.EXTENSION)
    c.report()
