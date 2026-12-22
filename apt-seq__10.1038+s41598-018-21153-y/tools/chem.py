from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, AnnotationSlot, DetailView, SourceCoverage, SourceItem, SequencingPlan
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from page import head,info
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,changes_molecule=True):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=changes_molecule);return y
    def clean(key,x,label,kind=K.MOLECULAR,*,state=None):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,kind,state=state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def sequencing_primers():
    return (sp.custom('Read 1', 'Read1CustomSeqB', READ1_CUSTOM_SEQB,
                      DROPSEQ_REFERENCE + '; custom Read 1 primer'),
            sp.NEXTERA['I1'], sp.NEXTERA['R2'])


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
    g.cover_source_item(SourceCoverage('native_joint_library_occupancy', 'modelled', 'index_pcr', reason=(
        'Reviewed 2026-12-22: Methods line 99 states joint PCR, the aptamer primers carrying the '
        'Nextera s7 tail and processing “as described” by Drop-seq; the cited Drop-seq v3.1 protocol '
        '(oligo table p. 3, pp. 18–19) prints the bead, New-P5-SMART and Read1CustomSeqB orders and '
        'names Nextera N70X. Both library classes are computed from those orders; N70X uses the '
        'standard Nextera i7 primer layout with an unreported member (standard-chemistry rule).')))
    g.cover_source_item(SourceCoverage('native_miseq_acquisition', 'modelled', 'submitted_library', reason=(
        'Reviewed 2026-12-22: the paper reports only paired-end MiSeq v3 sequencing and makes data '
        'available on request (no deposit). Read 1 (Read1CustomSeqB) and Read 2 (Nextera) follow the '
        'cited Drop-seq protocol and are drawn as inferred. The computed Read 2 mismatch on the '
        'aptamer class and the two possible aptamer acquisition routes are stated on the page; '
        'cycle counts and index acquisition remain open in the plan.')))
    return g

from dataclasses import dataclass
import nextera as nx
import illumina as il
import seqprimers as sp
from pcr import PCRPrimer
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
        sc.strand('aptamer',[Segment('source left flank',APT_HANDLE),Segment('TD05 affinity sequence',TD05_CORE,feature=feature('aptseq.td05','feature_barcode','fixed')),Segment('source right flank',APT_RIGHT),Segment('printed B before A tail','B',placeholder=True,bottom='V',note='Source IUPAC B is C/G/T.'),Segment('source polyA tail','A'*21)],label='DNA TD05 example;source folded population' if self.folded else 'DNA TD05 source strand;fold state no longer asserted')
        sc.note('aptamer','One published panel member;other source aptamers differ. No binding specificity/yield or predicted fold supplied.')
        if self.copied:
            bead = bead_reference_parts()
            dna = complement_segments(sc.strands['aptamer'].segs[:-1])
            sc.anneal('aptamer copy', [*bead, *dna], to='aptamer',
                      pair=('Selected 3′ dT footprint', 'source polyA tail'),
                      label='INFERRED — selected DNA copy with the bead-derived identifiers')
            fragment = Segment('RNA-derived interval', 'X' * 24, placeholder=True)
            sc.strand('transcript RNA', [fragment], label='Separate RNA template class')
            copied, = complement_segments([fragment])
            sc.anneal('transcript cDNA', [*bead[1:4], copied], to='transcript RNA',
                      pair=(copied.name, fragment.name),
                      label='INFERRED — cDNA with bead-derived identifiers')
        sc.aptamer_population=self;return sc


DROPSEQ_REFERENCE = 'Cited Drop-seq laboratory protocol v3.1, 28 December 2015, p. 3'


SPACER = 'GCCTGTCCGCGG'
NEW_P5_SMART = 'AATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC'
READ1_CUSTOM_SEQB = 'GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC'
TSO_DNA = SMART + 'GAAT'
if NEW_P5_SMART != il.P5 + SPACER + SMART + 'AC' or READ1_CUSTOM_SEQB != SPACER + SMART + 'AC':
    raise ValueError('Drop-seq v3.1 oligo table transcription no longer assembles')
I7 = feature('aptseq.i7', 'sample_index', 'unknown',
             note='Nextera N70X member not reported for this study.')


def bead_end_parts():
    """Bead-derived interval copied into every amplicon (SMART handle onward)."""
    return [Segment('SMART handle', SMART + 'AC', inferred=True),
            Segment('Cell barcode', 'J' * 12, placeholder=True,
                    feature=feature('aptseq.cell', 'cell_barcode', 'unknown')),
            Segment('UMI', 'N' * 8, placeholder=True,
                    feature=feature('aptseq.umi', 'umi', 'random')),
            Segment('dT30', 'T' * 30, inferred=True)]


def aptamer_insert_parts():
    """TD05 aptamer read on the bead-derived strand (reverse complement of the source order)."""
    return [Segment('Complement of printed B', 'V', placeholder=True, bottom='B'),
            Segment('TD05 right flank (rc)', revcomp(APT_RIGHT)),
            Segment('TD05 affinity sequence (rc)', revcomp(TD05_CORE),
                    feature=feature('aptseq.td05', 'feature_barcode', 'fixed')),
            Segment('TD05 left flank (rc)', revcomp(APT_HANDLE))]


def transcript_insert():
    return Segment('Transcript cDNA', 'X' * 24, placeholder=True)


def aptamer_amplicon_parts():
    return [*bead_end_parts(), *aptamer_insert_parts(),
            Segment('Aptamer-primer Nextera tail (rc)', revcomp(APT_EXTENSION))]


def transcript_amplicon_parts():
    return [*bead_end_parts(), transcript_insert(), Segment('Template-switch CCC', 'CCC'),
            Segment('TSO complement', revcomp(TSO_DNA))]


def _two_duplexes(first, second, labels):
    scene = Scene()
    for name, parts, label in (('aptamer', first, labels[0]), ('transcript', second, labels[1])):
        scene.strand(name + ' top', parts, label=label)
        scene.anneal(name + ' bottom', complement_segments(parts), to=name + ' top',
                     pair=(parts[0].name + "'", parts[0].name))
    return scene


def mixed_amp_reference(precursor=None):
    """Both amplicon classes after joint PCR, drawn with the bead-derived strand on top."""
    return _two_duplexes(aptamer_amplicon_parts(), transcript_amplicon_parts(),
                         ('INFERRED — TD05 aptamer amplicon (aptamer-primer tail at right)',
                          'INFERRED — transcript amplicon (SMART at both ends)'))


def tagmented_reference(precursor=None):
    """Short aptamer amplicon left intact; transcript class tagmented next to its bead end."""
    scene = Scene()
    parts = aptamer_amplicon_parts()
    scene.strand('aptamer top', parts, label='INFERRED — aptamer amplicon, expected to escape tagmentation')
    scene.anneal('aptamer bottom', complement_segments(parts), to='aptamer top',
                 pair=(parts[0].name + "'", parts[0].name))
    top = [*bead_end_parts(), transcript_insert()]
    gap = Segment('Tn5 9-base duplicated target', 'x' * nx.TAGMENTATION_GAP, placeholder=True)
    bottom = [Segment('Transferred s7 arm', nx.S7, inferred=True),
              Segment('Transferred mosaic end', nx.ME, inferred=True), gap,
              *complement_segments(top)]
    scene.strand('transcript top', top, label='INFERRED — bead-end transcript fragment, recessed 3′ end')
    scene.anneal('transcript bottom', bottom, to='transcript top',
                 pair=('Transcript cDNA\'', 'Transcript cDNA'),
                 unpaired=('Transferred s7 arm', 'Transferred mosaic end', gap.name))
    scene.anneal('non-transferred ME', [Segment('Non-transferred mosaic end', nx.ME_RC, inferred=True)],
                 to='transcript bottom', pair=('Non-transferred mosaic end', 'Transferred mosaic end'))
    scene.note('transcript top', 'Only fragments with an s7 adapter at the cut amplify with N70X.')
    return scene


def library_parts(kind):
    p5 = Segment('P5', il.P5, inferred=True)
    spacer = Segment('New-P5-SMART spacer', SPACER, inferred=True)
    i7 = Segment('i7 index', 'N' * 8, placeholder=True, feature=I7)
    p7 = Segment('P7 (rc)', il.P7_RC, inferred=True)
    if kind == 'aptamer':
        middle = [*bead_end_parts(), *aptamer_insert_parts(),
                  Segment('Aptamer-primer Nextera tail (rc)', revcomp(APT_EXTENSION))]
    else:
        middle = [*bead_end_parts(), transcript_insert(),
                  Segment('Tn5 9-base duplicated target', 'X' * nx.TAGMENTATION_GAP, placeholder=True),
                  Segment('Mosaic end (rc)', nx.ME_RC, inferred=True),
                  Segment('s7 (rc)', nx.S7_RC, inferred=True)]
    return [p5, spacer, *middle, i7, p7]


def library_construct(kind):
    return Construct(library_parts(kind), name=f'Apt-seq {kind} library')


def indexed_reference(precursor=None):
    return _two_duplexes(library_parts('aptamer'), library_parts('transcript'),
                         ('INFERRED — TD05 aptamer library', 'INFERRED — transcript library'))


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
    product=g.product('mixed_amp','Co-amplified transcript andaptamerDNA population;stillone physical mixture',K.MOLECULAR, state=mixed_amp_reference(copied.state), inferred=True)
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
    p5 = g.input('index_p5', 'New-P5-SMART PCR hybrid oligo (Drop-seq v3.1)', K.OLIGO,
                 state=Construct([Segment('New-P5-SMART', NEW_P5_SMART, inferred=True)]),
                 inferred=True, source=DROPSEQ_REFERENCE + '; oligo table (printed T*A*C phosphorothioates)')
    n70x = g.input('index_n70x', 'Nextera N70X index oligo; member not reported', K.OLIGO,
                   state=Construct([Segment('P7', il.P7, inferred=True),
                                    Segment('i7 index', 'N' * 8, placeholder=True, feature=I7),
                                    Segment('s7', nx.S7, inferred=True)]),
                   inferred=True, source=DROPSEQ_REFERENCE + ', pp. 18–19; Nextera N70X (standard Illumina Nextera i7 index primer layout)')
    index_mix = g.input('index_mix', 'Nextera PCR mix (Drop-seq v3.1)', K.CATALYST)
    indexed = g.product('indexed_mixture', 'Indexed aptamer and transcript libraries in one preparation',
                        K.MOLECULAR, state=indexed_reference(), inferred=True,
                        chemical_state=library_construct('aptamer'))
    g.react('index_pcr', 'INFERRED — New-P5-SMART and N70X add P5, P7 and the i7 index to both classes',
            S.PCR, ((x,R.TEMPLATE), (p5,R.STRUCTURAL), (n70x,R.STRUCTURAL),
                    (index_mix,R.CATALYST)), (indexed,),
            geometry=PCRGeometry.exact(
                Construct(aptamer_amplicon_parts(), name='TD05 aptamer amplicon'),
                PCRPrimer('New-P5-SMART', NEW_P5_SMART, len(SMART) + 2, inferred=True),
                PCRPrimer('Nextera N70X', il.P7 + 'N' * 8 + nx.S7, len(nx.S7), inferred=True),
                statement='New-P5-SMART ends in the bead SMART handle and AC. N70X ends in s7, which '
                          'the aptamer primer installed on the aptamer class. On the transcript class '
                          'the initial gap fill copies the transferred s7 adapter, giving the same N70X site.'))
    x = clean('library_cleanup', indexed, 'Recover indexed libraries with the cited AMPure XP cleanup',
              kind=K.LIBRARY, state=indexed.state)
    run_source = 'Published PMC5811598, Single-cell experiments and Sequencing and data analysis'
    device = g.input('miseq', 'Illumina MiSeq with MiSeq Reagent Kit v3, paired-end',
                     K.CONDITION, source=run_source)
    submitted = g.product('submitted_library', 'Recovered joint library at paired-end acquisition',
                          K.LIBRARY, state=x.state, chemical_state=library_construct('transcript'))
    g.react('submit_library', 'Submit the recovered aptamer and transcript library to MiSeq',
            S.GENERIC, ((x, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'submit_library', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        library=library_construct('transcript'), primers=sequencing_primers(),
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_uses={'Read 1': 'extract', 'Read 2': 'include'},
        limitation='The paper reports paired-end MiSeq v3 reads without cycle counts. Read roles '
                   'follow the cited Drop-seq protocol. The Nextera Read 2 primer has no mosaic-end '
                   'match on the aptamer class (computed), so aptamer identity must come from a '
                   'Read 1 that runs past the dT30 tract or from an unreported custom primer. '
                   'Whether an index read was acquired is not reported.'))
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
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph()
    primers = sequencing_primers()
    aptamer_primers = (primers[0], primers[1], sp.mismatching(
        primers[2], 'The aptamer class carries s7 followed by the TD05 flank, not the mosaic end '
                    'that the 3′ end of the Nextera Read 2 primer needs.'))
    aptamer_view = sp.diagram(library_construct('aptamer'), aptamer_primers,
                              caption='INFERRED — TD05 aptamer library: Read1CustomSeqB reads the cell '
                                      'barcode and UMI, then the dT30 tract and the aptamer',
                              short_labels=True)
    readout = SequencingReadout(
        'submitted_library',
        caption='INFERRED — transcript library with the Drop-seq read primers',
        note='Both classes share the bead-derived cell barcode and UMI, which link aptamer counts '
             'to the transcriptome of the same cell. In the transcript library Read 1 gives the '
             'barcode and UMI and Read 2 the cDNA. In the aptamer library the aptamer starts after the first 51 '
             'bases of Read 1: the barcode, UMI, dT30 and the printed B position. The '
             'Nextera Read 2 primer has no mosaic-end match there. The study matched three '
             'overlapping 20-mers per aptamer anywhere in a read and collapsed hits by UMI. '
             'Run cycles are not reported and the data are available only on request.',
        after_html='<h3>Aptamer library</h3>' + aptamer_view).render(graph)
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>Apt-seq</h1>',
        '<p>Polyadenylated DNA aptamers bound to cell-surface targets are captured on Drop-seq '
        'beads next to the cell’s mRNA. The aptamer sequence itself identifies the binder, and the '
        'bead barcode assigns it to a cell.</p>',
        '<p><a href="https://doi.org/10.1038/s41598-018-21153-y">Delley et al. (2018)</a> · '
        '<a href="01_apt.html">Research note</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From stained cells to the joint aptamer and transcript library</h2>',
        '<p>The aptamer PCR primer carries the Nextera s7 tail, so the short aptamer amplicon '
        'already has the end that tagmentation gives the transcript fragments. One indexing PCR '
        'then finishes both classes.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(('submitted_library', 'capture_product'),)),
        readout,
        '<details><summary>Potential N70X contacts on the two classes</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details></main>',
    ))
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
    c('Reviewed joint route publishable',g.publication_problems(),[])
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41598-018-21153-y_supp_41598_2018_21153_MOESM1_ESM.pdf.txt'
    if p.exists():
        t=p.read_text();c('Published TD05core andNextera-tailedprimer',TD05_CORE in t and APT_EXTENSION+APT_HANDLE in t,True);c('Mixed-sugarTSOnotation',SMART+'GAATrGrGrG' in t,True)
    else:c.skip('PublishedSI transcription','Externaloriginalabsent')
    bead_input=next(p.material for p in g.steps['copy'].inputs if p.role is R.STRUCTURAL)
    c('Copying consumes retained bead component rather than a second stock addition',(bead_input in g.steps['capture'].outputs,g.steps['capture'].inputs[1].material in g.steps['encapsulate'].outputs),(True,True))
    c('One extension reaction represents both copied substrate classes',g.steps['copy'].kind,S.EXTENSION)
    c('Both retained library classes carry the bead barcode, UMI and i7; only the aptamer adds TD05',
      tuple(tuple(part.feature.id for part in g.materials['submitted_library'].state.strands[name].segs
                  if part.feature) for name in ('aptamer top', 'transcript top')),
      (('aptseq.cell', 'aptseq.umi', 'aptseq.td05', 'aptseq.i7'), ('aptseq.cell', 'aptseq.umi', 'aptseq.i7')))
    lib = library_construct('aptamer')
    c('Nextera Read 2 cannot prime on the aptamer class (no mosaic end after s7)',
      sp.locate(lib, sequencing_primers()[2]) is None, True)
    c('Read1CustomSeqB reaches the aptamer only after barcode, UMI, dT30 and B',
      sum(len(seg.top) for seg in lib.segments[3:7]), 51)
    c('finished page carries completion marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
