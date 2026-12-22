"""Protocol-owned 3′READS model; the published Methods comparison is still held."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (
    Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature,
    panel, workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_model import role
from protocol_graph import (
    AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
    StepKind as S, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
    DepositedReadLayout, SequencingPlan, Terminal, Disposition,
)
FORWARD_DEPOSIT = DepositedReadLayout(
    'SRR618488', (('Read 1', 80),),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR618488&rettype=full&retmode=xml',
)
from protocol_views import render_annotations
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
import seqprimers as sp

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.REVERSE_TRANSCRIPTION} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.REVERSE_TRANSCRIPTION:
        primer=g.input(key+'_primer','SourceRTprimer;exacthistoricalgeometryunassembled',K.OLIGO,state=scene(key+'_primer','[source RT primer]'));inputs.append((primer,R.STRUCTURAL))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
from illumina import TRUSEQ_SMALL_RNA_RA3,TRUSEQ_SMALL_RNA_RA5,P5,P7
from chemdraw import Construct
SOURCE='PublishedMOESM157SupplementaryTable1(originalPDFp10rendered),associatedAMPMC3560312 overview73–79/Methods129–141. Finalmainapplicabilityunreviewed;publishedSIoligoinventorydistinctfromunassembledwholelibrary.'
SOURCE_OLIGO_EXCEPTIONS={'capture_oligo':'Generic guard does not expand source CU5T45 plus prose into actual DNA T45/RNA U5. Coordinator independently read associated original PMC3560312 Results73 and Methods131 on2026-10-29:45thymidines at5primeportion,5uridines at3primeportion,5primebiotin. One capture-oligo macro exemption only; all actual sugars/width/orientation retained. Whole descriptor Source/have check present. Not an absence audit.'}
UMI=feature('reads3.random4','umi','random',note='PublishedTable1footnote:4randomnucleotidesfacilitateclustersanddistinguishRNAfragments/removePCRredundancy.')
INDEX=feature('reads3.i7','sample_index','fixed',note='PublishedbracketCGTGATmultiplexingindexexample;notstudysampleassignment.')
@dataclass(frozen=True)
class CaptureOligo:
    def scene(self):
        sc=Scene();sc.strand('capture',[Segment('DNA45','T'*45),Segment('RNA5','U'*5)],mod5='biotin');return sc
    @property
    def ordered_sugars(self):return (('DNA','T'*45),('RNA','U'*5))
    def selected_rna_release(self,body,tail,remain):
        if not body or set(body)-set('ACGU') or type(tail)is not int or type(remain)is not int or not 0<=remain<=tail:raise ValueError('Explicitselectedtailcleavageboundaryrequired,notperfectRNaseHprediction')
        return (body+'A'*remain,'A'*(tail-remain))

def selected_tail_capture(oligo):
    (dna_kind, dna_tail), (rna_kind, rna_tail) = oligo.ordered_sugars
    captured = Scene()
    captured.strand('RNA', [
        role('RNA body'),
        Segment('Proximal poly(A) region', 'A' * len(rna_tail), inferred=True),
        Segment('Distal poly(A) region', 'A' * len(dna_tail), inferred=True),
    ], label='INFERRED — selected fully paired poly(A) interval')
    captured.anneal('capture oligo', [
        Segment(dna_kind + ' capture region', dna_tail),
        Segment(rna_kind + ' capture region', rna_tail),
    ], to='RNA', pair=(rna_kind + ' capture region', 'Proximal poly(A) region'),
                    mod5='bead-bound biotin')
    captured.note('RNA', 'The proximal RNA–RNA contact can protect terminal adenosines. '
                       'The drawing leaves fragment and cleavage distributions open.')
    return captured


PAGE_FILE = '3-reads.html'
TITLE = '3′READS — poly(A) selection and sequencing'


def render_page():
    graph = protocol_graph()
    reverse_graph = graph_for_direction('reverse')
    forward_plan = graph.sequencing['sequencing_input']
    reverse_plan = reverse_graph.sequencing['sequencing_input']
    starting_rna = graph.materials['washed_capture'].state
    workflow = Workflow(MolecularState('RNA retained on the CU₅T₄₅ capture oligo',
                                       tuple(starting_rna.rows())), track_graph=False)
    for material, title in (
        ('released', 'RNase H releases the captured RNA fragments'),
        ('three_ligated', 'The recovered RNA gains a 3′ adapter'),
        ('five_ligated', 'The phosphorylated RNA gains a 5′ adapter'),
        ('rt_product', 'INFERRED — the RT primer on the 3′ adapter copies the RNA into cDNA'),
        ('library', 'INFERRED — the two printed PCR primers add P5, P7 and the index'),
    ):
        workflow.react(title, graph.materials[material].state.rows())
    return '\n'.join((
        head(TITLE),
        f'<main class="wrap"{"" if graph.publication_problems() else " data-protocol-complete=\"true\""}>'
        f'<h1>{TITLE}</h1>',
        '<p><a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('Forward route: CU₅T₄₅ capture of the mouse cell-line mix, GEO GSM1039195. '
             'RT and PCR primers are assigned to routes by complementarity to the printed adapters.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the captured RNA to the forward-route library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full forward-route capture and library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'sequencing_input')),
        '</details>',
        '<details><summary>Forward-route RT and PCR primer contacts</summary>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(graph.materials['sequencing_input'].state.rows(),
              caption='INFERRED — forward-route library built by the two printed PCR primers'),
        sp.read_spec_table((sp.read_spec(
            'Read 1', f"{forward_plan.read_lengths['Read 1']} reported",
            'Transcript-derived sequence toward the RNA 3′ end and informative terminal As.',
            'include'),), 'Mouse CU₅T₄₅ cell-line mix, Genome Analyzer IIx, GSM1039195. '
                            'The matched archive stores fixed 80-base reads. The loaded '
                            'sequencing primer is not reported; no index read is reported.'),
        info(forward_plan.read_uses['Read 1']),
        '</section>',
        '<details><summary>Separate reverse-route reads and preparation</summary>',
        sp.read_spec_table((sp.read_spec(
            'Read 1', reverse_plan.read_lengths['Read 1'],
            'Four random identifier bases, variable poly(T), then transcript-derived sequence',
            'extract_then_include'),), 'The associated Methods describe sequencing from the RNA 3′ end.'),
        info(reverse_plan.read_uses['Read 1']),
        workflow_panel(workflow_from_protocol_graph(reverse_graph, 'sequencing_input')),
        render_annotations(reverse_graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))

@dataclass(frozen=True)
class BlockedAdapter:
    direction:str='reverse'
    identifier:str='NNNN'
    def __post_init__(self):
        if self.direction not in {'forward','reverse'} or len(self.identifier)!=4 or set(self.identifier)-set('ACGTN'):raise ValueError('Actualsourceorientationand4ntidentifierrequired')
    def construct(self):
        return Construct(([Segment('identifier',self.identifier,placeholder='N' in self.identifier,feature=UMI),Segment('body',revcomp(TRUSEQ_SMALL_RNA_RA5))] if self.direction=='reverse' else [Segment('body',TRUSEQ_SMALL_RNA_RA3)]))
    def scene(self):
        sc=Scene();sc.strand('adapter',self.construct().segments+[Segment('terminal_ddC','C')],mod5='rApp',mod3='2prime3primedideoxy (blocked)');return sc
    @property
    def terminal_block(self):return ('2prime3primedideoxycytidine','C')
    def complementary_reference(self):
        # Abstract DNA-complement reference only, not the operational RT product: primer landing remains unassembled.
        return Construct([Segment('ddC_complement','G')]+[Segment('complement_'+s.name,revcomp(s.top),placeholder=s.placeholder,feature=s.feature) for s in reversed(self.construct().segments)])

# Published Supplementary Table 1 as printed (row label -> sequence).
PRINTED_FIVE_ADAPTER = {'forward': revcomp(TRUSEQ_SMALL_RNA_RA3).replace('T', 'U'),
                        'reverse': TRUSEQ_SMALL_RNA_RA5.replace('T', 'U')}
PRINTED_RT_PRIMER = {'forward': 'CTAGCAGCCTGACATCTTGAGACTTG',
                     'reverse': 'GCCTTGGCACCCGAGAATTCCA'}


def rna_adapter(direction):
    """5′ RNA adapter assigned to a route by the printed PCR primers.

    Table 1 prints the two 5′ adapters under the opposite route labels: with the
    printed assignment neither route carries a site for both printed PCR
    primers. The model uses the swapped assignment (see SourceDiscrepancy).
    """
    return PRINTED_FIVE_ADAPTER['reverse' if direction == 'forward' else 'forward']


def rt_primer(direction):
    """RT primer assigned to a route by complementarity to its printed 3′ adapter.

    The oligo printed for the reverse route pairs with the forward 3′ adapter. The
    oligo printed for the forward route is the reverse-route primer written 3′→5′;
    read 5′→3′ it pairs with the whole reverse 3′ adapter body.
    """
    if direction == 'forward':
        return PRINTED_RT_PRIMER['reverse']
    return PRINTED_RT_PRIMER['forward'][::-1]


def reverse_pcr_primer():return Construct([Segment('P7',P7),Segment('i7','CGTGAT',feature=INDEX),Segment('fixed','GTGACTGGAGTT'+revcomp(TRUSEQ_SMALL_RNA_RA3))])


def printed_assignment_contacts():
    """Which printed 5′ adapter each printed PCR primer can contact, per route label."""
    landing = TRUSEQ_SMALL_RNA_RA5[:-5]
    p7_tail = revcomp(TRUSEQ_SMALL_RNA_RA3)
    out = {}
    for label, rna in PRINTED_FIVE_ADAPTER.items():
        dna = rna.replace('U', 'T')
        out[label] = (dna.startswith(landing), dna == p7_tail)
    return out


def phosphorylated_fragment(parts):
    ready = Scene()
    ready.strand('RNA fragment', parts, label='Selected ligation-competent RNA',
                 mod5='phosphate', mod3='OH')
    ready.ligation_end('RNA fragment', parts[-1].name, kind='single-strand',
                       polarity='3-prime', owner='substrate')
    return ready


def three_prime_join(substrate, adapter):
    parts = adapter.construct().segments + [Segment('terminal_ddC', 'C')]
    ready = adapter.scene()
    rna = substrate.strands['RNA fragment'].segs
    ready.ligation_end('adapter', parts[0].name, kind='single-strand',
                       polarity='5-prime', text='Activated adapter 5′ end')
    joined = Scene()
    joined.strand('selected ligation product', [*rna, *parts],
                  mod5='phosphate', mod3='2′,3′-dideoxy (blocked)')
    joined.junction('selected ligation product', rna[-1].name, parts[0].name)
    return AdapterLigationGeometry.known(
        'single-strand', substrate, ready,
        statement='Local inferred 3′ hydroxyl on a compatible RNA fragment joins the '
                  'printed 5′ preadenylated adapter. The terminal ddC remains at the distal end.',
    ), joined


def five_prime_join(three_joined, adapter):
    parts = three_joined.strands['selected ligation product'].segs
    ready = Scene()
    ready.strand('3′-adapted RNA', parts, mod5='phosphate', mod3='2′,3′-dideoxy (blocked)')
    ready.strand('adapter', [adapter], mod3='OH')
    ready.ligation_end('3′-adapted RNA', parts[0].name, kind='single-strand',
                       polarity='5-prime', owner='substrate')
    ready.ligation_end('adapter', adapter.name, kind='single-strand', polarity='3-prime')
    joined = Scene()
    joined.strand('selected ligation product', [adapter, *parts], mod3='2′,3′-dideoxy (blocked)')
    joined.junction('selected ligation product', adapter.name, parts[0].name)
    joined.junction('selected ligation product', parts[1].name, parts[2].name)
    return AdapterLigationGeometry.known(
        'single-strand', ready,
        statement='Local inferred adapter 3′ hydroxyl joins the source-phosphorylated RNA 5′ end. '
                  'This representative molecule retains the pre-existing 3′ adapter junction.',
    ), joined


def graph_for_direction(direction='reverse'):
    if direction not in {'forward','reverse'}:raise ValueError('ActualpublishedTable1orientationrequired')
    g=ProtocolGraph('3′READS — '+direction+'source-tablebranch',authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','SourceextractedtotalRNA;study-specificsamplecontextunassigned',K.MOLECULAR,primary=True)
    kit_beads = g.input('poly_a_reagent', 'Poly(A)Purist MAG oligo(dT)10–25 beads',
                        K.SELECTION)
    kit_bound = g.product('poly_a_bound', 'Bead-associated poly(A)-enriched RNA', K.MOLECULAR)
    kit_unbound = g.product('poly_a_unbound', 'Unbound supernatant held pending recovery check',
                            K.MOLECULAR, inferred=True)
    g.react('poly_a', 'Select poly(A) RNA on the kit oligo(dT) beads', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (kit_beads, R.SELECTION)), (kit_bound, kit_unbound))
    g.mark_terminal(Terminal(kit_unbound.id, Disposition.UNRESOLVED,
                             'The manual holds it until recovery is verified. Study fate is unassigned.'))
    kit_source = 'Ambion Poly(A)Purist MAG AM1922, manual 1922M Rev. B (2008), §§II.E–F; study revision open'
    retained = kit_bound
    for number, solution in enumerate((1, 1, 2, 2), 1):
        wash = g.input(f'poly_a_wash_{number}', f'Reference wash solution {solution}', K.CONDITION,
                       source=kit_source)
        washed = g.product(f'poly_a_washed_{number}', 'Washed bead-associated poly(A) RNA',
                           K.MOLECULAR, inferred=True)
        washes = g.product(f'poly_a_waste_{number}', 'Separated MAG wash fractions', K.WASTE,
                           inferred=True)
        step = f'wash_poly_a_{number}'
        g.react(step, f'INFERRED — wash retained beads with solution {solution}',
                S.CLEANUP, ((retained,R.TEMPLATE),(wash,R.CONDITION)), (washed,washes),
                source=kit_source)
        g.discard(washes, 'Removed in the historical manufacturer reference.')
        g.declare_reviewed_scope((wash.id,step),kit_source)
        retained = washed
    recovery = g.input('poly_a_recovery_condition', 'Reference warm THE RNA Storage Solution',
                       K.CONDITION, source=kit_source)
    eluates = []
    for number in (1, 2):
        eluate = g.product(f'poly_a_eluate_{number}', f'Warm RNA eluate {number}',
                           K.MOLECULAR, inferred=True)
        residual = g.product(f'poly_a_residual_{number}', f'Beads after elution {number}',
                             K.MOLECULAR, inferred=True)
        step = f'poly_a_recovery_{number}'
        g.react(step, f'INFERRED — recover warm eluate {number}', S.CLEANUP,
                ((retained,R.TEMPLATE),(recovery,R.CONDITION)), (eluate,residual),
                source=kit_source)
        g.declare_reviewed_scope((step,), kit_source)
        eluates.append(eluate)
        retained = residual
    g.mark_terminal(Terminal(retained.id,Disposition.UNRESOLVED,
                             'Exact study workup and remainder fates remain open.'))
    x = g.product('poly_a_eluate', 'Combined poly(A) RNA eluates for fragmentation', K.MOLECULAR)
    g.react('poly_a_recovery', 'INFERRED — combine the two reference warm eluates', S.POOL,
            tuple((eluate,R.TEMPLATE) for eluate in eluates), (x,),source=kit_source)
    precipitant = g.input('poly_a_precipitant', 'Reference ammonium acetate, glycogen and ethanol',
                           K.CONDITION, source=kit_source)
    precipitated = g.product('poly_a_precipitated', 'Recovered RNA pellet', K.MOLECULAR, inferred=True)
    supernatant = g.product('poly_a_precipitate_supernatant', 'Separated precipitation supernatant',
                            K.WASTE, inferred=True)
    g.react('precipitate_poly_a', 'INFERRED — precipitate and recover the eluted RNA',
            S.CLEANUP, ((x, R.TEMPLATE), (precipitant, R.CONDITION)),
            (precipitated, supernatant), source=kit_source)
    g.discard(supernatant, 'Removed during reference precipitation and pellet recovery.')
    storage = g.input('poly_a_storage_solution', 'Reference THE RNA Storage Solution',
                      K.CONDITION, source=kit_source)
    x = g.product('poly_a_resuspended', 'Resuspended poly(A) RNA for fragmentation',
                  K.MOLECULAR, inferred=True)
    g.react('resuspend_poly_a', 'INFERRED — resuspend the enriched RNA before fragmentation',
            S.GENERIC, ((precipitated, R.TEMPLATE), (storage, R.CONDITION)), (x,),
            changes_molecule=False, source=kit_source)
    g.declare_reviewed_scope((precipitant.id, 'precipitate_poly_a', storage.id, 'resuspend_poly_a'),
                             kit_source)
    x=op(g,'fragment',x,'SourceAmbionRNAfragmentation70C5min',S.FRAGMENTATION,reagent='SourceRNAfragmentationbuffer',product='AllRNAfragments/shorttails/remnantsuntilsourcecaptureselection')
    oligo=CaptureOligo();a=g.input('capture_oligo','Source5biotin-DNA45T/RNA5Uchimera',K.OLIGO,state=oligo.scene(),chemical_state=oligo);beads=g.input('beads','SourceMyOnestreptavidinC1beads',K.SELECTION);coated=g.product('coated_beads','Sourcebiotin-oligoassociatedbeads;freeoligocarryoverunquantified',K.SELECTION)
    g.react('coat_beads','Sourcecaptureoligoboundthrough5biotin',S.BINDING,((a,R.TEMPLATE),(beads,R.SELECTION)),(coated,))
    capture_source = 'Published 3′READS Methods, Library preparation (PMC3560312 XML text line 131)'
    binding_buffer = g.input('capture_binding_buffer',
        '10 mM Tris-HCl pH 7.5, 150 mM NaCl and 1 mM EDTA', K.CONDITION, source=capture_source)
    bound = g.product('bound', 'Poly(A)-tail complexes with CU5T45-coated beads',
                      K.MOLECULAR, state=selected_tail_capture(oligo))
    unbound = g.product('capture_unbound', 'Physically separated unbound fraction', K.WASTE)
    g.react('capture', 'INFERRED — selected poly(A) contact during the 1-hour room-temperature capture',
            S.AFFINITY_CAPTURE, ((x,R.TEMPLATE),(coated,R.SELECTION),(binding_buffer,R.CONDITION)),
            (bound,unbound), source=capture_source)
    g.discard(unbound, 'The bead-associated fraction is selected with possible carryover.')
    wash = g.input('capture_wash_buffer',
        '10 mM Tris-HCl pH 7.5, 1 mM NaCl, 1 mM EDTA and 10% formamide',
        K.CONDITION, source=capture_source)
    g.declare_reviewed_scope((binding_buffer.id,), capture_source)
    washed = g.product('washed_capture', 'Washed bead-bound RNA and capture oligo complexes',
                       K.MOLECULAR, state=bound.state)
    wash_waste = g.product('capture_wash_waste', 'Separated low-salt wash fraction', K.WASTE)
    g.react('capture_wash', 'Wash bound RNA before RNase H release', S.CLEANUP,
            ((bound, R.TEMPLATE), (wash, R.CONDITION)), (washed, wash_waste), source=capture_source)
    g.discard(wash_waste, 'The low-salt wash is physically separated from the beads.')
    x=op(g,'rnase_h',washed,'SourceRNaseH37C1htailcleavage/release',S.DIGESTION,reagent='SourceRNaseH5U',catalyst=True,product='ReleasedRNAwithselectedterminalAspluscleavedRNAresidues/beads/chimericcaptureoligos/reagents;exactcleavageboundarynotfixedtofiveAs')
    rna = role('Native terminal RNA fragment')
    tail = Segment('Residual poly(A) example', 'AAA', inferred=True,
                   note='Three illustrative terminal adenosines. The actual residual length varies.')
    release = Scene()
    release.strand('tail-retaining RNA', [rna, tail],
                   label='Representative released class with an informative residual tail')
    release.strand('RNA without an informative tail', [role('other released RNA fragments')],
                   label='Separate released population; fragment end identities and frequencies unassigned')
    released=g.product('released','Collected RNA eluate after RNase H',K.MOLECULAR,state=release);remains=g.product('capture_remains','Remainingbead/captureoligo/tailfragmentcompanions;laterfateunassigned',K.MOLECULAR);g.react('collect','SourceelutedRNAphysicalrecovery',S.CLEANUP,((x,R.TEMPLATE),),(released,remains));g.mark_terminal(Terminal(remains.id,Disposition.UNRESOLVED,'Nofabricatedbead/remnantstorageordiscard.'))
    x=clean(g,'organic',released,'Sourcephenol/chloroformandEtOH',state=released.state)
    x=op(g,'pnk',x,'SourceT4kinase5endphosphorylation',S.END_REPAIR,reagent='SourceT4kinase',catalyst=True,product='5phosphorylatedRNAclassesplusenzymaticremnants;notadjacentRNAseqSAP3enddephosphorylation',
         state=phosphorylated_fragment(x.state.strands['tail-retaining RNA'].segs))
    x=clean(g,'rneasy',x,'SourceRNeasycleanup',state=x.state)
    adapter = BlockedAdapter(direction)
    geometry, joined = three_prime_join(x.state, adapter)
    a = g.input('three_adapter', f'Published Table 1 {direction} 3′ adapter',
                K.ADAPTER, state=adapter.scene(), chemical_state=adapter)
    ligation_source = 'Associated PMC3560312 Methods line 131 and published Supplementary Table 1'
    cat = g.input('rnl2', 'Bioo Scientific truncated T4 RNA ligase II', K.CATALYST,
                  source=ligation_source)
    y = g.product('three_ligated', '3′-adapter reaction mixture', K.MOLECULAR,
                  state=joined, inferred=True)
    g.react('three_ligate', 'Ligate preadenylated 3′ adapter', S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (cat, R.CATALYST)), (y,),
            geometry=geometry, source=ligation_source)
    five_adapter = Segment('sourceRNA', rna_adapter(direction))
    geometry, joined = five_prime_join(joined, five_adapter)
    adapter_state = Scene()
    adapter_state.strand('five', [five_adapter])
    a = g.input('five_adapter', f'Published Table 1 {direction} 5′ RNA adapter',
                K.ADAPTER, state=adapter_state)
    cat = g.input('rnl1', 'NEB T4 RNA ligase I', K.CATALYST, source=ligation_source)
    z = g.product('five_ligated', '5′-adapter reaction mixture', K.MOLECULAR,
                  state=joined, inferred=True)
    g.react('five_ligate', 'Ligate 5′ adapter to the 3′-adapted RNA', S.LIGATION,
            ((y, R.TEMPLATE), (a, R.STRUCTURAL), (cat, R.CATALYST)), (z,),
            geometry=geometry, source=ligation_source)
    rt_order = Construct([Segment('RT primer', rt_primer(direction), inferred=direction == 'reverse')],
                         name=f'{direction.capitalize()}-route RT primer')
    p = g.input('rt_primer', f'Table 1 RT primer assigned to the {direction} route', K.OLIGO,
                state=rt_order, source='Published Supplementary Table 1; route assignment computed')
    cat = g.input('ssiii', 'Source SuperScript III', K.CATALYST)
    adapted_rna = z.state.strands['selected ligation product'].segs
    adapter_dna = adapted_rna[0].top.replace('U', 'T')
    rna_as_dna = Construct([
        replace(part, top=part.top.replace('U', 'T')) for part in adapted_rna
    ], name='Two-adapter RNA template, displayed as DNA letters')
    rt_copy = PrimerExtension(
        rna_as_dna, rt_order, len(rt_order) if direction == 'forward' else len(rt_order),
        'The assigned RT primer pairs with the printed 3′ adapter of this route.',
        template_mod3='ddC',
    )
    reference_cdna = rt_copy.product('First-strand cDNA')
    first_strand = Scene()
    first_strand.strand('selected first-strand cDNA',
                        [replace(part, inferred=True) for part in reference_cdna],
                        label='INFERRED — cDNA copied from the RT primer through the 5′ RNA adapter')
    first_strand.strand('carried RNA', adapted_rna,
                        label='Adapted RNA template carried into PCR')
    first_strand.junction('carried RNA', adapted_rna[0].name, adapted_rna[1].name,
                          'Retained RNA 5′ adapter bond')
    first_strand.junction('carried RNA', adapted_rna[2].name, adapted_rna[3].name,
                          'Retained RNA 3′ adapter bond')
    x = g.product('rt_product', 'RT mixture containing cDNA and carried RNA and reagents',
                  K.MOLECULAR, state=first_strand)
    g.react('rt', 'Reverse-transcribe the adapted RNA from its 3′ adapter', S.REVERSE_TRANSCRIPTION,
            ((z, R.TEMPLATE), (p, R.STRUCTURAL), (cat, R.CATALYST)), (x,))
    g.annotate(DetailView(
        'rt', 'INFERRED — RT primer on the route’s 3′ adapter',
        'Table 1 prints this primer under the other route label'
        + (' and in 3′→5′ order' if direction == 'reverse' else '')
        + '. Its complementarity to the printed 3′ adapter assigns it to this route.',
        state=rt_copy))
    p5 = Segment('P5 tail', P5)
    landing = Segment('3′ annealing region', TRUSEQ_SMALL_RNA_RA5[:-5])
    forward_primer = Construct([p5, landing], name='Published forward PCR primer')
    f = g.input('pcr_f', 'Published Table 1 forward PCR primer', K.OLIGO, state=Scene(),
                chemical_state=forward_primer)
    f.state.strand('f', [p5, landing])
    r = g.input('pcr_r', 'Published Table 1 reverse PCR primer with example index',
                K.OLIGO, state=reverse_pcr_primer())
    cat = g.input('phusion', 'Source Phusion', K.CATALYST)
    pcr_source = 'Associated PMC3560312 Methods, 3′READS, line 131'
    cycles = g.input('pcr_cycles', '12 Phusion PCR cycles in the associated Methods',
                     K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope((cycles.id,), pcr_source)
    if direction == 'forward':
        if not adapter_dna.startswith(landing.top):
            raise ValueError('Table 1 forward PCR footprint disagrees with the retained adapter')
        first_primer, first_id, first_nt = forward_primer, f.id, len(landing)
        second_primer, second_nt = r.state, len(TRUSEQ_SMALL_RNA_RA3)
    else:
        if not r.state.top().endswith(adapter_dna):
            raise ValueError('Table 1 reverse PCR footprint disagrees with the retained adapter')
        first_primer, first_id, first_nt = r.state, r.id, len(adapter_dna)
        second_primer, second_nt = forward_primer, len(landing)
    first_pcr_copy = PrimerExtension(
        reference_cdna, first_primer, first_nt,
        'The printed PCR primer pairs to the copied 5′ RNA adapter at the cDNA 3′ end.',
    )
    daughter = first_pcr_copy.product('First PCR daughter')
    reciprocal = PrimerExtension(
        daughter, second_primer, second_nt,
        'The other printed PCR primer pairs to the copied RT-primer end of the daughter.',
    )
    library_strand = reciprocal.product('Indexed 3′READS library strand')
    geometry = StrandPCRGeometry(
        first_strand,
        (PCRStrandContact('selected first-strand cDNA', first_id, first_primer, first_nt),),
        'The printed primer contacts the copied 5′ RNA adapter on the first strand. The '
        'reciprocal printed primer pairs with the copied RT-primer end of that daughter.',
    )
    amplified_duplex = Scene.duplex(
        [Segment('Transcript-derived insert', 'XXXXXXXX', placeholder=True)
         if part.is_role_token() else replace(part, inferred=True) for part in library_strand],
        label='INFERRED — indexed library duplex from the two printed PCR primers',
    )
    amplification_mixture = deepcopy(amplified_duplex)
    amplification_mixture.strand('RNA-derived material',
                                 [role('Possible adapted RNA and thermal fragments')],
                                 label='Separate population; integrity and physical fate unassigned')
    amplification_mixture.strand(
        'possible original cDNA', first_strand.strands['selected first-strand cDNA'].segs,
        label='Possible original cDNA from the RT mixture',
    )
    y = g.product('pcr_product', 'Amplification mixture containing DNA copies and carried material',
                  K.MOLECULAR, state=amplification_mixture)
    g.react('pcr', 'INFERRED — 12-cycle Phusion amplification with the printed primer pair',
            S.PCR, ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (cat, R.CATALYST),
                    (cycles, R.CONDITION)), (y,), geometry=geometry, source=pcr_source)
    g.annotate(DetailView(
        'pcr', 'INFERRED — first printed PCR primer on the copied 5′ adapter',
        first_pcr_copy.statement, state=first_pcr_copy))
    g.annotate(DetailView(
        'pcr', 'INFERRED — reciprocal printed PCR primer on the first daughter',
        reciprocal.statement, state=reciprocal))
    lib = g.product('library', 'Reported 3′READS DNA library',
                    K.LIBRARY, state=amplified_duplex)
    g.react('identity', 'Identify the reported DNA library within the amplification mixture', S.GENERIC,
            ((y, R.TEMPLATE),), (lib,), changes_molecule=False,
            reason='Selected amplified DNA view. The source does not specify a post-PCR '
                   'separation or the fate of carried RNA-derived material.')
    sequencing_source = 'Associated 3′READS manuscript PMC3560312, JATS Methods line 131'
    if direction == 'forward':
        sequencing_source += '; GEO GSM1039195 and ENA SRX205309 / SRR618488'
    machine = g.input('gaiix', 'Illumina Genome Analyzer GAIIx', K.CONDITION,
                      source=sequencing_source)
    loaded = g.product('sequencing_input', '3′READS library submitted for single-end acquisition',
                       K.LIBRARY, state=lib.state)
    g.react('submit_library', 'Submit the direction-specific 3′READS preparation to GAIIx',
            S.GENERIC, ((lib,R.TEMPLATE),(machine,R.CONDITION)), (loaded,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((machine.id, 'submit_library', loaded.id), sequencing_source)
    processing = (
        'Use the last aligned position to identify reads with at least two non-genomic As '
        'on the 3′ side.'
        if direction == 'forward' else
        'The first four random nucleotides and subsequent terminal Ts are removed before alignment. '
        'Use the trimmed tract to identify uniquely aligned reads with at least two '
        'non-genomic Ts.'
    )
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 72},
        read_uses={'Read 1': processing},
        deposited_reads=(FORWARD_DEPOSIT,) if direction == 'forward' else (),
        limitation='Associated Methods report GAIIx single-end 72 bases. Published Table 1 '
                   'oligos are assigned to routes by complementarity (see the Table 1 discrepancy). '
                   'The loaded Read 1 sequencing primer is not reported. PASS classification '
                   'applies to acquired reads.'))
    contacts = printed_assignment_contacts()
    g.annotate(SourceDiscrepancy(
        loaded.id, 'Supplementary Table 1 route labels for the 5′ adapters and RT primers',
        (SourceClaim('Published Supplementary Table 1, 5′ adapters',
                     'Forward: CCUUGGCACCCGAGAAUUCCA; Reverse: GUUCAGAGUUCUACAGUCCGACGAUC.'),
         SourceClaim('Published Supplementary Table 1, RT primers',
                     'Forward: CTAGCAGCCTGACATCTTGAGACTTG; Reverse: GCCTTGGCACCCGAGAATTCCA.'),
         SourceClaim('Published Supplementary Table 1, 3′ adapters and PCR primers',
                     'Forward 3′ adapter TGGAATTCTCGGGTGCCAAGG; reverse 3′ adapter '
                     'NNNNGATCGTCGGACTGTAGAACTCTGAAC; one P5 and one indexed P7 PCR primer for both routes.')),
        'The model gives each route the 5′ adapter printed under the other label, the RT primer '
        'printed as “Reverse” to the forward route, and the “Forward” RT primer read 3′→5′ '
        '(GTTCAGAGTTCTACAGTCCGACGATC) to the reverse route.',
        'With the printed labels the forward route has two copies of the P7-primer site '
        f'(P5 contact {contacts["forward"][0]}) and the reverse route two copies of the P5 '
        f'site (P7 contact {contacts["reverse"][1]}), so neither could be amplified by the printed '
        'primer pair. The printed “Forward” RT primer pairs with no printed adapter as written. '
        'The reassignment gives each route one site for each PCR primer and an RT primer '
        'matching its own 3′ adapter. The forward route then equals the standard TruSeq small RNA layout.',
        'The authors’ intended labels and the RT primer actually used for the reverse route are '
        'inferred, not stated.'))
    if direction == 'forward':
        g.annotate(SourceDiscrepancy(
            loaded.id, 'Reported acquisition and deposited read length differ',
            (SourceClaim('GEO GSM1039195 sample protocol and associated Methods',
                         'The source reports 1 × 72 on Genome Analyzer IIx.'),
             SourceClaim('SRA SRR618488, matched CU₅T₄₅ forward sample',
                         'Single-end Genome Analyzer IIx, with a fixed deposited read length of 80 bases.')),
            'The read table uses the reported acquisition length.',
            'The sample description identifies the original forward route. SRA read '
            'statistics show one 80-base read per spot with zero length standard deviation.',
            'The cause of the length difference and actual cycle schedule remain open.'))
    g.declare_reviewed_scope((
        'total_rna', 'poly_a_reagent', 'poly_a', 'poly_a_recovery_condition',
        'poly_a_recovery', 'fragment_reagent', 'fragment',
        'capture_oligo', 'beads', 'coat_beads', 'capture', 'capture_wash_buffer', 'capture_wash',
        'rnase_h_reagent', 'rnase_h', 'collect', 'organic_condition', 'organic',
        'pnk_reagent', 'pnk', 'rneasy_condition', 'rneasy', 'three_adapter', 'rnl2',
        'three_ligate', 'five_adapter', 'rnl1', 'five_ligate', 'rt_primer', 'ssiii', 'rt',
        'pcr_f', 'pcr_r', 'phusion', 'pcr', 'identity', 'library'), SOURCE)
    g.add_source_item(SourceItem('published_methods', 'Final published Methods comparison',
                                 'https://doi.org/10.1038/nmeth.2288'))
    # Published Nature Methods PDF (user download 2026-12-21), Online Methods "3′READS":
    # same poly(A) selection, fragmentation, CU5T45 capture, RNase H release, PNK, RNeasy,
    # Rnl2tr/Rnl1 ligation, SuperScript III RT, 12-cycle Phusion PCR and GAIIx 72-nt single
    # read as the author manuscript; it cites Supplementary Table 1 (the AAM said Table 2).
    g.cover_source_item(SourceCoverage('published_methods', 'modelled', 'pcr'))
    g.add_source_item(SourceItem('pending_rt', 'Actual branch-specific RT and PCR geometry',
                                 'Published Supplementary Table 1 (re-read 2026-12-20) prints every '
                                 'adapter, RT and PCR oligo. Computing contacts shows the 5′ adapter '
                                 'and RT primer rows carry swapped route labels (and the reverse RT '
                                 'primer printed 3′→5′). With the reassignment each route has an RT '
                                 'primer on its 3′ adapter and one site for each printed PCR primer; '
                                 'declared as a SourceDiscrepancy.'))
    g.cover_source_item(SourceCoverage('pending_rt', 'modelled', 'pcr'))
    g.add_source_item(SourceItem('kit_manual', 'Historical Poly(A)Purist MAG preparation instructions',
                                 'PMC3560312 Methods and AM1922 manufacturer manual §§II.E–F.'))
    g.cover_source_item(SourceCoverage('kit_manual', 'modelled', 'resuspend_poly_a'))
    return g
def protocol_graph():
    return graph_for_direction('forward')
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=CaptureOligo();c('SourcecaptureoligoretainsDNAandRNAsugars',a.ordered_sugars,(('DNA','T'*45),('RNA','U'*5)))
    kept,lost=a.selected_rna_release('ACGU',20,3);c('SelectedRNaseHconservestailresidues',kept+lost,'ACGU'+'A'*20)
    b=BlockedAdapter('reverse','ACGT');c('ActualddCremainsnucleotideplusblock',b.terminal_block,('2prime3primedideoxycytidine','C'))
    c('ComplementaryreferenceincludesddCbasewithoutcopyingblock',b.complementary_reference().top()[0],'G')
    c('Randomidentifieridentitypreservedincomplementaryreference',b.complementary_reference().segments[-1].feature.id,b.construct().segments[0].feature.id)
    g=protocol_graph();c('5adapterligationfollows3adapterligation',g.steps['five_ligate'].inputs[0].material,'three_ligated')
    c('CaptureRNAreleasedbeforephosphorylation',g.steps['pnk'].inputs[0].material,'organic_kept')
    c('AdjacentstandardRNAseqSAPnotimported','sap' not in g.steps,True)
    for direction, primer_id in (('forward', 'pcr_f'), ('reverse', 'pcr_r')):
        branch = graph_for_direction(direction)
        geometry = branch.steps['pcr'].geometry
        c(direction + ' founding PCR contact uses the retained RT state',
          geometry.template is branch.materials['rt_product'].state, True)
        c(direction + ' founding PCR contact uses the printed primer',
          geometry.contacts[0].primer_id, primer_id)
    c('Reviewed published Methods leave the graph publishable', g.publication_problems(), [])
    c('Printed 5′ adapter labels give neither route both PCR contacts',
      printed_assignment_contacts(), {'forward': (False, True), 'reverse': (True, False)})
    for direction in ('forward', 'reverse'):
        library = ''.join(part.top for part in graph_for_direction(direction).materials['library'].state.strands['top'].segs)
        c(direction + ' library carries P5 and P7 ends',
          (P5 in library or revcomp(P5) in library) and (P7 in library or revcomp(P7) in library), True)
    c('Page carries the graph-complete marker', 'data-protocol-complete="true"' in render_page(), True)
    src=Source(sources_root()/'3-reads__10.1038+nmeth.2288'/'nmeth.2288_41592_2013_BFnmeth2288_MOESM157_ESM.pdf.txt','get_sources --slugs3-reads__10.1038+nmeth.2288;originalp10rendered')
    if have(c,src,label='publishedTable1'):
        t=''.join(src.path.read_text().split());c('Wholepublishedreverseadapterwithterminalmods','5’-rApp/NNNN'+revcomp(TRUSEQ_SMALL_RNA_RA5)+'/3ddC' in t,True)
        c('Publishedidentifierfunctionandindexexplicit','eliminateredundantreadscausedbyPCR' in t and 'nucleotidesinbracketaretheindex' in t,True)
    main=Source(sources_root()/'3-reads__10.1038+nmeth.2288'/'nmeth.2288_PMC3560312.xml.txt','get_sources --slugs3-reads__10.1038+nmeth.2288;associatedAMoverview73/Methods131')
    if have(c,main,label='sourcecapturecomposition'):
        text=main.path.read_text();c('Wholecapturedescriptorestablishes45DNA5RNAand5biotin','45 thymidines (Ts) at the 5′ portion and 5 uridines (Us) at the 3′ portion' in text and 'through biotin at its 5′ end' in text,True)
    c.report()
if __name__=='__main__':selftest()
