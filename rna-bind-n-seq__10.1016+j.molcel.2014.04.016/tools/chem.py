from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                            Terminal, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceClaim, SourceCoverage, SourceDiscrepancy,
                            SourceItem, SequencingPlan)
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA5
from page import head,info
import seqprimers as sp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import molecule, role
from protocol_views import SequencingReadout, deposited_read_layouts, render_annotations
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,extra=()):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,tuple(inputs)+tuple(extra),(y,),changes_molecule=kind is not S.GENERIC,reason='Source-positive operational interface; named supplemental chemistry and complete molecular inventory/geometry remain unreviewed.' if kind is S.MAGIC else '');return y
    def clean(key,x,label,*,state=None):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,state=state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def incomplete(g,protein_present):
    g.declare_reviewed_scope(COMMON_SCOPE+(('protein','equilibrate')if protein_present else ()),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT))
    g.annotate(SourceDiscrepancy(
        'rt', 'Printed RT primer versus the printed RNA 3′ flank',
        (SourceClaim('Published Supplemental Methods §1.2, p. 4',
                     'RNA pool 3′ flank UGGAAUUCUCGGGUGUCAAGG; T7 template CCTTGACACCCGAGAATTCCA'),
         SourceClaim('Published Supplemental Methods §1.3, pp. 4–5',
                     'RBNS RT primer GCCTTGGCACCCGAGAATTCCA; RPI arm ending CCTTGGCACCCGAGAATTCCA')),
        'The model keeps both printed sequences. The RT primer pairs with the flank over its '
        '15 3′-terminal bases; the distal base and the extra 5′ G are drawn unpaired.',
        'The printed RT primer and RPI arm read GTGCCAAGG where the RNA flank and T7 template '
        'give GTGTCAAGG; the primer also has one extra 5′ base.',
        'Whether the study oligos match the printed RT primer or the printed flank is not stated. '
        'The library ends are drawn from the RT primer, which the RPI primers then copy.',
        slot=AnnotationSlot.INTRO))
    g.cover_source_item(SourceCoverage(
        'unassembled', 'modelled', 'pcr',
        'Reviewed 2026-12-20. The published article (Molecular Cell 54, 887–900, journal PDF '
        'mmc3, Experimental Procedures, RBNS) delegates the library steps to Supplemental '
        'Experimental Procedures §§1.2–1.3, which give the RNA pool, T7 template, RT primer, '
        'RP1 and RPI1–RPI10. Supplementary Table S1 (mmc2) holds R values; Tables S2 and S3 '
        'are cited for SKA robustness and CLIP comparison and contain no library chemistry. '
        'SuperScript III is standard vendor chemistry (2026-12-20 rule); the stand-alone and '
        'First-Strand guides were read and their RNase H difference is stated. The graph '
        'follows one full-length copy through the sequential RP1 and RPI contacts, marked '
        'inferred; the flank mismatch is declared as a published discrepancy.'))
    return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition

def join(g,key,inputs,label,kind=S.BINDING,state=None):
    y=g.product(key+'_product',label+';unremoved companion species remain',K.MOLECULAR,state=state)
    g.react(key,label,kind,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,),reason='The source reports copying or amplification. The full reagent inventory and molecular geometry remain unassigned.' if kind is S.MAGIC else '');return y

def split(g,key,x,labels):
    out=[g.product(key+'_'+str(i+1),label,K.MOLECULAR,state=x.state) for i,label in enumerate(labels)]
    g.react(key,'Physical source allocation;amounts explicit only where inspected',S.SPLIT,((x,R.TEMPLATE),),tuple(out));return out

def render_page():
    from chemdraw import Workflow

    graph = protocol_graph()
    plan = graph.sequencing[LANE]
    start = graph.materials['rt_allocation_1']
    route = Workflow(MolecularState('Recovered CELF1 selection RNA prepared for reverse transcription',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('rt_product', 'Copy the recovered RNA with the published RT primer',
         'The inferred full-length copy retains the randomized interval. The published '
         'flank and primer agree at the primer’s 3′ end. Distal pairing remains open.'),
        (ENDPOINT, 'Recover the indexed PCR product',
         'The conditional duplex retains the 40-base analyte between primer-derived ends. '
         'A six-base RPI index identifies the preparation.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(omit=('extent unassigned',) if key == 'rt_product' else ()),
                    name=title, note=caption)
    readout = SequencingReadout(
        LANE, caption='INFERRED — representative CELF1 library with standard small RNA Read 1 and index primers',
        after_html=(
            '<p>Reads from the CELF1 sample report the composition of recovered RNA. The input '
            'library measures starting composition, and the zero-protein control estimates '
            'background from the recovery. The six-base RPI index identifies each library in the '
            'shared lane; which RPI each library used is not reported.</p>'
            + '<details><summary>Matched stored read layouts</summary>' + deposited_read_layouts(plan)
            + '</details>'))
    return '\n'.join((
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p><a href="01_chem.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the recovered RNA to the indexed cDNA</h2>',
        workflow_panel(route),
        '<details><summary>Full CELF1 selection and shared sequencing pool</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, LANE)), '</details>',
        '<details><summary>Separate input-RNA comparator library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'input_library',
                                                    stop_steps={'ivt_gel'})), '</details>',
        '<details><summary>Zero-protein affinity control</summary>',
        workflow_panel(workflow_from_protocol_graph(protein_graph(False), ENDPOINT)), '</details>',
        '<details><summary>RT and PCR contacts and reagent scope</summary>', info(LIMIT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        readout.render(graph),
        '</main>',
    ))

TITLE='RNA Bind-n-Seq — CELF1 selection and library preparation'
SOURCE=('Associated author manuscript PMC4142047, Experimental Procedures and design overview; '
        'published Supplemental Methods §§1.2–1.3, pp. 3–5.')
LIMIT=('Private CELF1 and zero-protein branch diagrams. The inferred RT view covers the contiguous '
       'contact at the primer 3′ end. Actual distal pairing, complete copy and PCR product geometry, '
       'the selected SuperScript III formulation and acquisition remain open. The standalone '
       'enzyme manual treats RNase H as conditional, while the First-Strand System guide '
       'includes RNA removal. The article does not identify which instructions apply.')
ENDPOINT='gel_cleanup_kept'
LANE='hiseq_lane_loading'
READOUT=('The input-RNA library and the protein concentration series, including zero protein, were '
         'sequenced together in an Illumina HiSeq 2000 lane. Per-library index assignments, '
         'read cycles and the loaded primers are not reported; the standard small RNA Read 1 and '
         'index primers are inferred from RP1 and the RPI orders. The 40-base randomized RNA '
         'interval is the target of sequencing. A selected CELF1 run and its input '
         'comparator each store one forward application read of 40 bases.')
ARCHIVES = tuple(
    DepositedReadLayout(run, (('Read 1', 40),),
                        'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'
                        f'db=sra&id={experiment}&rettype=full&retmode=xml')
    for experiment, run in (('SRX516691', 'SRR1231971'), ('SRX516695', 'SRR1231975'))
)
RNA_5P_FLANK = 'GAGUUCUACAGUCCGACGAUC'
RNA_3P_FLANK = 'UGGAAUUCUCGGGUGUCAAGG'
RT_PRIMER = 'GCCTTGGCACCCGAGAATTCCA'
RP1 = P5 + TRUSEQ_SMALL_RNA_RA5
RPI_ARM = 'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
READ1 = sp.custom('Read 1', 'Inferred TruSeq Small RNA Read 1 footprint (RA5)', TRUSEQ_SMALL_RNA_RA5,
                  'Published Supplemental Methods §1.3, RP1 order',
                  'RP1 carries the RA5 sequence next to the insert. The loaded primer is not reported.')
INDEX_READ = sp.custom('Index 1 (i7)', 'Inferred TruSeq Small RNA index read footprint',
                       revcomp(RPI_ARM),
                       'Published Supplemental Methods §1.3, RPI1–RPI10 orders',
                       'The libraries were pooled in one lane, so an index read is implied; '
                       'its acquisition is not reported.')
RPI_INDEXES = ('CGTGAT', 'ACATCG', 'GCCTAA', 'TGGTCA', 'CACTGT',
               'ATTGGC', 'GATCTG', 'TCAAGT', 'CTGATC', 'AAGCTA')


def sequenced_library(state):
    """The P7-to-P5 strand of the representative indexed duplex."""
    names = {'Selected index': 'RPI sample index', 'published RPI common arm': 'RPI arm'}
    segments = []
    for segment in state.strands['top'].segs:
        if 'random RNA insert' in segment.name:
            segment = replace(segment, name='Copied random 40-base RNA insert')
        elif 'RP1' in segment.name:
            segment = replace(segment, name='RP1-derived end')
        else:
            segment = replace(segment, name=names.get(segment.name, segment.name))
        segments.append(segment)
    return Construct(segments, name='INFERRED — representative RBNS library')


def rt_contact():
    expected = revcomp(RT_PRIMER).replace('T', 'U')
    contact = next(i for i, (actual, paired) in enumerate(zip(RNA_3P_FLANK, expected))
                   if actual != paired)
    scene = Scene()
    scene.strand('RNA flank', [
        Segment('contact', RNA_3P_FLANK[:contact], inferred=True),
        Segment('distal RNA', RNA_3P_FLANK[contact:]),
    ], label='Published RNA 3′ flank')
    scene.anneal('RT primer', [
        Segment('distal primer', RT_PRIMER[:-contact]),
        Segment('primer 3′ contact', RT_PRIMER[-contact:], inferred=True),
    ], to='RNA flank', pair=('primer 3′ contact', 'contact'), unpaired=('distal primer',),
        label='Published RT primer')
    return scene


def indexed_pcr_primer(index_id='rbns_pcr_index'):
    index = feature(index_id, 'sample_index', 'whitelist',
                    whitelist='Published Supplemental Methods §1.3, RPI1–RPI10')
    return Construct((
        Segment('P7', P7),
        Segment('Selected index', 'N' * len(RPI_INDEXES[0]), placeholder=True, feature=index),
        Segment('published RPI common arm', RPI_ARM),
    ), name='One RPI primer from the reported family')


def rp1_geometry(template, primer):
    return StrandPCRGeometry(
        template.state,
        (PCRStrandContact('5′-flank-complete cDNA', primer.id,
                          primer.state, len(RNA_5P_FLANK)),),
        'The source RP1 terminal tract contacts the copied RNA 5′ flank on this '
        'selected first-strand class. RT-short products may lack this site.',
    )


def indexed_pcr_view(template, rp1, rpi):
    geometry = rp1_geometry(template, rp1)
    first, = geometry.bindings()
    indexed_contact = PrimerExtension(
        first.product('Conditional RP1 daughter'), rpi.state, len(RT_PRIMER) - 1,
        'The RPI common 3′ tract pairs to the copied RT primer except at the first 5′ base.',
    )
    daughter = indexed_contact.product('Conditional indexed PCR daughter')
    duplex = Scene.duplex(
        [replace(part, inferred=True) for part in daughter],
        label='INFERRED — successful indexed duplex on the conditional full-length cDNA',
    )
    return geometry, indexed_contact, duplex


@dataclass(frozen=True)
class SelectedRNA:
    bases:str
    def __post_init__(self):
        if not self.bases or set(self.bases)-set('ACGU'):raise ValueError('ExplicitRNAlettersrequired')
    def conditional_cdna(self):return ''.join({'A':'T','C':'G','G':'C','U':'A'}[b] for b in self.bases[::-1])

def protein_graph(protein_present=True):
    if type(protein_present)is not bool:raise ValueError('Explicit source protein/no-proteincondition required')
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    ivt_source = 'Published Supplemental Methods §1.2, Preparation of random RNA.'
    template = g.input('ivt_template', 'RBNS T7 template with a symbolic 40-base random region',
                       K.OLIGO, primary=True)
    t7_oligo = g.input('ivt_t7_oligo', 'Source T7 promoter oligo', K.OLIGO)
    promoter_end = Segment('Template promoter footprint', 'CCCTATAGTGAGTCGT')
    partner = Segment('T7 oligo paired tract', 'ACGACTCACTATAGGG')
    promoter = Scene()
    promoter.strand('template', [
        Segment('Template flank', 'CCTTGACACCCGAGAATTCCA'),
        Segment('Random window', 'N' * 40, placeholder=True),
        Segment('Downstream template flank', 'GATCGTCGGACTGTAGAACT'),
        promoter_end,
    ])
    promoter.anneal('promoter oligo', [Segment('5′ overhang', 'TAAT'), partner],
                    to='template', pair=(partner.name, promoter_end.name),
                    unpaired=('5′ overhang',))
    annealed = g.product('ivt_annealed_template', 'RBNS template with an annealed T7 promoter',
                         K.MOLECULAR, state=promoter)
    thermal = g.input('ivt_anneal_conditions', '65 °C for 5 min, then room temperature for 2 min',
                     K.CONDITION)
    g.react('ivt_anneal', 'Anneal the T7 oligo to form the promoter duplex', S.HYBRIDIZATION,
            ((template, R.TEMPLATE), (t7_oligo, R.STRUCTURAL), (thermal, R.CONDITION)),
            (annealed,), source=ivt_source)
    transcript = Scene()
    transcript.strand('RNA', [
        Segment('Published RNA 5′ flank', RNA_5P_FLANK),
        Segment('Randomized RNA interval', 'N' * 40, placeholder=True),
        Segment('Published RNA 3′ flank', RNA_3P_FLANK),
    ], label='Published RNA pool sequence after transcription and gel recovery')
    ivt_state = deepcopy(promoter)
    ivt_state.strand('RNA', transcript.strands['RNA'].segs,
                     label='Newly transcribed RNA beside the parental DNA')
    x = op('ivt', annealed, 'Transcribe the random RNA pool with T7 RNA polymerase',
           'T7 RNA polymerase from Ampliscribe or HiScribe; selected kit and conditions unassigned',
           kind=S.TRANSCRIPTION, reagent_kind=K.CATALYST, reagent_role=R.CATALYST,
           state=ivt_state)
    x = clean('ivt_gel', x, 'Recover transcribed RNA from a 6% TBE–urea polyacrylamide gel',
              state=transcript)
    input_control,selected=split(g,'input_allocate',x,('0.5 pmol input RNA comparator','RNA allocated to the selected binding condition'))
    buffer = g.input('binding_buffer',
                     'Published binding buffer with Tris, KCl, MgCl₂, Tween, BSA, DTT and poly I/C',
                     K.CONDITION, source=SOURCE)
    inhibitor=g.input('rnase_inhibitor','Actual source40U Superasin contribution in binding conditions',K.MOLECULAR)
    if protein_present:
        p=g.input('protein','SourceCELF1 purified afterGST-SBPexpression/GSTcleavage;SBPcaptureassociationnoncovalent',K.MOLECULAR)
        p=op('equilibrate',p,'Sourceproteinconditionequilibrated30minRT;concentrationunassigned',extra=((buffer,R.CONDITION),))
        x=join(g,'bind',(selected,p,inhibitor),'SourceRNA1µM+40USuperasin,1hRT;sourceCELF1route,notRBFOX37°Ccondition', state=selected.state)
    else:x=op('bind',selected,'Sourcezeroproteincontrolcondition;RNA1µM/1hRT plusbuffer/inhibitor,notfictionalproteininput',extra=((inhibitor,R.STRUCTURAL),(buffer,R.CONDITION)), state=selected.state)
    bead_stock = g.input('streptavidin', 'Streptavidin magnetic bead stock', K.MOLECULAR)
    washed_beads = clean('prepare_beads', bead_stock, 'Wash the streptavidin beads three times')
    bead_buffer = g.input('bead_binding_buffer',
                          'Separate aliquot of the published binding buffer for bead equilibration',
                          K.CONDITION, source=SOURCE)
    beads = g.product('equilibrated_beads', 'Prepared 1 mg streptavidin bead contribution',
                      K.MOLECULAR)
    g.react('equilibrate_beads', 'Equilibrate the cleaned beads in binding buffer for capture',
            S.GENERIC, ((washed_beads, R.TEMPLATE), (bead_buffer, R.CONDITION)), (beads,),
            changes_molecule=False, source=SOURCE)
    x=join(g,'capture',(x,beads),'Source1hSBPprotein/RNAcapture or zero-proteinbackgroundcondition', state=x.state)
    bound = g.product('collected_capture_beads', 'Collected streptavidin beads with retained material',
                      K.MOLECULAR, state=x.state)
    unbound = g.product('capture_unbound', 'Capture liquid containing unbound RNA', K.WASTE)
    g.react('remove_unbound', 'Collect the beads and remove the unbound RNA fraction',
            S.CLEANUP, ((x, R.TEMPLATE),), (bound, unbound), source=SOURCE)
    g.discard(unbound, 'Source removes the unbound fraction before washing the retained beads.')
    x = clean('wash', bound, 'Wash the collected beads once with 1 mL of wash buffer', state=bound.state)
    hc=g.input('heat_condition','Source70C10min elution conditions',K.CONDITION)
    x=op('heat',x,'Source70°C10min100µL10mMTrispH7/1mMEDTA/1%SDSelution;beads/denaturedprotein/reagentsremainuntilcollection','Actual100ulTris/EDTA/SDS elution contribution',kind=S.THERMAL_TREATMENT,reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL,extra=((hc,R.CONDITION),), state=x.state)
    y=g.product('eluate','Sourcecollectedelutedmaterial containingRNA andpossibleprotein/remnants;notyetextracted',K.MOLECULAR,state=x.state);rest=g.product('bead_remainder','Residualbeads/liquid/unreleasedmaterial;sourcecollectionseparatesfromeluate',K.MOLECULAR)
    g.react('collect','Source physically collectelutedmaterial',S.CLEANUP,((x,R.TEMPLATE),),(y,rest));g.terminals[rest.id]=Terminal(rest.id,Disposition.UNRESOLVED,'Residualfractionnotautomaticallydestroyedorsequenced.')
    x=clean('rna_extract',y,'Recover aqueous RNA by phenol/chloroform extraction',state=y.state)
    x=clean('rna_precipitate',x,'Retain ethanol-precipitated RNA for RT allocation',state=x.state)
    x, remainder = split(g,'rt_allocation',x,('Half of recovered RNA for RT','Remaining half of recovered RNA'))
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Follow-up of the remaining half is open.'))
    rtprimer=g.input('rt_primer','Published RBNS RT primer',K.OLIGO,
                     state=molecule('RBNS RT primer',(Segment('RT primer',RT_PRIMER),)))
    rt=g.input('rt_enzyme','SuperScript III reverse transcriptase',K.CATALYST)
    copied_view = Scene()
    copied_view.strand('extent unassigned', (
        Segment('Primer-derived 5′ end', RT_PRIMER),
        role('RNA-derived DNA; extent unresolved'),
    ), label='Source cDNA class with unassigned endpoint')
    flank = RNA_5P_FLANK.replace('U', 'T')
    copied_view.strand('5′-flank-complete cDNA', (
        Segment('RT primer in selected cDNA', RT_PRIMER),
        Segment('Copied random RNA insert', 'N' * 40, placeholder=True),
        Segment('Complement of the RNA 5′ flank', revcomp(flank), inferred=True),
    ), label='INFERRED — first strand if RT reaches the printed 5′ flank')
    cdna=g.product('rt_product','New cDNA in the RT preparation',K.MOLECULAR,state=copied_view)
    g.react('rt','Reverse-transcribe the allocated selected RNA',S.REVERSE_TRANSCRIPTION,
            ((x,R.TEMPLATE),(rtprimer,R.STRUCTURAL),(rt,R.CATALYST)),(cdna,))
    g.annotate(DetailView('rt','INFERRED — contiguous RT primer contact',
        'The published RNA flank and RT primer pair at the primer 3′ end. The printed distal '
        'sequences differ, leaving distal pairing and copy extent open.',state=rt_contact()))
    f=g.input('pcr_forward','RNA PCR primer 1 (RP1)',K.OLIGO,
              state=Construct((Segment('RP1', RP1),)))
    r=g.input('pcr_reverse','One of the indexed RNA PCR primers RPI1–RPI10',K.OLIGO,
              state=indexed_pcr_primer())
    pcr_mix=g.input('pcr_mix','Phusion High-Fidelity DNA Polymerase',K.CATALYST)
    geometry, indexed_contact, indexed_duplex = indexed_pcr_view(cdna, f, r)
    indexed_duplex.note('top', 'The RPI interval here belongs to the selected recovery condition.')
    amp = g.product('pcr_product', 'Indexed PCR products before purification',
                    K.MOLECULAR, state=MolecularState(
                        'Indexed PCR copies and possible original cDNA',
                        tuple(indexed_duplex.rows()) + tuple(cdna.state.rows())))
    amplification_source = 'Published Supplemental Methods §1.3, pp. 4–5'
    cycle_count = 'Published 8–10-cycle Phusion program; exact sample count unassigned'
    capture_program = g.input('capture_pcr_program', cycle_count,
                              K.CONDITION, source=amplification_source)
    g.declare_reviewed_scope((capture_program.id,), amplification_source)
    g.react('pcr','Amplify cDNA with RP1 and one RPI primer for 8–10 cycles',S.PCR,
            ((cdna,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pcr_mix,R.CATALYST),
             (capture_program,R.CONDITION)),(amp,),geometry=geometry, source=amplification_source)
    g.annotate(DetailView('pcr', 'INFERRED — RPI contact on the RP1 daughter',
                          indexed_contact.statement, state=indexed_contact.rows()))
    gel=g.input('gel_cleanup_selection','8% TBE polyacrylamide gel',K.SELECTION)
    lib=g.product(ENDPOINT,'Gel-purified indexed RBNS sequencing library',K.LIBRARY, state=indexed_duplex)
    excluded=g.product('gel_cleanup_removed','Other gel fractions',K.WASTE)
    g.react('gel_cleanup','Gel-purify indexed PCR products',S.CLEANUP,
            ((amp,R.TEMPLATE),(gel,R.SELECTION)),(lib,excluded))
    g.discard(excluded,'The isolated library is the retained fraction.')
    input_scope = 'Published Supplemental Methods §1.3, p. 4; associated manuscript RBNS design overview.'
    input_rt = g.product('input_cdna', 'First-strand cDNA from the separate 0.5 pmol input RNA',
                         K.MOLECULAR, state=cdna.state)
    g.react('input_rt', 'Reverse-transcribe the independent input RNA comparator',
            S.REVERSE_TRANSCRIPTION, ((input_control, R.TEMPLATE), (rtprimer, R.STRUCTURAL),
                                      (rt, R.CATALYST)), (input_rt,), source=input_scope)
    input_index = g.input('input_index', 'Independent RPI contribution for the input RNA library',
                          K.OLIGO, state=indexed_pcr_primer('rbns_input_pcr_index'))
    input_forward = g.input('input_forward', 'Independent RP1 contribution for the input RNA library',
                            K.OLIGO, state=f.state, source=input_scope)
    input_polymerase = g.input('input_polymerase', 'Phusion contribution for the input RNA library',
                                K.CATALYST, source=input_scope)
    input_program = g.input('input_pcr_program', cycle_count, K.CONDITION, source=input_scope)
    g.declare_reviewed_scope((input_forward.id, input_polymerase.id, input_program.id), input_scope)
    input_geometry, input_contact, input_duplex = indexed_pcr_view(input_rt, input_forward, input_index)
    input_duplex.note('top', 'The RPI interval here belongs to the independently amplified input comparator.')
    input_amp = g.product('input_indexed_cdna', 'Input-control indexed PCR products', K.MOLECULAR,
                          state=MolecularState(
                              'Input-comparator PCR copies and possible original cDNA',
                              tuple(input_duplex.rows()) + tuple(input_rt.state.rows())))
    g.react('input_pcr', 'Amplify and index the input RNA cDNA independently', S.PCR,
            ((input_rt, R.TEMPLATE), (input_forward, R.STRUCTURAL), (input_index, R.STRUCTURAL),
             (input_polymerase, R.CATALYST), (input_program, R.CONDITION)), (input_amp,),
            geometry=input_geometry, source=input_scope)
    g.annotate(DetailView('input_pcr', 'INFERRED — input RPI contact on its RP1 daughter',
                          input_contact.statement, state=input_contact.rows()))
    input_gel = g.input('input_gel_selection', 'Separate 8% TBE gel recovery for the input library',
                        K.SELECTION)
    input_library = g.product('input_library', 'Recovered input RNA comparator library', K.LIBRARY,
                              state=input_duplex)
    input_waste = g.product('input_gel_waste', 'Excluded input-library gel fractions', K.WASTE)
    g.react('input_gel_cleanup', 'Gel-purify the input comparator library', S.CLEANUP,
            ((input_amp, R.TEMPLATE), (input_gel, R.SELECTION)), (input_library, input_waste),
            source=input_scope)
    g.discard(input_waste, 'Outside the recovered input library.')
    other = g.input('other_concentration_libraries', 'Other prepared libraries from this same protein concentration series',
                    K.LIBRARY)
    population = Scene()
    population.strand('other condition libraries', [role('Other concentration libraries and their indexes')],
                      label='Further library contributions; members unassigned')
    pooled_state = MolecularState(
        'Selected, input-control and other concentration libraries in one lane',
        tuple(lib.state.rows()) + tuple(input_library.state.rows()) + tuple(population.rows()),
    )
    lane = g.product('hiseq_lane_pool', 'Source HiSeq 2000 lane pool with selection and input libraries',
                     K.LIBRARY, state=pooled_state)
    g.react('pool_lane', 'Pool the selected protein-concentration libraries and the input comparator',
            S.POOL, ((lib, R.TEMPLATE), (input_library, R.TEMPLATE), (other, R.TEMPLATE)),
            (lane,), changes_molecule=False, source=input_scope)
    instrument = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION,
                         source=input_scope)
    loaded = g.product(LANE, 'Combined library submitted for one HiSeq 2000 lane',
                       K.LIBRARY, state=lane.state)
    g.react('load_lane', 'Submit the pooled libraries for the reported lane',
            S.GENERIC, ((lane, R.TEMPLATE), (instrument, R.CONDITION)), (loaded,),
            changes_molecule=False, source=input_scope)
    g.sequence(loaded, SequencingPlan(
        library=sequenced_library(lib.state), primers=(READ1, INDEX_READ),
        acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',),
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'demultiplex'},
        limitation=READOUT, deposited_reads=ARCHIVES))
    g.declare_reviewed_scope(('input_rt', 'input_index', 'input_pcr', 'input_gel_selection',
                              'input_gel_cleanup', 'other_concentration_libraries', 'pool_lane', 'hiseq_lane_pool', instrument.id, 'load_lane', LANE),
                             input_scope)
    return incomplete(g,protein_present)

# Literal reviewed targets from associated main153-155; neither opaque copying
# nor known high-level preparation covers the original unassembled source item.
COMMON_SCOPE=tuple('ivt_template ivt_t7_oligo ivt_anneal_conditions ivt_anneal ivt_reagent ivt ivt_gel_selection ivt_gel input_allocate binding_buffer rnase_inhibitor bind streptavidin prepare_beads_selection prepare_beads bead_binding_buffer equilibrate_beads capture remove_unbound wash_selection wash heat_condition heat_reagent heat collect rna_extract_selection rna_extract rna_precipitate_selection rna_precipitate rt_allocation rt_primer rt_enzyme rt pcr_forward pcr_reverse pcr_mix pcr pcr_product gel_cleanup_selection gel_cleanup gel_cleanup_kept'.split())

def protocol_graph():return protein_graph()
def selftest():
    from checks import Check
    c=Check();g=protocol_graph();zero=protein_graph(False);r=SelectedRNA('AUGC')
    c('RNA/protein association is binding',g.steps['bind'].kind,S.BINDING)
    c('No-protein control receives actual inhibitor','rnase_inhibitor' in zero.materials,True)
    c('Thermal elution has physical buffer contribution',g.materials['heat_reagent'].kind,K.MOLECULAR)
    c('Gel cleanup selects the actual indexed PCR product',g.steps['gel_cleanup'].inputs[0].material,'pcr_product')
    c('Gel cleanup supplies the indexed library to sequencing',g.producer_of(ENDPOINT).id,'gel_cleanup')
    c('ConditionalDNAcopyreportscomplementarysequence',r.conditional_cdna(),'GCAT')
    c('CopycalculationretainsoriginalRNA',r.bases,'AUGC')
    try:SelectedRNA('ATGC');bad=False
    except ValueError:bad=True
    c('RNAconstructorrejectsDNAthymidine',bad,True)
    c('Zero-proteincontroldoesnotinventprotein','protein' in zero.materials,False)
    c('Protein capture follows RNA binding',g.steps['capture'].inputs[0].material,'bind_product')
    c('Extractionusesactualcollectedeluate',g.steps['rna_extract'].inputs[0].material,'eluate')
    c('Input RNA comparator reaches the sequencing pool', g.steps['pool_lane'].inputs[1].material, 'input_library')
    c('Graph is publishable',g.publication_problems(),[]);c.report()
