"""Slic-seq: source-qualified SI-geometry partial model, published conflicts retained.

No reaction recipe is imported from its cited library predecessor (reference29).
"""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import Construct,Scene,Segment,revcomp,feature
from illumina import TRUSEQ_SMALL_RNA_RA3, INDEX2_PRIMER_RC, INDEX1_PRIMER
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PrimerExtension
from protocol_graph import (ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,
    Terminal,Disposition,SequencingPlan,DepositedReadLayout,SourceItem,SourceCoverage,DetailView)

AUTHORITY='PublishedPMC10484733Methods119/Data127/Results+actualPDFp2–4; publishedSIoriginalp13TableS1. Closedtwo-originalpass.'
SI_RNA_ARM=INDEX2_PRIMER_RC[:19]
MAIN_RNA_ARM=TRUSEQ_SMALL_RNA_RA3
DNA_ARM='A'+INDEX1_PRIMER[:21]
RT_PRIMER='A'+revcomp(SI_RNA_ARM)

@dataclass(frozen=True)
class EndClass:
    origin: str
    three: str
    def __post_init__(self):
        if (self.origin,self.three) not in {('old','vicinal-OH'),('old','oxidized-aldehyde'),('EndoV','OH')}:
            raise ValueError('Only source-selected qualitative end classes are represented')
    def oxidize_old(self):
        if (self.origin,self.three)!=('old','vicinal-OH'):
            raise ValueError('This local relation describes periodate acting on the selected original vicinal-OH end')
        return EndClass('old','oxidized-aldehyde')
    def require_three_oh(self):
        if self.three not in ('OH','vicinal-OH'):
            raise ValueError('Oxidized old end is not the selected 3OH ligation acceptor')
        return self

def selected_end_classes():
    return {'old_end':EndClass('old','vicinal-OH').oxidize_old(),
            'new_upstream_end':EndClass('EndoV','OH'),
            'new_downstream_five':'P',
            'scope':'Qualitative source EndoV cleavage class; other/unreacted ends and exact RNA substrates unassembled'}

def random_n10():
    return Segment('source DNA5 randomN10','NNNNNNNNNN',placeholder=True,
        feature=feature('slicseq.fragment_barcode','inline_barcode','random',
            note='Source describes duplicate discrimination; random-hexamer(N10) wording and exact processing window mapping unresolved. No cell/sample or RNA3N6 role inherited.'))

def adapter_scene(version,which):
    if version not in ('si','main') or which not in ('RNA3','DNA5'):
        raise ValueError('Choose explicit source version and RNA3/DNA5 component')
    if which=='RNA3':
        parts=[Segment('source RNA3 diversityN6','NNNNNN',note='Source says sequencing quality/diversity, not assigned a UMI role'),
               Segment('RNA3 fixed arm',SI_RNA_ARM if version=='si' else MAIN_RNA_ARM)]
        mod5='rApp activation, not backbone nucleotide'
    else:
        parts=[random_n10(),Segment('DNA5 fixed arm',DNA_ARM)];mod5='P'
    if version=='main':
        parts.append(Segment('appended terminalddC','C',note='Actual appended dideoxycytidine nucleotide with no3OH'))
    sc=Scene();sc.strand('adapter',parts,mod5=mod5,
        mod3='SpC3 non-nucleotide blocker' if version=='si' else 'ddC, no3OH')
    return sc

def adapter_length(version,which):
    return sum(len(s.top) for s in adapter_scene(version,which).strands['adapter'].segs)

def source_ordering(version,which):
    if which=='RNA3':bases='NNNNNN'+(SI_RNA_ARM if version=='si' else MAIN_RNA_ARM)
    elif which=='DNA5':bases='NNNNNNNNNN'+DNA_ARM
    else:raise ValueError('Unknown adapter')
    if version=='main':return ('/5rApp/' if which=='RNA3' else '/5Phos/')+bases+'/3ddC/'
    if version=='si':return ('5’rAPP-' if which=='RNA3' else '5’Phos-')+bases+'-3SpC3'
    raise ValueError('Unknown source version')

def rt_primer_scene():
    sc=Scene();sc.strand('RT',[Segment('unpaired5A','A'),Segment('RT complement',revcomp(SI_RNA_ARM))]);return sc

def si_rt_binding_scene():
    """Explicitly SI-qualified intended product, default inferred RNA/junction."""
    sc=Scene();sc.strand('template',[
        Segment('upstream RNA','[unassembled RNA]',placeholder=True,inferred=True),
        Segment('source RNA3 diversityN6','NNNNNN'),Segment('RNA3 fixed arm',SI_RNA_ARM)],
        mod3='SpC3 non-nucleotide blocker')
    sc.anneal('RT',[Segment('unpaired5A','A'),Segment('RT complement',revcomp(SI_RNA_ARM))],
        to='template',pair=('RT complement','RNA3 fixed arm'),unpaired=('unpaired5A',))
    return sc

def rna3_processing_scene(*, digested):
    scene = Scene()
    adapter = adapter_scene('si','RNA3').strands['adapter'].segs
    scene.strand('ligated RNA', [Segment('upstream RNA','[unassembled RNA]',
                 placeholder=True,inferred=True), *adapter],
                 label='INFERRED intended ligated RNA',mod3='SpC3 non-nucleotide blocker')
    scene.junction('ligated RNA','upstream RNA',adapter[0].name,'RNA-to-adapter bond')
    if digested:
        scene.strand('free adapter products', [Segment('RecJf products',
                     '[free-adapter digestion products and possible residual adapter]',
                     placeholder=True)],label='Free-adapter material before purification')
    else:
        scene.strand('free adapter',list(adapter),label='INFERRED deactivated free adapter',
                     mod5='phosphate',mod3='SpC3 non-nucleotide blocker')
    return scene


def si_rt_product():
    sc = Scene()
    sc.strand('cDNA', [
        Segment('RT primer',RT_PRIMER),
        Segment('copied RNA3 diversity region','NNNNNN',placeholder=True,inferred=True),
        Segment('RNA-derived cDNA','[variable cDNA]',placeholder=True,inferred=True),
    ],label='INFERRED representative SSIII product',mod3='OH')
    sc.note('cDNA','The source primer supplies the 5′ end; the copied RNA extent is unassigned.')
    sc.ligation_end('cDNA','RNA-derived cDNA',kind='single-strand',polarity='3-prime',
                    owner='substrate')
    return sc


def intended_acceptor_scene(kind):
    sc=Scene();sc.strand('acceptor',[Segment('whole '+kind,'[unassembled '+kind+']',placeholder=True,inferred=True)],mod3='INFERRED intended3OH')
    sc.ligation_end('acceptor','whole '+kind,kind='single-strand',polarity='3-prime',owner='substrate')
    return sc

def si_geometry(which, *, acceptor=None):
    sc=adapter_scene('si',which)
    first=sc.strands['adapter'].segs[0].name
    sc.ligation_end('adapter',first,kind='single-strand',polarity='5-prime',owner='adapter')
    if acceptor is None:
        acceptor = intended_acceptor_scene('RNA' if which=='RNA3' else 'cDNA')
    return AdapterLigationGeometry.known('single-strand',sc,acceptor,
        statement='Explicit SI-qualified donor geometry only. Main prints different RNA3 arm and appendedddC blockers. Actual-usedvariant/whole substrate/junction unresolved; intendedacceptor inferred by construction.')

def si_ligated_cdna():
    scene = Scene()
    cdna = si_rt_product().strands['cDNA'].segs
    adapter = adapter_scene('si', 'DNA5').strands['adapter'].segs
    scene.strand('ligated cDNA', [*cdna, *adapter],
                 label='INFERRED representative Table S1 cDNA–adapter product',
                 mod3='SpC3 non-nucleotide blocker')
    scene.junction('ligated cDNA', cdna[-1].name, adapter[0].name, 'cDNA-to-adapter bond')
    return scene


def protocol_graph():
    g=ProtocolGraph('Slic-seq treatedHEK293T, explicitSI-qualifiedpartialgeometry',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','SourceHEK293Tcells; actualtranscripts/inosineoccupancy unassigned',K.BIOLOGICAL,primary=True)
    def reagent(key,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(key,label,kind,**kw),role
    def op(key,label,kind,inputs=(),product='Source mixture including unreacted/other/off-product classes; whole molecules/occupancy unassembled',chemical_state=None,state=None,**kw):
        nonlocal x
        y=g.product(key+'_product',product,K.MOLECULAR,chemical_state=chemical_state,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(key,label,*,state=None):
        nonlocal x
        y=g.product(key+'_kept','Actual retainedfraction, imperfect molecular recovery/carryover unassigned',K.MOLECULAR,state=state)
        w=g.product(key+'_waste','Actual discardedworkup fractions; notideal specificity',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),reagent(key+'_conditions',label)),(y,w));g.discard(w,'Physical workup');x=y
    total_rna = Scene()
    total_rna.strand('RNA', [Segment('unknown transcript', '[RNA]', placeholder=True)])
    op('extract', 'Extract total RNA using the cited TRIzol procedure', S.EXTRACTION,
       (reagent('trizol', 'TRIzol reagent and delegated extraction conditions'),),
       state=total_rna, product='Extracted RNA preparation before recovery',
       source='Published Methods, RNA extraction and fragmentation, JATS line 99')
    clean('rna_isolation', 'Recover total RNA from the extraction', state=total_rna)
    op('polya', 'Bind polyadenylated RNA to oligo(dT)25 beads', S.BINDING,
       (reagent('polya_beads', 'Prepared source oligo(dT)25 beads', K.SELECTION, R.SELECTION),),
       product='Bead-associated poly(A) RNA and unbound material before recovery')
    clean('polya_workup', 'Recover poly(A) RNA from the bead preparation')
    op('dnase', 'Digest residual genomic DNA with TURBO DNase', S.DIGESTION,
       (reagent('dnase_enzyme', 'TURBO DNase', K.CATALYST, R.CATALYST),
        reagent('dnase_conditions', 'Source DNase treatment conditions unassigned')))
    op('fragment', 'Fragment polyadenylated RNA at 70 °C for 10 min', S.FRAGMENTATION,
       (reagent('fragment_reagent', 'Ambion RNA fragmentation reagent', K.MOLECULAR, R.STRUCTURAL),
        reagent('fragment_conditions', '70 °C for 10 min')),
       product='Fragmented RNA with unresolved cleavage positions and ends')
    repaired_ends = Scene()
    repaired_ends.strand('selected RNA', [Segment('repaired RNA interval', '[RNA fragment]',
                         placeholder=True, inferred=True)],
                         label='INFERRED — a selected periodate-reactive RNA end',
                         mod3='2′,3′-cis-diol')
    op('pnk', 'Process the fragmented RNA ends with T4 PNK before periodate oxidation',
       S.END_REPAIR,
       (reagent('pnk_enzyme', 'T4 PNK', K.CATALYST, R.CATALYST),
        reagent('pnk_conditions', 'Source PNK conditions and ATP use unassigned')),
       state=repaired_ends,
       product='End-repaired RNA mixture; one periodate-reactive 3′ class shown')
    oxidized_ends = Scene()
    oxidized_ends.strand('selected RNA', [Segment('oxidized RNA interval', '[RNA fragment]',
                          placeholder=True)],
                          label='Selected old RNA terminus after periodate oxidation',
                          mod3='2′,3′-dialdehyde')
    op('periodate','Source50mMNaIO4/25C30min/dark blocksoldRNA3ends',S.CHEMICAL_CONVERSION,
       (reagent('periodate_reactant','Preparedperiodatereactant, notcatalyst',K.MOLECULAR,R.STRUCTURAL),reagent('periodate_conditions','Source25C30mindark')),
       state=oxidized_ends,
       product='SourceoxidizedoldterminalaldehydeRNAclasses plusunreacted/backgroundRNA; no perfectoxidationassumed',chemical_state={'selected_old_end':'oxidized-aldehyde','other_classes':'unreacted/otherendsunassigned'})
    cleavage = intended_acceptor_scene('RNA')
    cleavage.strand('downstream', [Segment('unknown downstream RNA', '[RNA]', placeholder=True)],
                    mod5='P', label='Representative downstream cleavage product')
    op('endov','SourceEndoV37C60min;10mMTris7.5/.5mMMn/50mMK/1mMDTT/5percentglycerol',S.DIGESTION,
       (reagent('endov_enzyme','SourceEndonucleaseV NEBM0305S',K.CATALYST,R.CATALYST),reagent('endov_conditions','SourceMn-containingbuffer; noMg/Ca substitution')),
       state=cleavage, product='SelectedupstreamRNA3OH/downstreamRNA5P cleavageclasses atsecondbond3toI; oldoxidizedends/uncut/offtargetRNA retained asotherclasses, noexclusiveenrichmentclaim',
       chemical_state={'selected_upstream_three':'OH','selected_downstream_five':'P','position':'secondphosphodiester3toI','old_ends':'oxidized-class retained','scope':'qualitative classes, wholeRNA/atommap/yieldsunassembled'})
    a=g.input('si_rna3','ExplicitSI-qualifiedRNA3adapterN6+19ntarm/5rApp/3SpC3; actualusedvariantunresolved',K.ADAPTER,state=adapter_scene('si','RNA3'),chemical_state={'five_prime':'rApp','three_prime':'SpC3','backbone_length':adapter_length('si','RNA3')})
    rna_insert = intended_acceptor_scene('RNA').strands['acceptor'].segs[0]
    rna3_parts = a.state.strands['adapter'].segs
    adapted = Scene()
    adapted.strand('ligated RNA', (rna_insert, *rna3_parts),
                   label='INFERRED — selected Table S1 RNA–adapter product',
                   mod3='SpC3 non-nucleotide blocker')
    adapted.junction('ligated RNA', rna_insert.name, rna3_parts[0].name,
                     'Selected RNA 3′ end to the SI adapter 5′ end')
    op('rna3_ligate','SourceRNA3adapterligation, SI-qualifiedlocalgeometry; ligaseidentity/dose/conditionsunassigned',S.LIGATION,
       ((a,R.STRUCTURAL),reagent('rna3_ligase','SourceRNA3ligationcatalystunassembled; identitynotborrowedfromref29',K.CATALYST,R.CATALYST),reagent('rna3_conditions','SourceRNA3ligationconditionsunassembled')),
       geometry=si_geometry('RNA3',acceptor=x.state),state=adapted,
       product='Selected RNA3 product and copresent released AMP, free RNA, adapter and other products',
       chemical_state={'copresent':'ActivationAMP released frombackbone butnotphysicallyseparated; fullbyproductfatesunassigned'})
    op('deadenylase','Deactivate unligated RNA3 adapter',S.CHEMICAL_CONVERSION,
       (reagent('deadenylase_enzyme','Source5primeDeadenylase',K.CATALYST,R.CATALYST),),
       state=rna3_processing_scene(digested=False),
       product='Intended ligated RNA, deadenylated free adapter and other material')
    op('recjf','Digest excess RNA3 adapter with RecJf',S.DIGESTION,
       (reagent('recjf_enzyme','SourceRecJf',K.CATALYST,R.CATALYST),),
       state=rna3_processing_scene(digested=True),
       product='RNA ligation preparation with free-adapter digestion products before purification')
    clean('rna3_clean', 'Recover ligated RNA after excess adapter processing', state=adapted)
    rp=g.input('rt_primer','Source20ntSSIII RTprimer',K.OLIGO,state=rt_primer_scene())
    op('rt','Copy representative RNA into first-strand cDNA with SuperScript III',S.REVERSE_TRANSCRIPTION,
       ((rp,R.STRUCTURAL),reagent('ssiii','SourceSSIIIcatalyst',K.CATALYST,R.CATALYST),reagent('rt_nts','RTnucleotidecomponentrequiredbycopying; physicalstock/doseunassembled, notfreshinheritedref29addition',K.MOLECULAR,R.STRUCTURAL),reagent('rt_conditions','SourceRTconditionsunassembled')),
       state=si_rt_product(),product='Representative first-strand cDNA and co-carried reaction material')
    b=g.input('si_dna5','ExplicitSI-qualifiedDNA5adapterN10+22ntarm/5P/3SpC3; actualusedvariantunresolved',K.ADAPTER,state=adapter_scene('si','DNA5'),chemical_state={'five_prime':'P','three_prime':'SpC3','backbone_length':adapter_length('si','DNA5')})
    op('dna5_ligate','SourceDNA5adapterligation aftercDNAsynthesis, SI-qualifiedlocalgeometry',S.LIGATION,
       ((b,R.STRUCTURAL),reagent('dna5_ligase','SourceDNA5ligationcatalystunassembled; identitynotinherited',K.CATALYST,R.CATALYST),reagent('dna5_conditions','SourceDNA5ligationconditionsunassembled; noATPvolumeinvented')),
       geometry=si_geometry('DNA5',acceptor=x.state),state=si_ligated_cdna(),product='IntendedcDNA3OH-to-adapter5Pclasses plusnativeRNA/cDNA/freeadaptor/offproducts; wholeproductsunassembled')
    clean('dna5_clean','Purify after DNA5 adapter ligation; exact workup unassigned',state=x.state)
    prod=g.product('post_qpcr_stock','Actualremainingproductionstock after qPCR sampling, amountunassigned',K.MOLECULAR,state=x.state)
    qa=g.product('qpcr_aliquot','ActualsourceqPCRaliquot, amount/reagentmixunassigned',K.MOLECULAR,state=x.state)
    g.react('qpcr_split','SourceqPCRtoassesscycles takesactualQCaliquot',S.SPLIT,((x,R.TEMPLATE),),(prod,qa))
    assay_mix = g.input('qpcr_reagents', 'Source qPCR supplies; primer orders and reagent identities unassigned',
                        K.CONDITION)
    measured = g.product('qpcr_measured_sample', 'Analytical material outside the retained library', K.QC)
    cycles = g.product('qpcr_cycle_choice', 'Cycle count chosen from the qPCR assay', K.CONDITION)
    g.react('measure_qpcr', 'Use the analytical qPCR result to select production cycles',
            S.GENERIC, ((qa, R.TEMPLATE), (assay_mix, R.CONDITION)), (measured, cycles),
            changes_molecule=False, source=AUTHORITY)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical contribution.'))
    x = prod
    pf=g.input('neb_forward','SourceNEBprimercomponent, wholebody/indexidentityunassembled',K.OLIGO)
    pr=g.input('neb_reverse','OtherNEBprimercomponent, wholebody/indexidentityunassembled',K.OLIGO)
    stock=g.input('pcr_supplies','Aggregate productionPCR reagent supplies; physical packaging/numberofstocks/composition/volumes unassigned',K.MOLECULAR)
    pe=g.product('pcr_enzyme','Polymerase supply component; stock packaging/identity/dose unassigned',K.CATALYST)
    pn=g.product('pcr_nts','Nucleotide supply component; stock packaging/dose unassigned',K.MOLECULAR)
    pc=g.product('pcr_buffer','Condition supply component; stock packaging/composition unassigned',K.CONDITION)
    g.react('pcr_components','Represent copresent PCR supply components without asserting a premix or separate additions',S.GENERIC,((stock,R.TEMPLATE),),(pe,pn,pc),changes_molecule=False)
    copied_parts = [
        Segment(part.name, 'N' * 24, placeholder=True, inferred=True)
        if part.top.startswith('[') else part
        for part in x.state.strands['ligated cDNA'].segs
    ]
    fixed_arm_reference = PrimerExtension(
        Construct(copied_parts, name='Selected SI-qualified adapter-ligated cDNA'),
        Construct([Segment('Complement of the Table S1 DNA5 fixed arm', revcomp(DNA_ARM),
                           inferred=True)]),
        len(DNA_ARM),
        'A complementary reference matches the retained DNA5 fixed interval at the '
        '3′ end of the SI-qualified cDNA. Native NEB primer order and occupancy remain open.',
    )
    copied_view = Scene.duplex(copied_parts, label='INFERRED — copied interval of the Table S1 reference')
    copied_view.note('top', 'The illustrated duplex retains the adapter-associated regions and the unknown insert. '
                     'Study-specific primer additions and complete termini remain unassigned.')
    op('pcr','SourceNEBprimerPCR, cycleschosenbyqPCR; conditionsunassigned',S.PCR,
       ((pf,R.STRUCTURAL),(pr,R.STRUCTURAL),(pe,R.CATALYST),(pn,R.STRUCTURAL),
        (pc,R.CONDITION),(cycles,R.CONDITION)), state=copied_view,
       geometry=PCRGeometry.unavailable(x.state,reason='The retained post-ligation cDNA supplies the production PCR after the analytical aliquot is removed. Table S1 supports the arm classes in the single-strand reference. The NEB primer orders and first-copy contact remain unassigned.'))
    g.annotate(DetailView('pcr', 'INFERRED — complementary footprint on the retained DNA5 reference',
                          fixed_arm_reference.statement, state=fixed_arm_reference.rows()))
    clean('library_clean','SelectedsourceNEBNextSamplePurificationBeads; lowmeltingagarosealternativeexcluded',state=x.state)
    run_source = 'Published PMC10484733 Methods, Preprocessing of SLIC-seq data'
    platform = g.input('hiseq_x_ten', 'Illumina HiSeq X Ten', K.CONDITION, source=run_source)
    lib = g.product('library', 'SLIC-seq library at sequencing submission', K.LIBRARY, state=x.state)
    g.react('load', 'Submit the recovered library for paired-end HiSeq X Ten acquisition',
            S.GENERIC, ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((platform.id, 'load', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={
            'Read 1': 'Contributes to paired RNA-fragment mapping. '
                      'The author example trims 10 bases from its 3′ end.',
            'Read 2': 'Contributes to paired RNA-fragment mapping. '
                      'The author example trims 10 bases from its 5′ end.',
        },
        deposited_reads=(DepositedReadLayout(
            'SRR19373811', (('Read 1', 150), ('Read 2', 150)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR19373811',
        ),),
        limitation='The archive confirms two fixed 150-base mates for treated HEK293T replicate 1. '
                   'Its processed-data description gives alternate trims. The sample-specific trim, '
                   'physical sequencing positions and index acquisition remain open.',
    ))
    g.declare_reviewed_scope((
        'cells', 'extract', 'trizol', 'rna_isolation', 'rna_isolation_conditions',
        'polya', 'polya_beads', 'polya_workup', 'polya_workup_conditions', 'dnase',
        'dnase_enzyme', 'dnase_conditions', 'fragment', 'fragment_reagent', 'fragment_conditions',
    ), 'Published PMC10484733 Methods, RNA extraction and fragmentation')
    g.declare_reviewed_scope((
        'pnk', 'pnk_conditions', 'pnk_enzyme', 'periodate', 'periodate_conditions',
        'periodate_reactant', 'endov', 'endov_conditions', 'endov_enzyme', 'si_rna3',
        'rna3_ligate', 'rna3_conditions', 'rna3_ligase', 'deadenylase', 'deadenylase_enzyme',
        'recjf', 'recjf_enzyme', 'rna3_clean', 'rna3_clean_conditions', 'rt', 'rt_primer',
        'rt_conditions', 'rt_nts', 'ssiii', 'si_dna5', 'dna5_ligate', 'dna5_conditions',
        'dna5_ligase', 'dna5_clean', 'dna5_clean_conditions', 'qpcr_split', 'measure_qpcr',
        'qpcr_reagents', 'pcr_supplies', 'pcr_components', 'neb_forward', 'neb_reverse',
        'pcr', 'library_clean', 'library_clean_conditions',
    ), 'Published PMC10484733 Methods lines 115–131 and published Supplementary Table S1')
    g.add_source_item(SourceItem('adapter_discrepancy','Main119/PDFp2 RNA3N6+smallRNAarm/3ddC andDNA5N10+22ntarm/3ddC; SIoriginalp13TableS1 insteadRNA3N6+19ntarm/3SpC3 andDNA5samebody/3SpC3. BothgiveRT20.','LocalgeometryexplicitlySI-qualified; noactual-usedvariantclaim, sourceerrorassignment or main/SI merging. Mainalternativespreservedaswholemodifiedcomponents.'))
    g.add_source_item(SourceItem('barcode_discrepancy','Main127/PDFp3 says randomhexamer(N10), describesduplicate-discriminatingbarcodes; ResultsPDFp4 separatelysaysRNA3N6 improvessequencequality.','RetainphysicalN10andN6; N10inlinefeaturehasduplicate-discriminationpurposewithprocessing-mappinglimit, noRNA3N6UMI/cell/sampleassignment or target-ampliconinheritance.'))
    g.cover_source_item(SourceCoverage('barcode_discrepancy', 'modelled', 'dna5_ligate',
        'The original DNA5 N10 is shown physically. The author example trims ten bases from '
        'processed terminal regions. The archived README lists an alternative.'))
    g.add_source_item(SourceItem('predecessor_limit','Main119citesreference29asmodifiedlibrarypredecessor.','Reference 29 associated manuscript and Extended Protocols, biological RNA library steps 38–40, reviewed. These confirm the Table S1 fixed RNA3 arm, RT primer and DNA5 order in the predecessor scope. The Slic-seq Methods and Table S1 differ; the m1A-MAP dependency remains open.'))
    return g

PAGE_FILE = 'slic-seq.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page, deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    title = 'Slic-seq — native analytical library preview'
    workflow = workflow_from_protocol_graph(graph, 'endov_product', stop_steps={'periodate'})
    for material, title_step in (
        ('rna3_ligate_product', 'Attach the RNA adapter to the new 3′ end'),
        ('rt_product', 'Copy the adapted RNA into cDNA'),
        ('dna5_ligate_product', 'Add the barcode-bearing cDNA adapter'),
        ('library', 'Amplify and recover the library represented by Table S1'),
    ):
        workflow.react(title_step, graph.materials[material].state.rows())
    return assemble_page(graph, [
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        info('Private preview. The main Methods report a 3′ adapter with a longer fixed arm '
             'and ddC blocks on both adapters. Supplementary Table S1 prints a 19-base '
             'fixed arm and C3 blocks. The inferred local geometry uses Table S1. '
             'The GEO sample record repeats the main Methods orderings. The physical adapter '
             'variant and exact amplification and sequencing contacts remain open.'),
        AnnotationSlot.INTRO,
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table([
            read_spec(role, plan.read_lengths[role], plan.read_uses[role], 'include')
            for role in plan.acquired_roles
        ], 'Treated HEK293T replicate 1. Both mates store 150 bases. The trims '
           'refer to an author analysis example.'),
        info('EndoV cleavage creates a new RNA 3′ end beside inosine. The analysis combines '
             'the mapped truncation with an A-to-G mismatch at the second base of a processed, '
             'strand-oriented read. The exact raw cycle, library primer positions and index '
             'acquisition remain open.'),
        panel(graph.materials['library'].state.rows(),
              caption='INFERRED — selected Table S1 library regions'),
        '<h2>From the inosine-adjacent cleavage to the sequenced cDNA</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        workflow_panel(workflow),
        '<details><summary>Alternative trims and archive evidence</summary>',
        info(plan.limitation),
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Full extraction, end processing and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '<p><a href="01_slic-seq.html">Research notes and source discrepancies</a></p></main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();root=sources_root()/HERE.parent.name
    for version,name in [('main','nar_gkad604_PMC10484733.xml.txt'),('si','nar_gkad604_supp_gkad604_supplemental_files_revised_NAR-SI_4.pdf.txt')]:
        p=root/name
        if have(c,Source(p,'https://doi.org/10.1093/nar/gkad604')):
            t=''.join(p.read_text().split()).replace('′','’').upper()
            for which in ('RNA3','DNA5'):c('Wholemodifiedsource '+version+which,source_ordering(version,which).upper() in t,True)
            c('WholeRTsource '+version,RT_PRIMER in t,True)
    blocked=selected_end_classes()['old_end']
    try:blocked.require_three_oh();bad=False
    except ValueError:bad=True
    c('Oldoxidizedendcannotbechosen3OHacceptor',bad,True)
    c('FreshEndoVendcanbechosen3OHacceptor',selected_end_classes()['new_upstream_end'].require_three_oh().origin,'EndoV')
    c('UnoxidizedcontrolendstillhasOH',EndClass('old','vicinal-OH').require_three_oh().origin,'old')
    c('MainDNAphysicalddCaddsC',adapter_length('main','DNA5')-adapter_length('si','DNA5'),1)
    c('MainRNAarmnotreplacedbySI',MAIN_RNA_ARM==SI_RNA_ARM,False)
    c('SIboundtemplatehasnoactivationAMP',si_rt_binding_scene().strands['template'].mod5,'')
    c('SIupstreamRNAinferreddefault',si_rt_binding_scene().strands['template'].segs[0].inferred,True)
    c('RNA3N6hasnosequencingidentifierrole',adapter_scene('si','RNA3').strands['adapter'].segs[0].feature,None)
    c('DNA5N10structuredinlinefeature',adapter_scene('si','DNA5').strands['adapter'].segs[0].feature.role,'inline_barcode')
    c('PeriodateafterPNK',g.steps['periodate'].inputs[0].material,'pnk_product')
    c('EndoVafterblocking',g.steps['endov'].inputs[0].material,'periodate_product')
    c('RNA3ligationafternewendcreation',g.steps['rna3_ligate'].inputs[0].material,'endov_product')
    c('RecJfafterdeadenylase',g.steps['recjf'].inputs[0].material,'deadenylase_product')
    c('ProductionretainsactualpostQCstock',g.steps['pcr'].inputs[0].material,'post_qpcr_stock')
    c('qPCRfractionisQC',g.terminals['qpcr_measured_sample'].disposition,Disposition.QC)
    c('NoNEBprimerbodyborrowed',g.materials['neb_forward'].state,None)
    c('Privatepartial',bool(g.publication_problems()),True)
    c.report()

if __name__=='__main__':selftest()
