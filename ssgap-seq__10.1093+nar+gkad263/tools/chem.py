"""Private ssGap-seq: retained crosslinked chromatin conversion before reversecrosslinking."""
from pathlib import Path
from dataclasses import replace
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from base_conversion import bisulfite_path
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceClaim,SourceCoverage,SourceDiscrepancy,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from illumina import CANONICAL_ARM_READ2, P5, P7, P7_RC, TRUSEQ_READ1
import seqprimers as sp
EXPOSED_C_PATH = bisulfite_path(protected=False)
# Plain step names; the printed condition text becomes a condition input of the step.
STEP_NAMES = {
    'crosslink': 'Crosslink the cells with formaldehyde', 'quench': 'Quench with glycine',
    'cell_wash': 'Wash and store the crosslinked cells', 'sonicate': 'Shear chromatin by sonication',
    'antibody_bind': 'Bind the chicken anti-RecA antibody', 'ip_wash': 'Wash the captured chromatin',
    'bisulfite': 'Treat the chromatin with bisulfite without denaturation',
    'bisulfite_wash': 'Wash away bisulfite on the Amicon filter',
    'desulphonate': 'Desulphonate with NaOH, leaving uracil at exposed cytosines',
    'rnase': 'Digest RNA with RNase A', 'reverse_crosslink': 'Reverse crosslinks with proteinase K and heat',
}


class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True);self.moved=[]
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned', *, state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        if key in STEP_NAMES:
            inputs=tuple(inputs)+(self.cond(key+'_step_conditions',label),);label=STEP_NAMES[key]
            self.moved.append(key+'_step_conditions')
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy = tuple(self.g.product(key + '_' + name, txt,
                                  K.QC if disp is Disposition.QC else K.MOLECULAR, state=self.x.state)
                   for name, txt, disp in branches)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self, key, label, *, source=None):
        kept = self.g.product(key + '_kept', 'Recovered fraction; carryover unassigned',
                              K.MOLECULAR, state=self.x.state)
        waste = self.g.product(key + '_waste', 'Separated workup fraction', K.WASTE)
        condition = self.cond(key + '_condition', label)
        self.g.react(key, STEP_NAMES.get(key, label), S.CLEANUP, ((self.x, R.TEMPLATE), condition),
                     (kept, waste), source=source)
        self.g.discard(waste, 'Source physical separation; specificity and yield are unassigned.')
        self.x = kept
    def capture(self, key, label, inputs, *, state=None):
        bound = self.g.product(key + '_bound', 'Bound material; purity unassigned',
                               K.MOLECULAR, state=self.x.state if state is None else state)
        unbound = self.g.product(key + '_unbound', 'Unretained physical capture fraction',
                                 K.MOLECULAR)
        self.g.react(key, label, S.AFFINITY_CAPTURE, ((self.x, R.TEMPLATE),) + tuple(inputs),
                     (bound, unbound))
        self.g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED,
                                      'No later recovery assigned.'))
        self.x = bound

from pcr import PCRGeometry, PCRPrimer
XGEN_NOTE = ('IDT xGen Methyl-Seq RUO21-0492_004 Appendix C prints the completed TruSeq-type adapters; '
             'the Stubby adapter extent within this site is not printed (standard vendor chemistry, inferred).')
I5 = feature('ssgap.i5', 'sample_index', 'unknown', group='ssgap.sample', note='xGen UDI i5; member and 8/10-bp width not reported')
I7 = feature('ssgap.i7', 'sample_index', 'unknown', group='ssgap.sample', note='xGen UDI i7; member and 8/10-bp width not reported')
R2_STUBBY = Segment('R2 Stubby adapter (Read 2 site)', CANONICAL_ARM_READ2, inferred=True, note=XGEN_NOTE)
R1_STUBBY = Segment('R1 Stubby adapter (Read 1 site)', revcomp(TRUSEQ_READ1), inferred=True, note=XGEN_NOTE)
I5_PRIMER = P5 + 'N' * 8 + TRUSEQ_READ1
I7_PRIMER = P7 + 'N' * 8 + revcomp(CANONICAL_ARM_READ2)


def index_primer_scene(side):
    s = Scene()
    if side == 'i5':
        s.strand('primer', [Segment('P5', P5, 'p5', inferred=True),
                            Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I5),
                            Segment('Read 1 site', TRUSEQ_READ1, inferred=True)])
    else:
        s.strand('primer', [Segment('P7', P7, 'p7', inferred=True),
                            Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
                            Segment('Read 2 site complement', revcomp(CANONICAL_ARM_READ2), inferred=True)])
    return s
def adapted_precursor(stage, prior):
    """Regional library precursor from the IDT workflow, with unknown oligo orders."""
    parent = tuple(prior.strands['parent'].segs) if stage != 'r2' else (
        *prior.strands['converted DNA'].segs,
        Segment('Adaptase tail', 'X' * 8, placeholder=True, inferred=True,
                note='Variable low-complexity tail; length unassigned'),
        R2_STUBBY,
    )
    s = Scene()
    s.strand('parent', parent, label='INFERRED adapted parent strand')
    if stage != 'r2':
        copied = complement_segments(parent) if stage == 'copy' else list(prior.strands['copy'].segs)
        if stage == 'r1':
            copied_end = copied[-1]
            adapter = R1_STUBBY
            copied.append(adapter)
        s.anneal('copy', copied, to='parent', pair=(copied[0].name, parent[-1].name),
                 label='INFERRED complementary uracil-free library strand',
                 unpaired=(R1_STUBBY.name,) if stage == 'r1' else ())
        if stage == 'r1':
            s.junction('copy', copied_end.name, adapter.name,
                       'Conditional attachment to the end of the extension copy')
            s.note('copy', 'The copied strand receives R1 Stubby at its 3′ end (kit reference, inferred).')

    return s

def amplified_library(precursor):
    *converted_insert, tail, _ = precursor.strands['parent'].segs
    amplified_insert = [
        replace(part, top=part.top.replace(EXPOSED_C_PATH.after(1), EXPOSED_C_PATH.after(2)),
                note='Illustrative DNA copy of the converted U.' if 'U' in part.top else part.note)
        for part in converted_insert
    ]
    scene = Scene.duplex([
        Segment('P5', P5, inferred=True),
        Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I5),
        Segment('Read 1 side', TRUSEQ_READ1, inferred=True),
        *amplified_insert,
        tail,
        Segment('Read 2 side', CANONICAL_ARM_READ2, inferred=True),
        Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
        Segment('P7 complement', P7_RC, inferred=True),
    ], label='INFERRED — xGen indexed library with variable Adaptase tail')
    scene.note('top', 'IDT Appendix C gives the completed adapter regions; index members are not reported.')
    return scene


PAGE_FILE = 'ssgap-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    start = graph.materials['library_input_selected']
    workflow = Workflow(MolecularState('Bisulfite-treated IP DNA with uracil at exposed cytosines',
                                       tuple(start.state.rows())), track_graph=False)
    for material, title in (
        ('adaptase_product', 'INFERRED — tail the original strand and attach R2 Stubby'),
        ('adaptase_extension_product', 'INFERRED — extend the complementary copy'),
        ('ligate_r1_product', 'INFERRED — attach R1 Stubby to the copy'),
        ('library', 'INFERRED — add indexes and flow-cell ends by PCR'),
    ):
        workflow.react(title, graph.materials[material].state.rows())
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return '\n'.join((
        head('ssGap-seq'),
        f'<main class="wrap"{complete}><h1>ssGap-seq</h1>',
        '<p><a href="01_ssgap-seq.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>RecA-bound chromatin from crosslinked <i>E. coli</i> is immunoprecipitated and treated '
        'with bisulfite without denaturation, so cytosines in single-stranded gaps become uracil '
        'while duplex DNA is largely protected. The recovered single strands are made into an '
        'xGen Methyl-Seq (Adaptase) library; C-to-T runs in the reads mark the exposed DNA.</p>',
        info('INFERRED: the Stubby adapters and indexing primers are drawn as the TruSeq-type '
             'sequences IDT prints for the completed xGen library (Appendix C). The Adaptase tail '
             'is a low-complexity tail of about 8 bases whose bases are not disclosed, and the index '
             'members are not reported.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From converted DNA to the sequencing library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full IP, conversion and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        SequencingReadout('library', caption='INFERRED — xGen library with TruSeq read primers',
                          note='Paired 150-base reads on a MiniSeq. Read 1 reads into the converted '
                               'insert; Read 2 starts with the Adaptase tail. The study trimmed 25 nt '
                               'from the 5′ end and 20 nt from the 3′ end before mapping.').render(graph),
        '<details><summary>Archive evidence and read handling</summary>',
        info(graph.sequencing['library'].limitation),
        '</details>',
        '</main>',
    ))


def protocol_graph():
    b=B('ssGap-seq selectedchickenantiRecAcomponent','PublishedPMC10287960Methods59–85; publishedSI FigS1. Main200–300bp/actualRNase dose selected; SI300–500bp/.2mgml differencesretained. No wholehistoricalkitconstructorinheritance.','Source40mlOD~.5MG1655Ecoli cellcomponent, non-UV selectedbranch; genotype/proteinvariantsnotextrapolated');g=b.g
    b.op('crosslink','Source1percentformaldehyde10minRT',S.CROSS_LINKING,(b.cond('formaldehyde','Source1percentformaldehyde'),))
    b.op('quench','Source125mMglycine10minRT',S.QUENCHING,(b.cond('glycine','Source125mMglycine'),))
    b.clean('cell_wash','Source2xicecoldTBSwash/pelletstored−80C')
    b.op('resuspend', 'Resuspend the crosslinked pellet in 2 mL ChIP lysis buffer',
         S.GENERIC, (b.cond('lysis_conditions', 'Source20mMTris8/150mMNaCl/1mMEDTA/'
                            '1percentTriton/1percentdeoxycholate/2xproteaseinhibitors'),),
         product='Whole pellet suspension before sonication and clarification')
    b.op('sonicate','SourceCovarisS2main200–300bp; SI FigS1states300–500bp, notnormalized',S.FRAGMENTATION,(b.cond('covaris','Source8x60s20percentdutyintensity8/200cyclesburst5–8C'),))
    sup=g.product('clarified_lysate','Sourcesupernatant afterinsolubleremoval',K.MOLECULAR);pel=g.product('clarify_pellet','Sourceinsolublepellet',K.MOLECULAR);g.react('clarify','Source16000g5min4C',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('centrifuge','Sourcecentrifugation')),(sup,pel));g.mark_terminal(Terminal(pel.id,Disposition.UNRESOLVED,'Separatedpelletlaterfateunassigned'));b.x=sup
    b.split('lysate_aliquot','Source250ullysateselectedfrom~2mlclarifiedstock',[('selected','Source250ullysate',None),('rest','Untransferredclarifiedlysatestock; actualvolumelossunassigned',Disposition.UNRESOLVED)])
    b.op('antibody_bind','Source250ullysisbuffer+5ulchickenantiRecA4Covernight',S.BINDING,(b.stock('antibody','SourcephysicalchickenantiRecAprotein5ul',K.MOLECULAR,R.STRUCTURAL),b.cond('antibody_conditions','Source250ullysisbuffer/overnight4C')))
    resin = g.input('preciphen_raw', 'PrecipHen agarose stock for chicken anti-RecA capture',
                    K.MOLECULAR)
    washed_resin = g.product('preciphen', '100 µL source prewashed PrecipHen resin', K.SELECTION)
    resin_wash = g.product('preciphen_wash', 'Separated resin prewash fraction', K.WASTE)
    g.react('prewash_preciphen', 'Prewash the PrecipHen resin with ChIP lysis buffer',
            S.CLEANUP, ((resin, R.TEMPLATE),
                        b.cond('preciphen_wash_buffer', 'Source ChIP lysis buffer')),
            (washed_resin, resin_wash))
    g.discard(resin_wash, 'Resin prewash separated before capture')
    target = Scene()
    local_cytosine = Segment('Illustrative exposed cytosine', EXPOSED_C_PATH.after(0), inferred=True)
    genomic_window = (
        Segment('Unassigned genomic flank', 'X' * 12, placeholder=True),
        local_cytosine,
        Segment('Opposite unassigned genomic flank', 'X' * 11, placeholder=True),
    )
    target.strand('native DNA', genomic_window,
                  label='Selected single-stranded interval in crosslinked chromatin')
    b.capture('ip', 'Incubate with the prewashed PrecipHen resin for 2 h at room temperature',
              ((washed_resin, R.SELECTION),), state=target)
    b.clean('ip_wash','Source2x1mleachlysis/highsalt500mMNaCl/LiCl250mM/TE; retainbeads')
    eluates=[]
    for i in [1,2]:
        e=g.product('eluate'+str(i),'Source250uleluate'+str(i),K.MOLECULAR,state=target);r=g.product('resin'+str(i),'Sourcepostelutionresin/residualmixture',K.MOLECULAR,state=target);g.react('elute'+str(i),'Source250ul.1MNaHCO3/1percentSDS5min',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('elution_conditions'+str(i),'Sourceelutionbuffer')),(e,r));eluates.append(e);b.x=r
    g.mark_terminal(Terminal(b.x.id,Disposition.UNRESOLVED,'Post-secondelutionresinfateunassigned'))
    pool=g.product('eluate_pool','Actual500ulcombinedtwoeluates',K.MOLECULAR,state=target);g.react('pool_eluates','Sourcepooltwo250uleluates',S.POOL,tuple((x,R.TEMPLATE)for x in eluates),(pool,));b.x=pool
    ip_source = 'Published PMC10287960 Immunoprecipitation, line 73'
    b.clean('ip_filter', 'Retain the pooled IP chromatin on the Amicon filter',
            source=ip_source)
    b.clean('ip_buffer_exchange', 'Remove residual elution buffer on the Bio-Spin P6 column',
            source=ip_source)
    b.op('bisulfite','Sourceadd460ul5Mbisulfite/20mMhydroquinone37C18hNONdenaturing',S.CHEMICAL_CONVERSION,(b.cond('bisulfite_solution','Fresh5Mstock/20mMhydroquinone addedsolution; finaldilutionnotcalled5M'),),product='Sourcecrosslinkedchromatin withC→UconversionenrichedinssDNA; dsDNAconversion/background/unconvertedclassespersist. ChemicalU, notreportedT.')
    b.clean('bisulfite_wash','SourceAmicon10kfourwaterwashesBEFOREdesulphonation')
    converted = Scene()
    converted.strand('converted DNA', (
        genomic_window[0],
        replace(local_cytosine, name='Illustrative converted cytosine', top=EXPOSED_C_PATH.after(1),
                note='Physical uracil after desulphonation. Actual conversion sites are unassigned.'),
        genomic_window[2],
    ), label='Selected converted strand in the retained preparation')
    b.op('desulphonate','Source.3MNaOH20minRTdesulphonation',S.CHEMICAL_CONVERSION,(b.cond('naoh','Source.3MNaOH'),),product='SourceconvertedDNAchromatin/unconvertedclasses; no3end/wholeproductinference', state=converted)
    bisulfite_source = 'Published PMC10287960 Non-denaturing bisulfite treatment, line 77'
    b.clean('post_naoh_filter', 'Remove NaOH with the Amicon filter and TE washes',
            source=bisulfite_source)
    b.clean('post_naoh', 'Exchange the retained chromatin into Tris on a Bio-Spin P6 column',
            source=bisulfite_source)
    b.op('rnase','Source1ul10ugulRNaseA37C10min; SI FigS1 insteadlabels.2mgml',S.DIGESTION,(b.stock('rnase_enzyme','SourceRNaseA10ugactualaddition; incubationvolumeunassigned'),), state=converted)
    b.op('reverse_crosslink','Source200ultotal/PK.25mgml/1percentSDS65C4h',S.DEPROTEINIZATION,(b.stock('pk','SourceProteinaseK'),b.cond('reverse_conditions','SourceSDS65C4hthermalreversecrosslink+proteinasecompoundboundary')),product='Sourceproteolyzed/reversecrosslinkedconvertedDNAwithresidualproteins; completecrosslinkreversalnotassumed', state=converted)
    b.capture('dna_column_bind', 'INFERRED — bind bisulfite-treated IP DNA to Monarch silica',
              (b.stock('dna_cleanup_matrix', 'Monarch PCR & DNA Cleanup silica matrix',
                       K.SELECTION,R.SELECTION),
               b.cond('dna_binding_buffer', 'Kit binding buffer; study preparation and amount unassigned')))
    b.clean('dna_column_wash', 'INFERRED — wash bound IP DNA on the Monarch column')
    b.clean('dna_cleanup', 'Recover IP DNA in source 20 µl EB (10 mM Tris, pH 8.5)')
    b.split('library_input','Source10ulof20ulIPDNAselectedforlibrary',[('selected','Source10ullibraryinput',None),('rest','SourceuntransferredIPDNAstock',Disposition.UNRESOLVED)])
    xgen_source = ('IDT xGen Methyl-Seq DNA Library Prep Kit RUO21-0492_004 (07/23), '
                   'Figure 1, pp. 14–16 and Appendix C')
    r2 = b.stock('adaptase_preparation', 'R2 Stubby adapter contribution in the vendor Adaptase reaction',
                 K.ADAPTER, R.STRUCTURAL, inferred=True, source=xgen_source)
    b.op('adaptase', 'INFERRED kit reference — tail the original and attach the R2 adapter',
         S.ADAPTER_ATTACHMENT, (r2,), state=adapted_precursor('r2', b.x.state))
    b.op('adaptase_extension', 'INFERRED kit reference — extend the complementary copy',
         S.EXTENSION, (
             b.stock('extension_oligo', 'Vendor extension primer; order unresolved',
                     K.OLIGO, R.STRUCTURAL, inferred=True, source=xgen_source),
             b.stock('extension_enzyme', 'Vendor extension enzyme', inferred=True,
                     source=xgen_source),
         ), state=adapted_precursor('copy', b.x.state))
    b.clean('xgen_extension_cleanup',
            'INFERRED kit reference — recover copied DNA after extension',
            source=xgen_source)
    r1_stock = Scene()
    r1_stock.strand('R1 Stubby stock', [
        R1_STUBBY,
    ])
    r1 = b.stock('r1_stubby', 'R1 Stubby adapter contribution', K.ADAPTER, R.STRUCTURAL,
                 inferred=True, state=r1_stock, source=xgen_source)
    b.op('ligate_r1', 'INFERRED kit reference — ligate R1 Stubby to the copied strand',
         S.LIGATION, (
             r1, b.stock('r1_ligase', 'Vendor R1 ligation enzyme', inferred=True,
                          source=xgen_source),
         ), geometry=AdapterLigationGeometry.unavailable(
             'The matching kit diagram establishes the acceptor strand. '
             'Exact covalent end geometry and study oligo orders remain open.', b.x.state, r1[0].state),
         state=adapted_precursor('r1', b.x.state))
    b.clean('xgen_ligation_cleanup',
            'INFERRED kit reference — recover ligation products before indexing',
            source=xgen_source)
    g.declare_reviewed_scope(
        ('adaptase', 'adaptase_preparation', 'adaptase_extension', 'extension_oligo',
         'extension_enzyme', 'xgen_extension_cleanup', 'xgen_extension_cleanup_condition',
         'ligate_r1', 'r1_stubby', 'r1_ligase', 'xgen_ligation_cleanup',
         'xgen_ligation_cleanup_condition'),
        xgen_source + '; conditional reagent-family reference only',
    )
    st=g.input('pcr_preparation','SourcehistoricalxGen16cyclepreparedPCRreaction',K.MOLECULAR);cat=g.product('pcr_catalyst','PCRcatalystcomponentofsamehistoricalreaction',K.CATALYST);nt=g.product('pcr_nt','PCRnucleotidesofsamepreparedreaction',K.MOLECULAR);f=g.product('pcr_f','xGen UDI i5 indexing primer (P5, i5, Read 1 site; inferred)',K.OLIGO,state=index_primer_scene('i5'),inferred=True);r=g.product('pcr_r','xGen UDI i7 indexing primer (P7, i7, Read 2 site; inferred)',K.OLIGO,state=index_primer_scene('i7'),inferred=True);g.react('pcr_components','RepresentonesourcepreparedPCRstock; no freshspecificenzyme/NTdoseinferred',S.GENERIC,((st,R.TEMPLATE),),(cat,nt,f,r),changes_molecule=False)
    pcr_program = g.input('pcr_program', '16 published library amplification cycles; individual holds unassigned',
                          K.CONDITION, source='Published PMC10287960 Library preparation, line 85')
    precursor = b.x.state
    template = Construct([*complement_segments([R1_STUBBY]), *precursor.strands['parent'].segs],
                         name='R1/R2 Stubby-adapted converted strand')
    b.op('pcr','Add indexes and flow-cell ends with xGen UDI primers',S.PCR,((cat,R.CATALYST),(nt,R.STRUCTURAL),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pcr_program,R.CONDITION)),geometry=PCRGeometry.exact(
            template, PCRPrimer('xGen i5 primer', I5_PRIMER, 20, inferred=True),
            PCRPrimer('xGen i7 primer', I7_PRIMER, 20, inferred=True),
            statement='The indexing primers prime on the R1 and R2 Stubby sites and complete the '
                      'TruSeq-type adapters printed in IDT Appendix C.'),
         state=amplified_library(b.x.state))
    g.declare_reviewed_scope((pcr_program.id, 'pcr'),
                             'Published PMC10287960 Library preparation, line 85; native contacts open.')
    b.clean('spri1','SourcefirstSPRIpurificationround');b.clean('spri2','SourcesecondSPRIpurificationround')
    assay_source = 'Published PMC10287960 Library preparation, line 85'
    production = g.product('library_qc_production', 'Quantified library stock retained for sequencing',
                            K.MOLECULAR, state=b.x.state)
    qubit = g.product('library_qc_qubit', 'Separate Qubit aliquot', K.QC, state=b.x.state)
    qpcr = g.product('library_qc_qpcr', 'Separate qPCR aliquot', K.QC, state=b.x.state)
    g.react('library_qc', 'Allocate purified library for quantification',
            S.SPLIT, ((b.x, R.TEMPLATE),), (production, qubit, qpcr),
            changes_molecule=False, source=assay_source)
    for key, aliquot, label in (('qubit', qubit, 'Qubit'), ('qpcr', qpcr, 'qPCR')):
        assay = g.input(key + '_assay', label + ' library quantification', K.CONDITION,
                        source=assay_source)
        observed = g.product(key + '_measurement', f'{label} quantification result', K.QC)
        g.react('measure_' + key, f'Quantify the separate library aliquot by {label}',
                S.GENERIC, ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (observed,),
                changes_molecule=False, source=assay_source)
        g.mark_terminal(Terminal(observed.id, Disposition.QC, 'Independent analytical material.'))
        g.declare_reviewed_scope((assay.id, 'measure_' + key), assay_source)
    g.declare_reviewed_scope(('library_qc',), assay_source)
    b.x = production
    b.split('loading','Selectedsequencingaliquot/remainder; amountunassigned',[('selected','Sourceproductionloadingaliquot',None),('rest','Untransferredfinishedlibrarystock',Disposition.UNRESOLVED)])
    run_source = 'Published PMC10287960 Library preparation, line 85'
    instrument = g.input('miniseq_mid', 'Illumina MiniSeq, 300-cycle Mid Output kit',
                         K.CONDITION, source=run_source)
    lib = g.product('library', 'Selected ssGap-seq library submitted to the MiniSeq',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the selected library to the MiniSeq', S.GENERIC,
            ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'load', lib.id), run_source)
    final = Construct(lib.state.strands['top'].segs, name='INFERRED — xGen Methyl-Seq library')
    g.sequence(lib, SequencingPlan(
        library=final, primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['I2'],
                                 sp.mismatching(sp.TRUSEQ['R2'], 'its 3′-terminal T lies opposite the last '
                                                'Adaptase tail base, which IDT does not disclose')),
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The published MiniSeq Methods give paired 150-base reads. SRA SRR21953825 matches '
                   'the log-phase MG1655 RecA replicate and reports 1,215,362 spots. Its mate means '
                   'are 150.64 and 150.68 bases, with nonzero length variation. The xGen guide places '
                   'Adaptase tail sequence at the start of raw Read 2. Historical indexes, exact '
                   'primer contacts and the molecular identity of discarded sequence remain open. The study '
                   'reports downstream CLC trimming of 25 nt from the 5′ end and 20 nt from the 3′ end '
                   'before retaining reads 101–105 nt long. The processing offsets leave the adapter '
                   'boundaries unassigned.'))
    g.annotate(SourceDiscrepancy(
        'sonicate', 'Shearing range',
        (SourceClaim('Published Methods, Chromatin shearing by sonication', '200–300 bp'),
         SourceClaim('Published Supplementary Figure S1', '300–500 bp')),
        'Use the detailed Methods value for the selected preparation.',
        'The figure independently summarizes the workflow.',
        'The exact native fragment distribution is open.'))
    g.annotate(SourceDiscrepancy(
        'rnase', 'RNase A quantity',
        (SourceClaim('Published Methods, Reverse crosslinking and purification of IP DNA', '1 µL of 10 µg/µL'),
         SourceClaim('Published Supplementary Figure S1', '0.2 mg/mL')),
        'Retain the detailed Methods addition.',
        'The figure and prose specify different quantities and the incubation volume is open.',
        'Their relationship and the actual final concentration remain unassigned.'))
    g.declare_reviewed_scope(
        ('source', 'antibody', 'antibody_bind', 'antibody_conditions', 'ip', 'ip_wash',
         'ip_wash_condition', 'preciphen_raw', 'preciphen_wash_buffer', 'prewash_preciphen',
         'elute1', 'elute2', 'elution_conditions1', 'elution_conditions2', 'pool_eluates',
         'ip_filter', 'ip_filter_condition', 'ip_buffer_exchange', 'ip_buffer_exchange_condition'),
        ip_source)
    g.declare_reviewed_scope(
        ('bisulfite', 'bisulfite_solution', 'bisulfite_wash', 'bisulfite_wash_condition',
         'desulphonate', 'naoh', 'post_naoh_filter', 'post_naoh_filter_condition',
         'post_naoh', 'post_naoh_condition'), bisulfite_source)
    g.declare_reviewed_scope(
        ('centrifuge', 'resuspend', 'crosslink', 'formaldehyde', 'quench', 'glycine',
         'cell_wash', 'cell_wash_condition', 'lysis_conditions', 'sonicate', 'covaris',
         'clarify', 'lysate_aliquot'),
        'Published PMC10287960 Preparation for immunoprecipitation and Chromatin shearing, lines 57–73.')
    g.declare_reviewed_scope(
        ('rnase', 'rnase_enzyme', 'reverse_crosslink', 'reverse_conditions', 'pk',
         'dna_column_bind', 'dna_cleanup_matrix', 'dna_binding_buffer', 'dna_column_wash',
         'dna_column_wash_condition', 'dna_cleanup', 'dna_cleanup_condition'),
        'Published PMC10287960 Reverse crosslinking and purification of IP DNA, line 81. '
        'The Monarch recovery is shown as a regional kit reference.')
    g.declare_reviewed_scope(
        ('library_input', 'pcr_preparation', 'pcr_components', 'spri1', 'spri1_condition',
         'spri2', 'spri2_condition', 'loading'),
        'Published PMC10287960 Library preparation, line 85 and named xGen kit.')
    g.add_source_item(SourceItem(
        'source_differences', 'Methods and Supplementary Figure S1 shearing and RNase differences',
        'Published PMC10287960 Methods lines 69 and 81 and Supplementary Figure S1.'))
    g.cover_source_item(SourceCoverage(
        'source_differences', 'modelled', 'sonicate',
        'The distinct reported shearing ranges and RNase additions remain separate in the source discrepancies.'))
    g.add_source_item(SourceItem(
        'historical_native_contacts', 'Study-specific xGen precursor adapter and indexing primer orders',
        'Published PMC10287960 line 85 and IDT RUO21-0492_004 Appendix C. '
        'The completed fixed regions are supported as a reference. Historical revision and native '
        'Stubby lengths, ligation end chemistry, occupied PCR sites and index values remain open.'))
    g.cover_source_item(SourceCoverage('historical_native_contacts', 'modelled', 'pcr'))
    g.declare_reviewed_scope(tuple(b.moved), 'Published PMC10287960 Methods lines 57–81; step conditions as printed')
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('BisulfiteBEFOREproteinase',g.steps['bisulfite'].inputs[0].material,'ip_buffer_exchange_kept');c('RNaseAFTERconversionworkup',g.steps['rnase'].inputs[0].material,'post_naoh_kept');c('PKAFTERrnase',g.steps['reverse_crosslink'].inputs[0].material,'rnase_product');c('NoDNApurificationbeforebisulfite',g.steps['dna_column_bind'].inputs[0].material,'reverse_crosslink_product');c('Secondelutionusesretainedresin',g.steps['elute2'].inputs[0].material,'resin1');c('Pooltwoproducedeluates',len(g.steps['pool_eluates'].inputs),2);c('Kitonlyselected10ul',g.steps['adaptase'].inputs[0].material,'library_input_selected');c('Noautomatedsecondbisulfite',sum(s.kind==S.CHEMICAL_CONVERSION and s.id=='bisulfite'for s in g.steps.values()),1);c('PCRnucleotidesfrompreparedstock',g.producer_of('pcr_nt').id,'pcr_components');c('LibraryQCnotwholeproduction',g.steps['loading'].inputs[0].material,'library_qc_production');c('Antibodyaddedonce',sum(any(p.material=='antibody'for p in s.inputs)for s in g.steps.values()),1);c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c('Preconversion buffer exchange takes the filter retentate',
      g.steps['ip_buffer_exchange'].inputs[0].material, 'ip_filter_kept')
    c('Postdesulphonation buffer exchange takes the filter retentate',
      g.steps['post_naoh'].inputs[0].material, 'post_naoh_filter_kept')
    converted = g.materials['library_input_selected'].state.strands['converted DNA'].segs
    c('Adaptase retains the converted original from the selected input',
      tuple(g.materials['adaptase_product'].state.strands['parent'].segs[:-2]), tuple(converted))
    p5, i5, r1, *insert, tail, r2, i7, p7 = g.materials['library'].state.strands['top'].segs
    c('Completed kit reference carries the fixed ordered read and flow-cell intervals',
      (p5.top, r1.top, r2.top, p7.top), (P5, TRUSEQ_READ1, CANONICAL_ARM_READ2, P7_RC))
    c('The Adaptase tail remains immediately on the Read 2 side of the insert',
      (insert[-1].name, tail.name, i5.placeholder, i7.placeholder),
      (converted[-1].name, 'Adaptase tail', True, True))
    c('The illustrated exposed cytosine is physical U before amplification and T in the library',
      (converted[1].top, insert[1].top), ('U', 'T'))
    c.report()
if __name__=='__main__':selftest()
