"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, panel, workflow_from_protocol_graph, workflow_panel
from page import head,info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,extra_inputs=()):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION))+tuple(extra_inputs),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',
                  K.MOLECULAR,state=x.state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out




def qc(g,key,x,label):
    keep=g.product(key+'_retained','Sourceproductionremainder; analyticalaliquotamountnotinvented',
                   K.MOLECULAR,state=x.state);test=g.product(key+'_assay','Separateanalyticalaliquotforthe sourceassay',K.QC)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(keep,test));g.mark_terminal(Terminal(test.id,Disposition.QC,'Analyticalmaterialdoesnotbecomethepreparativesequencingtemplate.'));return keep

def index_pcr(g, key, x, cycles, *, commercial):
    forward_label = 'i5 indexing primer family; selected member unresolved'
    reverse_label = 'i7 indexing primer family; selected member unresolved'
    if commercial:
        primer_mix = g.input(key+'_primer_mix', 'Combined i5/i7 indexing primer allocation', K.MOLECULAR)
        f = g.product(key+'_f', forward_label, K.OLIGO)
        r = g.product(key+'_r', reverse_label, K.OLIGO)
        g.react(key+'_primer_components', 'Track the i5 and i7 components of the same primer addition',
                S.GENERIC, ((primer_mix, R.STRUCTURAL),), (f, r), changes_molecule=False,
                source='Published Supplementary Note, Indexing PCR')
    else:
        f = g.input(key+'_f', 'IDT '+forward_label, K.OLIGO)
        r = g.input(key+'_r', 'IDT '+reverse_label, K.OLIGO)
    master = g.input(key+'_master','KAPA Uracil+ ReadyMix; SI specifies 25 µL, optimized allocation open',
                     K.MOLECULAR)
    cat=g.product(key+'_enzyme','Polymerase component from same actual KAPA ReadyMix allocation',K.CATALYST)
    nt=g.product(key+'_nt','Nucleotide component from same actual KAPA ReadyMix allocation; exact formulation unassigned',K.MOLECULAR)
    buffer=g.product(key+'_buffer','Buffer component from same actual KAPA ReadyMix allocation; exact formulation unassigned',K.CONDITION)
    g.react(key+'_components','Expose actual ReadyMix components, not physical separation or fresh stocks',S.GENERIC,((master,R.STRUCTURAL),),(cat,nt,buffer),changes_molecule=False)
    indexed_state = deaminated_template()
    indexed_state.strand('indexed_copies', [
        Segment('Indexed DNA copies', '[indexed copies; primer bodies and genomic intervals unassigned]',
                placeholder=True),
    ], label='New DNA classes distinct from possibly co-carried input templates')
    y=g.product(key+'_product','SourcePCRcopiesplusoriginaltemplates/unextendedprimersandreactionremnants; exactbackbonesunassembled',
                K.MOLECULAR,state=indexed_state,inferred=True)
    primer_limit = ('The selected members of the combined commercial indexing allocation remain open.'
                    if commercial else 'The selected orders of the separately named IDT primer families remain open.')
    g.react(key,'Index the retained deaminated DNA by PCR',S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.STRUCTURAL),(buffer,R.CONDITION),(cycles,R.CONDITION)),(y,),geometry=PCRGeometry.unavailable(
        x.state, reason='The retained original strand has adapter-derived ends. Exact 5pyC '
                        'orders, index primer footprints and strand associations at PCR entry remain open. '
                        + primer_limit), source='Published Supplementary Note, Indexing PCR' if commercial
        else 'Published Methods, optimized DM-seq library preparation');return y

SOURCE='AssociatedPMC10763687 optimizedMethods199/GBMacquisition227; publishedMOESM1 Table1renderedp2 anddetailedprocedure572–800; DOI10.1038/s41589-023-01318-1. Main50µlA3A andSIcommercial100µlformamidebranchesdistinct.'
COPY_WRITTEN='GA/5mC/TGGAGTT/5mC/AGA/5mC/GTGTG/5mC/T/5mC/TT/5mC/GAT/5mC/'
COPY_BODY=COPY_WRITTEN.replace('/5mC/','C')
@dataclass(frozen=True)
class ModifiedDNA:
    sequence:str
    marks:tuple=()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGTU'):raise ValueError('explicitDNA nucleobasesrequired')
        if len(dict(self.marks))!=len(self.marks) or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' or mark not in {'5mC','5hmC','5gmC','5cxmC','5pyC'} for i,mark in self.marks):raise ValueError('namedmodifiedcytosinepositionsrequired')
    def glucosylate_selected(self):return replace(self,marks=tuple((i,'5gmC' if m=='5hmC' else m) for i,m in self.marks))
    def carboxymethylate_selected(self,positions):
        marks=dict(self.marks)
        for i in positions:
            if type(i)is not int or i<0 or self.sequence[i:i+2]!='CG' or i in marks:raise ValueError('selectednativeunmodifiedCpGrequired; notsynthetic5mC orotherCcontext')
            marks[i]='5cxmC'
        return replace(self,marks=tuple(sorted(marks.items())))
    def deaminate_selected(self):
        marks=dict(self.marks);seq=list(self.sequence);retained=[]
        for i,b in enumerate(seq):
            if b!='C':continue
            m=marks.get(i)
            if m=='5hmC':raise ValueError('unprotected5hmC fate not assigned bythisselectedclass')
            if m=='5mC':seq[i]='T'
            elif m is None:seq[i]='U'
            else:retained.append((i,m))
        return ModifiedDNA(''.join(seq),tuple(retained))
    def copied_insert_reference(self):
        # Sequence relation only: fullBst product also includesactualmethylatedprimer.
        from chemdraw import revcomp
        seq=revcomp(self.sequence.replace('U','T'));return ModifiedDNA(seq,tuple((i,'5mC') for i,b in enumerate(seq) if b=='C'))

def copy_primer():
    sc=Scene();sc.strand('copy_primer',[Segment('v2',COPY_BODY,note='EveryCexplicitlywritten/5mC/inpublishedTable1; DNAprimer, notnativegenomicmethylation')]);return sc

PAGE_FILE = "dm-seq.html"


def copied_strand_preview():
    primer = copy_primer().strands["copy_primer"].segs[0]
    copied = Segment("Copied genomic sequence", "X" * 30, placeholder=True,
                     note="Synthetic 5mC at incorporated cytosines")
    state = Scene()
    state.strand("copy", [primer, copied], label="New copy from published v2 primer")
    state.junction("copy", primer.name, copied.name, "Inferred extension boundary")
    state.strand("originals", [Segment("original DNA", "[independent original DNA]",
                                       placeholder=True)], label="Original strand classes")
    return state


def deaminated_template():
    """Track a continuous original DNA strand through the two post-deamination allocations."""
    state = Scene()
    adapter_5 = Segment("Retained 5′ adapter arm", "[5pyC adapter arm]", placeholder=True)
    genomic = Segment("Deaminated genomic interval", "[partially deaminated DNA]", placeholder=True,
                      note="Selected original strand. Unprotected C can become dU and 5mC can "
                           "become dT. Protected cytosines can remain modified.")
    adapter_3 = Segment("Retained 3′ adapter arm", "[5pyC adapter arm]", placeholder=True)
    state.strand("original", (adapter_5, genomic, adapter_3),
                 label="Representative original adapter-bearing strand")
    state.junction("original", adapter_5.name, genomic.name, "Adapter-to-genomic boundary")
    state.junction("original", genomic.name, adapter_3.name, "Genomic-to-adapter boundary")
    state.strand("copy_pool", (Segment("Other DNA classes", "[copy-derived and residual DNA]",
                                       placeholder=True),),
                 label="Other DNA classes; strand associations unassigned")
    return state


def render_page():
    from seqprimers import read_spec, read_spec_table

    title = "DM-Seq — private glioblastoma library preview"
    graph = protocol_graph()
    plan = graph.sequencing["submitted_gbm_library"]
    states = graph.materials
    precursor = states["copied"]
    route = Workflow(MolecularState(precursor.label, tuple(precursor.state.rows())),
                     track_graph=False)
    route.react("Recover the converted original DNA for indexing",
                states["qpcr_retained"].state.rows(),
                name="Adapter-bearing original alongside other carried DNA classes",
                note="The methylated copy is separate from the original DNA that carries the readout.")
    route.react("Add sample index regions to the retained DNA",
                states["index_pcr_product"].state.rows(),
                name="Indexed product class and possibly co-carried input DNA",
                note="The selected index members and occupied primer sites remain unresolved.")
    route.react("Recover and submit the library",
                states["submitted_gbm_library"].state.rows(),
                name="Recovered sequencing library",
                note="The concentration and size checks use separate material.")
    return "\n".join((
        head(title), '<main class="wrap">', f"<h1>{title}</h1>",
        '<p class="research-notes"><a href="01_dm_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The glioblastoma library used one 75-base genomic read. In the '
        'original-strand orientation, T at a CpG is the DM-Seq 5mC signal. '
        'Protected unmodified CpG cytosines and protected 5hmC read as C. '
        'The study’s actual index members and acquired index cycles remain open.</p>',
        panel(states["submitted_gbm_library"].state.rows(),
              caption="Regional indexing product with native primer geometry unresolved"),
        '<h2>From the recovered DNA to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Read assignment and acquisition evidence</summary>',
        read_spec_table((
            read_spec("Read 1", plan.read_lengths["Read 1"],
                      plan.read_uses["Read 1"], "include"),
        ), plan.limitation),
        '</details>',
        '<details><summary>Full molecular preparation and source limits</summary>',
        info("The new copy retains the published methylated v2 primer. The joined "
             "genomic sequence, custom adapter-side ligation geometry and final PCR remain unresolved."),
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_gbm_library")),
        '</details>',
        "<details><summary>Analytical qPCR for the indexing cycle count</summary>",
        info("The detailed guide uses a separate aliquot to estimate the half-maximum cycle. "
             "The resulting decision informs indexing of the retained sample."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "qpcr_result", stop_steps={"qpcr"}), reference=True),
        "</details>",
        "</main>",
    ))


def graph_for_branch(branch='optimized_gbm'):
    if branch not in {'optimized_gbm','si_commercial'}:raise ValueError('sourceoptimizedGBMorSIcommercialalternativebranchrequired')
    g=ProtocolGraph('DM-Seq — '+branch,authority=SOURCE,representation='published_instance')
    x=g.input('genomic','SourceextractedgenomicDNA; originalcytosinemodificationsnotinstantiated',K.MOLECULAR,primary=True)
    spike=g.input('spikes','SourceextractedunmethylatedpUC19/CpGmethylatedlambda/T4hmC DNAcontrolmix; targetoccupancymeasurednotassumedperfect',K.MOLECULAR);y=g.product('spiked','SourceDNA/controlmixture; independentgenomicDNA speciesnotonecovalentstrand',K.MOLECULAR)
    g.react('spike','Source1:100controlmix:genomicDNA massratio',S.GENERIC,((x,R.TEMPLATE),(spike,R.SPIKE_IN)),(y,),changes_molecule=False);x=y
    x=op(g,'shear',x,'SourceCovarisshearing; detailedSI~550bp example',S.FRAGMENTATION)
    x=cleanup(g,'shear_clean',x,'Source1.2xSPRI')
    x=qc(g,'input_qubit',x,'SourceanalyticalQubitquantification')
    g.declare_reviewed_scope(
        ('genomic', 'spikes', 'spike', 'shear_stock', 'shear',
         'shear_clean_condition', 'shear_clean', 'input_qubit'),
        'Published MOESM1 Supplementary Note, input fragmentation and recovery; '
        'associated manuscript Tumor DNA and Spike-In Controls for the GBM input scope',
    )
    end_prep_source = 'Published MOESM1 Supplementary Note, End-Repair DNA'
    host_insert = Segment('Human genomic DNA insert', 'N' * 12, placeholder=True)
    end_prep = dA_tailed_scene(
        EndPreparedDuplex((host_insert,)),
        label='Representative host DNA after end repair and dA-tailing')
    end_buffer = g.input('endprep_buffer', 'NEBNext Ultra II End Prep Reaction Buffer',
                         K.CONDITION, source=end_prep_source)
    end_program = g.input('endprep_program', '20 °C for 30 min then 65 °C for 30 min',
                          K.CONDITION, source=end_prep_source)
    x=op(g,'endprep',x,'Repair DNA ends and add 3′ dA with NEBNext Ultra II End Prep',S.END_REPAIR,
         reagent='NEBNext Ultra II End Prep Enzyme Mix (E7546S)',catalyst=True,
         extra_inputs=((end_buffer, R.CONDITION), (end_program, R.CONDITION)),
         state=end_prep,
         product='End-prep mixture; representative host duplex shown with 5′ phosphates and 3′ dA overhangs')
    g.declare_reviewed_scope(('endprep_stock', end_buffer.id, end_program.id, 'endprep'),
                             end_prep_source)
    ligation_source = 'Published MOESM1 Supplementary Note, Ligate Illumina Y-Shaped Adapters'
    adapter_stock = g.input('adapter_stock', 'Custom 5-propynyl-C IDT xGEN adapter oligos',
                            K.ADAPTER, state=scene('Stock adapter strands and terminal geometry unresolved'),
                            source=ligation_source)
    annealing = g.input('adapter_annealing_program', 'Source adapter annealing program',
                        K.CONDITION, source=ligation_source)
    adapter = g.product('adapter', 'Annealed custom 5-propynyl-C Y-adapter stock',
                        K.ADAPTER, state=scene('Annealed Y adapter; actual strand pairing unassigned'))
    g.react('anneal_adapters', 'Anneal the custom 5-propynyl-C adapter stock before ligation',
            S.THERMAL_TREATMENT, ((adapter_stock, R.TEMPLATE), (annealing, R.CONDITION)),
            (adapter,), source=ligation_source)
    g.declare_reviewed_scope((adapter_stock.id, annealing.id, 'anneal_adapters'), ligation_source)
    cat = g.input('ligase', 'Source Ultra II Ligation Master Mix', K.CATALYST)
    enhancer = g.input('ligation_enhancer', 'Source separately added NEBNext Ligation Enhancer',
                       K.CONDITION, source=ligation_source)
    ligation_view = dA_tailed_scene(
        EndPreparedDuplex((host_insert,)),
        label='Possible unligated end-prepared genomic duplex')
    ligation_view.strand('adapter-bearing class',
                         [Segment('Left adapter region', '[left adapter; junction unassigned]',
                                  placeholder=True), host_insert,
                          Segment('Right adapter region', '[right adapter; junction unassigned]',
                                  placeholder=True)],
                         label='Representative strand of the adapter-bearing product class')
    y=g.product('ligated','Source adapter-bearing DNA with possible unreacted companions',
                K.MOLECULAR,state=ligation_view)
    g.react('ligate','Sourceannealed5pyCadapterligation20°C15min',S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),
            (cat,R.CATALYST),(enhancer,R.CONDITION)),(y,),geometry=AdapterLigationGeometry.unavailable(
            'Supplementary Protocol specifies E7546S, which supplies the 3′ dA-tailed, 5′ phosphorylated DNA end class. The custom adapter contact and exact ligated junction remain unresolved.',
            x.state, adapter.state), source=ligation_source)
    x=cleanup(g,'adapter_clean',y,
              'Retain the bead-bound fraction after left-sided 1.2× SPRI and elute in more than 6 µL nuclease-free water')
    x=qc(g,'ligated_qubit',x,'Qubit HS aliquot from the recovered post-ligation eluate')
    g.declare_reviewed_scope((cat.id, enhancer.id, 'ligate', 'adapter_clean_condition',
                              'adapter_clean', 'ligated_qubit'), ligation_source)
    used=g.product('copy_input','Source'+('10ng' if branch=='optimized_gbm' else '~1–10ng')+'ligatedDNAallocatedtocopyreaction',
                   K.MOLECULAR,state=x.state);rest=g.product('copy_remainder','UnallocatedligatedDNA; laterfateunassigned',
                                                            K.MOLECULAR,state=x.state);g.react('copy_allocate','Sourcecopyinputallocation',S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Sourceallocatedmassknown; noassumptionofperfectligationyieldorzero remainder.'))
    copynts=tuple(g.input('copy_'+name.lower(),'Actual source '+name+' contribution,1mM individual final concentration; no stock-packaging inference',K.MOLECULAR) for name in ('dATP','dGTP','dTTP','dmCTP'))
    primer=g.input('copy_primer','Publishedfullymethylatedcopyprimer(v2)',K.OLIGO,state=copy_primer(),chemical_state=ModifiedDNA(COPY_BODY,tuple((i,'5mC') for i,b in enumerate(COPY_BODY) if b=='C')));cat=g.input('bst','Actual source Bst largefragment8U contribution; not unoptimized Klenow',K.CATALYST);y=g.product('copied','OriginalDNAplusselectedmethylatedBstcopy-strands retainingactualv2primer andpossibleuncopied/displacedDNA/enzymes; sequencecopydoesnotpreservenativemethylation',K.MOLECULAR,state=copied_strand_preview(),inferred=True)
    g.react('copy','INFERRED — retain the v2 primer in the Bst copy after annealing and Bst extension at 65 °C for 30 min',S.EXTENSION,((used,R.TEMPLATE),(primer,R.STRUCTURAL),(cat,R.CATALYST))+tuple((n,R.STRUCTURAL) for n in copynts),(y,))
    gt=g.input('glucosylate_gt','Actual source T4betaGT10U contribution',K.CATALYST)
    sugar=g.input('glucosylate_sugar','Actual source UDPglucose40uM contribution',K.MOLECULAR)
    x=op(g,'glucosylate',y,'SourcebetaGT/UDPglucose37°C1hprotectoriginal5hmC',S.CHEMICAL_CONVERSION,reagent='Source37C1h programme and buffer conditions',product='Selected5hmC→5gmCDNA withsyntheticmCcopy/originalbiologicalmCandothercytosines/remnantsretained',extra_inputs=((gt,R.CATALYST),(sugar,R.STRUCTURAL)))
    x=op(g,'mungbean',x,'SourceMungBeanNuclease30°C30min',S.DIGESTION,reagent='SourceMungBeanNuclease; exactefficiency/enddistributionunreviewed',catalyst=True,product='SelectedcopiedDNAclassespluscleavageproducts/uncleavedDNA/reagents; noinstantremovalorperfectcopyselection')
    x=cleanup(g,'mung_clean',x,'Source1.2xSPRI')
    mt=g.input('cx_mtase','Actual optimized source MBP-M.MpeI-N374K0.5uM contribution',K.CATALYST)
    donor=g.input('cx_donor','Actual source CxSAM160uM contribution',K.MOLECULAR)
    x=op(g,'cx',x,'SourceMBP-M.MpeI-N374K/CxSAM37°Covernight;95°C5min',S.CHEMICAL_CONVERSION,reagent='Source carboxymethylation buffer and37Covernight/95C5min programme',product='SelectedoriginalunmodifiedCpGs→5cxmC; original5mCand5gmC/syntheticmCcopy/5pyCadaptersremainotherclasses; carryoverretained',extra_inputs=((mt,R.CATALYST),(donor,R.STRUCTURAL)))
    x=op(g,'pk',x,'SourceProteinaseK37°C15min',S.DEPROTEINIZATION,reagent='SourceProteinaseK',catalyst=True,product='ModifiedDNAplusproteolysisproducts/buffersuntilSPRI')
    x=cleanup(g,'pk_clean',x,'Source1.2xSPRI')
    g.declare_reviewed_scope(
        ('copy_allocate', 'copy_datp', 'copy_dgtp', 'copy_dttp', 'copy_dmctp', 'copy_primer',
         'bst', 'copy', 'glucosylate_gt', 'glucosylate_sugar', 'glucosylate_stock', 'glucosylate',
         'mungbean_stock', 'mungbean', 'mung_clean_condition', 'mung_clean',
         'cx_mtase', 'cx_donor', 'cx_stock', 'cx', 'pk_stock', 'pk',
         'pk_clean_condition', 'pk_clean'),
        'Published Optimized DM-Seq workflow and Supplementary Table 1, v2 primer; '
        'declared retained classes and reagent roles only',
    )
    deaminase=g.input('deaminase','Source commercialAPOBEC contribution; SI-specific allocation' if branch=='si_commercial' else 'Source optimized A3A contribution; dose/conditions require citedACE reference, not SIcommercialAPOBEC substitution',K.CATALYST)
    if branch=='si_commercial':
        x=op(g,'denature',x,'SourceSI20%formamide85°C10min thencoldblock',S.THERMAL_TREATMENT,reagent='Source16µlDNA+4µlformamide; coolingblocknotationreportedinsource')
        x=op(g,'deaminate',x,'SourcecommercialAPOBEC100µltotal;4°C→50°Cslowramp/hold',S.CHEMICAL_CONVERSION,product='Selectedoriginal5mC→T, unprotectedC→U;5cxmC/5gmC/5pyCretained; deaminatedsyntheticcopyandotherDNA/reagentsremainphysical',
             state=deaminated_template(),extra_inputs=((deaminase,R.CATALYST),))
    else:
        x=op(g,'denature',x,'Sourceoptimizedmain snapcoolingafterDNAdenaturation',S.THERMAL_TREATMENT,reagent='SourceoptimizedA3AconditionsperdirectACEreference; nocommercial100µlformamidemerge')
        x=op(g,'deaminate',x,'SourceoptimizedA3A50µlreactionperreference25',S.CHEMICAL_CONVERSION,product='Selectedoriginal5mC→T, unprotectedC→U;5cxmC/5gmC/5pyCretained; deaminatedsyntheticcopyandotherDNA/reagentsremainphysical',
             state=deaminated_template(),extra_inputs=((deaminase,R.CATALYST),))
    x=cleanup(g,'deamination_clean',x,'Source1.2xSPRI')
    g.declare_reviewed_scope(
        ('deamination_clean_condition', 'deamination_clean'),
        'Published Optimized DM-Seq workflow and Supplementary Note; post-conversion purification',
    )
    qpcr_source = 'Published MOESM1 Supplementary Note, qPCR steps 1–3 and Indexing PCR'
    analytical = g.product('qpcr_assay', 'Independent deaminated DNA aliquot for analytical qPCR',
                           K.QC, state=x.state)
    production = g.product('qpcr_retained', 'Deaminated DNA retained for production indexing',
                           K.MOLECULAR, state=x.state)
    g.react('qpcr', 'Withdraw the analytical template from the deaminated DNA',
            S.SPLIT, ((x, R.TEMPLATE),), (production, analytical), changes_molecule=False,
            source=qpcr_source)
    assay = g.input('qpcr_master', 'KAPA qPCR Master Mix KK4621', K.CATALYST,
                    source=qpcr_source)
    qpcr_primers = g.input('qpcr_primer_stock', 'Analytical indexing-primer allocation',
                           K.MOLECULAR, source=qpcr_source)
    qpcr_f = g.product('qpcr_forward', 'Forward role in the analytical primer allocation',
                       K.OLIGO)
    qpcr_r = g.product('qpcr_reverse', 'Reverse role in the analytical primer allocation',
                       K.OLIGO)
    g.react('qpcr_primer_components', 'Identify the two analytical primer roles',
            S.GENERIC, ((qpcr_primers, R.TEMPLATE),), (qpcr_f, qpcr_r),
            changes_molecule=False, source=qpcr_source)
    amplified = g.product('qpcr_amplified', 'Independent amplification mixture for fluorescence measurement',
                          K.MOLECULAR, inferred=True)
    g.react('qpcr_amplify', 'INFERRED from the detailed guide — amplify the analytical aliquot',
            S.PCR, ((analytical, R.TEMPLATE), (qpcr_f, R.STRUCTURAL),
                    (qpcr_r, R.STRUCTURAL), (assay, R.CATALYST)),
            (amplified,), geometry=PCRGeometry.unavailable(
                analytical.state, reason='The guide names the analytical indexing-primer allocation. '
                'Its selected orders and contacts on the retained adapter-bearing DNA remain open.'),
            source=qpcr_source)
    result = g.product('qpcr_result', 'Analytical qPCR trace with estimated half-maximum cycle',
                       K.QC)
    cycles = g.product('index_cycle_decision', 'Production cycle selection informed by the analytical trace',
                       K.CONDITION)
    g.react('qpcr_measure', 'INFERRED from the detailed guide — estimate the cycle at half-maximum fluorescence',
            S.GENERIC, ((amplified, R.TEMPLATE),), (result, cycles),
            changes_molecule=False, source=qpcr_source)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Only the cycle decision feeds production PCR.'))
    g.declare_reviewed_scope(('qpcr', 'qpcr_master', 'qpcr_primer_stock', 'qpcr_primer_components',
                              'qpcr_amplify', 'qpcr_measure'), qpcr_source)
    x=index_pcr(g,'index_pcr',production,cycles,commercial=branch=='si_commercial')
    x=cleanup(g,'pcr_clean',x,'Source0.8xSPRI')
    indexing_source = ('Published Supplementary Note, Indexing PCR; combined primer allocation'
                       if branch == 'si_commercial' else
                       'Published Methods, Optimized DM-Seq workflow; IDT indexing primers and KAPA Uracil+ ReadyMix')
    g.declare_reviewed_scope(
        ('index_pcr_master', 'index_pcr_components', 'index_pcr',
         'pcr_clean_condition', 'pcr_clean'),
        indexing_source + '; reagent classes and recovery only; exact primer contacts open',
    )
    if branch == 'si_commercial':
        g.declare_reviewed_scope(('index_pcr_primer_mix', 'index_pcr_primer_components'), indexing_source)
    else:
        g.declare_reviewed_scope(('index_pcr_f', 'index_pcr_r'), indexing_source)
    if branch == 'si_commercial':
        final_qc_source = 'Published MOESM1 Supplementary Note, BioAnalyzer Quality Control'
        concentration = g.product('qubit_qc', 'Library concentration sample for Qubit HS',
                                  K.QC, state=x.state)
        sizing = g.product('bioanalyzer_qc', 'Library size and adapter-dimer measurement sample',
                           K.QC, state=x.state)
        retained = g.product('final_qc_retained', 'Library stock retained after analytical allocation',
                             K.MOLECULAR, state=x.state)
        g.react('final_qc', 'Allocate concentration and size QC samples from the same library',
                S.SPLIT, ((x, R.TEMPLATE),), (retained, concentration, sizing),
                changes_molecule=False, source=final_qc_source)
        g.mark_terminal(Terminal(concentration.id, Disposition.QC, 'Qubit HS concentration measurement.'))
        g.mark_terminal(Terminal(sizing.id, Disposition.QC,
                                 'Bioanalyzer sizing and adapter-dimer assessment. Repeat SPRI is conditional.'))
        g.declare_reviewed_scope(('final_qc',), final_qc_source)
        x = retained
    else:
        x=qc(g,'final_qc',x,'SourceQubit/Bioanalyzeranalyticalmaterialseparatefromproductionlibrary')
        g.declare_reviewed_scope(('final_qc',), 'Published Supplementary Note, BioAnalyzer Quality Control; analytical roles only')
    loading=g.product('load_selected','Selected source sequencing contribution; amount unassigned',
                      K.LIBRARY,state=x.state,chemical_state=x.chemical_state)
    untransferred=g.product('load_remainder','Untransferred postQC production stock; amount unassigned',
                            K.MOLECULAR,state=x.state,chemical_state=x.chemical_state)
    g.react('load_allocate','Select actual loading contribution without assuming whole library stock consumed',S.SPLIT,((x,R.TEMPLATE),),(loading,untransferred),changes_molecule=False)
    g.mark_terminal(Terminal(untransferred.id,Disposition.UNRESOLVED,'Untransferred source production stock, not silently discarded.'));x=loading
    g.declare_reviewed_scope(('load_allocate',), 'Published Supplementary Note, Illumina Sequencer; amount unassigned')
    limitation = ('Exact adapter, copy and primer geometry and SI elution-to-indexing scaling remain open. '
                  'Unamplified copies and computational filtering do not physically remove DNA.')
    if branch=='optimized_gbm':
        run_source = ('Published Nature Chemical Biology article DOI 10.1038/s41589-023-01318-1, '
                      'Glioblastoma bioinformatics; associated manuscript PMC10763687 line 227')
        instrument = g.input('nextseq', 'Illumina NextSeq with High Output kit v2.5',
                             K.CONDITION, source=run_source)
        submitted = g.product('submitted_gbm_library', 'GBM DM-Seq library at instrument submission',
                              K.LIBRARY, state=x.state, chemical_state=x.chemical_state)
        g.react('submit_gbm_library', 'Submit the GBM DM-Seq library for sequencing',
                S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, 'submit_gbm_library', submitted.id), run_source)
        x = submitted
        plan = SequencingPlan(
            acquired_roles=('Read 1',), read_lengths={'Read 1': 75},
            read_uses={'Read 1': 'Trim and align human genomic reads for CpG methylation analysis.'},
            limitation='GBM Illumina NextSeq High Output v2.5, 75 bp single-end. The '
                       'study names both indexing-primer families, with no GBM acquisition '
                       'cycles for either index specified in Glioblastoma bioinformatics. '
                       'The independently prepared BS-Seq comparison used the same reported '
                       'genomic-read configuration. ' + limitation,
        )
    else:
        plan = SequencingPlan(limitation='Commercial APOBEC comparison for Extended Data 7 and 8. '
                              'The supplement kit list does not identify a sample run. '+limitation)
    g.sequence(x, plan)
    g.add_source_item(SourceItem(
        'pending', 'Native 5pyC adapter and indexing geometry, and delegated ACE-seq method',
        'The version of record names custom IDT xGen adapters and delegates its '
        'A3A deamination to Wang et al. ACE-seq, reference 42. The applicable '
        'preparation scope, full custom orders, occupied contacts and sample index '
        'acquisition remain open.'))
    return g

def protocol_graph():return graph_for_branch()
def selftest():
    from checks import Check
    c=Check();original=ModifiedDNA('ACGCCGC',((4,'5mC'),(6,'5hmC')));protected=original.glucosylate_selected().carboxymethylate_selected((1,));product=protected.deaminate_selected()
    c('deaminationdistinguishesphysicalnative5mCTfromunprotectedCU',(product.sequence[4],product.sequence[3]),('T','U'))
    c('selectedprotectedcytosinesretainactualadducts',dict(product.marks),{1:'5cxmC',6:'5gmC'})
    c('nativeoriginalisnotrewrittenbyconstructingchemicalproduct',original.sequence,'ACGCCGC')
    copy=original.copied_insert_reference();c('syntheticcopycontains5mCindependentofnativepattern',set(dict(copy.marks)),{i for i,b in enumerate(copy.sequence) if b=='C'})
    try:original.carboxymethylate_selected((4,));bad=False
    except ValueError:bad=True
    c('native5mCcannotbepassedasunmodifiedCxMTasesubstrate',bad,True)
    g=protocol_graph();c('qPCRreactionnotpreparativePCRinput',g.steps['index_pcr'].inputs[0].material,'qpcr_retained')
    c('uncopiedDNAdebrisretaineduntilSPRI',g.steps['mung_clean'].inputs[0].material,'mungbean_product')
    c('commercialalternativekeepsseparatedenaturationcondition','formamide' in graph_for_branch('si_commercial').steps['denature'].label and 'formamide' not in g.steps['denature'].label,True)
    c('Spike addition is noncovalent',g.steps['spike'].changes_molecule,False)
    c('Copy receives actual methylated nucleotide rather than dCTP',g.steps['copy'].inputs[-1].material,'copy_dmctp')
    c('Index polymerase derives from same actual ReadyMix',g.steps['index_pcr_components'].inputs[0].material,'index_pcr_master')
    commercial = graph_for_branch('si_commercial')
    c('SI index primers derive from the same actual combined addition',
      tuple(commercial.producer_of('index_pcr_'+key).id for key in ('f','r')),
      ('index_pcr_primer_components',)*2)
    c('Original full source scope remains uncovered','pending' in g.source_coverage,False)
    c('incompletegeometrypreventspromotion',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
