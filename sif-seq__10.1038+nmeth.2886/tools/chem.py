"""Source-qualified SIF-seq reporter construction, cell selection and NGS recovery."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import Scene,Segment,Construct,revcomp,complement_segments
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import STEM
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
AUTHORITY='AssociatedAMPMC4008384/EMS57097 Methods113–145/Results82–86; publishedSI19actualFigS1p2/TableS2p9firstsixwholeorders/Notep10–12vectorroles. PublishedmainPDFHTML-notPDF, no fullfinal/AMequivalence. SelectedmNanogBACRP24-73P7/insulatedH19/E14ESundifferentiatedbranch.'
SOURCE_ORDERS={'adaptor_a':'GGGGACAAGTTTGTACAAAAAAGCAGGCTCGCTCTTCCGATC*T','adaptor_b':'/5Phos/GATCGGAAGAGCGACCCAGCTTTCTTGTACAAAGTGGTCCCC','forward':'GGGGACAAGTTTGTACAAAAAAGCAGGCT','reverse':'GGGGACCACTTTGTACAAGAAAGCTGGGT','yfp_f':'GAAGCGCGATCACATGGT','yfp_r':'CCATGCCGAGAGTGATCC'}
CORE_B=STEM+'GA';CORE_A=revcomp(CORE_B)
A=SOURCE_ORDERS['adaptor_a'].replace('*','');B=SOURCE_ORDERS['adaptor_b'].removeprefix('/5Phos/')
F=SOURCE_ORDERS['forward'];REV=SOURCE_ORDERS['reverse']
TRANSFECTIONS=10;RECOVERY_PCRS=5
QIAAMP_GUIDE = 'QIAGEN QIAamp DNA Mini and Blood Mini Handbook, June 2012, Appendix B pp. 51–52 and spin protocol steps 3–11, pp. 27–28.'

def oligo_scene(name):
    s=Scene()
    if name=='adaptor_a':s.strand('oligo',[Segment('unpaired_attb1_arm',A[:28]),Segment('paired_core',CORE_A),Segment('terminal_3T','T',note='SourcePSbondimmediatelybeforethisphysicalT; no3primeblock')])
    elif name=='adaptor_b':s.strand('oligo',[Segment('paired_core',CORE_B),Segment('unpaired_attb2_arm',B[14:])],mod5='P')
    else:s.strand('oligo',[Segment(name,SOURCE_ORDERS[name])])
    return s

def adaptor_scene():
    if A!=A[:28]+CORE_A+'T' or B!=CORE_B+B[14:] or len(A)!=43 or len(B)!=42:raise ValueError('SourcewholeYadaptorchanged')
    s=Scene();s.strand('attb1',[Segment('unpaired_attb1_arm',A[:28]),Segment('paired_a',CORE_A),Segment('terminal_3T','T',note='SourcePSbondbeforethisT; ligationendnotblocked')])
    s.anneal('attb2',[Segment('paired_b',CORE_B),Segment('unpaired_attb2_arm',B[14:])],to='attb1',pair=('paired_b','paired_a'),unpaired=('unpaired_attb2_arm',),mod5='P')
    s.note('attb1','Knownwhole43/42ntsourceYadaptor:14bpcoreonly, two28ntarmsunpaired; unpairedtailannotationdoesnotclaimadditionalduplexorfreeoligos.')
    s.ligation_end('attb1','terminal_3T',kind='cohesive',polarity='3-prime',owner='adapter',text='Source3Tprotrusion/attB2opposing5Pcompatiblewithsource3A-tailedBACDNA; whole molecules remain unassigned')
    return s


def prepared_bac_duplex(*, tailed=False):
    insert = Segment('selected BAC duplex', 'NNNNNNNN', placeholder=True,
                     note='Unknown insert sequence and length')
    if not tailed:
        view = Scene()
        view.strand('top', [insert], mod5='P', label='Selected end-repaired blunt BAC duplex')
        bottom = complement_segments([insert])
        view.anneal('bottom', bottom, to='top', pair=(bottom[0].name,insert.name), mod5='P')
        return view
    return dA_tailed_scene(EndPreparedDuplex(Construct([insert])),
                           label='Selected BAC duplex with opposing 3′ dA overhangs')


def bac_adaptor_ligation():
    ready = adaptor_scene()
    a_parts = list(ready.strands['attb1'].segs)
    b_parts = list(ready.strands['attb2'].segs)
    bac_top = Segment('BAC top flank', 'NNNNNNNN', placeholder=True)
    bac_bottom = Segment('BAC bottom flank', 'NNNNNNNN', placeholder=True)
    bac_a = Segment('BAC 3′ dA', 'A')
    ready.anneal('BAC bottom', [bac_bottom,bac_a], to='attb1',
                 pair=(bac_a.name,'terminal_3T'), mod3='OH')
    ready.anneal('BAC top', [bac_top], to='BAC bottom', pair=(bac_top.name,bac_bottom.name),
                 above=True, mod5='P')
    ready.ligation_end('BAC bottom',bac_a.name,kind='cohesive',polarity='3-prime',
                       owner='substrate')
    ready.ligation_end('BAC top',bac_top.name,kind='cohesive',polarity='5-prime',
                       owner='substrate')

    joined = Scene()
    joined.strand('attB1–BAC strand',[*a_parts,bac_top],
                  label='INFERRED selected local Y-adaptor joins')
    joined.anneal('BAC–attB2 strand',[bac_bottom,bac_a,*b_parts],to='attB1–BAC strand',
                  pair=(bac_a.name,'terminal_3T'),unpaired=('unpaired_attb2_arm',))
    joined.junction('attB1–BAC strand','terminal_3T',bac_top.name)
    joined.junction('BAC–attB2 strand',bac_a.name,'paired_b')
    return AdapterLigationGeometry.known(
        'cohesive', ready,
        statement='The selected BAC 3′ dA pairs with the source adaptor 3′ dT. '
                  'The adjacent 5′ phosphates support the two drawn covalent joins.'), joined


def cloning_reference():
    """Conditional two-ended reference; heterogenous genomic molecules are not assigned."""
    return Construct([Segment('left_source_adapter_context',A,inferred=True),Segment('unknown_BAC_insert','[BAC fragment]',placeholder=True,inferred=True,note='Actualfragmentsequence/bothoriginalendsunassigned; intendedligationcontextonly'),Segment('right_source_adapter_context',B,inferred=True)],'INFERRED source-derived intendedcloning-templateclass')

# Integrated LR product (inferred).  The SI prints the study vector pSKB1-Venus-H19 with
# attR1 (...GAGATCAGCTTATC|ACAAGTTTGTACAAAAAAG...) and attR2 (...CTTTCTTGTACAAAGTGGT|
# GATCCTGCAGGTCGAC...).  BP then LR recombination within the identical core sequences
# regenerates attB1/attB2 between these vector flanks and the adaptor-derived insert
# ends; the four 5′ G of each adaptor are not retained.  The bases are vector and
# adaptor sequence printed by the study; the recombined junction is inferred.
VECTOR_ATTR1_FLANK = 'GAGATCAGCTTATC'
VECTOR_ATTR2_FLANK = 'GATCCTGCAGGTCGAC'
ATTB_PRIMER_ANNEAL = len(F) - 4


PCR_PROGRAM_SOURCE = 'Dickel et al. Methods, PMC4008384 JATS line 145'


def integrated_template():
    return Construct([
        Segment('pSKB1-Venus-H19 flank before attB1', VECTOR_ATTR1_FLANK, inferred=True),
        Segment('attB1 (LR product)', A[4:29], inferred=True),
        Segment('adaptor-attB1 remainder', A[29:], inferred=True),
        Segment('integrated BAC fragment', '[BAC fragment]', placeholder=True, inferred=True,
                note='Selected BAC fragment; sequence and length vary between integrations'),
        Segment('adaptor-attB2 remainder', B[:13], inferred=True),
        Segment('attB2 (LR product)', B[13:-4], inferred=True),
        Segment('pSKB1-Venus-H19 flank after attB2', VECTOR_ATTR2_FLANK, inferred=True),
    ], 'INFERRED integrated Gateway expression cassette at Hprt')


def recovery_pcr_geometry():
    return PCRGeometry.exact(
        integrated_template(), PCRPrimer('attB1F', F, anneal_nt=ATTB_PRIMER_ANNEAL),
        PCRPrimer('attB2R', REV, anneal_nt=ATTB_PRIMER_ANNEAL),
        statement='INFERRED — attB1F and attB2R anneal by their 3′ 25 nt to the regenerated attB1 '
                  'and attB2 sites; their 5′ GGGG tails do not match the vector flanks.')


def recovery_reference():
    return Construct([Segment('attB1F primer', F, inferred=True),
                      Segment('adaptor-attB1 remainder', A[29:], inferred=True),
                      Segment('integrated BAC fragment', '[BAC fragment]', placeholder=True, inferred=True),
                      Segment('adaptor-attB2 remainder', B[:13], inferred=True),
                      Segment('attB2R primer complement', revcomp(REV), inferred=True)],
                     'INFERRED recovery amplicon from the integrated cassette')

def initial_reverse_binding_scene(ligated: Scene):
    retained = ligated.strands['BAC–attB2 strand'].segs
    core, arm = retained[-2:]
    offset = len(core.top) + len(arm.top) - len(REV)
    template = [
        *retained[:-2],
        Segment('source_b_prefix', core.top[:offset], inferred=True),
        Segment('reverse_primer_window', core.top[offset:] + arm.top, inferred=True),
    ]
    scene = Scene()
    scene.strand('BAC–attB2 strand', template, mod5='BAC continuation')
    scene.anneal('attB2R', [Segment('source_reverse_primer', REV)],
                 to='BAC–attB2 strand', pair=('source_reverse_primer', 'reverse_primer_window'))
    return scene


def cloning_pcr_geometry(ligated: Scene):
    return PCRGeometry.unavailable(
        ligated, reason='The incoming material carries a source-derived local Y-adaptor junction. '
        'The attB2R contact is shown separately on one denatured strand. Both occupied '
        'first-cycle primer sites and the complete BAC template remain unresolved.')


def completed_cloning_pcr_geometry():
    return PCRGeometry.exact(cloning_reference(),PCRPrimer('attB1F',F,anneal_nt=len(F)),PCRPrimer('attB2R',REV,anneal_nt=len(REV)),statement='INFERRED intendedcompleted-adaptorPCRreferenceonly: bothsourceprimerlandingscomputedafterYarmscopied. Not the actualinitialPCRsubstrate/first-cyclegeometry.')

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('unknown_integrated_template','[unassembled]',placeholder=True,inferred=True)]);return s

def _same_state(x):
    out={}
    if x.state is not None:out['state']=x.state
    if x.chemical_state is not None:out['chemical_state']=x.chemical_state.copy()
    return out

class Trace:
    def __init__(self,g,x):self.g=g;self.x=x
    def inp(self,key,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.inp(key,label,K.CATALYST,R.CATALYST)
    def op(self,key,label,ports=(),kind=S.MAGIC,product=None,**kw):
        state=kw.pop('state',None);chemical_state=kw.pop('chemical_state',None)
        y=self.g.product(key+'_product',product or 'Actualsourceoperation; wholeheterogeneousmolecules/occupiedjunctions/conversion/offproductsunassembled',K.MOLECULAR,**({'state':state}if state is not None else{}),**({'chemical_state':chemical_state}if chemical_state else{}))
        if kind==S.MAGIC:kw.setdefault('reason','Actualsourceoperation; fulloccupiedsubstrates/products/atommap/yieldunassembled, notabsence.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y;return y
    def cleanup(self,key,label,ports=(),preserve=False):
        y=self.g.product(key+'_kept','Actualretainedsourceworkupfraction',K.MOLECULAR,**(_same_state(self.x)if preserve else{}));w=self.g.product(key+'_excluded','Actualexcludedworkupfraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(ports)+(self.inp(key+'_conditions',label),),(y,w));self.g.discard(w,'Sourceexcludedphysicalfraction, recoveryunassigned');self.x=y;return y
    def allocation(self,key,label,selected,rest,qc=False,kind=K.MOLECULAR):
        a=self.g.product(key+'_selected',selected,K.QC if qc else kind,**_same_state(self.x));r=self.g.product(key+'_remainder',rest,self.x.kind,**_same_state(self.x))
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(a,r));self.g.mark_terminal(Terminal(a.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,selected if qc else rest));self.x=r if qc else a;return self.x
    def components(self,key,label,items):
        stock=self.g.input(key,label,K.MOLECULAR);out=[];ports=[]
        for suffix,kind,role,text in items:
            y=self.g.product(key+'_'+suffix,text,kind);out.append(y);ports.append((y,role))
        self.g.react(key+'_components','Sameactualsuppliesinventorycomponents; stockpackagingunassignedunlessnamedpreparedmix, noextrafreshdose',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ports)


# Fixed curator-reviewed target lists; actual arrays follow source ten-transfection/five-PCR recipes.
CONSTRUCTION_SCOPE = ('bac_dna', 'forward_stock', 'forward_allocations', 'reverse_stock', 'reverse_allocations', 'shear_bac', 'shear_conditions', 'size_select', 'size_select_conditions', 'end_it_supplies', 'end_it_supplies_components', 'end_repair', 'repair_cleanup', 'repair_cleanup_conditions', 'a_tail', 'klenow', 'datp', 'tail_conditions', 'tail_cleanup', 'tail_cleanup_conditions', 'adaptor_a', 'adaptor_b', 'anneal_adapter', 'anneal_conditions', 'adapter_use', 'ligation_supplies', 'ligation_supplies_components', 'adapter_ligate', 'ligation_cleanup', 'ligation_cleanup_conditions', 'qubit', 'clone_pcr_input', 'pfu_supplies', 'pfu_supplies_components', 'clone_pcr', 'clone_size', 'clone_size_conditions', 'bp_input', 'pdonr221', 'gateway_bp', 'bp_clonase', 'bp_conditions', 'bp_transfer', 'h19_vector', 'gateway_lr', 'lr_clonase', 'lr_conditions', 'lr_transform', 'top10_cells', 'transform', 'soc', 'transform_conditions', 'bacterial_growth', 'lb', 'ampicillin', 'growth_conditions', 'plasmid_maxi', 'plasmid_maxi_conditions', 'maxi_supplies', 'pmei', 'pmei_enzyme', 'pmei_conditions', 'linear_dna', 'linear_dna_conditions', 'transfection_dna_allocations')
CELL_SELECTION_SCOPE = ('es1_cells', 'es1_components', 'es1_integration', 'es1_hbs', 'es1_electroporation', 'es1_hat', 'es1_hat_select', 'es1_hat_conditions', 'es1_ht', 'es1_ht_feed', 'es1_ht_conditions', 'es2_cells', 'es2_components', 'es2_integration', 'es2_hbs', 'es2_electroporation', 'es2_hat', 'es2_hat_select', 'es2_hat_conditions', 'es2_ht', 'es2_ht_feed', 'es2_ht_conditions', 'es3_cells', 'es3_components', 'es3_integration', 'es3_hbs', 'es3_electroporation', 'es3_hat', 'es3_hat_select', 'es3_hat_conditions', 'es3_ht', 'es3_ht_feed', 'es3_ht_conditions', 'es4_cells', 'es4_components', 'es4_integration', 'es4_hbs', 'es4_electroporation', 'es4_hat', 'es4_hat_select', 'es4_hat_conditions', 'es4_ht', 'es4_ht_feed', 'es4_ht_conditions', 'es5_cells', 'es5_components', 'es5_integration', 'es5_hbs', 'es5_electroporation', 'es5_hat', 'es5_hat_select', 'es5_hat_conditions', 'es5_ht', 'es5_ht_feed', 'es5_ht_conditions', 'es6_cells', 'es6_components', 'es6_integration', 'es6_hbs', 'es6_electroporation', 'es6_hat', 'es6_hat_select', 'es6_hat_conditions', 'es6_ht', 'es6_ht_feed', 'es6_ht_conditions', 'es7_cells', 'es7_components', 'es7_integration', 'es7_hbs', 'es7_electroporation', 'es7_hat', 'es7_hat_select', 'es7_hat_conditions', 'es7_ht', 'es7_ht_feed', 'es7_ht_conditions', 'es8_cells', 'es8_components', 'es8_integration', 'es8_hbs', 'es8_electroporation', 'es8_hat', 'es8_hat_select', 'es8_hat_conditions', 'es8_ht', 'es8_ht_feed', 'es8_ht_conditions', 'es9_cells', 'es9_components', 'es9_integration', 'es9_hbs', 'es9_electroporation', 'es9_hat', 'es9_hat_select', 'es9_hat_conditions', 'es9_ht', 'es9_ht_feed', 'es9_ht_conditions', 'es10_cells', 'es10_components', 'es10_integration', 'es10_hbs', 'es10_electroporation', 'es10_hat', 'es10_hat_select', 'es10_hat_conditions', 'es10_ht', 'es10_ht_feed', 'es10_ht_conditions', 'pool_es', 'expand_cells', 'expansion_medium', 'expansion_conditions', 'input_control_allocation', 'pre_trypsin_wash', 'pre_trypsin_wash_conditions', 'trypsin', 'trypsin_reagent', 'trypsin_conditions', 'post_trypsin_wash', 'post_trypsin_wash_conditions', 'sort_suspension', 'saline', 'strainer', 'strain_cells', 'strain_cells_conditions', 'facs', 'facs_conditions')
RECOVERY_SCOPE = ('sorted_dna_allocations', 'sorted1_pcr_supplies', 'sorted1_pcr_supplies_components', 'sorted1_pcr', 'sorted2_pcr_supplies', 'sorted2_pcr_supplies_components', 'sorted2_pcr', 'sorted3_pcr_supplies', 'sorted3_pcr_supplies_components', 'sorted3_pcr', 'sorted4_pcr_supplies', 'sorted4_pcr_supplies_components', 'sorted4_pcr', 'sorted5_pcr_supplies', 'sorted5_pcr_supplies_components', 'sorted5_pcr', 'sorted_pool_pcr', 'sorted_ampure', 'sorted_ampure_conditions', 'sorted_loading', 'sorted_ngs_supplies', 'sorted_ngs_finish', 'sorted_library', 'input_dna_allocations', 'input1_pcr_supplies', 'input1_pcr_supplies_components', 'input1_pcr', 'input2_pcr_supplies', 'input2_pcr_supplies_components', 'input2_pcr', 'input3_pcr_supplies', 'input3_pcr_supplies_components', 'input3_pcr', 'input4_pcr_supplies', 'input4_pcr_supplies_components', 'input4_pcr', 'input5_pcr_supplies', 'input5_pcr_supplies_components', 'input5_pcr', 'input_pool_pcr', 'input_ampure', 'input_ampure_conditions', 'input_loading', 'input_ngs_supplies', 'input_ngs_finish', 'input_library')
def reviewed_inventory(g):
    g.declare_reviewed_scope(CONSTRUCTION_SCOPE,'AssociatedAMMethods113–127 BAC/Y-adaptor/PCR/Gateway/plasmidpreparation; publishedSI19TableS2p9 sixwholeoligos/Notep10–12 vectorroles. WholeBAC/vector/junctionsequencesremainunassembled.')
    g.declare_reviewed_scope(CELL_SELECTION_SCOPE,'AssociatedAMMethods129–137 tensourceEStransfections/HAT/HT/pool/FACS; publishedSI19FigS1p2 unsortedcontrolbeforeFACS. Literal0.4umstrainerretained; no differentiatedbranchPFAimport.')
    g.declare_reviewed_scope(RECOVERY_SCOPE,'AssociatedAMMethods145: separateinput/sortedgDNA, fiveactualPCRs/sample pooled/AMPure/PacBioRS. ActualSMRTfinishingclassesopaque; no modernkitrecipe orreadlength invented.')
    for item,target in (('source_version','sorted_library'),('known_interface','adapter_ligate'),('selection_scope','pool_es'),('source_literals','strain_cells'),('ngs_boundary','sorted_ngs_finish')):
        g.cover_source_item(SourceCoverage(item,'modelled',target))


def recover_genomic_dna(g, group, population):
    """Use the period cultured-cell handbook as a conditional local workup."""
    prefix = group + '_gdna_'
    protease = g.input(prefix + 'protease', 'Handbook protease or proteinase K',
                       K.CATALYST, source=QIAAMP_GUIDE)
    lysis = g.input(prefix + 'al', 'Handbook buffer AL', K.CONDITION, source=QIAAMP_GUIDE)
    lysate = g.product(prefix + 'lysate', 'Protease-treated cell lysate', K.MOLECULAR,
                       inferred=True, source=QIAAMP_GUIDE)
    g.react(prefix + 'lyse', 'QIAamp reference — lyse cells with protease and buffer AL',
            S.DEPROTEINIZATION, ((population, R.TEMPLATE), (protease, R.CATALYST),
                                 (lysis, R.CONDITION)), (lysate,), source=QIAAMP_GUIDE)
    ethanol = g.input(prefix + 'ethanol', 'Ethanol for membrane loading', K.CONDITION,
                      source=QIAAMP_GUIDE)
    column = g.input(prefix + 'column', 'QIAamp Mini spin column', K.SELECTION,
                     source=QIAAMP_GUIDE)
    retained = g.product(prefix + 'retained', 'DNA retained on the spin membrane', K.MOLECULAR,
                         inferred=True, source=QIAAMP_GUIDE)
    flowthrough = g.product(prefix + 'flowthrough', 'Separated column load filtrate', K.WASTE,
                            inferred=True, source=QIAAMP_GUIDE)
    g.react(prefix + 'bind', 'QIAamp reference — add ethanol and load the spin membrane',
            S.AFFINITY_CAPTURE, ((lysate, R.TEMPLATE), (ethanol, R.CONDITION),
                                 (column, R.SELECTION)), (retained, flowthrough), source=QIAAMP_GUIDE)
    g.discard(flowthrough, 'The reference spin protocol removes the column load filtrate.')
    for buffer in ('AW1', 'AW2'):
        key = prefix + buffer.lower()
        wash = g.input(key, 'Handbook buffer ' + buffer, K.CONDITION, source=QIAAMP_GUIDE)
        washed = g.product(key + '_retained', 'DNA retained after the ' + buffer + ' wash',
                           K.MOLECULAR, inferred=True, source=QIAAMP_GUIDE)
        filtrate = g.product(key + '_filtrate', 'Separated ' + buffer + ' wash filtrate',
                             K.WASTE, inferred=True, source=QIAAMP_GUIDE)
        g.react(key + '_wash', 'QIAamp reference — wash the membrane with buffer ' + buffer,
                S.CLEANUP, ((retained, R.TEMPLATE), (wash, R.CONDITION)), (washed, filtrate),
                source=QIAAMP_GUIDE)
        g.discard(filtrate, 'The reference spin protocol removes each liquid wash fraction.')
        retained = washed
    eluent = g.input(prefix + 'eluent', 'Buffer AE or water; study choice open', K.CONDITION,
                     source=QIAAMP_GUIDE)
    dna = g.product(prefix + 'kept', 'Recovered genomic DNA for this sample', K.MOLECULAR)
    spent = g.product(prefix + 'spent_column', 'Used column with possible residual bound material',
                      K.MOLECULAR, inferred=True, source=QIAAMP_GUIDE)
    g.react(prefix + 'elute', 'QIAamp reference — collect genomic DNA in the eluate',
            S.CLEANUP, ((retained, R.TEMPLATE), (eluent, R.CONDITION)), (dna, spent),
            source=QIAAMP_GUIDE)
    g.mark_terminal(Terminal(spent.id, Disposition.UNRESOLVED,
                             'The used column is outside the PCR input. Its study disposition is open.'))
    g.declare_reviewed_scope(tuple(prefix + key for key in (
        'protease', 'al', 'lyse', 'ethanol', 'column', 'bind', 'aw1', 'aw1_wash',
        'aw2', 'aw2_wash', 'eluent', 'elute',
    )), QIAAMP_GUIDE)
    return dna


def protocol_graph():
    g=ProtocolGraph('SIF-seq selectedmNanogBAC/insulatedH19/ESYFPselectionandPacBioDNArecovery',authority=AUTHORITY,representation='published_instance')
    bac=g.input('bac_dna','ActualpreparedBACRP24-73P7DNA; entiresequence/shearedfragmentidentitiesunassigned',K.MOLECULAR,primary=True);b=Trace(g,bac)
    g.add_source_item(SourceItem('source_version','PublishedmainFunction-based identification of mammalian enhancers using site-specific integration; actualreadmainisassociatedAMEMS57097/PMC4008384.','FinalPDFreturnedHTML. Wholefinal/AMequivalenceunverified. PublishedSI19sourceoligos/Noterolesusedlocally, no fullvendor/Gateway/SMRTrecipe inherited.'))
    g.add_source_item(SourceItem('known_interface','PublishedTableS2attB1PSbeforeterminalT/attB25P; whole43/42ntYorders,14bpcore,28/28ntunpairedarms/one3T.','Onlyintendedtwo-endedreferencecontextinferredbydefault; exactprimerlandingscomputedlocally. No uniforminsert/ligationpurityorpropagationofadaptorPSontonewPCRbackbones.'))
    g.add_source_item(SourceItem('selection_scope','AMsource10transfections/library and5genomicPCRreactions/sample, actualpoolingaftereacharray.','Templateallocatedbeforeeachrealreaction. HATtargetsintendedHprt-restoredsingle-copyclasses; exactgenomicjunctions/offtargets/copydistributionunassembled. SourceYFP/inputlibrariesnotphysicallypooledtogether.'))
    g.add_source_item(SourceItem('source_literals','AMMethods137prints1percentw/vsaline and0.4umstrainer; publishedmainVORnowreadandprintsthesame.','Preserveliteralstrainerspecification/executeddeviceunassigned, no40umrepair/publicationerrorclaim. No4percentPFAfromdifferentiatedbranchimportedintoselectedESpreparation.'))
    g.add_source_item(SourceItem('ngs_boundary','AMPCRAmplifyingInsertsandSequencing145positivelystates5PCRproducts/sample pooled/AMPure/PacBioRS.','UpstreamplasmidconstructionandFACSnotsequencing. ActualSMRTfinishing/adapter/readprimer/polymerasedoses/barcodes/readlengthunassembled; do notinventmodernSMRTbellkit.'))
    # Source stocks, with actual PCR-use allocations rather than reuse of one whole bottle.
    primers={}
    names=['clone']+[group+str(i)for group in ('sorted','input')for i in range(1,RECOVERY_PCRS+1)]
    for which in ('forward','reverse'):
        stock=g.input(which+'_stock','Actualsource'+which+'primerstock; totalamount/concentrationunassigned',K.OLIGO,state=oligo_scene(which),chemical_state={'source_ordering':SOURCE_ORDERS[which],'ordered_end_modifications':'unassigned'})
        outs=[]
        for use in names:
            y=g.product(which+'_'+use,'Actualprimerallocationfor'+use+'reaction; doseunassigned',K.OLIGO,**_same_state(stock));outs.append(y);primers[(which,use)]=y
        rest=g.product(which+'_remainder','Untransferredsourceprimerstock; amountunassigned',K.OLIGO,**_same_state(stock));outs.append(rest)
        g.react(which+'_allocations','SourceprimerstockcontributionstoclonePCRand10distinctgenomicPCRreactions',S.SPLIT,((stock,R.TEMPLATE),),tuple(outs));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Exactuntransferredprimeramountunassigned'))
    b.op('shear_bac','SourceBioruptorXLorSonifierII450mechanicalfragmentation',ports=(b.inp('shear_conditions','Actualsourceinstrumentchoiceunassigned'),),kind=S.FRAGMENTATION)
    b.cleanup('size_select','Sourceagarose~1to1.6kb/QIAquickGelExtraction')
    endkit=b.components('end_it_supplies','ActualEnd-Itend-repairkitinventory; exactstockcount/formulationunassigned',[
        ('catalysts',K.CATALYST,R.CATALYST,'Actualsourceend-repaircatalystclass; identitiesunassigned'),('conditions',K.CONDITION,R.CONDITION,'ActualsourceEnd-Itconditions/substratecomponentsunassembled')])
    b.op('end_repair', 'Repair BAC fragments to selected phosphorylated blunt ends',
         ports=endkit, kind=S.END_REPAIR, state=prepared_bac_duplex(),
         source='Associated manuscript BAC preparation; Epicentre End-It catalogue specification')
    b.cleanup('repair_cleanup','SourceQIAquickPCRPurification',preserve=True)
    b.op('a_tail','Source50ul/15UKlenowexo-minus/.2mMdATP/1xNEBuffer2/37C30min',ports=(b.cat('klenow','Actual15UKlenow3to5exo-minus'),b.inp('datp','Actual0.2mMdATP',K.MOLECULAR,R.STRUCTURAL),b.inp('tail_conditions','Actual50ul/NEBuffer2/37C30min')),kind=S.TAILING,product='BAC fragment mixture with a selected dA-tailed duplex view',state=prepared_bac_duplex(tailed=True))
    b.cleanup('tail_cleanup','SourceQIAquickPCRPurification',preserve=True)
    oa=g.input('adaptor_a','SourceHPLCAdatpor-attB1withPSbondbeforeterminal3T',K.OLIGO,state=oligo_scene('adaptor_a'),chemical_state={'source_ordering':SOURCE_ORDERS['adaptor_a'],'phosphorothioate_bond_between_zero_based':[41,42],'terminal_nucleotide':'physicalT; not3block'})
    ob=g.input('adaptor_b','SourceHPLCAdaptor-attB2/5P',K.OLIGO,state=oligo_scene('adaptor_b'),chemical_state={'source_ordering':SOURCE_ORDERS['adaptor_b'],'five_prime':'P'})
    ad=g.product('annealed_adapter','Actualequimolar95C/slowcoolYadaptorstock',K.OLIGO,state=adaptor_scene(),chemical_state={'source_whole_orders':{k:SOURCE_ORDERS[k]for k in ('adaptor_a','adaptor_b')},'core_bp':14,'adaptor_a_PS_bond':[41,42],'adaptor_b_5prime':'P'})
    g.react('anneal_adapter','SourceequimolarHPLCstrands95Cheatblock/slowreturnRT',S.HYBRIDIZATION,((oa,R.TEMPLATE),(ob,R.STRUCTURAL),b.inp('anneal_conditions','Actualsourceannealingprogramme')),(ad,))
    tmp=b.x;b.x=ad;ad_use=b.allocation('adapter_use','Actual2uMadaptorcontributionto50ulligation; stockconcentration/volumeunassigned','Actualsourceadaptorligationallocation','ActualuntransferredYadaptorstock',kind=K.OLIGO);b.x=tmp
    lig=b.components('ligation_supplies','ActualNEBNextQuickLigationModule supplies aggregateinventory; notprovenonepremix',[
        ('ligase',K.CATALYST,R.CATALYST,'ActualsourceDNAligaseclass; preciseidentity/stockdoseunassigned'),('buffer',K.CONDITION,R.CONDITION,'ActualsourceQuickLigationconditions/formulationunassembled')])
    geometry, joined = bac_adaptor_ligation()
    b.op('adapter_ligate','INFERRED — seal the selected dA-tailed BAC fragment to the Y-adaptor',
         ports=((ad_use,R.STRUCTURAL),)+lig,kind=S.LIGATION,geometry=geometry,state=joined,
         chemical_state={'reference_scope':'Selected local junctions; fragment sequence and occupancy open'})
    b.cleanup('ligation_cleanup','SelectedmNanogsource35ulAMPureXPper50ulligation',preserve=True)
    b.allocation('qubit','ActualQubitdsDNAHSanalyticalaliquot; amountunassigned','ActualQubitQCcontribution','ActualpostQCDNAstock',qc=True)
    b.allocation('clone_pcr_input','Actual5to10nglibraryDNAfor50ulPCR','Actual5to10ngPCRtemplateclass','UntransferredadaptedDNAstock')
    pfu=b.components('pfu_supplies','Actual50ulPfuUltraIIFusionHSPCRsuppliesaggregate; stockpackagingunassigned',[
        ('enzyme',K.CATALYST,R.CATALYST,'ActualPfuUltraIIFusionHSenzymeclass'),('nts',K.MOLECULAR,R.STRUCTURAL,'ActualPCRnucleotideclass; sourceindividualdosesunassigned'),('buffer',K.CONDITION,R.CONDITION,'ActualPCRbufferco-components')])
    b.op('clone_pcr','INFERRED — intended completed-adaptor product view; source95C2min/20x95C20s65C20s72C15s/72C3min',ports=((primers[('forward','clone')],R.STRUCTURAL),(primers[('reverse','clone')],R.STRUCTURAL))+pfu,kind=S.PCR,geometry=cloning_pcr_geometry(b.x.state),state=cloning_reference(),chemical_state={'reference_scope':'INFERRED intendedPCRclass; wholeinsert/offproductsunassigned','PCR_copy_modifications':'No automaticinheritanceoforiginaladaptorPSor5Pontoallnewstrands'})
    b.cleanup('clone_size','INFERRED — retained primer-end reference; source1percentagarose1to1.6kb/QIAquickelute25ul',preserve=True)
    b.allocation('bp_input','INFERRED — retained primer-end reference; actualupto100ngof25uleluateforBP','Actualupto100ngampliconlibrary','Untransferred25ulDNAeluatestock')
    donor=g.input('pdonr221','Actual200ngpDONR221; wholevectorunassembled',K.MOLECULAR)
    b.op('gateway_bp','Source15ulBP/3ulBPClonaseII/200ngpDONR221/RT~20h',ports=((donor,R.TEMPLATE),b.cat('bp_clonase','Actual3ulBPClonaseIIpreparedenzymemix'),b.inp('bp_conditions','Actual15ulreactionRT~20h')),kind=S.SITE_SPECIFIC_RECOMBINATION,product='SourceBPmixturewithentryproduct/unreactedtemplates/byproducts; exactjunctionsunassembled')
    b.allocation('bp_transfer','Actual10of15ulBPmixturetoLR','Actual10ulBPforLR','Actualnominal5ulBPstockuntransferred')
    dest=g.input('h19_vector','Actual2ul150ngulfrozenpreparedpSKB1-Venus-H19destinationvector; exactfullmapunassembled',K.MOLECULAR,chemical_state={'source_roles':['Hprthomologyarms','Gatewaycloningsite','minimalhsp68promoter','VenusYFP','H19insulatorbeforeHprtpromoter'],'full_sequence_scope':'PresentinselectedSIbutnotfullyassembled/coordinatevalidatedinthispass'})
    b.op('gateway_lr','Source10ulBP+2ulvector+3ulLRClonaseII/RT~20h',ports=((dest,R.TEMPLATE),b.cat('lr_clonase','Actual3ulLRClonaseIIpreparedenzymemix'),b.inp('lr_conditions','SourceRT~20h; listednominal15ultotal')),kind=S.SITE_SPECIFIC_RECOMBINATION,product='SourceLRmixturewithreporterplasmidlibrary/unreactedDNA/byproducts; completevectorsunassembled')
    b.allocation('lr_transform','Actual1ulofLRmixturefortransformation','Actual1ulLRDNAcontribution','UntransferredLRmixture; nominal14uliflistedvolumesadd')
    bacteria=g.input('top10_cells','Actual50ulOneShotTOP10electrocompetentEcoli',K.BIOLOGICAL)
    b.op('transform','Sourceelectroporate1ulLRinto50ulTOP10; SOCrecovery30min',ports=((bacteria,R.TEMPLATE),b.inp('soc','ActualrichSOCmedium contribution, amountunassigned',K.MOLECULAR,R.STRUCTURAL),b.inp('transform_conditions','Actualsourceelectroporationprogrammeunassigned')))
    b.op('bacterial_growth','Source500mlLB/200ugmlampicillin37C~12.5h',ports=(b.inp('lb','Actual500mlLBgrowthmedium',K.MOLECULAR,R.STRUCTURAL),b.inp('ampicillin','Actual200ugmlampicillinselectiondrug',K.MOLECULAR,R.STRUCTURAL),b.inp('growth_conditions','Actual37C~12.5h')),product='Sourcegrownplasmidlibrary/bacterialpopulation; copyyield/clonecompositionunassembled')
    b.cleanup('plasmid_maxi','SourceQiagenPlasmidMaxi/large-low-copyprotocol; numberofpreps/yieldunassigned',ports=(b.inp('maxi_supplies','ActualMaxikitworkupinventoryunassembled',K.MOLECULAR,R.STRUCTURAL),))
    b.op('pmei','SourcePmeIplasmidlinearization',ports=(b.cat('pmei_enzyme','ActualsourcePmeI'),b.inp('pmei_conditions','Exactsourcewholevectorcutpositions/doseunassembled')),kind=S.DIGESTION,product='SourcePmeI-linearizedreporterplasmidlibrarycollection; wholeDNAends/junctionsunassembled')
    b.cleanup('linear_dna','Sourcephenol/chloroform/70percentEtOH/recoverTris.1mMEDTA7.5')
    # Ten independently allocated templates/cell contributions, then actual pooled populations.
    templates=[]
    for i in range(1,TRANSFECTIONS+1):templates.append(g.product('transfection_dna_'+str(i),'Actual~20uglinearplasmidDNAallocationforoneof10sourceelectroporations',K.MOLECULAR))
    remainder=g.product('linear_dna_remainder','Untransferredlinearizedplasmidlibrarycollection; totalyield/amountunassigned',K.MOLECULAR)
    g.react('transfection_dna_allocations','AllocateDNA BEFOREtenactual~20ugelectroporations; noyieldassumption',S.SPLIT,((b.x,R.TEMPLATE),),tuple(templates)+(remainder,));g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'SourceuntransferredlinearDNAstockquantityunassigned'))
    culture_source = 'PMC4008384 Online Methods, SIF-seq in mouse embryonic stem cells'
    selected=[]
    for i,dna in enumerate(templates,1):
        tag='es'+str(i);host=g.input(tag+'_cells','Actual1to1.5x10^7E14Tg2a.4malemouseEScellcontribution; Hprt36kbdeletionexons1–2',K.BIOLOGICAL)
        context=g.product(tag+'_context','Sameactualhostcell/genomiccontextcomponent',K.BIOLOGICAL);hr=g.product(tag+'_endogenous_hr','Endogenoussourcehosthomologousrecombinationmachineryclass; notfreshpurifiedenzyme',K.CATALYST)
        g.react(tag+'_components','Samehostcellinventoryviews, nophysicalisolationoraddedHRenzyme',S.GENERIC,((host,R.TEMPLATE),),(context,hr),changes_molecule=False)
        cells=g.product(tag+'_transfected','Sourceelectroporated/intendedHprt-integratedreporterpopulation; exactjunction/copy/offtargetsunassembled',K.BIOLOGICAL)
        g.react(tag+'_integration','Source~20ugDNA/.8mlHBS/250V500uF/transfectionandhosthomologousintegration',S.INTEGRATION,((dna,R.TEMPLATE),(context,R.TEMPLATE),(hr,R.CATALYST),b.inp(tag+'_hbs','Actual0.8mlHEPESbufferedsaline'),b.inp(tag+'_electroporation','Actual250V500uF')),(cells,))
        hat=g.input(tag+'_hat','ActualsourceHATsupplementedESselectionmedium contribution; doseunassigned',K.SELECTION,chemical_state={'named_source_components':['hypoxanthine','aminopterin','thymidine'],'source_scope':'NamedHATsupplement, no extraseparatefreshnucleosidedosesinvented'})
        yes=g.product(tag+'_selected','ActualHAT-selectedcellpopulation; intendedHprt-restorationenrichmentnotperfectgenotyping',K.BIOLOGICAL);no=g.product(tag+'_excluded','Actualdrug-selectionexcludedcell/materialfraction',K.WASTE)
        g.react(tag+'_hat_select','SourceHATselectionstarts24haftertransfection/3to10days',S.SELECTION,((cells,R.TEMPLATE),(hat,R.SELECTION),b.inp(tag+'_hat_conditions','Actual24hstart/3to10days')),(yes,no));g.discard(no,'Actualsourceexcludeddrug-selectionfraction')
        ht = g.input(tag + '_ht', 'ES cell medium supplemented with 1× HT', K.CONDITION,
                     chemical_state={'source_components': ['hypoxanthine', 'thymidine']})
        fed = g.product(tag + '_ht_cells', 'HAT-selected population after two days of HT feeding',
                        K.BIOLOGICAL)
        g.react(tag + '_ht_feed', 'Feed HAT-selected cells with HT-supplemented medium for two days',
                S.GENERIC, ((yes, R.TEMPLATE), (ht, R.CONDITION),
                            b.inp(tag + '_ht_conditions', 'Two days of HT feeding')), (fed,),
                changes_molecule=False, source=culture_source)
        selected.append(fed)
    pooled=g.product('pooled_es_cells','Actualsame-librarypooloftenindependentselectedtransfectionpopulations',K.BIOLOGICAL)
    g.react('pool_es','Sourcepoolsame-libraryselectedcells BEFOREexpansion/sorting',S.POOL,tuple((x,R.TEMPLATE)for x in selected),(pooled,))
    expanded = g.product('expand_cells_product', 'Expanded pooled ES-cell population', K.BIOLOGICAL)
    medium = b.inp('expansion_medium', 'Fresh ES cell medium')
    plates = b.inp('expansion_conditions', 'Culture on fresh plates')
    g.react('expand_cells', 'Expand the pooled cells on fresh plates before sorting',
            S.GENERIC, ((pooled, R.TEMPLATE), medium, plates), (expanded,),
            changes_molecule=False, source=culture_source)
    b.x = expanded
    unsorted=g.product('input_cells','Actualpre-sortunsortedcellaliquotforinputcontrol',K.BIOLOGICAL);sortcells=g.product('sort_cells','ActualsourcecellcontributionforphysicalYFPsorting',K.BIOLOGICAL)
    g.react('input_control_allocation','SI1actualaliquotcollectedBEFOREsorting, remainingcontributionforsorting; amountsunassigned',S.SPLIT,((b.x,R.TEMPLATE),),(unsorted,sortcells));b.x=sortcells
    b.cleanup('pre_trypsin_wash', 'Wash adherent cells with PBS before harvesting')
    b.op('trypsin', 'Release cells with trypsin',
         ports=(b.cat('trypsin_reagent', 'Source trypsin'),
                b.inp('trypsin_conditions', 'Harvest conditions; exposure duration unassigned')),
         kind=S.DEPROTEINIZATION, product='Detached cells and trypsin-containing medium',
         source='Associated manuscript, Sorting')
    b.cleanup('post_trypsin_wash', 'Pellet the cells, remove trypsin and wash with PBS')
    b.op('sort_suspension', 'Resuspend cells in saline by repeated pipetting',
         ports=(b.inp('saline', 'Source 1% w/v saline'),), kind=S.GENERIC)
    b.cleanup('strain_cells', 'Pass the resuspended cells through a strainer',
              ports=(b.inp('strainer', 'Source prints 0.4 µm; executed specification unassigned',
                           K.SELECTION, R.SELECTION),))
    yfp=g.product('yfp_cells','ActualFACSselectedrobustYFP-expressingcellpopulation',K.BIOLOGICAL);neg=g.product('nonselected_cells','ActualnonselectedFACSoutcome; amount/fateunassigned',K.BIOLOGICAL)
    g.react('facs','SourceInflux/Spigot6.1.10physicalYFPsorting; controlcalibrationoutsideproductiontrace',S.PARTITION,((b.x,R.TEMPLATE),b.inp('facs_conditions','Actualsourcegatecalibratedpositive/negativecontrols, numericgateunassigned')),(yfp,neg));g.mark_terminal(Terminal(neg.id,Disposition.UNRESOLVED,'NonselectedcellfractionnotNGSinputforselectedsortedbranch'))
    for group,population in [('sorted',yfp),('input',unsorted)]:
        b.x = recover_genomic_dna(g, group, population)
        genomic_view = Scene.duplex(list(integrated_template()),
                                    label=group + ' genomic DNA: integrated cassette (inferred)',
                                    unpaired=("integrated BAC fragment'",))
        aliquots = [
            g.product(group + '_dna_' + str(i), 'Up to 100 ng genomic DNA for one 50 µL recovery PCR',
                      K.MOLECULAR, state=genomic_view)
            for i in range(1, RECOVERY_PCRS + 1)
        ]
        rest=g.product(group+'_gdna_remainder','UntransferredsourcegDNAstock; quantityunassigned',
                       K.MOLECULAR,state=genomic_view)
        g.react(group+'_dna_allocations','Allocate actualgDNA BEFOREfiveindependentPCRreactions',S.SPLIT,((b.x,R.TEMPLATE),),tuple(aliquots)+(rest,));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'ActualgDNAstockremainderunassigned'));products=[]
        for i,dna in enumerate(aliquots,1):
            tag=group+str(i);sup=b.components(tag+'_pcr_supplies','Actual50ulPlatinumTaqHFPCRsuppliesaggregate; packaging/stockcountunassigned',[
                ('enzyme',K.CATALYST,R.CATALYST,'ActualPlatinumTaqHighFidelityenzymeclass'),('nts',K.MOLECULAR,R.STRUCTURAL,'ActualPCRnucleotidecomponentclass; dosesunassigned'),('buffer',K.CONDITION,R.CONDITION,'ActualPCRbufferco-components')])
            product=g.product(tag+'_pcr_product','ActualindependentrecoveryPCRproductclass; primer-endviewinferred, wholegenomicinsert/offproductsunassembled',K.MOLECULAR,state=recovery_reference(),chemical_state={'reference_scope':'INFERRED primer-derivedDNAends, notwholeintegratedtemplate','sample_group':group})
            prog=b.inp(tag+'_program','50 µL with up to 100 ng gDNA; 94 °C 2 min, then 30 cycles of 94 °C 30 s, 55 °C 30 s, 68 °C 90 s')
            g.react(tag+'_pcr','INFERRED — amplify the integrated inserts from the attB sites',S.PCR,((dna,R.TEMPLATE),(primers[('forward',tag)],R.STRUCTURAL),(primers[('reverse',tag)],R.STRUCTURAL))+sup+(prog,),(product,),geometry=recovery_pcr_geometry(),source=PCR_PROGRAM_SOURCE);g.declare_reviewed_scope((prog[0].id,),PCR_PROGRAM_SOURCE);products.append(product)
        pool=g.product(group+'_pcr_pool','Actualphysicalpoolof5independentsame-samplePCRproducts',
                       K.MOLECULAR,state=products[0].state,
                       chemical_state={'reference_scope':'Representative primer-derived interval carried from one of the pooled products','sample_group':group})
        g.react(group+'_pool_pcr','INFERRED — retained primer-end view; sourcepoolfiveactualPCRproductsBEFOREAMPurepurification',S.POOL,tuple((x,R.TEMPLATE)for x in products),(pool,));b.x=pool;b.cleanup(group+'_ampure','INFERRED — retained primer-end view; sourceAMPureXPpurification; ratio/elutionvolumeunassigned',preserve=True)
        b.allocation(group+'_loading','INFERRED — retained primer-end view; actualPacBioRSfinishing/loadingcontribution; amountunassigned','Actualsourceampliconallocationforsequencing','Untransferredsampleampliconstock')
        finishing=g.input(group+'_ngs_supplies','ActualreportedPacBioRSfinishing/loadinginventory; precisechemistry/SMRTbell/primer/polymerasedosesunassembled',K.MOLECULAR)
        library=g.product(group+'_prepared_library',
                          'PacBio RS preparation; tracked internal amplicon interval only',
                          K.LIBRARY,state=b.x.state,inferred=True)
        g.react(group+'_ngs_finish','AMsourcePCRampliconssequencedonPacBioRS; finishingunassembled',S.MAGIC,((b.x,R.TEMPLATE),(finishing,R.STRUCTURAL)),(library,),reason='ActualNGSendpointreported; no modernSMRTbell/adapter/primer/lengthdefaultimported. Upstreamconstruct/FACSstagesnotsequencing.')
        acquisition_source = 'Dickel et al. Methods, PMC4008384 JATS line 145'
        instrument = g.input(group+'_pacbio_rs', 'PacBio RS sequencing context', K.CONDITION)
        loaded = g.product(group+'_library', 'Source amplicon library delivered for PacBio RS sequencing',
                           K.LIBRARY, state=library.state)
        g.react(group+'_pacbio_handoff', 'Submit this sample library for PacBio RS sequencing',
                S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((instrument.id, group+'_pacbio_handoff'), acquisition_source)
        g.sequence(loaded,SequencingPlan(limitation='ActualsourcePacBioRSampliconsequencing; exactSMRTfinishing/runlength/primerlanding/barcodesunassembled. Sortedversusinputcomparisoncomputational, no physicalmixingofthese2libraries.'))
    reviewed_inventory(g)
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('SourceadaptorAphysical43nt',len(A),43);c('SourceadaptorBphysical42nt',len(B),42)
    c('Exact14bpcore',CORE_A,revcomp(CORE_B));adaptor_scene();completed_cloning_pcr_geometry()
    c('Sourceone3Toverhang',A[-1],'T');c('PSbeforeterminalT',SOURCE_ORDERS['adaptor_a'][-3:],'C*T')
    c('Knownprimerbodies29each',(len(F),len(REV)),(29,29))
    c('SourceinitialYdoesnotinventtwo-primercompletedduplex',g.steps['clone_pcr'].geometry.availability,'unavailable')
    c('Cloningreferenceuncertainbydefault',all(s.inferred for s in cloning_reference()),True)
    c('Recoveryreferenceuncertainbydefault',all(s.inferred for s in recovery_reference()),True)
    c('Actualadapterallocationpreservesstate',g.materials['adapter_use_selected'].state is not None,True)
    c('Ligationusesactualadapterallocation',g.steps['adapter_ligate'].inputs[1].material,'adapter_use_selected')
    c('ClonePCRusesselected5to10ng',g.steps['clone_pcr'].inputs[0].material,'clone_pcr_input_selected')
    c('LRusesactual10of15BP',g.steps['gateway_lr'].inputs[0].material,'bp_transfer_selected')
    c('Transformationusesactual1ulLR',g.steps['transform'].inputs[0].material,'lr_transform_selected')
    c('TenindependenttemplatesallocatedBEFOREtransfection',len(g.steps['transfection_dna_allocations'].outputs)-1,10)
    c('Tentransfectionproductsphysicallypooled',len(g.steps['pool_es'].inputs),10)
    c('FirstintegrationusesactualDNAallocation',g.steps['es1_integration'].inputs[0].material,'transfection_dna_1')
    c('LastintegrationusesdistinctactualDNAallocation',g.steps['es10_integration'].inputs[0].material,'transfection_dna_10')
    c('UnsortedcontrolallocatedbeforeFACS',g.steps['input_control_allocation'].outputs,('input_cells','sort_cells'))
    for group in ('sorted','input'):
        c(group+'fiveDNAtemplatesallocatedbeforePCR',len(g.steps[group+'_dna_allocations'].outputs)-1,5)
        c(group+'actual5PCRproductsinpool',tuple(x.material for x in g.steps[group+'_pool_pcr'].inputs),tuple(group+str(i)+'_pcr_product'for i in range(1,6)))
        c(group+'pooledPCRstockpreservesprimerendview',g.materials[group+'_ampure_kept'].state is not None,True)
        c(group+'NGSusesactualallocation',g.steps[group+'_ngs_finish'].inputs[0].material,group+'_loading_selected')
    c('Nofakeinputsortedlibrarypool',any({x.material for x in s.inputs}=={'sorted_library','input_library'}for s in g.steps.values()),False)
    p=sources_root()/HERE.parent.name/'nmeth.2886_41592_2014_BFnmeth2886_MOESM19_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/nmeth.2886')):
        t=p.read_text()
        for key,raw in SOURCE_ORDERS.items():c('WholepublishedTable2ordering '+key,raw in t,True)
    main=sources_root()/HERE.parent.name/'nmeth.2886_PMC4008384.xml.txt'
    if have(c,Source(main,'https://doi.org/10.1038/nmeth.2886')):
        t=main.read_text();c('SourcefivePCRandpool','Five PCR reactions were performed for each sample and pooled'in t,True);c('Sourcetentransfections','Ten such transfections were performed for each library'in t,True);c('SourceactualPacBioRSendpoint','PCR amplicons were sequenced using a PacBio RS'in t,True)
    c('Reviewedpublicationinventory',g.publication_problems(),[])
    c('ActualanalyticalallocationtypedQC',g.materials['qubit_selected'].kind,K.QC)
    g.input('unreviewed_added_stock','Regression-only unreviewed input',K.CONDITION)
    c('Unreviewedinventorycannotautopublish',any('unreviewed_added_stock' in issue and 'source-inventory' in issue for issue in g.publication_problems()),True)
    c.report()

PAGE_FILE = 'sif_seq.html'
def render_page():
    from page import head, info
    from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
    from protocol_views import assemble_page, OligoSection, OligoEntry
    from seqprimers import read_spec, read_spec_table
    g=protocol_graph().require_publishable()
    oligos=OligoSection('Known cloning and recovery oligos',tuple(OligoEntry(name,tuple(oligo_scene(name).strands['oligo'].segs),mods=('phosphorothioate before terminal 3′ T' if name=='adaptor_a' else '5′ phosphate' if name=='adaptor_b' else '')) for name in ('adaptor_a','adaptor_b','forward','reverse')))
    sorted_recovery = workflow_panel(
        workflow_from_protocol_graph(g, 'sorted_library',
                                     stop_steps=frozenset({'sorted1_pcr'})),
        caption="From one representative recovery amplicon to the selected library",
    )
    input_recovery = workflow_panel(
        workflow_from_protocol_graph(g, 'input_library',
                                     stop_steps=frozenset({'input_control_allocation'})),
        caption="Unsorted-control genomic recovery",
    )
    return assemble_page(g, [
        head('SIF-seq — enhancer selection and sequencing'),
        '<div class="wrap" data-protocol-complete="true"><h1>SIF-seq</h1>',
        info('Source: <a href="https://doi.org/10.1038/nmeth.2886">Dickel et al.</a>. '
             'The published article (Methods, p. 8 of the Nature Methods PDF) and its '
             'supplement supply the modeled sections; the associated manuscript agrees '
             'on every preparation step used here.'),
        info('The article prints <strong>1% w/v saline</strong> and a '
             '<strong>0.4 µm strainer</strong>. The actual strainer specification '
             'remains unverified.'),
        '<h2>Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', None, 'Recovered mouse genomic insert', 'include'),
        ), 'The YFP-selected sample and unsorted control have separate PacBio RS libraries. '
           'Exact SMRT finishing, primer placement, barcode assignments and run lengths remain open.'),
        '<h2>YFP-selected library</h2>', sorted_recovery,
        '<details><summary>Unsorted control recovery</summary>', input_recovery, '</details>',
        '<details><summary>Full preparation and other material outcomes</summary>',
        protocol_graph_panels(g), '</details>',
        '<details><summary>Supporting molecular views and research notes</summary>',
        oligos,
        panel(adaptor_scene().rows(), caption='Published Y-adaptor orders. '
              'The heterogeneous BAC ligation products are unresolved.'),
        panel(initial_reverse_binding_scene(g.materials['clone_pcr_input_selected'].state).rows(),
              caption='INFERRED — local attB2R contact on the retained denatured BAC–attB2 strand.'),
        '<p>The QIAamp workup follows a conditional 2012 handbook reference. '
        'Study settings and eluent remain open. The source leaves complete '
        'BAC inserts, vector/genomic junctions and off-target products unresolved.</p>',
        '<p><a href="01_sif-seq.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])

if __name__=='__main__':selftest()
