"""Source-local TF-chRDP: shared immunocapture, independent DNA/RNA libraries."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct,Scene,Segment,feature,complement_segments,MolecularState,
                     Workflow,workflow_panel)
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceCoverage,SequencingPlan
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer
from tagmentation import compact_gapped_duplex
import illumina as il
import nextera as nx
import seqprimers as sp
AUTHORITY = (
    "Ning et al. 2025, PMC11925928 Methods 3.13 and 3.18; "
    "Yang et al. 2025, PMC11901021 Table 1 and §§3.1, 4.3–4.4; "
    "Vazyme TD202 v24.1 and S603 v9.1 compatible indexed primer section."
)
PAGE_FILE = 'tf-chrdp.html'

INDEX_WIDTH = 8
I5 = feature('tfchrdp.i5', 'sample_index', 'unknown',
             note='TD202 i5 family; study revision and member unassigned')
I7 = feature('tfchrdp.i7', 'sample_index', 'unknown',
             note='TD202 i7 family; study revision and member unassigned')


def inferred_transfer(substrate):
    """Selected heteroadapter candidate with the same-stock comparator arms."""
    core = Segment(substrate, 'N' * 26, placeholder=True)
    left = Segment('Left insert stagger', 'N' * nx.TAGMENTATION_GAP, placeholder=True)
    right = Segment('Right insert stagger', 'N' * nx.TAGMENTATION_GAP, placeholder=True)
    s5 = Segment('S5 handle', nx.S5, 'r1', inferred=True)
    s7 = Segment('S7 handle', nx.S7, 'r2', inferred=True)
    me = Segment('Mosaic end', nx.ME, 'me', inferred=True)
    me_rc = Segment('Mosaic complement', nx.ME_RC, 'me', inferred=True)
    tagged = Scene()
    tagged.strand('left', [s5, me, left, core], label='Inferred S5 transfer strand')
    tagged.anneal('right', [s7, me, right, *complement_segments((core,))],
                  to='left', pair=(substrate + "'", substrate),
                  label='Inferred S7 transfer strand')
    tagged.anneal('left short', [me_rc], to='left', pair=(me_rc.name, me.name))
    tagged.anneal('right short', [me_rc], to='right', pair=(me_rc.name, me.name), above=True)
    compact_gapped_duplex(tagged, top='left', bottom='right', left_short='left short',
                          right_short='right short', gap_nt=nx.TAGMENTATION_GAP)
    filled = Construct([
        *tagged.strands['left'].segs,
        *complement_segments(tagged.strands['right'].segs[:-1]),
    ], name='Inferred copy-completed Tn5 sites')
    return tagged, filled


def primer_orders():
    return (
        Construct([
            Segment('P5', il.P5, 'p5', inferred=True),
            Segment('i5', 'N' * INDEX_WIDTH, 'cbc', feature=I5),
            Segment('S5 handle', nx.S5, 'r1', inferred=True),
        ], name='TD202-compatible i5 primer'),
        Construct([
            Segment('P7', il.P7, 'p7', inferred=True),
            Segment('i7', 'N' * INDEX_WIDTH, 'cbc', feature=I7),
            Segment('S7 handle', nx.S7, 'r2', inferred=True),
        ], name='TD202-compatible i7 primer'),
    )


# Curator-reviewed inventory of this source's actual inputs and operations.
# These fixed source groups do not enumerate graph nodes at runtime. Repetition
# follows the source's control/production arms, not a shared biological recipe.
SHARED_CAPTURE_SCOPE = (
    'source_cells','treat','fu','initial_wash','initial_wash_conditions',
    'fa','fa_stock','fa_quench','fa_glycine','fa_quench_conditions',
    'fa_wash','fa_wash_conditions','egs','egs_stock','egs_quench',
    'egs_glycine','egs_quench_conditions','egs_wash','egs_wash_conditions',
    'treatment_pool','treatment_pool_scope','sample','lysis','lysis_buffer',
    'permeabilize','sds','nuclear_wash','nuclear_wash_conditions',
    'sonic_resuspend','sonic_buffer','sonic_allocate','sonic1','sonic1_conditions',
    'sonic2','sonic2_conditions','sonic3','sonic3_conditions','sonic_pool',
    'clarify','clarify_conditions','preclear_beads_raw','preclear_beads_wash',
    'preclear_beads_wash_conditions','ip_beads_raw','ip_beads_wash',
    'ip_beads_wash_conditions','anti_p53','antibody_load','antibody_conditions',
    'preclear','preclear_binding_conditions','preclear_remove','preclear_remove_conditions','preip_qc_allocate',
    'antibody_wash','antibody_wash_conditions','ip','ip_binding_conditions','ip_wash','ip_wash_conditions',
    'three_fractions',
)
DNA_RECOVERY_SCOPE = ('decrosslink','pk','buffers','column','column_conditions','collect','quant')
RNA_RECOVERY_SCOPE = (
    'decrosslink','pk','rna_buffer','boil','boil_conditions','trizol','trizol_supply',
    'chloroform','chloroform_supply','chloroform_conditions','ethanol','ethanol_supply',
    'column_load','column_load_conditions','column_rwt','column_rwt_conditions','dnase_mix_stock','dnase_mix_components',
    'dnase','rwt_first','rwt_conditions','rwt_reapply','rwt_reapply_conditions',
    'rna_wash','rna_wash_conditions','dnase_inactivate','dnase_stop','rt_input',
    'hexamers','rt_dntp','prime','ssiii','rnaseout','rt_other','rt','pol1','rnaseh',
    'ligase','second_dntp','second_buffer','second','t4pol','t4pol_stock',
    'edta','stop','stop_conditions','cdna_clean','cdna_clean_conditions',
    'cdna_collect','cdna_qc',
)
TAGMENT_PCR_SCOPE = (
    'template','tn5_stock','tn5_components','tag','tag_conditions','sds','sds_supply',
    'master_stock','master_components','index_one','index_two','copy_sites','pcr',
)
TESTING_SCOPE = ('test_clean','test_clean_conditions','test_analysis')
LIBRARY_SELECTION_SCOPE = (
    'volume','eb','first_size','first_selection','second_size','second_size_conditions',
    'second_selection','library_collect','library_quant','loading','load','library',
)

def declare_page_scope(g):
    g.declare_reviewed_scope(SHARED_CAPTURE_SCOPE,
        'Published TF-chRDP main Methods3.1–3.9: selected HCT116/5-FU/p53 route, same-treatment pool, actual three sonication tubes, pre-IP QC aliquots, bead preparation and three post-IP fractions. Aggregate cardinality and molecular occupancy remain unassigned.')
    for prefix in ('dna_control','dna'):
        g.declare_reviewed_scope(tuple(prefix+'_'+target for target in DNA_RECOVERY_SCOPE),
            'Published Methods3.11.1/3.12: separately processed DNA QC and IP-DNA, source buffers/proteinase K, column workup, eluate transfer and analytical fractions.')
    g.declare_reviewed_scope(('dna_bead_remove','dna_bead_remove_conditions'),
        'Published Methods3.12: magnetic removal of production IP beads before DNA purification; no bead-removal step invented for the bead-free input control.')
    for prefix in ('rna_control','rna'):
        g.declare_reviewed_scope(tuple(prefix+'_'+target for target in RNA_RECOVERY_SCOPE),
            'Published Methods3.11.2/3.14–3.17: distinct RNA workup, actual retained/reapplied RWT flow-through, DNase mix, random-hexamer SSIII and second-strand/T4-polymerase processing. Inventory classes do not assign full kit formulations or occupied products.')
    for prefix in ('dna_control','dna','rna_control','rna'):
        g.declare_reviewed_scope(tuple(prefix+'_'+target for target in TAGMENT_PCR_SCOPE),
            'Published Methods3.13.1–3.13.2 and explicit RNA reuse3.18: actual Tn5/PCR supplies, same-stock component classes and paired index-primer functions. DNA-test dose is a reference, not an invented optimized production amount or canonical oligo body.')
    for prefix in ('dna_control','rna_control'):
        g.declare_reviewed_scope(tuple(prefix+'_'+target for target in TESTING_SCOPE),
            'Published Methods3.13.1/3.18: input-derived test cleanup and Qubit/Qsep suitability measurement; controls are not sequenced or physically pooled with production libraries.')
    for prefix in ('dna','rna'):
        g.declare_reviewed_scope(tuple(prefix+'_'+target for target in LIBRARY_SELECTION_SCOPE),
            'Published Methods3.13.3–3.13.4 and3.18: first0.61x supernatant, second19ul bead addition, eluate/analytical/loading allocations and independent NovaSeqPE150 DNA/RNA endpoints. Optimized yields, whole molecules and read landing remain unresolved.')
    for item,target in (('scope','source_cells'),('array_scope','sonic_allocate'),('kit_scope','dna_tag')):
        g.cover_source_item(SourceCoverage(item,'modelled',target))
    return g.require_publishable()

def unknown_scene(name):
    sc=Scene();sc.strand('source',[Segment(name,'[whole source molecule unassembled]',placeholder=True)]);return sc

class T:
    def __init__(self,g,x):self.g=g;self.x=x
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return self.g.input(key,label,kind,**kw),role
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,ports=(),kind=S.MAGIC,geometry=None,state=None,source=None):
        y=self.g.product(key+'_product','Actual '+label+' mixture; wholeoccupiedmolecules/recoveryunassembled',K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Source-localpositiveoperation; completeoccupiedsubstrates/products/formulations/individualmolecularfatesunassembled, notabsence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        if source is not None:kw['source']=source
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y;return y
    def clean(self,key,label,ports=(),*,state=None):
        y=self.g.product(key+'_kept','Actual retained '+label+' fraction; recoveryunassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_excluded','Actual removed '+label+' fractions',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_conditions',label))+tuple(ports),(y,w));self.g.discard(w,'Actualsourceexcludedfraction, notperfectmolecularspecificity');self.x=y;return y
    def take(self,key,label,rest,qc=False,*,state=None):
        a=self.g.product(key+'_selected',label,K.QC if qc else K.MOLECULAR,state=state);r=self.g.product(key+'_rest',rest,K.MOLECULAR,state=state);self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(a,r));self.g.mark_terminal(Terminal(a.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else rest));self.x=r if qc else a;return self.x
    def components(self,key,label,items):
        st=self.g.input(key+'_stock',label,K.MOLECULAR);xs=[self.g.product(key+'_'+name,caption,kind,**kw)for name,caption,kind,role,kw in items];self.g.react(key+'_components','Components ofSAMEactualstock; nofreshduplicateadditions/physicalseparation',S.GENERIC,((st,R.TEMPLATE),),tuple(xs),changes_molecule=False);return tuple((x,row[3])for x,row in zip(xs,items))

def washed_beads(g,key,label):
    raw=g.input(key+'_raw',label,K.MOLECULAR);b=T(g,raw);b.clean(key+'_wash','Three1ml0.1percentTritonDPBS washes; retainProteinGbeads');return b.x

def dna_recover(t,key,control=False):
    te = '30 µL TE into the 10 µL QC aliquot' if control else '40 µL TE into the bead preparation'
    t.op(key+'_decrosslink', 'Treat the DNA preparation with Proteinase K at 65 °C overnight, 900 rpm',
         kind=S.DEPROTEINIZATION, source='Published §3.11.1',
         ports=(t.stock(key+'_pk', '10 µL Proteinase K'),
                t.cond(key+'_buffers', te + ' and 50 µL ChIP elution buffer')))
    recovered = molecular_class('dna')
    if not control:
        t.clean(key+'_bead_remove', 'Separate the original IP beads from the DNA fraction',
                state=recovered)
    t.clean(key+'_column', 'Recover chromatin DNA from the cleanup column', state=recovered)
    t.take(key+'_collect', 'Actual 14 µL of 15 µL DNA eluate',
           'Untransferred 1 µL DNA elution stock', state=recovered)
    t.take(key+'_quant', 'Actual Qubit 4 analytical allocation; Qsep fragment QC on control only',
           'DNA stock after analytical allocation', qc=True, state=recovered)
    return t.x

def rna_to_cdna(t,key,control=False):
    buffer = '85 µL into the 10 µL RNA QC aliquot' if control else '95 µL into the RNA IP bead preparation'
    t.op(key+'_decrosslink', 'Treat the RNA preparation with Proteinase K at 50 °C for 45 minutes, 900 rpm',
         kind=S.DEPROTEINIZATION, source='Published §3.11.2',
         ports=(t.stock(key+'_pk', '5 µL Proteinase K'),
                t.cond(key+'_rna_buffer', 'RNA Proteinase K buffer: ' + buffer)))
    t.op(key+'_boil', 'Heat the RNA preparation and cool it before TRIzol addition',
         kind=S.THERMAL_TREATMENT, source='Published §3.11.2',
         ports=(t.cond(key+'_boil_conditions', '95 °C for 10 minutes, then ice for 5 minutes'),))
    extraction_source = "Published Methods §§3.11.2 and 3.14.1–3.14.2"
    t.op(key+'_trizol', 'Mix and incubate the released RNA preparation with TRIzol',
         ports=(t.cond(key+'_trizol_supply', '500 µL TRIzol; vortex 10 s and incubate 10 min at room temperature'),),
         kind=S.GENERIC, state=t.x.state, source=extraction_source)
    aqueous = t.g.product(key+'_chloroform_kept', 'Transferred RNA-bearing aqueous phase',
                          K.MOLECULAR, state=unknown_scene('RNA in the recovered aqueous phase'))
    excluded = t.g.product(key+'_chloroform_excluded', 'Organic phase, interface and untransferred liquid',
                           K.WASTE)
    t.g.react(key+'_chloroform', 'Separate the phases and transfer the aqueous supernatant',
              S.EXTRACTION, ((t.x,R.TEMPLATE), t.cond(key+'_chloroform_supply', '100 µL chloroform'),
                             t.cond(key+'_chloroform_conditions', 'Vortex 10 s, centrifuge at 16,100 rcf for 15 min at 4 °C and transfer 400 µL')),
              (aqueous, excluded), source=extraction_source)
    t.g.discard(excluded, 'Physical fractions left behind at the aqueous transfer.')
    t.x = aqueous
    t.op(key+'_ethanol', 'Mix the transferred aqueous fraction with ethanol for column loading',
         ports=(t.cond(key+'_ethanol_supply', '600 µL absolute ethanol'),),
         kind=S.GENERIC, state=aqueous.state, source=extraction_source)
    column_rna = unknown_scene('RNA retained on the MinElute membrane')
    t.clean(key+'_column_load', 'Load the RNA mixture onto MinElute in successive aliquots of up to 700 µL',
            state=column_rna)
    t.clean(key+'_column_rwt', 'Wash the loaded column with 350 µL Buffer RWT before DNase',
            state=t.x.state)
    dn=t.components(key+'_dnase_mix','Actual80ulpreparedDNaseIincubationmix:70ulRDD+10ulDNasestock',(('dnase','DNaseIcomponentofsame80ulphysicalmix',K.CATALYST,R.CATALYST,{}),('buf','RDDcomponentofsame80ulphysicalmix',K.CONDITION,R.CONDITION,{})))
    t.op(key+'_dnase','On-columnDNase20–30C15min',ports=dn,kind=S.DIGESTION)
    # Source specifically reapplies the RWT flow-through once before discarding it.
    bound=t.g.product(key+'_rwt_bound','Actualcolumn-boundRNAfraction afterfirst500ulRWTpass',K.MOLECULAR);flow=t.g.product(key+'_rwt_flow','ActualRWTflowthrough RETAINEDforone reapplication',K.MOLECULAR)
    t.g.react(key+'_rwt_first','Sourcefirst500ulRWTpass:keepflowthrough temporarily',S.CLEANUP,((t.x,R.TEMPLATE),t.cond(key+'_rwt_conditions','Source500ulRWT/10000rpm15s')),(bound,flow))
    rejoined=t.g.product(key+'_rwt_reapplied','ActualcolumnRNA aftersameflowthroughreapplied',K.MOLECULAR);w=t.g.product(key+'_rwt_discard','Actualexcludedsecondpassflowthrough',K.WASTE);t.g.react(key+'_rwt_reapply','Reapply SAMEretainedRWTflowthrough to SAMEcolumn',S.CLEANUP,((bound,R.TEMPLATE),(flow,R.STRUCTURAL),t.cond(key+'_rwt_reapply_conditions','10000rpm15s; secondflowthroughdiscarded')),(rejoined,w));t.g.discard(w,'Source secondpassRWTflowthroughdiscarded');t.x=rejoined
    t.clean(key+'_rna_wash','500ulRPE then500ul80percentEtOH/2minspin/dry5min/elute14ulwater')
    t.op(key+'_dnase_inactivate','65C15min afterRNAelution',ports=(t.cond(key+'_dnase_stop','Actualsourceheatprogramme'),),kind=S.QUENCHING)
    t.take(key+'_rt_input','Actual13ulRNAof14uleluate','Untransferred1ulRNAeluate')
    n6=Scene();n6.strand('randomprimer',[Segment('Randomhexamer','NNNNNN',note='Source randomprimingfamily; NOT deduplicationUMI')])
    hexamer = t.stock(key+'_hexamers','1 µL of 50 ng/µL random hexamer stock',
                      K.OLIGO,R.STRUCTURAL,state=n6)
    nucleotides = t.stock(key+'_rt_dntp','1 µL of 10 mM dNTP mix',K.MOLECULAR,R.STRUCTURAL)
    primed = t.g.product(key+'_prime_product','RNA with co-present primer and nucleotide mixture',K.MOLECULAR)
    primer = t.g.product(key+'_primed_hexamer','Random hexamer already present in the primed mixture',
                         K.OLIGO,state=n6)
    carried_nucleotides = t.g.product(key+'_primed_nucleotides',
                                     'dNTPs already added to the priming mixture', K.MOLECULAR)
    t.g.react(key+'_prime','Add hexamers and dNTPs, heat 65 °C for 5 min, then chill on ice',
              S.HYBRIDIZATION,((t.x,R.TEMPLATE),hexamer,nucleotides),(primed,primer,carried_nucleotides))
    t.x=primed
    t.op(key+'_rt','Copy random-primed RNA with SuperScript III at 25 °C for 10 min, then 50 °C for 50 min',
         kind=S.REVERSE_TRANSCRIPTION,
         state=molecular_class('hybrid'),
         ports=((primer,R.STRUCTURAL),(carried_nucleotides,R.STRUCTURAL),t.stock(key+'_ssiii','1 µL of 200 U/µL SuperScript III'),
                t.stock(key+'_rnaseout','1 µL of 40 U/µL RNaseOUT',K.MOLECULAR,R.STRUCTURAL),
                t.stock(key+'_rt_other','4 µL water, 3 µL 10× RT buffer, 4 µL of 25 mM MgCl₂ and 2 µL of 0.1 M DTT',
                        K.MOLECULAR,R.STRUCTURAL)))
    t.op(key+'_second','Synthesize the second DNA strand in the RNase H, polymerase I and ligase reaction',
         kind=S.EXTENSION,state=molecular_class('cdna'),
         ports=(t.stock(key+'_pol1','4 µL of 10 U/µL E. coli DNA polymerase I'),
                t.stock(key+'_rnaseh','1 µL of 2 U/µL E. coli RNase H'),
                t.stock(key+'_ligase','1 µL of 10 U/µL E. coli DNA ligase'),
                t.stock(key+'_second_dntp','3 µL of 10 mM dNTP mix',K.MOLECULAR,R.STRUCTURAL),
                t.cond(key+'_second_buffer','81 µL water and 30 µL 5× Invitrogen Second Strand Buffer; '
                       '150 µL reaction at 16 °C for 2 h')),
         source='Published Methods 3.16 and Invitrogen Second Strand Buffer 10812-014 MAN0000906 Rev. 2.0.')
    blunt = Scene.duplex([Segment('Selected RNA-derived cDNA duplex','XXXXXX',
                                  placeholder=True,inferred=True)],
                         label='INFERRED selected blunt-ended cDNA')
    t.op(key+'_t4pol','Blunt the second-strand cDNA with T4 DNA polymerase',kind=S.END_REPAIR,
         ports=(t.stock(key+'_t4pol_stock','3.3 µL of 3 U/µL NEB M0203S T4 DNA polymerase; '
                        '12 °C for 15 min at 1100 rpm'),),state=blunt,
         source='Published Methods 3.16 and NEB M0203 product information on blunt-end repair.')
    t.op(key+'_stop','Add10ul0.5MEDTAonice',ports=(t.stock(key+'_edta','Actual10ul0.5MEDTA',K.MOLECULAR,R.STRUCTURAL),t.cond(key+'_stop_conditions','Actualsourceiceprogramme')),kind=S.QUENCHING,state=blunt)
    t.clean(key+'_cdna_clean','Actual294ulAMPure(1.8x)/two800ul80percentEtOH/dry~3min/elute14ulEB',state=blunt)
    t.take(key+'_cdna_collect','Actual12ulof14ulcDNAeluate','Untransferred2ulcDNAelutionstock',state=blunt)
    t.take(key+'_cdna_qc','ActualQubit4/Qsep analyticalallocation','cDNAstockafteractualQC',qc=True,state=blunt)
    return t.x

def tagment(t,key,testing=False):
    dose='ActualspecifiedDNAQCtest8ul4ngtemplate/0.33ulTn5'if key=='dna_control'else'Source-selectedworkingtemplate/Tn5allocation; actualoptimizedamountunassigned. SourceDNA-testingreference8ul4ng/.33ulTn5 isnotassignedasoptimizeddose'
    t.take(key+'_template',dose,'UntransferredsourceDNA/cDNAstock afterselectedTn5allocation',state=t.x.state)
    loaded=t.components(key+'_tn5','Selected active BGI LS-EZ-E-00009O Tn5 mixture; '+dose+'; study loading step unassigned',(('enzyme','Tn5catalystcomponentofSAMEactualselectedtransposomestock; sourceDNA-testreference0.33ul, optimizeddoseunassigned',K.CATALYST,R.CATALYST,{}),('adapters','SourcefunctionalDNAadaptercomponentsofSAMEactualselectedTn5stock; wholeorders/speciesunassembled',K.ADAPTER,R.STRUCTURAL,{'state':unknown_scene('SourceTn5adapterinventoryunassembled')})))
    substrate = 'RNA-derived cDNA interval' if key.startswith('rna') else 'Chromatin DNA interval'
    tagged, filled = inferred_transfer(substrate)
    t.op(key+'_tag','Tagment the selected DNA with Tn5',kind=S.TAGMENTATION,state=tagged,
         ports=loaded+(t.cond(key+'_tag_conditions','55 °C for 10 min, then cool to 4 °C. '
                             'The DNA test used 6.67 µl water, 8 µl template, 5 µl 4× THS TD and 0.33 µl Tn5. Section 3.18 reuses the '
                             'workflow for cDNA. Optimized production dose is unassigned.'),))
    t.op(key+'_sds','Quench the tagmentation reaction with SDS',kind=S.QUENCHING,state=tagged,
         ports=(t.cond(key+'_sds_supply','3 µl 0.2% SDS, 37 °C for 5 min, room temperature '
                       'for 5 min, then on ice for more than 5 min'),))
    master=t.components(key+'_master','Actual25ulHigh-Fidelity2xPCRMasterMixNEBM0541 referenceallocation',(('enzyme','DNApolymerasecomponentofSAMEactual25ulmastermix',K.CATALYST,R.CATALYST,{}),('nt','NucleotidecomponentsofSAMEactual25ulmastermix',K.MOLECULAR,R.STRUCTURAL,{}),('buffer','BuffercomponentsofSAMEactual25ulmastermix',K.CONDITION,R.CONDITION,{})))
    forward, reverse = primer_orders()
    i5 = PCRPrimer(forward.name, forward.top(), len(nx.S5), inferred=True)
    i7 = PCRPrimer(reverse.name, reverse.top(), len(nx.S7), inferred=True)
    index_one = t.stock(key+'_index_one', i7.name, K.OLIGO, R.STRUCTURAL,
                        state=reverse, inferred=True)
    index_two = t.stock(key+'_index_two', i5.name, K.OLIGO, R.STRUCTURAL,
                        state=forward, inferred=True)
    program=t.cond(key+'_pcr_program','72 °C 3 min, 98 °C 30 s, eight cycles at 98 °C 15 s, 60 °C 30 s and 72 °C 3 min, then 72 °C 5 min')
    t.g.declare_reviewed_scope((key+'_pcr_program',), 'Published PMC11925928 Methods, line 421')
    t.op(key+'_copy_sites', 'Complete the two adapter copies in the indexing PCR mixture',
         ports=master+(program,), kind=S.EXTENSION,
         state=Scene.duplex(filled.segments, label=filled.name),
         source=AUTHORITY)
    geometry = PCRGeometry.exact(
        filled, i5, i7,
        statement='The compatible primer tips pair to the copied S5 and S7 handles. '
                  'Study-specific index members remain open.',
        amplicon_id=key+'_pcr_product')
    finished = pcr_product(geometry, forward, reverse, name='Inferred indexed TF-chRDP duplex',
                           whole_placeholders=True)
    t.op(key+'_pcr', 'Inferred — add P5 and P7 during indexing PCR',
         ports=(index_one, index_two)+master+(program,), kind=S.PCR,
         state=Scene.duplex(finished.segments, label=finished.name),
         geometry=geometry, source=AUTHORITY)
    if testing:
        t.clean(key+'_test_clean','Source1xAMPureaftertestingPCR')
        t.take(key+'_test_analysis','ActualQubit/QseptestingQC; source250–600bp/>30ngsuitabilitycriteria, not imposed yield','UntransferredTn5teststockafteranalysis',qc=True);t.g.mark_terminal(Terminal(t.x.id,Disposition.UNRESOLVED,'Remaininganalyticalteststock, notsequenced'));return
    indexed = t.x.state
    t.op(key+'_volume','Adjust the PCR product volume with EB',
         ports=(t.stock(key+'_eb','EB volume adjustment',K.MOLECULAR,R.STRUCTURAL),),
         kind=S.GENERIC,state=indexed)
    sup=t.g.product(key+'_first_supernatant','Retained first 0.61× supernatant',
                    K.MOLECULAR,state=indexed)
    beads=t.g.product(key+'_first_beads','Excluded first bead-bound fraction',K.WASTE)
    first_selection=t.stock(key+'_first_selection','61 µL AMPure',K.SELECTION,R.SELECTION)
    t.g.react(key+'_first_size','Retain the first selection supernatant',
              S.SELECTION,((t.x,R.TEMPLATE),first_selection),(sup,beads),changes_molecule=False)
    t.g.discard(beads,'Actual first bead-bound fraction excluded.')
    t.x=sup
    t.clean(key+'_second_size','Add beads to the transferred supernatant and recover the bead eluate',
            ports=(t.stock(key+'_second_selection','19 µL AMPure',K.SELECTION,R.SELECTION),),
            state=indexed)
    t.take(key+'_library_collect','Actual 6 µL of 8 µL finished library eluate',
           'Untransferred 2 µL finished library eluate',state=indexed)
    t.take(key+'_library_quant','Actual Qubit 4 analytical allocation',
           'Final library remaining after quantification',qc=True,state=indexed)
    t.take(key+'_loading','Selected final sequencing aliquot; amount unassigned',
           'Untransferred finished library stock',state=indexed)
    lib = t.g.product(key + '_library', 'Selected ' + key + ' library loading aliquot',
                      K.LIBRARY,state=indexed)
    t.g.react(key + '_load', 'Load the NovaSeq 6000 paired-end run',
              S.GENERIC, ((t.x, R.TEMPLATE),), (lib,), changes_molecule=False)
    t.g.sequence(lib, SequencingPlan(
        library=finished, primers=(sp.NEXTERA['R1'], sp.NEXTERA['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='The published Methods specify paired 150-base reads for the separate DNA and RNA-derived '
                   'libraries. Primer contacts are inferred. Actual index read cycles and members remain open.',
    ))

def protocol_graph():
    g=ProtocolGraph('TF-chRDP sharedp53capture and separateDNA/RNAlibraryroutes',authority=AUTHORITY,representation='published_instance');cells=g.input('source_cells','Actualsame-treatmentHCT116culturecollection; dishnumbersunassigned, notone30Mcelldish',K.BIOLOGICAL,primary=True);t=T(g,cells)
    t.op('treat','375uM5FU9h selectedtreatment, notDMSOcontrol',ports=(t.stock('fu','Actual5FU375uM culturemediumallocation; aggregateamountunassigned',K.MOLECULAR,R.STRUCTURAL),))
    t.clean('initial_wash','Two20mlDPBS washes perdishreference')
    t.op('fa', 'Cross-link with formaldehyde first', kind=S.CROSS_LINKING,
         source='Published §3.3.1',
         ports=(t.cond('fa_stock', '20 mL of 1% formaldehyde per dish, 20 min at room temperature and 50 rpm'),))
    t.op('fa_quench','Glycine1.74ml2.5Mperdishreference/0.2Mfinal/10min',ports=(t.stock('fa_glycine','Actualaggregateglycineallocations; sourceperdishreference retained',K.MOLECULAR,R.STRUCTURAL),t.cond('fa_quench_conditions','ActualRT10min50rpm')),kind=S.QUENCHING);t.clean('fa_wash','Two20mlDPBS washesperdishreference')
    t.op('egs', 'Cross-link the washed cells with EGS', kind=S.CROSS_LINKING,
         source='Published §3.3.2',
         ports=(t.cond('egs_stock', '20 mL of 2 mM EGS per dish, 45 min at room temperature and 50 rpm'),))
    t.op('egs_quench','Glycine1.74ml2.5Mperdishreference/10min',ports=(t.stock('egs_glycine','Actualaggregateglycineallocations',K.MOLECULAR,R.STRUCTURAL),t.cond('egs_quench_conditions','ActualRT10min50rpm')),kind=S.QUENCHING);t.clean('egs_wash','TwoDPBS washes then coldDPBS/PI rinse/scrape')
    t.op('treatment_pool','Physicalsame-treatmentcellpool after~20Mcellsperdishcollection; dishcardinalityunassembled',ports=(t.cond('treatment_pool_scope','Actualsourcephysicalpool boundary; unknownnumberofcontributingdishstocks, nofakeone-dish30Msample'),))
    t.clean('pooled_cell_wash', 'Pellet the pooled cells and discard the supernatant at 2,000 rpm for 5 min at 4 °C')
    t.op('pooled_cell_resuspend', 'Resuspend the pooled cell pellet in DPBS and count the cells',
         kind=S.GENERIC, source='Published §3.3.3')
    t.take('sample', 'Select a counted aliquot of approximately 30 million cells',
           'Untransferred same-treatment pooled cells')
    t.clean('sample_pellet', 'Pellet the selected aliquot at 5,000 rpm for 5 min at 4 °C')
    g.declare_reviewed_scope(
        ('pooled_cell_wash', 'pooled_cell_wash_conditions', 'pooled_cell_resuspend',
         'sample_pellet', 'sample_pellet_conditions'), 'Published §3.3.3')
    t.op('lysis','10ml0.1percentSDSFAbuffer+PI/RT15min',ports=(t.stock('lysis_buffer','Actual10mlSDSFAbufferwithPI allocation',K.MOLECULAR,R.STRUCTURAL),))
    t.op('permeabilize', 'Permeabilize the nuclei with SDS', kind=S.PERMEABILIZATION,
         source='Published §3.5.2',
         ports=(t.cond('sds', 'Add 1 mL of 10% SDS and rotate at 37 °C for 20 min'),))
    t.clean('nuclear_wash','2000rpm10min4C,retainpellet;10ml0.1percentSDSFAbufferwash then12000rpm15min')
    t.op('sonic_resuspend', 'Resuspend the nuclear pellet before division into sonication tubes',
         kind=S.GENERIC, source='Published §3.6',
         ports=(t.cond('sonic_buffer', '3 mL of 0.1% SDS lysis buffer with protease inhibitor'),))
    tubes=[g.product('sonic_tube_'+str(i),'Actual1mlsonicationtube'+str(i),K.MOLECULAR)for i in range(1,4)];g.react('sonic_allocate','Actual3mlstockdividedintoTHREE1mlsonicationtubes',S.SPLIT,((t.x,R.TEMPLATE),),tuple(tubes));sonics=[]
    for i,x in enumerate(tubes,1):
        t.x=x;t.op('sonic'+str(i),'Source38percentamplitude5min/30son-off/onice',ports=(t.cond('sonic'+str(i)+'_conditions','Actualsameprogramme; fragment/enddistributionunassigned'),),kind=S.FRAGMENTATION);sonics.append(t.x)
    pool=g.product('sonicated_pool','Actualsonicatesreturnedtooriginal15mltube',K.MOLECULAR);g.react('sonic_pool','Sourcephysicalrecombination AFTERthreeactualsonications',S.POOL,tuple((x,R.TEMPLATE)for x in sonics),(pool,));t.x=pool;t.clean('clarify','2000rpm15min4C,RETAINchromatinsupernatant; source1mlcollectiontubes, exactrecoveredarraydistributionunassembled')
    pre=washed_beads(g,'preclear_beads','ActualaggregateProteinGpreclearbeadstock;50ulper-samplereference, subsequent1mlchromatinarray conventionunassembled');cap=washed_beads(g,'ip_beads','ActualaggregateProteinGIPbeadstock;150ulperantibodyreference')
    ab = g.input('anti_p53', '10 µg anti-p53 (sc-126) per sample', K.MOLECULAR)
    loaded = g.product('antibody_beads', 'Anti-p53 bound to prewashed Protein G beads; '
                       'occupancy unassigned', K.MOLECULAR)
    g.react('antibody_load', 'Bind anti-p53 to prewashed Protein G beads', S.BINDING,
            ((cap, R.TEMPLATE), (ab, R.STRUCTURAL),
             t.cond('antibody_conditions', '500 µL 0.1% Triton X-100/DPBS, 8 h at 4 °C and 12 rpm')),
            (loaded,))
    t.op('preclear', 'Bind nonspecific material to the separate preclear beads',
         ports=((pre, R.STRUCTURAL),
                t.cond('preclear_binding_conditions', 'At least 1 h at 4 °C and 12 rpm')),
         kind=S.BINDING)
    t.clean('preclear_remove','Retainpreclearedchromatin, remove nonspecificProteinGboundfraction')
    dq=g.product('dna_qc','Actual10ulpreIPDNAQCsample',K.MOLECULAR);rq=g.product('rna_qc','Actual10ulpreIPRNAQCsample',K.MOLECULAR);production=g.product('ip_chromatin','Actualpreclearedchromatinremainingaftertwo10ulQCaliquots',K.MOLECULAR);g.react('preip_qc_allocate','SourceTWO10ulcontrols BEFOREp53IP',S.SPLIT,((t.x,R.TEMPLATE),),(dq,rq,production))
    before=t.x;t.x=loaded;t.clean('antibody_wash','Two1ml0.1percentTritonDPBS washesbeforechromatinIP');washed=t.x;t.x=production
    t.op('ip', 'Bind p53-associated chromatin to the washed antibody beads',
         ports=((washed, R.STRUCTURAL),
                t.cond('ip_binding_conditions', 'Overnight at 4 °C and 12 rpm')),
         kind=S.BINDING)
    t.clean('ip_wash','RemoveIPsupernatant, threeLowSalt/twoHighSalt/twoTEwashes1mleach4C5min')
    dna=g.product('dna_fraction','ActualpostwashbeadcomplexallocationforDNA',K.MOLECULAR);rna=g.product('rna_fraction','ActualpostwashbeadcomplexallocationforRNA',K.MOLECULAR);protein=g.product('protein_fraction','ActualpostwashbeadcomplexallocationforLC-MS/MSproteinidentification; NOTDNAbarcode',K.MOLECULAR);g.react('three_fractions','AllocateactualwashedcomplexestoTHREEseparatetubes; fractionsizesunassigned',S.SPLIT,((t.x,R.TEMPLATE),),(dna,rna,protein));g.mark_terminal(Terminal(protein.id,Disposition.UNRESOLVED,'Actualnon-NGSassaycontinuation outside thismodel; LC-MS/MSfraction isnot aQCcontrol orDNA/RNAsequencinglibrary'))
    for key,stock in [('dna_control',dq),('dna',dna)]:
        t.x=stock;dna_recover(t,key,control=key.endswith('control'));tagment(t,key,testing=key.endswith('control'))
    for key,stock in [('rna_control',rq),('rna',rna)]:
        t.x=stock;rna_to_cdna(t,key,control=key.endswith('control'));tagment(t,key,testing=key.endswith('control'))
    g.add_source_item(SourceItem('scope',AUTHORITY,'Source-qualified shared IP and independent DNA/RNA workflows; no perfect-purity or whole-library molecule claim.'))
    g.add_source_item(SourceItem('array_scope','~20Mcellsperdish pooledbytreatment→30Mselectedsample; threeactual1mlsonications.','Actualdishcardinality, recovered1mlchromatindistribution andper-samplebeadstockmultiplicityunassembled; nofakephysicalcell/nucleic-acidpool orone-dosecloning.'))
    g.add_source_item(SourceItem('kit_scope','The article names the BGI Tn5 stock and Vazyme TD202 indexing family.', 'The compatible prep is inferred from the same-stock comparator and the vendor primer guides. The actual loaded stock and sample index members remain open.'));return declare_page_scope(g)

def molecular_class(kind,*,substrate='chromatin DNA interval'):
    """Source-supported molecule classes; never fabricated DNA/RNA sequences."""
    sc=Scene()
    if kind in {'precomplex','complex','captured','dna','cdna'}:
        body = role('RNA-derived cDNA fragment' if kind == 'cdna' else substrate, inferred=True)
        bottom, = complement_segments((body,))
        sc.strand('top', [body], label='INFERRED DNA class')
        sc.anneal('bottom', [bottom], to='top', pair=(bottom.name, body.name),
                  unpaired=(bottom.name,), label='DNA complement class')
    if kind in {'precomplex','complex','captured','rna','hybrid'}:
        sc.strand('rna',[role('associated RNA' if kind in {'precomplex','complex','captured'} else 'purified RNA template',inferred=True)],
                  label='Separate RNA class')
        if kind=='hybrid':
            sc.strand('first_cdna',[role('first-strand DNA copied from RNA',inferred=True)],rev=True,
                      label='INFERRED first cDNA')
    if kind=='precomplex':
        sc.note('rna','Native protein / nucleic-acid context before FA/EGS treatment; exact occupied associations are unassembled.')
    if kind in {'complex','captured'}:
        sc.note('rna','Protein association '+('retained by anti-p53 / Protein G capture' if kind=='captured' else 'stabilized by formaldehyde then EGS')+'; crosslink atoms and occupancy unassembled.')
    if kind=='rna':
        sc.strand('n6',[Segment('Source random hexamers','NNNNNN',placeholder=True,length_bp=6)],label='Random hexamers; not UMI')
    return sc


def presentation_workflow(graph, initial, transitions):
    material = graph.materials[initial]
    workflow = Workflow(MolecularState(material.label, tuple(material.state.rows())), track_graph=False)
    for endpoint, title in transitions:
        state = graph.materials[endpoint]
        workflow.react(title, state.state.rows(), name=state.label)
    return workflow


def render_page():
    from page import head, info
    from protocol_views import assemble_page, SequencingReadout, SourceRead, WorkflowSection

    g = protocol_graph()
    dna = presentation_workflow(g, 'dna_template_selected', (
        ('dna_tag_product', 'Tagment chromatin DNA and transfer the inferred S5 and S7 arms'),
        ('dna_copy_sites_product', 'Copy both adapter ends in the indexing mixture'),
        ('dna_pcr_product', 'Add P5 and P7 with the indexed primer pair'),
        ('dna_library', 'Recover the final library after the two bead selections'),
    ))
    rna = presentation_workflow(g, 'rna_rt_product', (
        ('rna_t4pol_product', 'Make and finish double-stranded cDNA'),
        ('rna_tag_product', 'Tagment the recovered cDNA with the same inferred arms'),
        ('rna_copy_sites_product', 'Copy both adapter ends in the indexing mixture'),
        ('rna_pcr_product', 'Add P5 and P7 with the indexed primer pair'),
        ('rna_library', 'Recover the final library after the two bead selections'),
    ))
    return assemble_page(g, [
        head('TF-chRDP — joint capture, separate DNA/RNA libraries'),
        '<main class="wrap" data-protocol-complete="true"><h1>TF-chRDP</h1>',
        info('<a href="https://doi.org/10.3389/fcell.2025.1561540">Ning et al., Frontiers in Cell and Developmental Biology (2025)</a> · <a href="01_tf-chrdp.html">Research notes</a>'),
        '<p>The published HCT116 preparation captures transcription-factor-associated complexes and then separates DNA, RNA and protein fractions.</p>',
        '<h2>Chromatin DNA library</h2>',
        workflow_panel(dna),
        '<h2>Independent RNA-derived library</h2>',
        workflow_panel(rna),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The same-stock comparator and the named Vazyme index family support the inferred '
        'primer contacts. The experimental index members, loaded adapter stock and acquisition '
        'of index reads remain open.</p>',
        *[
            SequencingReadout(
                terminal, caption=f'Inferred P5/P7 library from {material}',
                reads=(SourceRead('Read 1', 150, material, 'include'),
                       SourceRead('Read 2', 150, f'Opposite mate in {material}', 'include')),
            ).render_library(g)
            for terminal, material in (
                ('dna_library', 'chromatin DNA'), ('rna_library', 'RNA-derived cDNA'))
        ],
        '</section>',
        '<details><summary>Shared capture, controls and full physical workflows</summary>',
        WorkflowSection('Source-qualified capture and library workflows'),
        '</details></main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('FA precedes EGS via actual washed stock',g.steps['egs'].inputs[0].material,'fa_wash_kept')
    c('Three actual sonication aliquots',g.steps['sonic_allocate'].outputs,('sonic_tube_1','sonic_tube_2','sonic_tube_3'))
    c('Sonication products recombined onlyafter separate actualtreatment',[x.material for x in g.steps['sonic_pool'].inputs],['sonic'+str(i)+'_product'for i in range(1,4)])
    c('SharedpreIPQCtwo10ulactualcontrols',[x for x in g.steps['preip_qc_allocate'].outputs],['dna_qc','rna_qc','ip_chromatin'])
    c('IP receives QC-depletedchromatin not QCaliquot',g.steps['ip'].inputs[0].material,'ip_chromatin')
    c('ActualthreeIPfractionsnotindividualclonebarcodes',g.steps['three_fractions'].outputs,('dna_fraction','rna_fraction','protein_fraction'))
    c('Protein is nonNGSassaycontinuation not a QCcontrol',g.terminals['protein_fraction'].disposition,Disposition.UNRESOLVED)
    c('DNA begins actual DNAfraction',g.steps['dna_decrosslink'].inputs[0].material,'dna_fraction')
    c('RNA begins actual RNAfraction',g.steps['rna_decrosslink'].inputs[0].material,'rna_fraction')
    c('SeparateDNAQCprocessed from actual10ulcontrol',g.steps['dna_control_decrosslink'].inputs[0].material,'dna_qc')
    c('SeparateRNAQCprocessed from actual10ulcontrol',g.steps['rna_control_decrosslink'].inputs[0].material,'rna_qc')
    for k in ('rna','rna_control'):
        c('DNase fromsame actual80ulmix '+k,g.producer_of(k+'_dnase_mix_dnase').id,k+'_dnase_mix_components')
        c('On-column DNase consumes the prewashed RNA stock ' + k,
          g.steps[k+'_dnase'].inputs[0].material, k+'_column_rwt_kept')
        c('Actualchloroform supply port '+k,any(x.material==k+'_chloroform_supply'for x in g.steps[k+'_chloroform'].inputs),True)
        c('RWTflowthrough physically reapplied not destroyedfirst '+k,g.steps[k+'_rwt_reapply'].inputs[1].material,k+'_rwt_flow')
        c('Firststrand uses selected13ulof14 '+k,g.steps[k+'_prime'].inputs[0].material,k+'_rt_input_selected')
        c('N6randomprimerhasnoUMIfeature '+k,g.materials[k+'_hexamers'].state.strands['randomprimer'].segs[0].feature,None)
        c('Secondstrand not fresh unrelatedRNA '+k,g.steps[k+'_second'].inputs[0].material,k+'_rt_product')
        c('T4pol follows actual secondstrand '+k,g.steps[k+'_t4pol'].inputs[0].material,k+'_second_product')
    for k in ('dna_control','dna','rna_control','rna'):
        c('ActualTn5enzyme andadapter share physicalstock '+k,g.producer_of(k+'_tn5_enzyme').id,g.producer_of(k+'_tn5_adapters').id)
        c('ActualPCRenzyme andNT share physicalmastermix '+k,g.producer_of(k+'_master_enzyme').id,g.producer_of(k+'_master_nt').id)
    for k in ('dna','rna'):
        c('Secondsizefraction uses retained .61xsupernatant '+k,g.steps[k+'_second_size'].inputs[0].material,k+'_first_supernatant')
        c('Libraryonlyselectedfinalloadingstock '+k,g.steps[k+'_load'].inputs[0].material,k+'_loading_selected')
        c('DNA test reference not fabricatedoptimizedproductiondose '+k,'actualoptimizedamountunassigned'in g.materials[k+'_template_selected'].label,True)
        c('Source PE150 '+k,g.sequencing[k+'_library'].read_lengths,{'Read 1': 150, 'Read 2': 150})
        plan = g.sequencing[k+'_library']
        c('Both sequencing primers land on the inferred indexed duplex '+k,
          tuple(sp.locate(plan.library, primer).strand for primer in plan.primers),
          ('bottom', 'top'))
        c('Final recovery carries the actual modeled indexed duplex '+k,
          g.materials[k+'_library'].state, g.materials[k+'_pcr_product'].state)
    c('Onlytwoindependentproductionlibrariessequenced',set(g.sequencing),{'dna_library','rna_library'})
    c('DNA/RNA libraries not physicallymixed',any(set(x.material for x in st.inputs)=={'dna_library','rna_library'}for st in g.steps.values()),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'fcell.2025.1561540_PMC11925928.xml.txt'
    if have(c,Source(p,'https://doi.org/10.3389/fcell.2025.1561540')):
        t=p.read_text()
        for label,needle in [('ActualsourceQCpair','Take two 10 µL aliquots'),('Actualsource3fractions','aliquot the beads into 3 separate tubes'),('RNA source milderdecrosslink','50°C for 45 min'),('ActualsourceRWTreapplication','Reapply the flow-through to the RNeasy MinElute spin column'),('Actualsource19beads','19 μL ((0.8–0.61) × volume)'),('PositivePCRsamephysicalMasterMix','25 μL of High-Fidelity 2× PCR Master Mix')]:c(label,needle in t,True)
    c.report()
if __name__=='__main__':selftest()
