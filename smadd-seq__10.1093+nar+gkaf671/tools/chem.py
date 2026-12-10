"""Private SMAdd-seq selected spheroplast source component, not ONT recipe reconstruction."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned',*,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy = tuple(self.g.product(key + '_' + name, txt,
                                  K.QC if disposition is Disposition.QC else K.MOLECULAR,
                                  state=self.x.state)
                   for name, txt, disposition in branches)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), yy,
                     changes_molecule=False)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y

ANGELICIN_STOCK_UL=50
ANGELICIN_STOCK_UM=10000
DILUENT_UL=490
SPHEROPLAST_UL=500
TOTAL_UL=SPHEROPLAST_UL+ANGELICIN_STOCK_UL+DILUENT_UL
LITERAL_CALCULATED_UM=ANGELICIN_STOCK_UL*ANGELICIN_STOCK_UM/TOTAL_UL
DECLARED_UM=500
WELL_UL=250
UNTRANSFERRED_UL=TOTAL_UL-3*WELL_UL
def protocol_graph():
    b=B('SMAdd-seq selected spheroplast preparation','PublishedPMC12276009main84–98/SI FigS1/S2. Upstreamref30preparationoutsideboundary; SQK-LSK110 end preparation and ligation inferred from the matching genomic DNA guide.','Sourcepreparedspheroplastsfrom250mllogculture; exactsourcepredecessorchemistryunassembled');g=b.g
    b.clean('spheroplast_wash','Source2xTMSorbitolwash/resuspend500ul1.2Msorbitol20mMTris8/1mMMgCl2')
    b.op('add_angelicin','Source50ul10mMangelicinin490ulbufferaddedto500ulsuspension;5minRT',S.GENERIC,(b.stock('angelicin','SourcephysicalangelicinSigmaA0956 stockin100percentethanol; actualtagprecursor',K.MOLECULAR,R.STRUCTURAL),b.cond('mix_conditions','Source5minRT; declared500uM vs literal1040ul/~480.8uM retained as sourcearithmeticdifference')),product='Sourceangelicin/spheroplastmixture, pre-UVnoncovalent/intercalated/freeclassesunassigned; notyetassumedcovalentadduct')
    branches=[('w'+str(i),'Source250ulwell'+str(i),None)for i in range(1,4)]+[('remainder','Nominal290uluntransferredsourcepreirradiationmixture; actualfateunassigned',Disposition.UNRESOLVED)]
    wells=b.split('plate_allocation','Literal1040ulsourceinput→3x250ulwells+nominal290uluntransferred',branches);recovered=[]
    for j,well in enumerate(wells[:3],1):
        b.x=well
        for i in range(1,8):
            b.op('uv'+str(j)+'_'+str(i),'Source365nmUVA5min onice/water, round'+str(i)+'of7',S.CHEMICAL_CONVERSION,(b.cond('uva'+str(j)+'_'+str(i),'SourceStratalinker2400power5.0/4EIKOF15T8BLbulbs; photochemicalconditions'),),product='SourceDNAangelicinadduct/unreacted/crosslinkedsideclasses; position/occupancy/yieldunassigned, notpuremonoadductorperfectaccessibility')
            b.op('dark'+str(j)+'_'+str(i),'Sourcealternating5mindarkincubationonice/water',S.THERMAL_TREATMENT,(b.cond('dark_conditions'+str(j)+'_'+str(i),'Sourcedark/icewater5min'),))
        b.op('well_recovery'+str(j),'SourcesamewellrecoverywithicecoldTMSorbitol100ulwashdescriptor; perwellallocationunassembled',S.GENERIC,(b.cond('recovery_buffer'+str(j),'Sourcewashrecoverybuffer; exactdistributedvolumeunassembled'),));recovered.append(b.x)
    pooled=g.product('irradiated_pool','Actualpooled3wellcontents+sourcewashrecovery',K.MOLECULAR);g.react('pool_wells','Sourcepoolallirradiatedwellsinto1.5mllowadhesiontube',S.POOL,tuple((x,R.TEMPLATE)for x in recovered),(pooled,));b.x=pooled
    b.op('hmw_lysate','Release genomic DNA before Monarch T3060L capture',
         S.EXTRACTION,
         (b.cond('hmw_extraction_conditions', 'Study-specific T3060L lysis and clarification settings unassigned'),),
         product='Extracted preparation for capture; study-specific lysis and clarification unassigned')
    capture = g.product('hmw_captured', 'Washed bead-associated genomic DNA fraction',
                        K.MOLECULAR)
    flowthrough = g.product('hmw_flowthrough', 'Nonretained capture and wash fractions', K.WASTE)
    g.react('hmw_capture', 'INFERRED — capture and wash HMW DNA on Monarch glass beads',
            S.CLEANUP, ((b.x, R.TEMPLATE),
                        b.stock('hmw_beads', 'Monarch DNA Capture Beads', K.SELECTION, R.SELECTION),
                        b.cond('hmw_capture_conditions', 'T3060 glass-bead capture and wash; study settings unassigned')),
            (capture, flowthrough), changes_molecule=False)
    g.discard(flowthrough, 'Removed from the library path; recovery and carryover unassigned')
    insert = Construct([Segment('Unknown genomic duplex interval', 'N' * 20,
                                placeholder=True, inferred=True)],
                       name='Schematic genomic duplex')
    eluate = g.product('hmw_extract_kept', 'Recovered HMW genomic DNA eluate', K.MOLECULAR,
                       state=Scene.duplex(list(insert), label='Marked native genomic DNA; sequence and adduct positions open'))
    residual = g.product('hmw_extract_waste', 'Separated capture beads and residual material', K.WASTE)
    g.react('hmw_extract', 'INFERRED — elute HMW DNA and separate it from the capture beads',
            S.CLEANUP, ((capture, R.TEMPLATE),
                        b.cond('hmw_elution', 'T3060 eluate recovery; study buffer and settings unassigned')),
            (eluate, residual), changes_molecule=False)
    g.discard(residual, 'Excluded capture matrix and residual material')
    b.x = eluate
    qc_source = 'Published PMC12276009, SMAdd-seq Methods, HMW DNA preparation line 94'
    production = g.product('dna_qc_production', 'Remaining high-molecular-weight DNA for library preparation',
                            K.MOLECULAR, state=b.x.state)
    assays = (
        ('qubit', 'Qubit DNA Broad Range kit', 'DNA concentration'),
        ('tapestation', 'TapeStation 4150 genomic DNA ScreenTape', 'Genomic DNA size profile'),
    )
    aliquots = [
        g.product('dna_qc_' + key, f'Separate analytical sample for {label}',
                  K.QC, state=b.x.state)
        for key, label, _ in assays
    ]
    g.react('dna_qc', 'Allocate DNA separately to library preparation and quality assays',
            S.SPLIT, ((b.x, R.TEMPLATE),), (production, *aliquots),
            changes_molecule=False, source=qc_source)
    for (key, label, measurement), aliquot in zip(assays, aliquots, strict=True):
        assay = g.input(key + '_assay', label, K.CONDITION, source=qc_source)
        observed = g.product(key + '_result', measurement, K.QC)
        g.react('measure_' + key, f'Measure the separate aliquot with {label}', S.GENERIC,
                ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (observed,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(observed.id, Disposition.QC, 'Independent analytical material.'))
        g.declare_reviewed_scope((assay.id, 'measure_' + key), qc_source)
    g.declare_reviewed_scope(('dna_qc',), qc_source)
    b.x = production
    b.split('library_input','Source3–4ugHMWDNAselectedforONTkit; otherstockretained',[('selected','Source3–4ugselectedDNA',None),('remainder','UntransferredHMWDNAstock; actualmass/fateunassigned',Disposition.UNRESOLVED)])
    ends = dA_tailed_scene(
        EndPreparedDuplex(insert, five_prime_phosphate=None,
                          five_prime_phosphates=(None, None), overhang_inferred=True),
        label='INFERRED — Opposing 3′ dA ends; native 5′ groups unassigned')
    b.op('ont_end_prep','INFERRED — repair and dA-tail the selected DNA using the SQK-LSK110 guide',
         S.END_REPAIR,(b.stock('ont_repair_mix','NEBNext FFPE DNA Repair Mix'),
                       b.cond('ont_repair_buffer','NEBNext FFPE DNA Repair Buffer'),
                       b.stock('ont_end_prep_mix','NEBNext Ultra II End-prep Enzyme Mix'),
                       b.cond('ont_end_prep_buffer','Ultra II End-prep Reaction Buffer')),
         product='End-prepared DNA with representative opposing 3′ dA tails',state=ends)
    g.declare_reviewed_scope(('ont_repair_buffer', 'ont_end_prep_buffer'),
                             'ONT Ligation sequencing gDNA (SQK-LSK110), DNA repair and end-prep')
    adapter_stock = Scene()
    adapter_stock.strand('AMX-F', [Segment('Historical adapter', '[strands and ends unassigned]',
                                           placeholder=True)])
    adapter = b.stock('ont_adapter','Adapter Mix F (AMX-F)',K.ADAPTER,R.STRUCTURAL,
                      state=adapter_stock)
    ligation_buffer = b.cond('ont_ligation_buffer', 'ONT Ligation Buffer (LNB) in the SQK-LSK110 reference')
    adapted = Scene.duplex(list(insert), label='INFERRED — motor-adapter-bearing native DNA')
    adapted.note('top', 'Attached sequencing adapter and motor (inferred from the SQK-LSK110 route). '
                 'The diagram leaves the occupied end, adapter strand lengths and physical junction open.')
    b.op('ont_ligation','INFERRED — ligate Adapter Mix F to prepared genomic DNA',
         S.LIGATION,(adapter,ligation_buffer,
                     b.stock('ont_ligase','NEBNext Quick T4 DNA Ligase')),
         geometry=AdapterLigationGeometry.unavailable(
             'The kit guide identifies dA-tailed genomic DNA and Adapter Mix F. '
             'The choice of optional end-prep cleanup, exact adapter strands and sealed junction remain unresolved.',
             b.x.state, adapter[0].state),
         product='Adapter-bearing library with other ligation products', state=adapted)
    g.declare_reviewed_scope(('ont_ligation_buffer',),
                             'ONT Ligation sequencing gDNA (SQK-LSK110), Adapter ligation and clean-up')
    cleanup_source = 'ONT Ligation sequencing gDNA (SQK-LSK110), Adapter ligation and clean-up'
    beads = g.input('ont_ligation_beads', 'AMPure XP beads in the SQK-LSK110 reference',
                    K.SELECTION, inferred=True, source=cleanup_source)
    wash = g.input('ont_ligation_wash_buffer', 'Reference LFB or SFB wash buffer; study choice open',
                   K.CONDITION, inferred=True, source=cleanup_source)
    recovered = g.product('ont_ligation_cleanup_kept', 'Recovered native library interval',
                          K.MOLECULAR, state=adapted, inferred=True)
    waste = g.product('ont_ligation_cleanup_waste', 'Separated ligation workup fractions', K.WASTE)
    g.react('ont_ligation_cleanup', 'INFERRED — recover ligated library by the guide bead cleanup',
            S.CLEANUP, ((b.x, R.TEMPLATE), (beads, R.SELECTION), (wash, R.CONDITION)),
            (recovered, waste), source=cleanup_source)
    g.discard(waste, 'Separated by the guide cleanup. Study partition and carryover remain open.')
    g.declare_reviewed_scope((beads.id, wash.id, 'ont_ligation_cleanup'), cleanup_source)
    b.x = recovered
    b.split('loading','Sourceapproximately1.5ugfinishedlibraryselectedforflowcell',[('selected','Sourceapproximately1.5ugloadingaliquot',None),('remainder','Untransferredfinishedlibrarystock; actualmass/fateunassigned',Disposition.UNRESOLVED)])
    library = g.product('library', 'Selected native DNA nanopore library aliquot', K.LIBRARY, state=b.x.state)
    run_source = 'Published SMADD-seq Methods, measurement library preparation, PMC12276009'
    flowcell = g.input('flowcell', 'MinION FLO-MIN106 flow cell with R9.4.1 pores',
                       K.CONDITION, source=run_source)
    g.react('load', 'Load the MinION R9.4.1 flow cell', S.GENERIC,
            ((b.x, R.TEMPLATE), (flowcell, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((flowcell.id, 'load'), run_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Basecall with Dorado, align to sacCer3, and align the current '
                             'signal to k-mers with Uncalled4 before adduct inference.'},
        limitation='The Methods specify SQK-LSK110, FLO-MIN106 and a 24-hour run with MUX scans '
                   'every six hours. ENA experiment SRX28217673 identifies the aligned yeast '
                   'spheroplast library, and SRR32943364 is a single-read MinION deposit. '
                   'Historical adapter, motor and native read-start geometry remain open.',
    ))
    g.declare_reviewed_scope(
        ('source', 'spheroplast_wash_condition', 'spheroplast_wash',
         'angelicin', 'mix_conditions', 'add_angelicin', 'plate_allocation'),
        'Published SMAdd-seq, Angelicin modification of yeast chromatin, PMC12276009 line 90. '
        'The source mixture and well allocations retain the published arithmetic ambiguity.',
    )
    illumination_steps = tuple(
        f'{operation}{well}_{cycle}'
        for well in range(1, 4)
        for cycle in range(1, 8)
        for operation in ('uva', 'uv', 'dark_conditions', 'dark')
    )
    g.declare_reviewed_scope(
        illumination_steps,
        'Published SMAdd-seq, PMC12276009 line 90, seven alternating UVA and dark intervals '
        'on each physically separate spheroplast allocation. Adduct occupancy remains open.',
    )
    g.declare_reviewed_scope(
        ('recovery_buffer1', 'well_recovery1', 'recovery_buffer2', 'well_recovery2',
         'recovery_buffer3', 'well_recovery3', 'pool_wells'),
        'Published SMAdd-seq, PMC12276009 line 94, pooling and recovery of the irradiated wells. '
        'The exact per-well rinse allocation remains open.',
    )
    g.add_source_item(SourceItem('unassembled','Sourcevolume/concentrationarithmeticdifference500uMvs1040ulliteralmixture, interpretedassourcevariantsnotnormalized.','Wholelibrarygeometry/upstreamref30kitdetailsunassembled; noabsenceaudit.'));return g

PAGE_FILE = 'smadd-seq.html'


def render_page():
    graph = protocol_graph()
    terminal = 'library'
    start = graph.materials['library_input_selected']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())),
                        track_graph=False)
    for key, action in (
        ('ont_end_prep_product', 'Infer repair and opposing 3′ dA tails from the cited kit'),
        ('ont_ligation_product', 'Infer ligation of the motor-adapter mix to prepared DNA'),
        (terminal, 'Recover and load the adapter-bearing library'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label)
    return '\n'.join((
        head('SMAdd-seq'), '<main class="wrap"><h1>SMAdd-seq</h1>',
        '<p><a href="01_smadd-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 'Variable', 'One native yeast DNA strand per MinION read. '
                      'Align its sequence to sacCer3 and its nanopore signal to k-mers to infer accessibility.', 'include'),
        ), 'Selected spheroplast archive SRX28217673 / SRR32943364. '
           'The retained adapter-bearing DNA is inferred from the historical kit route.'),
        '<h2>From marked yeast DNA to the native nanopore library</h2>',
        info('The published nominal angelicin concentration and the concentration implied by the '
             'printed preparation volumes differ. The exact exposure for this library remains open.'),
        workflow_panel(retained),
        '<details><summary>Historical kit preparation, cleanup and loading fractions</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal, stop_steps={'library_input'})),
        '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Literalnominaluntransferredmixture',UNTRANSFERRED_UL,290);c('Declaredconcentrationnotrewritten',DECLARED_UM,500);c('Literalrecipeconcentrationdifferent',round(LITERAL_CALCULATED_UM,3),480.769);c('Noangelicinreadditionduringphotocycles',sum(any(p.material=='angelicin'for p in s.inputs)for s in g.steps.values()),1);c('Threewellphotocyclecount',sum(k.startswith('uv')for k in g.steps),21);c('Eachwellactual7darkintervals',sum(k.startswith('dark')for k in g.steps),21);c('Pooltakes3producedwellfractions',len(g.steps['pool_wells'].inputs),3);c('ProductionDNAexcludesQC',g.steps['library_input'].inputs[0].material,'dna_qc_production');c('KitconsumesselectedDNAaliquot',g.steps['ont_end_prep'].inputs[0].material,'library_input_selected');c('Loadnotwholekitstock',g.steps['load'].inputs[0].material,'loading_selected');c('Remainderunresolved',g.terminals['plate_allocation_remainder'].disposition,Disposition.UNRESOLVED)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkaf671_PMC12276009.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1093/nar/gkaf671')):
        t=p.read_text();c('Originalliteral490ulbuffer', '490' in t and '500' in t and 'seven'in t,True)
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
