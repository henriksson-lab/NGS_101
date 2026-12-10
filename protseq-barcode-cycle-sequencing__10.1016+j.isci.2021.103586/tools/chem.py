from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head,info
from adapter_ligation import AdapterLigationGeometry
from restriction import ECORI
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'


def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.declare_reviewed_scope(('targets','foundation','forward_cololinker','reverse_cololinker','hybridize','chip','foundation_mix_supplies','foundation_mix','foundation_allocate','foundation_parts','seed','seed_wash_selection','seed_wash','universal_bridge','bridge_allocation','cycle1_bsa','cycle2_bsa','cycle3_bsa','cycle4_bsa','cycle5_bsa','cycle6_bsa','cycle1_digest','cycle2_digest','cycle3_digest','cycle4_digest','cycle5_digest','cycle6_digest','ngs_pair_supplies','ngs_pair_parts','ngs_adapter','ngs_bridge','ngs_mix_supplies','ngs_prepare','ngs_allocate','ngs_parts','ngs_ligate','adapter_wash_first_selection','adapter_wash_first','adapter_wash_selection','adapter_wash','phix','ht1','cartridge_control','ready'),SOURCE+'; literalreviewedselectedpreparation/cyclefunctions only, notwholeassignment/junction/sourceaudit.')
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition

def join(g,key,inputs,label):
    y=g.product(key+'_product',label+';unremoved companion species remain',K.MOLECULAR)
    g.react(key,label,S.GENERIC,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,),changes_molecule=False);return y

def render_page():
    graph = protocol_graph()
    retained = graph.materials['cycle6_release_wash_kept'].state
    ligation = Workflow(MolecularState('Selected chip-retained DNA chain', tuple(retained.rows())),
                        track_graph=False)
    ligation.react('Pair the library adapter and chip end through the bridge',
                   terminal_adapter_contact().rows(), name='Conditional 9/5 bridge contact',
                   note='The printed 9/5 bridge pairs to the adapter and the EcoRI-retained '
                        'Binder 10 terminal window in this example.')
    ligation.react('Join and retain the adapter-bearing DNA chain',
                   graph.materials[ENDPOINT].state.rows(), name='Representative washed chip product',
                   note='The on-chip molecule retains its chain. The selected run’s actual '
                        'binder member and complete occupied junction remain open.')
    return (
        head(TITLE) + '<main class="wrap"><h1>' + TITLE + '</h1>'
        + '<p><a href="01_chem.html">Research notes</a></p>'
        + '<h2 id="sequencing-readout">Sequencing readout</h2>'
        + read_spec_table((read_spec(
            'Sequencing output', 'Exact demonstration cycles open',
            'On-chip foundation and successive DNA binder barcodes encode the observed binding events.',
            'extract',
        ),), 'The analysis stops each read at the first P7 tract and assigns the '
              'observed barcode positions to binding cycles.')
        + info('The Results describe a 16-base bridge with 9 bases on the adapter side and 7 '
               'on the binder side. The sequencing Methods list a 14-base 9/5 bridge. '
               'This local comparison uses the printed 14-base order. The bridge used for '
               'the selected six-cycle run remains unverified.')
        + '<h2>Adapter addition to the retained chip barcodes</h2>'
        + workflow_panel(ligation)
        + '<details><summary>Full chip preparation, barcode cycles and restriction contact</summary>'
        + workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT))
        + panel(restriction_site_reference().rows(),
                caption='Restriction bridge contact on the Table S4 Binder 10 example')
        + info(LIMIT) + info(graph.sequencing[ENDPOINT].limitation)
        + '</details>'
        + '<details><summary>Matched six-cycle source archive</summary>'
        + info('The <a href="https://data.mendeley.com/datasets/f9hdn5xc3v/1">version 1 file inventory</a> '
               'lists the six-cycle DNA–DNA barcode-chain base calls separately from the one-cycle '
               'and peptide–nanobody records. Exact acquired cycles and chip-bound primer occupancy remain open.')
        + '</details></main>'
    )

from illumina import P5_RC
from chemdraw import revcomp
TITLE='ProtSeq — demonstrated chip barcode-cycle sequencing'
SOURCE='Published PMC8717419 Results262–278,STARMethods588–609/643–657/669–673;publishedSI TableS2/S4 andFigS3'
LIMIT='Private incomplete model of demonstrated DNA-DNA barcode-cycle NGS. This is not complete amino-acid/protein sequencing. Peptide–nanobody capture and TargetSwitchSELEX are separate demonstrations. Source-selected populations,not perfect cognate binding or six successful ligations per molecule. Complete foundation/cololinker/binder junction geometry remains unassembled.'
ENDPOINT='ready_product'
FOUNDATION='CGACTGCGAGCTGATGGCCTTGATGATAACG'
NGS_PREFIX='AGATCGGAAGAGCGTCGTGTAGGGAAAGA'
NGS_ADAPTER=NGS_PREFIX+P5_RC
NGS_BRIDGE='TTCCGATCTCGTTA'
NGS_BRIDGE_ADAPTER_CONTACT=9
RESTRICTION_BRIDGE = 'CTGCGCCTATACGAATTCGTTATC'
BINDER_10_RESTRICTION = 'GATAACGAATTCGTATAGGCGCAG'


def restriction_site_reference():
    scene = Scene()
    site = Segment('Binder 10 restriction spacer', BINDER_10_RESTRICTION)
    bridge = Segment('Restriction bridge', RESTRICTION_BRIDGE)
    scene.strand('binder', [site], label='Local interval of Binder 10')
    scene.anneal('bridge', [bridge], to='binder', pair=(bridge.name, site.name),
                 label='Restriction bridge used for digestion')
    return scene


def retained_terminal():
    cut = BINDER_10_RESTRICTION.index(ECORI.site) + ECORI.top_cut
    retained = BINDER_10_RESTRICTION[:cut]
    bridge_contact = NGS_BRIDGE[NGS_BRIDGE_ADAPTER_CONTACT:]
    if not retained.endswith(revcomp(bridge_contact)):
        raise ValueError('The 9/5 bridge must complement the retained Binder 10 terminal tract')
    return retained[-len(bridge_contact):]


def terminal_adapter_contact():
    """Conditional local joining view for the common retained window."""
    split = NGS_BRIDGE_ADAPTER_CONTACT
    sc = Scene()
    sc.strand('bridge', [Segment('adapter-side bridge arm', NGS_BRIDGE[:split]),
                         Segment('chip-side bridge arm', NGS_BRIDGE[split:])],
              label='Source NGS Adapter Bridge 9/5', rev=True)
    sc.anneal('retained chain', [
        Segment('Upstream chip barcode chain', '[upstream barcode chain]', placeholder=True),
        Segment('EcoRI-retained 3′ terminal window', retained_terminal(), inferred=True),
    ], to='bridge', pair=('EcoRI-retained 3′ terminal window', 'chip-side bridge arm'),
              label='Conditional chip chain', mod3='OH', above=True)
    sc.anneal('adapter', [Segment('Adapter contact', NGS_ADAPTER[:split]),
                         Segment('Adapter remainder', NGS_ADAPTER[split:])],
              to='bridge', pair=('Adapter contact', 'adapter-side bridge arm'),
              label='Universal NGS Adapter', mod5='P', above=True)
    return sc

BRIDGE_PREFIX='CTGCGCCTATAGGAATTCGTTATC';BRIDGE_SUFFIX='GGACACGGCCGTTATC'
@dataclass(frozen=True)
class UniversalBridge:
    prefix:str=BRIDGE_PREFIX
    universal_residues:tuple=('5-Nitroindole',)*12
    suffix:str=BRIDGE_SUFFIX
    def notation(self):return self.prefix+'/i5NitInd/'*len(self.universal_residues)+self.suffix
    def __post_init__(self):
        if self.universal_residues!=('5-Nitroindole',)*12:raise ValueError('Source12actual5NitIndresidues,not12randomDNA or inosines')
@dataclass(frozen=True)
class ObservedChain:
    recorded:tuple=()
    def record_observed_event(self,binder,cycle):
        if not binder or type(cycle)is not int or cycle<1 or (self.recorded and cycle<=self.recorded[-1][1]):raise ValueError('Explicit increasing source observation needed')
        return replace(self,recorded=self.recorded+((binder,cycle),))
def foundation():
    sc=Scene();sc.strand('foundation',[Segment('common source foundationbody','CGACTGCGAGCTGATG'),Segment('sourceFd7identity','GCCTTGAT',feature=feature('protseq.fd7','feature_barcode','fixed',note='Construct/target foundation identity,not cell or UMI.')),Segment('source foundationtail','GATAACG')],mod5='phosphate',label='Source TableS2 Fd7 example;exact experimental target assignment unassembled');return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    def clean(key,x,label,*,state=None):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,state=state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    def aliquots(k,stock,labels,remainder):
        parts=[g.product(k+'_'+str(i+1),label,stock.kind,state=stock.state,chemical_state=stock.chemical_state) for i,label in enumerate(labels)]
        rest=g.product(k+'_rest',remainder,stock.kind,state=stock.state,chemical_state=stock.chemical_state)
        g.react(k,'Actualsourceallocation toindependentportions, notcopyingstock',S.SPLIT,((stock,R.TEMPLATE),),parts+[rest]);g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferredstock, possiblyzero/handlingloss; quantityunassigned.'));return parts
    def ligate_chip(key, recipient, donor, ligase, buffer, label, evidence, limit):
        inputs = (recipient,) if recipient is donor else (recipient, donor)
        scenes = tuple(material.state for material in inputs if isinstance(material.state, Scene))
        product = g.product(key + '_product', label + '; unligated material may coexist',
                            K.MOLECULAR, state=recipient.state)
        g.react(key, label, S.LIGATION, ((recipient, R.TEMPLATE), (donor, R.STRUCTURAL),
                                       (ligase, R.CATALYST), (buffer, R.CONDITION)),
                (product,), source=evidence, geometry=AdapterLigationGeometry.unavailable(limit, *scenes))
        return product
    targets=g.input('targets','Actualsix-cycleDNA-target populations; individualmemberassignmentunexpanded',K.OLIGO,primary=True)
    fd=g.input('foundation','Actualsix-cyclefoundationpool; wholemember/targetassignmentunassembled. Fd7helper isONLYsourceinventoryreference, notassertedusedinmeasuredsixcyclerun.',K.OLIGO,chemical_state={'source_identity':feature('protseq.foundation','feature_barcode','unknown',note='Actualfoundationidentity; memberassignmentunassembled, noFd7 experimentalassignment')})
    fc=g.input('forward_cololinker','SourceFC wholepolymerunassembled',K.OLIGO);rc=g.input('reverse_cololinker','SourceRC wholepolymerunassembled',K.OLIGO)
    x=join(g,'hybridize',(targets,fd,fc,rc),'Compoundactualone-target-per-wellhybridizations BEFOREmixing,95→25Cstagedcool;10nMFC/othersinexcess. Independentmembercontributionsunexpanded, notpostreactioncopies.')
    chip=g.input('chip','ActualMiSeqflowcell surfaceoligos; historicalwholegeometryunreviewed',K.MOLECULAR)
    supplies=g.input('foundation_mix_supplies','Actual10ul2xBluntTAMM+HybridizationBuffer to100ulFoundationMix; sourceequalworkingstocks500pM→120pMfinal, exactmembershipunexpanded',K.MOLECULAR)
    prepared=g.product('foundation_mix_stock','Actual100ulFoundationMix fromcompletedsourcehybridizationarray andactualsupplies',K.MOLECULAR)
    g.react('foundation_mix','Sourceequalhybridizedtargetfoundationcontributions mixedwithligationsupplies',S.GENERIC,((x,R.TEMPLATE),(supplies,R.STRUCTURAL)),(prepared,),changes_molecule=False)
    portions=aliquots('foundation_allocate',prepared,['Actualfirst30ulFoundationMixload','Actualsecond30ulFoundationMixload'],'UntransferredFoundationMix; nominal40ulbeforeunquantifiedhandlingloss')
    dna=g.product('foundation_loaded_dna','CopresentDNAcomponents ofsameactualtwo30ulloads',K.MOLECULAR);cat=g.product('foundation_loaded_ligase','CopresentactualT4ligaseofsameFoundationMixloads',K.CATALYST);buf=g.product('foundation_loaded_buffer','OthercopresentFoundationMixsupplies/28C15min',K.CONDITION)
    g.react('foundation_parts','Components oftwoactualsequentialloads, notanextra enzymeaddition',S.GENERIC,((portions[0],R.TEMPLATE),(portions[1],R.STRUCTURAL)),(dna,cat,buf),changes_molecule=False)
    x = ligate_chip('seed', chip, dna, cat, buf, 'Ligate the foundation-containing material to the chip',
                     SOURCE, 'Occupied chip surface and foundation ends remain unassigned.')
    x=clean('seed_wash',x,'Source100percentformamidewash40C90s; retainchipclasses')
    blocking=g.input('block_supplies','Actualsourceblockingbuffer/ChipBlockingSolution inventory; exactcomponentbodies/packagingunassembled',K.MOLECULAR)
    blockers=g.product('block_oligos','ActualsourceblockingDNAfunctions; fullbodiesunassembled',K.OLIGO);blockother=g.product('block_other','Otheractualblockingmaterial; fullrecipeunassembled',K.MOLECULAR)
    g.react('block_parts','Actualblockinginventoryfunctions, notextra freesupplies',S.GENERIC,((blocking,R.TEMPLATE),),(blockers,blockother),changes_molecule=False)
    x=join(g,'block',(x,blockers,blockother),'Sourceblocksurface/exposedDNA,37C15min; occupancyunassigned')
    g.declare_reviewed_scope(('block_supplies', 'block_parts', 'block'),
                             'Published PMC8717419 Methods, Foundation ligation and blocking, line 601.')
    bridge=g.input('universal_bridge','Sourceordered12actual5NitInd bridge stock, notN12/inosine; wholevisualpairingunassembled',K.OLIGO,state=UniversalBridge(),chemical_state=UniversalBridge())
    bridge_parts=aliquots('bridge_allocation',bridge,['Actualsource bridgeportion forround'+str(i) for i in range(1,7)],'Untransferredsamebridge stock; amountsunassigned')
    chip_chain = Scene()
    chip_chain.strand('Retained chip barcode chain', [
        Segment('Barcode-chain interval', '[selected chain member]', placeholder=True),
        Segment('EcoRI-retained terminal window', retained_terminal(), inferred=True),
    ], label='INFERRED — representative on-chip DNA retained after cleavage and wash')
    cycle_source = 'Published PMC8717419 Methods, Barcoding cycles and barcode sequencing, lines 605–607.'
    for cycle,portion in enumerate(bridge_parts,1):
        name='cycle'+str(cycle)
        binder=g.input(name+'_binder','Actualround-specificDNA-binder/barcodepopulation; wholemember/junctionunassembled',K.OLIGO)
        mix=join(g,name+'_bridge',(binder,portion),'Source1:2binder/bridgeannealing95C5minthenRT1h; separateactualroundportion, notwhole-stockreuse')
        bsa=g.input(name+'_bsa','ActualsourceBSA AFTERannealing, BEFOREchipincubation; final100ugml',K.MOLECULAR)
        mix=join(g,name+'_bsa_add',(mix,bsa),'ActualpostannealingBSAaddition tosourcebinder solution')
        x=join(g,name+'_bind',(x,mix),'ActualDNA-DNAbinding RT30min; specificity/occupancyunassigned')
        x=clean(name+'_wash',x,'Wash out unbound binders; retain the chip-associated preparation',
                state=chip_chain)
        ligstock=g.input(name+'_ligase_stock','Actualsource2xT4BluntTAligasemix addition; exactDNA-sixcycledosesunassigned, noSpotTagdoseinheritance',K.MOLECULAR)
        lig=g.product(name+'_ligase','CopresentactualT4ligasecomponent',K.CATALYST);other=g.product(name+'_ligase_other','Other components of the same ligase mix',K.CONDITION)
        g.react(name+'_ligase_parts','Sameactualroundligasemixfunctions, noextrafreshdoses',S.GENERIC,((ligstock,R.TEMPLATE),),(lig,other),changes_molecule=False)
        x = ligate_chip(name + '_ligate', x, x, lig, other,
                         'Ligate a retained binder to the barcode foundation',
                         cycle_source, 'The same washed chip carries the binder and recipient chain. '
                         'The exact member, occupied bridge and sealed junction remain unassigned.')
        eco=g.input(name+'_ecori','ActualsourceEcoRI catalyst; selectedDNA-sixcycledoseunassigned',K.CATALYST)
        restriction=g.input(name+'_restriction_bridge','Knownsourcecomplementaryrestrictionbridge, fulloccupiedbindinggeometryunassembled',K.OLIGO,state=Construct([Segment('source restrictionbridge',RESTRICTION_BRIDGE)]))
        conditions=g.input(name+'_digest_buffer','ActualsourceCutSmart/digestionconditions; noSpotTagspecificvolumeimport',K.CONDITION)
        digested=g.product(name+'_digest_product','CleavedbinderDNA plusretainedchipbarcodeclasses andsourcecompanions; no aminoacidremoval',K.MOLECULAR)
        g.react(name+'_digest','ActualEcoRI DNAcleavage, releasedDNA remainsuntilwash',S.DIGESTION,((x,R.TEMPLATE),(eco,R.CATALYST),(restriction,R.STRUCTURAL),(conditions,R.CONDITION)),(digested,));x=digested
        x=clean(name+'_release_wash',x,'Recover the chip after binder release; selected DNA-cycle wash conditions remain open',
                state=chip_chain)
        g.declare_reviewed_scope(
            tuple(name + suffix for suffix in (
                '_binder', '_bridge', '_bsa_add', '_bind', '_wash_selection', '_wash',
                '_ligase_stock', '_ligase_parts', '_ligate', '_ecori', '_restriction_bridge',
                '_digest_buffer', '_release_wash_selection', '_release_wash',
            )), cycle_source)
    pairs=g.input('ngs_pair_supplies','Actualsource1.5ul2:1 1uMUniversalNGSadapter/bridgepreparation; exactconcentrationconventionunassigned',K.MOLECULAR)
    ad=g.product('ngs_adapter','Copresentknown5P universalNGSadaptor',K.OLIGO,state=adapter_scene());abr=g.product('ngs_bridge','CopresentknownNGSadapterbridge9/5',K.OLIGO,state=Construct([Segment('source bridge',NGS_BRIDGE)]))
    g.react('ngs_pair_parts','Actualsameadapter/bridge inventory, notnewfreeadditions',S.GENERIC,((pairs,R.TEMPLATE),),(ad,abr),changes_molecule=False)
    supplied=g.input('ngs_mix_supplies','Actual25ul2xBluntTAligaseMM+10ul10xCutSmart+63.5ulwater',K.MOLECULAR)
    stock=g.product('ngs_mix_stock','Actual100ulNGSligationpreparation',K.MOLECULAR)
    g.react('ngs_prepare','Actualsourceadapter/bridge+ligationsupplies preparation',S.GENERIC,((ad,R.TEMPLATE),(abr,R.STRUCTURAL),(supplied,R.STRUCTURAL)),(stock,),changes_molecule=False)
    loads=aliquots('ngs_allocate',stock,['Actualfirst30ulNGSligationload','Actualsecond30ulNGSligationload'],'UntransferredNGSligationstock, nominal40ulbeforehandlingloss')
    loadedDNA=g.product('ngs_loaded_dna','Adapter and bridge in the two sequential loading portions',K.MOLECULAR,state=adapter_bridge_scene());cat=g.product('ngs_loaded_ligase','SameactualT4ligasecomponent ofloadedmixture',K.CATALYST);buf=g.product('ngs_loaded_conditions','Sameactualsourcebuffer;40C2min45s',K.CONDITION)
    g.react('ngs_parts','Loadedmixturefunctions, noextraenzyme/adapterdoses',S.GENERIC,((loads[0],R.TEMPLATE),(loads[1],R.STRUCTURAL)),(loadedDNA,cat,buf),changes_molecule=False)
    tagged_view = Scene()
    tagged_view.strand('Adapter-bearing barcode chain', [
        *x.state.strands['Retained chip barcode chain'].segs,
        Segment('Attached adapter region', NGS_ADAPTER, inferred=True),
    ], label='INFERRED — representative adapter-bearing on-chip DNA')
    tagged_view.junction('Adapter-bearing barcode chain', 'EcoRI-retained terminal window',
                         'Attached adapter region', 'Conditional join')
    tagged_view.strand('Other material', [
        Segment('Ligation companions', '[unligated chip DNA, free adapter or bridge]',
                placeholder=True),
    ])
    tagged=g.product('ngs_ligate_product','Adapter-ligated chip barcodes, unligated molecules and reaction companions',
                     K.MOLECULAR, state=tagged_view, inferred=True)
    geometry=AdapterLigationGeometry.unavailable(
        'The adapter-to-bridge contact is checked. The opposite contact and sealed chip junction depend on the exact retained barcode-chain member.',
        x.state, loadedDNA.state)
    g.react('ngs_ligate','INFERRED — bridge-assisted adapter ligation on the retained chip',
            S.LIGATION,((x,R.TEMPLATE),(loadedDNA,R.STRUCTURAL),(cat,R.CATALYST),(buf,R.CONDITION)),
            (tagged,),geometry=geometry)
    retained_tagged = Scene()
    retained_tagged.strand('Adapter-bearing barcode chain', tagged_view.strands['Adapter-bearing barcode chain'].segs,
                           label='Representative product retained on chip')
    retained_tagged.junction('Adapter-bearing barcode chain', 'EcoRI-retained terminal window',
                             'Attached adapter region', 'Conditional join')
    x = clean('adapter_wash_first', tagged, 'Wash the ligated chip with 500 µL nuclease-free water',
              state=retained_tagged)
    x = clean('adapter_wash', x, 'Repeat the 500 µL water wash after 90 seconds', state=x.state)
    phix=g.input('phix','Actual20ul20pMdenaturedPhiX DNAcontrol',K.MOLECULAR);ht1=g.input('ht1','Actual580ulHT1buffer',K.CONDITION)
    run_source = 'Published PMC8717419 Methods, Barcoding cycles and barcode sequencing and NGS sequencing.'
    control = g.product('cartridge_phix_stock', 'Prepared 600 µL PhiX cartridge control', K.QC)
    g.react('cartridge_control', 'Dilute PhiX with HT1 for the cartridge sample well',
            S.GENERIC, ((phix, R.TEMPLATE), (ht1, R.CONDITION)),
            (control,), changes_molecule=False, source=run_source)
    instrument = g.input('adapted_miseq', 'MiSeq run with initial chip washing and cartridge library loading omitted',
                         K.CONDITION, source=run_source)
    ready = g.product(ENDPOINT, 'Washed chip submitted for barcode-chain sequencing',
                      K.LIBRARY, state=x.state)
    loaded_control = g.product('cartridge_phix', 'PhiX loaded separately into the cartridge sample well', K.QC)
    g.react('ready', 'Submit the washed chip and its separate cartridge control to the MiSeq',
            S.GENERIC, ((x, R.TEMPLATE), (control, R.TEMPLATE), (instrument, R.CONDITION)),
            (ready, loaded_control), changes_molecule=False, source=run_source)
    g.mark_terminal(Terminal(loaded_control.id, Disposition.QC,
                             'Separate control; native acquisition for this run remains open.'))
    g.declare_reviewed_scope((instrument.id, ready.id), run_source)
    end(g, ready, 'The MiSeq reads the on-chip DNA barcode chain. The analysis truncates each '
        'read at its first P7 sequence and counts the observed binder barcodes by cycle. '
        'The Methods give a 45–600 cycle range across runs. Exact cycles for the selected '
        'demonstration, primer contacts and whole-chain geometry remain open.')
    return incomplete(g)

def adapter_scene():
    sc=Scene();sc.strand('adapter',[Segment('sourcebody',NGS_PREFIX),Segment('sourcecanonicalP5reversecomplement',P5_RC)],mod5='phosphate');return sc

def adapter_bridge_scene():
    """Only the fully specified adapter-side contact of the reported 9/5 bridge."""
    width=NGS_BRIDGE_ADAPTER_CONTACT
    scene=Scene()
    scene.strand('adapter',[Segment('adapter contact',NGS_ADAPTER[:width]),
                            Segment('adapter remainder',NGS_ADAPTER[width:])],
                 mod5='phosphate',label='Source Universal NGS Adapter')
    scene.anneal('bridge',[Segment('paired bridge arm',NGS_BRIDGE[:width]),
                           Segment('opposite bridge arm',NGS_BRIDGE[width:])],
                 to='adapter',pair=('paired bridge arm','adapter contact'),
                 unpaired=('opposite bridge arm',),label='Source NGS Adapter Bridge 9/5')
    return scene


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph();n=ObservedChain().record_observed_event('sourcebinder',1).record_observed_event('sourceother',3)
    c('Observed missingcycle retainedwithout invented incorporation',tuple(z[1] for z in n.recorded),(1,3))
    c('5NitInd is actualmodifiedresidue,not DNA N/I',set(UniversalBridge().universal_residues),{'5-Nitroindole'})
    c('Bridge stocksplit feeds independentroundportions',g.steps['cycle2_bridge'].inputs[1].material,'bridge_allocation_2')
    c('BSAadded afteractualbinder/bridgeannealing',g.steps['cycle1_bsa_add'].inputs[0].material,'cycle1_bridge_product')
    c('The washed chip already carries the ligation partners',
      (g.steps['cycle1_ligate'].kind,
       tuple(port.material for port in g.steps['cycle1_ligate'].inputs[:2])),
      (S.LIGATION, ('cycle1_wash_kept', 'cycle1_wash_kept')))
    c('Restrictionbridge isactualDNAcontributor',g.steps['cycle1_digest'].inputs[2].material,'cycle1_restriction_bridge')
    contact = terminal_adapter_contact()
    c('Both printed 9/5 bridge arms have checked contacts on the conditional junction',
      (contact.strands['retained chain'].partner, contact.strands['adapter'].partner, retained_terminal()),
      ('bridge', 'bridge', 'TAACG'))
    c('PhiXcartridgecontrol separatefrombarcodechain',g.terminals['cartridge_phix'].disposition,Disposition.QC)
    c('Foundation retains5phosphate',foundation().strands['foundation'].mod5,'phosphate')
    c('Foundation identity is not UMI',foundation().strands['foundation'].segs[1].feature.role,'feature_barcode')
    c('Nextcycle receiveswashedretainedchip material',g.steps['cycle2_bind'].inputs[0].material,'cycle1_release_wash_kept')
    c('NGSadapter aftersixsourcecycles',g.steps['ngs_ligate'].inputs[0].material,'cycle6_release_wash_kept')
    c('NGSadapter physical5phosphate',adapter_scene().strands['adapter'].mod5,'phosphate')
    c('No aminoaciddegradation step in demonstrated DNA branch','aminoacid_degrade' in g.steps,False)
    c('Incomplete sourcegeometry staysprivate',g.publishable,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.isci.2021.103586_PMC8717419.xml.txt'
    if p.exists():
        t=p.read_text();c('Wholemodifieduniversalbridge source transcription',UniversalBridge().notation() in t,True);c('WholeproducedNGSadapter verbatim',''.join(s.top for s in g.materials['ngs_adapter'].state.strands['adapter'].segs) in t,True)
        c('WholeproducedNGSbridge verbatim',''.join(s.top for s in g.materials['ngs_bridge'].state.segments) in t,True)
    else:c.skip('Published originaltranscription','Externaloriginalabsent')
    table = p.with_name('j.isci.2021.103586_supp_mmc1.pdf.txt')
    if table.exists():
        binder, _, _ = table.read_text().split('DNA Binder 10', 1)[1].partition('DNA Binder 11')
        c('The retained EcoRI example uses the printed Table S4 Binder 10 interval',
          BINDER_10_RESTRICTION in binder, True)
    c.report()
