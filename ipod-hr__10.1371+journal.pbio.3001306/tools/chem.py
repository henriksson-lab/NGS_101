"""Private source-owned IPODinterface versusactualinput/RNAP preparations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, workflow_from_protocol_graph, workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy
from pcr import PCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,*,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

PAGE_FILE = 'ipod-hr.html'
AUTHORITY = ('Published PMC8282354 Methods, Sample Preparation and Data Analysis, '
             'S5 Table and published correction PMC9045836.')
SELECTED_RUNS = {'ipod': 'SRR10734160', 'input': 'SRR10734164', 'rnap': 'SRR10734168'}


def genomic_interval(label):
    """Display a local paired genomic interval with unknown length, ends and bases."""
    return Scene.duplex([Segment('genomic DNA interval', 'N' * 24, placeholder=True)], label=label)


ORIGINAL_CLARIFICATION_G=169000
CORRECTED_CLARIFICATION_G=15900
PHASE_SEPARATION_G=21130

def vendor_prepared_end():
    """Reference view of intended E7370 v9.1 end preparation."""
    insert = Segment('unknown paired DNA', 'N' * 24, placeholder=True)
    tail = Segment('3′ dA', 'A', inferred=True)
    sc = Scene()
    sc.strand('DNA', [insert, tail], mod5='P')
    sc.anneal('opposite strand', [insert, tail], to='DNA',
              pair=(insert.name, insert.name), mod5='P')
    for strand in sc.strands:
        sc.ligation_end(strand, tail.name, kind='cohesive',
                        polarity='3-prime', owner='substrate')
    return sc


def protocol_graph():
    b=B('IPOD-HR selected matched-culture interface/input/RNAP preparation',AUTHORITY,'WT E. coli K-12 MG1655, exponential M9/RDM/glucose culture');g=b.g
    rna=g.product('rna_comparator','Actual200ulculturepreservedin1mlDNA/RNAShieldforseparateRNAcomparison',K.MOLECULAR);rest=g.product('culture_production','ActualremainingcultureforIPODDNApreparation',K.BIOLOGICAL)
    g.react('rna_aliquot','Sourceremove200ulRNAcomparisonaliquotBEFORErifampin',S.SPLIT,((b.x,R.TEMPLATE),),(rna,rest));g.mark_terminal(Terminal(rna.id,Disposition.UNRESOLVED,'SeparateRNAcomparisonlibraryoutsideDNAgraph, notreturnedtoproduction.'));b.x=rest
    b.op('rifampin','Source150ugmlrifampin10minbeforecrosslinking',S.GENERIC,(b.cond('rifampin_conditions','SourcepretreatmentimmobilizesinitiatingRNAP/permitscompletion; notthecomputationalRNAPsubtraction'),))
    b.op('crosslink','Source1percentformaldehyde/10mMNaPO4RT5minvigorousshaking',S.CROSS_LINKING,(b.cond('fixative','SourceFA/NaPO4'),))
    b.op('quench','Source.333MglycineRT5min',S.QUENCHING,(b.cond('glycine','Source.333Mglycine'),))
    b.clean('cell_wash','Source2x10mlicePBSwash/dry/snapfreeze-80C; actualpelletstocks/untransferredcultureallocationunassembled')
    b.op('lyse','Source600ullysis/pellet30C15minReadyLyse',S.MAGIC,(b.stock('readylyse','Source52.5kUmlReadyLyse',K.CATALYST,R.CATALYST),b.cond('lysis_conditions','Source10mMTris8/50mMNaCl/proteaseinhibitors; stationary10xdilutionbranchnotmerged')))
    b.op('sonicate','SourceBranson25percentpower3x10s/10sicepauses',S.FRAGMENTATION,(b.cond('sonicate_conditions','Sourceweticebath'),))
    b.op('digest','Source30minicedigestionto50–200bp, calibratedpersourcestudy',S.DIGESTION,(b.stock('rnase_pre','Source60ugRNaseA',K.CATALYST,R.CATALYST),b.stock('dnase','Source6ulDNaseIFisher89835',K.CATALYST,R.CATALYST),b.cond('digestion_conditions','Source5.4ul100mMMnCl2/4.5ul100mMCaCl2; notMNase')))
    b.op('digest_stop','Source50ul500mMEDTApH8stop',S.QUENCHING,(b.cond('edta','SourceEDTAstop'),))
    clarified=g.product('clarified','Sourceclarifieddigestedlysatestock; matched-culturepooling/allocationunassembled',K.MOLECULAR);pellet=g.product('clarification_pellet','Actualnon-retainedclarificationpellet; laterfateunassigned',K.MOLECULAR)
    g.react('clarify','PublishedCORRECTED15900xg10min4C; original169000xgretainedinevidence',S.SPLIT,((b.x,R.TEMPLATE),b.cond('clarify_conditions','Actual2022correction15,900xg, notphaseextraction21,130xg')),(clarified,pellet));g.mark_terminal(Terminal(pellet.id,Disposition.UNRESOLVED,'Actualinsolublefractionexcludedfromselectedclarifiedstock.'));b.x=clarified
    matched = g.input('matched_clarified_lysate',
                      'Separately prepared clarified lysate from the same culture',
                      K.MOLECULAR, primary=True)
    pooled = g.product('matched_lysate_pool', 'Mixed clarified lysates for the matched comparison',
                       K.MOLECULAR)
    g.react('matched_pool', 'Pool clarified lysates in the reported matched-culture case',
            S.POOL, ((clarified, R.TEMPLATE), (matched, R.TEMPLATE)), (pooled,))
    b.x = pooled
    inp=g.product('input_50','Actual50ulcommoninputsample',K.MOLECULAR);remaining=g.product('clarified_remaining','Sourceclarifiedlysateaftercommoninputselection',K.MOLECULAR)
    g.react('input_aliquot','Source50ulinputremovedbeforefractionextraction',S.SPLIT,((b.x,R.TEMPLATE),),(inp,remaining))
    ipod=g.product('ipod_lysate','ActualIPODextractionallocationofsourcepreparedstock, volumeunassembled',K.MOLECULAR);rnap=g.product('rnap_lysate','ActualmatchedRNAPChIPallocation, volumeunassembled',K.MOLECULAR);rem=g.product('lysate_remainder','Untransferredsourcepreparedlysates; quantity/fateunassigned',K.MOLECULAR)
    g.react('matched_allocations', 'Allocate the pooled remainder to IPOD-HR and RNA polymerase ChIP', S.SPLIT,((remaining,R.TEMPLATE),),(ipod,rnap,rem),reason='Exact branch volumes and any unused stock remain unresolved.');g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Otherpreparedstockfatesunassembled.'))
    b.x=inp;input_fraction=b.op('input_dilute','Source50ulinputdiluted1:9inelutionbuffer',S.GENERIC,(b.cond('input_elution_buffer','Source450ulelutionbuffer50mMTris8/10mMEDTA/1percentSDS'),))
    b.x=ipod;b.op('phase_mix','Source1vollysate+1vol100mMTrisbase+2vol25:24:1phenolchloroformisoamyl,vortex/RT10min',S.GENERIC,(b.cond('phase_reagents','ActualsourceTrisbase/PCIstockvolumesrelative toselectedIPODlysate'),))
    disc=g.product('white_disc','Actualretainedwhiteaqueous-organicinterface proteinDNAenrichedfraction; molecularpurityunassigned',K.MOLECULAR,
                   state=genomic_interval('Retained protein-associated DNA interval'));aq=g.product('aqueous_phase','Actualremovedaqueousphase',K.WASTE);org=g.product('organic_phase','Actualremovedorganicphase',K.WASTE)
    g.react('phase_separate','Source21130xg2minRTseparateswhiteinterfacefrombothliquidphases',S.EXTRACTION,((b.x,R.TEMPLATE),b.cond('phase_spin','Source21,130xg2minRT, distinctfromcorrectedclarificationforce')),(disc,aq,org));g.discard(aq,'Sourceaqueousphasephysicallyremoved, nottheIPODDNAproduct.');g.discard(org,'Sourceorganicphasephysicallyremoved; interface retained.');b.x=disc
    b.clean('interface_wash1','Source350ulTE+350ul100mMTrisbase+700ul24:1chloroformisoamyl,vortex/21130xg2min,keepinterface')
    b.clean('interface_wash2','Source700ulTE+700ul24:1chloroformisoamyl,vortex/21130xg2min,keepinterface/wickresidualliquid')
    interface_fraction=b.op('interface_resuspend','Sourcewhiteinterfaceresuspend500ulelutionbuffer',S.GENERIC,(b.cond('interface_elution','Source50mMTris8/10mMEDTA/1percentSDS'),),state=b.x.state)
    b.x=rnap;b.op('rnap_ip_buffer','SourcemixdigestedRNAPlysate1:1with2xIPbuffer',S.GENERIC,(b.cond('ip_buffer','Source200mMTris8/600mMNaCl/4percentTriton/proteaseinhibitors2xstock'),))
    b.op('anti_rnap','Source10ulantiEcoliRNAPNeoCloneWP023overnight4C',S.BINDING,(b.stock('anti_rnap_stock','SourceactualRNAPantibodymolecularstock',K.MOLECULAR,R.STRUCTURAL),b.cond('antibody_conditions','Overnightrocking4C')))
    bead=g.product('rnap_bound','SourceProteinG/RNAPantibodyretainedfraction; capture/yieldunassigned',K.MOLECULAR);flow=g.product('rnap_flowthrough','ActualRNAPChIPnonretainedfraction',K.MOLECULAR)
    bead_stock = g.input('protein_g_stock', '50 µL Protein G Dynabead aliquot', K.MOLECULAR)
    equilibrated = g.product('protein_g', 'Equilibrated Protein G Dynabeads', K.SELECTION)
    g.react('rnap_bead_equilibration', 'Equilibrate Protein G beads in inhibitor-free IP buffer',
            S.GENERIC, ((bead_stock, R.TEMPLATE),
                        b.cond('rnap_equilibration_buffer', '1× IP buffer without protease inhibitors')),
            (equilibrated,), changes_molecule=False)
    g.react('rnap_capture', 'Capture RNA polymerase complexes on the equilibrated beads', S.AFFINITY_CAPTURE,
            ((b.x, R.TEMPLATE), (equilibrated, R.SELECTION),
             b.cond('rnap_capture_conditions', 'Rock for 2 h at 4 °C')), (bead, flow))
    g.mark_terminal(Terminal(flow.id, Disposition.UNRESOLVED, 'Later fate of the nonretained fraction is unresolved.'))
    b.x = bead
    b.clean('rnap_wash_a', 'Wash the captured beads with 1 mL of LiCl wash buffer A')
    b.clean('rnap_wash_b', 'Wash with 1 mL of high-salt deoxycholate wash buffer B')
    b.clean('rnap_wash_c', 'Wash with 1 mL of high-salt Triton wash buffer C')
    b.clean('rnap_wash_te', 'Wash with 1 mL of TE before elution')
    rnap_fraction = g.product('rnap_elute_product', 'RNAP-associated antigen eluate',
                              K.MOLECULAR)
    elution_residual = g.product('rnap_elution_residual', 'Residual post-elution bead material',
                                 K.MOLECULAR)
    g.react('rnap_elute', 'Elute the RNA polymerase ChIP material from the washed beads',
            S.EXTRACTION, ((b.x, R.TEMPLATE),
                           b.cond('rnap_elution', 'Source 500 µL elution buffer, 65 °C for 30 minutes, vortex every 5–10 minutes')),
            (rnap_fraction, elution_residual), changes_molecule=False)
    g.mark_terminal(Terminal(elution_residual.id, Disposition.UNRESOLVED,
                             'Residual bead material does not enter the reported eluate path.'))
    for name,start in [('input',input_fraction),('ipod',interface_fraction),('rnap',rnap_fraction)]:
        b.x=start
        b.op(name+'_reverse','Source65C6–16hcrosslinkreversal',S.THERMAL_TREATMENT,(b.cond(name+'_reverse_conditions','Actualsourcecommoncrosslinkreversal'),))
        b.op(name+'_rnase','Source100ugRNaseA37C2h',S.DIGESTION,(b.stock(name+'_rnase_stock','Actual100ugRNaseA',K.CATALYST,R.CATALYST),b.cond(name+'_rnase_conditions','Source37C2h')))
        b.op(name+'_pk','Source200ugProteinaseK50C2h',S.DEPROTEINIZATION,(b.stock(name+'_pk_stock','Actual200ugProteinaseK',K.CATALYST,R.CATALYST),b.cond(name+'_pk_conditions','Source50C2h')))
        extraction = b.cond(name+'_extraction_reagents', 'Phenol–chloroform extraction reagents')
        aqueous_dna = g.product(name+'_extracted_dna', 'DNA-containing aqueous extract', K.MOLECULAR,
                                state=genomic_interval('Recovered genomic DNA interval; ends open'))
        extraction_waste = g.product(name+'_extraction_waste', 'Excluded extraction fractions', K.WASTE)
        g.react(name+'_dna_extract', 'Recover the DNA-containing aqueous extract', S.EXTRACTION,
                ((b.x, R.TEMPLATE), extraction), (aqueous_dna, extraction_waste),
                changes_molecule=False)
        g.discard(extraction_waste, 'Excluded during phenol–chloroform extraction')
        b.x = aqueous_dna
        b.clean(name+'_dna_recover',
                'Ethanol-precipitate DNA with NaCl and wash the pellet with ice-cold 95% ethanol',
                extra=(b.stock(name+'_glycoblue', 'GlycoBlue coprecipitant',
                               K.MOLECULAR, R.STRUCTURAL),))
        q=g.product(name+'_qc','Actualfluorescentquantitationaliquot(PicoGreenorQuantIT),amountunassigned',K.QC);keep=g.product(name+'_dna_stock','ActualremainingproductionDNAstock',K.MOLECULAR,state=b.x.state)
        g.react(name+'_quant','SourceanalyticalDNAquantitation; optional2percentgelallocationsunassembled',S.SPLIT,((b.x,R.TEMPLATE),),(q,keep));g.mark_terminal(Terminal(q.id,Disposition.QC,'Actualanalyticalaliquotnotreturnedtoproduction.'));b.x=keep
        precursor_view = genomic_interval('Genomic interval in pre-PCR library; attached ends open')
        g.annotate(DetailView(
            keep.id, 'INFERRED — E7370 v9.1 end-preparation reference',
            'The later vendor Figure 1 describes repair, 5′ phosphorylation and A-tailing '
            'before adapter ligation. This reference shows the intended duplex end geometry. '
            'The study-era reagent and actual input ends are unresolved.',
            state=vendor_prepared_end()))
        b.op(name+'_library_prep', 'Historical E7370 pre-PCR library preparation', S.MAGIC,
             (b.stock(name+'_library_stock', 'Historical NEBNext Ultra DNA E7370 preparation stocks',
                      K.MOLECULAR, R.STRUCTURAL),),
             reason='Exact historical kit revision, adapter reagent and pre-PCR molecular assembly remain open.',
             state=precursor_view)
        b.clean(name+'_pre_pcr_cleanup',
                'Study pre-PCR Zymo DNA Clean & Concentrator-5 or Oligo Clean & Concentrator column cleanup')
        forward = b.stock(name+'_forward_primer', 'Forward member of study NEB single- or dual-index primer pair',
                          K.OLIGO, R.STRUCTURAL)
        reverse = b.stock(name+'_reverse_primer', 'Reverse member of study NEB single- or dual-index primer pair',
                          K.OLIGO, R.STRUCTURAL)
        polymerase = b.stock(name+'_pcr_mix', 'Historical E7370 PCR mix; exact revision unresolved')
        b.op(name+'_index_pcr', 'PCR enrichment with the study NEB index primer set', S.PCR,
             (forward, reverse, polymerase), geometry=PCRGeometry.unavailable(
                 b.x.state, reason='Study index-set identity and pre-PCR primer landing remain unassigned.'),
             state=genomic_interval('Genomic interval in indexed DNA; index positions open'))
        b.clean(name+'_post_pcr_cleanup',
                'Study final AMPure or Axygen bead cleanup; optional repeat for visible adapter dimers')
        b.split(name+'_load_aliquot','Sourcesequencingloadingallocation, amountunassigned','Actualloadingaliquot','UntransferredsourceindexedDNAstock, fateunassigned')
        lib = g.product(name + '_library', 'Source ' + name + ' matched DNA library', K.LIBRARY, state=b.x.state)
        g.react(name + '_load', 'Load the representative wild-type library',
                S.GENERIC, ((b.x, R.TEMPLATE),), (lib,), changes_molecule=False)
        g.sequence(lib, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 76, 'Read 2': 76},
            limitation='S5 Table lists 76 × 76 for the selected wild-type exponential '
                       'M9/RDM/glucose NEBNext Ultra DNA examples. Sample-index cycles '
                       'and native primer contacts remain open. Matching NextSeq 500 archives store '
                       '75 bases for each mate. IPOD, input and RNA '
                       'polymerase ChIP are separate measurements.',
        ))
    g.declare_reviewed_scope(
        ('phase_reagents', 'phase_mix', 'phase_spin', 'phase_separate', 'interface_elution',
         'interface_resuspend', 'ipod_reverse_conditions', 'ipod_reverse', 'ipod_rnase_stock',
         'ipod_rnase_conditions', 'ipod_rnase', 'ipod_pk_stock', 'ipod_pk_conditions', 'ipod_pk',
         'ipod_extraction_reagents', 'ipod_dna_extract', 'ipod_glycoblue',
         'ipod_dna_recover_condition', 'ipod_dna_recover', 'ipod_library_stock',
         'ipod_library_prep', 'ipod_pre_pcr_cleanup_condition', 'ipod_pre_pcr_cleanup',
         'ipod_forward_primer', 'ipod_reverse_primer', 'ipod_pcr_mix', 'ipod_index_pcr',
         'ipod_post_pcr_cleanup_condition', 'ipod_post_pcr_cleanup'),
        'Published PMC8282354 Methods, Sample Preparation and Library Preparation lines 272–310.')
    g.annotate(SourceDiscrepancy(
        'clarify', 'Lysate clarification force in the article and its correction',
        (SourceClaim('Published PMC8282354 Methods, IPOD-HR interface extraction',
                     'Clarified for 10 minutes at 169,000 x g at 4 °C.'),
         SourceClaim('Published correction PMC9045836 (journal.pbio.3001557)',
                     'Clarified for 10 minutes at 15,900 x g at 4 °C.')),
        'The model uses the corrected 15,900 x g.',
        'The authors corrected the force printed in the original Methods.',
        'None for the drawn molecules; the step only removes insoluble material.'))
    g.add_source_item(SourceItem('published_correction','Originalmain274pre-interface169000xg replacedbypublished2022correction15900xg10min4C; modelusescorrectedforce. Phaseextraction21130xg2mindistinct.','SourceMethods326–328 RNAPsignalsubtraction/inputnormalizationcomputationalonly, notphysicalRNApolymeraseorDNAdepletion.'));return g

def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    graph = protocol_graph()
    start = graph.materials['white_disc']
    route = Workflow(MolecularState('Protein-associated DNA retained at the phase interface',
                                    tuple(start.state.rows())), track_graph=False)
    for endpoint, action, explanation in (
        ('ipod_extracted_dna', 'Recover DNA from the interface fraction',
         'Crosslink reversal and removal of RNA and protein leave the selected interface DNA '
         'for recovery. The insert sequence and native fragment ends are open.'),
        ('ipod_library_prep_product', 'Attach library adapters to the recovered DNA',
         'The study used NEBNext Ultra DNA before library PCR. The historical adapter sequences '
         'and the adapter–insert junctions remain open.'),
        ('ipod_library', 'Enrich the indexed library',
         'The retained genomic interval is carried into the separately indexed IPOD library. '
         'Index identities and primer placements remain open.'),
    ):
        route.react(action, graph.materials[endpoint].state.rows(), name=action, note=explanation)

    return "\n".join([
        head("IPOD-HR"), '<main class="wrap"><h1>IPOD-HR</h1>',
        '<p><a href="01_ipod-hr.html">Research notes</a></p>',
        '<p>The selected wild-type K-12 experiment sequences three separately prepared DNA '
        'fractions. IPOD retains protein-associated DNA from the phase interface.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '76 reported / 75 stored', 'Genomic fragment, first mate', 'include'),
            read_spec('Read 2', '76 reported / 75 stored', 'Genomic fragment, second mate', 'include'),
        ), 'S5 Table gives 76 × 76. The matched first-replicate IPOD, input and RNA polymerase '
           'ChIP archives each store 75 × 75 on NextSeq 500. Index cycles and physical '
           'sequencing-primer contacts remain open.'),
        '<p>Both mates support mapping in each library. The IPOD and RNA polymerase signals '
        'are normalized to the input and then compared by computational subtraction.</p>',
        '<h2>From the phase-interface fraction to the indexed IPOD library</h2>',
        workflow_panel(route),
        '<details><summary>IPOD DNA recovery and library preparation</summary>',
        info(AUTHORITY), workflow_panel(workflow_from_protocol_graph(graph, 'ipod_library')),
        '</details>',
        '<details><summary>Matched input and RNA polymerase ChIP libraries</summary>',
        '<h3>Input DNA</h3>', workflow_panel(workflow_from_protocol_graph(graph, 'input_library')),
        '<h3>RNA polymerase ChIP DNA</h3>', workflow_panel(workflow_from_protocol_graph(graph, 'rnap_library')),
        '</details></main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('RNAcomparisonremovedbeforerifampin',g.steps['rifampin'].inputs[0].material,'culture_production')
    c('Inputremovedbeforeinterfaceallocation',g.steps['matched_allocations'].inputs[0].material,'clarified_remaining')
    c('Interfacewashretainsactualdisc',g.steps['interface_wash1'].inputs[0].material,'white_disc')
    c('Aqueousnotsequencingproduct',g.terminals['aqueous_phase'].disposition,Disposition.DISCARD)
    c('RNAPindependentcaptureinput',g.steps['rnap_ip_buffer'].inputs[0].material,'rnap_lysate')
    c('ThreeactualDNAlibraryclasses',set(g.sequencing),{'input_library','ipod_library','rnap_library'})
    c('No inventedRNAPphysicalsubtraction',all('subtract'not in k for k in g.steps),True)
    c('Clarificationandphasespinnotconflated',CORRECTED_CLARIFICATION_G!=PHASE_SEPARATION_G,True)
    for name in SELECTED_RUNS:
        c(name + ' retains a paired genomic interval at the sequencing endpoint',
          len(g.materials[name + '_library'].state.strands), 2)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'journal.pbio.3001557_PMC9045836.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1371/journal.pbio.3001557')):
        t=p.read_text();c('Actualpublishedoldforcevalue','169,000' in t,True);c('Actualpublishedcorrectedforcevalue','15,900' in t,True)
    c('Privatepartialremainsunready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
