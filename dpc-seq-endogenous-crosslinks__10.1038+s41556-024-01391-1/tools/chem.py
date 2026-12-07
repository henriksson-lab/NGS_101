"""Private source-owned endogenous-DPC preparation; published main319 instance."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment
from protocol_graph import Highlight, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import reported_adapter_end
TITLE='DPC-seq endogenous crosslinks, technical-preparation component'
AUTHORITY='PublishedOA PMC11098753 main181–187/319;publishedTable6MOESM8originalwholeapplications/orderingsread. Twooriginals; citedProtocolExchange10.21203/rs.3.pex-2562/v1actuallyblocked, no version substitution.'
E7645 = 'NEB NEBNext Ultra II DNA Library Prep manual E7645/E7103, rev 8b4c7f67ccca4b4a805ceed982ef49b6, Fig. 1 and §§1–3'
def adapted_dpc_template():
    """Regional E7645-compatible adapter-bearing library insert."""
    scene = Scene()
    scene.strand('parent', [
        Segment('left adapter arm', '[adapter arm]', placeholder=True, inferred=True),
        Segment('selected DPC fraction DNA', 'N' * 24, placeholder=True),
        Segment('right adapter arm', '[adapter arm]', placeholder=True, inferred=True),
    ], label='INFERRED adapter-bearing DPC library precursor')
    scene.anneal('insert complement', [
        Segment('insert duplex portion', 'n' * 24, placeholder=True),
    ], to='parent', pair=('insert duplex portion', 'selected DPC fraction DNA'))
    return scene

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','SourceRPE1technicalreplicate,seeded160000cells/welland24h1percentFBSsynchronization; actualharvestcountunassigned',K.BIOLOGICAL,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,label,kind,**kw),role)
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def op(key,label,kind,inputs=(),product='Sourcephysicalmixturewithresidualsubstrates/reagents; exactgeometryandcompletionunassigned',*,state=None,**kw):
        nonlocal x
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Sourcehistoricalkitcomponent/internalworkupandwholeproductgeometryunassembled.'
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);a=g.product(key+'_kept','Physicallyretainedsourcefraction;recovery/carryoverunassigned',K.MOLECULAR);w=g.product(key+'_waste','Sourcephysicallyremovedworkupfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Sourcephysicalworkup,noperfectmolecularselectivity.');x=a
    def aliquot(key, label, rest, *, conditions=()):
        nonlocal x
        used = g.product(key + '_used', label, K.MOLECULAR, state=x.state)
        remainder = g.product(key + '_rest', rest, K.MOLECULAR)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE), *conditions), (used, remainder),
                changes_molecule=False)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, rest))
        x = used
    def qc(key,label):
        nonlocal x
        a=g.product(key+'_kept','ProductionpreparationafterseparateQCaliquot',K.MOLECULAR);q=g.product(key+'_sample',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,q));g.mark_terminal(Terminal(q.id,Disposition.QC,label));x=a
    op('induce','Source1.75mMformaldehyde1h;selectedimmediatecollectionnot6hrecovery',S.CROSS_LINKING,(cond('formaldehyde','Sourceformaldehyde'),),product='SourceFA-treatedcellswithcovalentDPCsandotherlesions;nohomogeneouscrosslinkformationassumed')
    clean('pbs_wash','SourcetwicePBSwashandcellcollection')
    op('lysis','Source150ul2percentSDS/20mMTris7.5scrapelysis;freezeLN2/store-80C/thaw55C5min1200rpm',S.PERMEABILIZATION,(cond('lysis_condition','SourceSDS/Trisandtemperatureprogramme'),),product='Sourcemixeddenaturinglysate;solubleandDPC/proteinmaterialnotyetphysicallypartitioned')
    op('sonicate','SourceCovarisE220evo130ultube,one120scycle;nominalvesselcapacitynotdeclaredsamplealiquot',S.FRAGMENTATION,(cond('sonication_condition','SourceCovarisprogramme'),))
    op('dilute','Source1.5mltubetransfer+270ul2percentSDS/20mMTris7.5',S.GENERIC,(cond('dilution','SourceSDS/Trisaddition'),))
    control=g.product('input_10percent','Source10percenttotallysatephysicalInputaliquot',K.MOLECULAR);production=g.product('production_90percent','Sourceproductionlysateremainder',K.MOLECULAR);g.react('input_split','Physical10percentInputvsproductionremainder',S.SPLIT,((x,R.TEMPLATE),),(control,production));x=production
    ic=g.input('genejet_condition','SourceGeneJETGenomicDNAPurificationKit',K.CONDITION);inputdna=g.product('input_dna','SourceextractedInputDNAcontrol;laterlibrary/preparationpathunassembled',K.MOLECULAR);iw=g.product('input_waste','SourceGeneJETworkupfraction',K.WASTE);g.react('input_extract','Actual10percentInputDNAextraction,notallQCorsequencedbydefault',S.CLEANUP,((control,R.TEMPLATE),(ic,R.CONDITION)),(inputdna,iw));g.discard(iw,'Sourcekitphysicalworkup.');g.mark_terminal(Terminal(inputdna.id,Disposition.UNRESOLVED,'ExtractedInputcontrolisrealphysicalmaterial; laterlibraryscopeunassigned.'))
    pc=g.input('precipitate_condition','Source400ul200mMKCl/20mMTris7.5,ice5min/fullspeed4C5min',K.CONDITION);pellet=g.product('dpc_pellet','Sourceprotein/DPC-richpelletwithpossibleunlinkedDNAcarryover',K.MOLECULAR);soluble=g.product('soluble_dna','Sourcesoluble-DNAsupernatanttransferredforquantification',K.MOLECULAR);g.react('precipitate','SourceKCl-SDSpartitionretainsBOTHobservedfractions',S.CLEANUP,((x,R.TEMPLATE),(pc,R.CONDITION)),(pellet,soluble));x=pellet
    sr=g.input('soluble_rnase_enzyme','Source0.2mgmlDNase-freeRNaseAinSOLUBLEtube',K.CATALYST);sc=g.input('soluble_rnase_condition','Source37C30min',K.CONDITION);sd=g.product('soluble_rnase_product','SourceRNase-treatedsolubleDNApreparationwithRNAfragments',K.MOLECULAR);g.react('soluble_rnase','SourceindependentsolublefractionRNasetreatment',S.DIGESTION,((soluble,R.TEMPLATE),(sr,R.CATALYST),(sc,R.CONDITION)),(sd,))
    sq=g.product('soluble_qubit','SourceQubitHSanalyticalaliquotfromsolubleDNA;allocationunassigned',K.QC);srest=g.product('soluble_remainder','Sourceunmeasuredsolublepreparationremainder',K.MOLECULAR);g.react('soluble_qc','SeparateactualQubitaliquotfromentiresolublestock',S.SPLIT,((sd,R.TEMPLATE),),(sq,srest));g.mark_terminal(Terminal(sq.id,Disposition.QC,'SourcequantificationforDPCratio'));g.mark_terminal(Terminal(srest.id,Disposition.UNRESOLVED,'SourceunmeasuredsolubleDNAisnotimplicitlydiscarded/returnedtoproduction.'))
    for i in range(1,4):clean('wash'+str(i),'Sourcewash'+str(i)+':400ulKClbuffer55C5min1200rpm→ice5min→fullspeed4C5min;retainreprecipitatedpellet')
    op('proteinase','Source400ulKClbuffer+ProteinaseK0.2mgml55C45min800rpm',S.DEPROTEINIZATION,(stock('proteinase_k','SourceProteinaseK'),),product='SourceproteolyzedDPC-richpreparationwithDNA/proteinfragments/residualconjugates;notprovedchemicalreversalofthecrosslink')
    op('bsa','Sourceadd10ulUltraPureBSA,ice5min',S.GENERIC,(stock('bsa_stock','SourceBSAphysicalproteincontribution',K.MOLECULAR,R.STRUCTURAL),))
    cold=g.input('cold_spin_condition','Sourcefullspeed4C5min',K.CONDITION);dna=g.product('released_supernatant','SourcecollectedDNA-containingsupernatantafterproteinprecipitation',K.MOLECULAR);res=g.product('post_pk_pellet','Sourceco-separatedresidualprecipitate',K.MOLECULAR);g.react('post_pk_spin','SourcephysicalsupernatantcollectionafterBSA/coldspin',S.CLEANUP,((x,R.TEMPLATE),(cold,R.CONDITION)),(dna,res));g.mark_terminal(Terminal(res.id,Disposition.UNRESOLVED,'Sourcecollectssupernatant;remainingpelletlaterfateunassigned.'));x=dna
    op('rnase','Source0.2mgmlDNase-freeRNaseA37C30mininCROSSLINKEDfraction',S.DIGESTION,(stock('rnase_a','SourcefreshRNaseAinsourceDPCtube'),))
    qc('qubit','SourceQubitHSaliquotfromcrosslinkedDNA;ratioanalysisnotphysicalfractionation')
    aliquot('library_dna','Source50ngDPC-fractionDNAselectedforlibraryconstruction','UntransferredcrosslinkedDNAstock;amount/laterfateunassigned')
    op('precipitate_dna1','Source300mMsodiumacetate+1ulglycogen+2.5xethanol',S.GENERIC,(stock('glycogen1','Source1ulglycogenmolecularcarrier',K.MOLECULAR,R.STRUCTURAL),cond('ethanol1','SourceNaAc/ethanolprecipitationconditions')))
    clean('ethanol1_clean','Sourceethanolprecipitationphysicalrecovery/resuspend20ulnuclease-freewater;carrier/carryoverunassigned')
    op('gel_stain','Source1percentagarosegelstainedSYBR-Gold',S.GENERIC,(stock('sybr_gold','SourceSYBR-GoldDNAbindingdyemolecularcontribution;amountunassigned',K.MOLECULAR,R.STRUCTURAL),cond('gel_condition','Sourceagaroseelectrophoresis/staining')),product='Sourcegel-separated/stainedDNAwithbound/freedyestatesunassembled;noassumedquantitativedyeremoval')
    aliquot('gel_band','Sourceexcised400–1000bpDNA-smeargelslices','Unselectedgelregions/material;laterfateunassigned')
    op('gel_elute','Source500ul10mMTris8/1mMEDTA/0.02percentSDS,rotate4Covernight',S.GENERIC,(cond('gel_extraction_buffer','Sourcegel-extractionbuffer'),),product='Sourcegelslices/bufferwithdiffusedandresidualDNA/dyecarrierclasses')
    fc=g.input('spinx_condition','SourceSpin-X14000g10min4C',K.CONDITION);flow=g.product('spinx_eluate','SourcecollectedDNA-containingcolumneluate',K.MOLECULAR);gel=g.product('spinx_residual','Sourcecolumn/gelresidualmaterial',K.MOLECULAR);g.react('spinx','PhysicalSpin-Xeluateseparation',S.CLEANUP,((x,R.TEMPLATE),(fc,R.CONDITION)),(flow,gel));g.mark_terminal(Terminal(gel.id,Disposition.UNRESOLVED,'Residualgel/columnfractionnotassumedfullyDNA-free.'));x=flow
    op('precipitate_dna2','Sourceethanolprecipitateasbefore;300mMNaAc/1ulglycogen/2.5xethanol',S.GENERIC,(stock('glycogen2','Sourcefreshsecond1ulglycogencarrier',K.MOLECULAR,R.STRUCTURAL),cond('ethanol2','SourceNaAc/ethanolconditions')))
    clean('ethanol2_clean','SourcephysicalDNAprecipitation/resuspend50ulwater')
    insert = Construct([Segment('Selected DPC fraction DNA', 'N' * 24, placeholder=True)])
    end_prep = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=True),
                              label='Representative E7645 end-prepared fragment')
    op('kit_end_prep','INFERRED — E7645 end repair, phosphorylation and dA-tailing',S.END_REPAIR,
       (stock('kit_end_prep_mix','NEBNext Ultra II End Prep mix'),),state=end_prep,
       source=E7645)
    geometry = reported_adapter_end(
        'NEBNext adapter family reference', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', substrate_scenes=(x.state,), inferred=True,
        statement='E7645 Figure 1 gives the compatible dT end. The actual separately ordered '
                  'DPC-seq adapter and occupied junction remain unassigned.',
    )
    op('kit_adapter_ligation','INFERRED — ligate the diluted adapter to end-prepared DNA',
       S.LIGATION,(stock('kit_adapter','Source 1:10 diluted adapter; exact order unassigned',
                         K.ADAPTER,R.STRUCTURAL,state=geometry.scenes[0]),
                   stock('kit_ligase','NEBNext Ultra II Ligation Master Mix')),
       geometry=geometry,state=adapted_dpc_template(),source=E7645)
    op('kit_pre_pcr','Recover adapter-bearing DNA for PCR',S.MAGIC,
       (cond('kit_pre_pcr_recovery','Guide cleanup or size-selection path; exact choice unassigned'),),
       state=x.state,source=E7645)
    g.annotate(Highlight('kit_pre_pcr','Adapter-dependent opening in the E7645 guide',
        'USER opening is specified for the NEBNext hairpin option. The study '
        'does not identify the ordered adapter, so this is a guide condition.'))
    prep = g.input('kit_pcr_preparation', 'Guide NEBNext Ultra II Q5 Master Mix',
                   K.MOLECULAR, source=E7645, inferred=True)
    poly = g.product('kit_polymerase', 'Polymerase in the Q5 Master Mix', K.CATALYST, inferred=True)
    nts = g.product('kit_nucleotides', 'Nucleotides in the Q5 Master Mix', K.MOLECULAR, inferred=True)
    g.react('pcr_components', 'Identify co-present roles of the guide Q5 Master Mix',
            S.GENERIC, ((prep, R.TEMPLATE),), (poly, nts), changes_molecule=False, source=E7645)
    primers = g.input('kit_primer_supply', 'Guide PCR primer supply; separate or combined format unassigned',
                      K.MOLECULAR, inferred=True, source=E7645)
    f = g.product('kit_forward', 'Forward oligo contribution from the selected primer supply',
                  K.OLIGO, inferred=True, source=E7645)
    r = g.product('kit_reverse', 'Reverse oligo contribution from the selected primer supply',
                  K.OLIGO, inferred=True, source=E7645)
    g.react('pcr_primer_components', 'Identify the two primer roles in the selected supply',
            S.GENERIC, ((primers, R.TEMPLATE),), (f, r), changes_molecule=False, source=E7645)
    amplified = Scene()
    amplified.strand('library DNA', [
        Segment('unknown library arm', '[adapter arm]', placeholder=True, inferred=True),
        Segment('copied selected DPC fraction DNA', 'N' * 24, placeholder=True),
        Segment('opposite library arm', '[adapter arm]', placeholder=True, inferred=True),
    ], label='INFERRED — regional amplified DPC-fraction library class')
    amplified.anneal('insert complement', [
        Segment('copied insert duplex region', 'n' * 24, placeholder=True),
    ], to='library DNA', pair=('copied insert duplex region', 'copied selected DPC fraction DNA'))
    op('pcr', 'Amplify the recovered adapter-bearing DNA for seven cycles', S.PCR,
       ((poly, R.CATALYST), (nts, R.STRUCTURAL), (f, R.STRUCTURAL), (r, R.STRUCTURAL)),
       state=amplified, geometry=PCRGeometry.unavailable(
           x.state, reason='The E7645 guide supplies the amplification master mix separately '
           'from the primer inputs and gives separate or combined primer options. The '
           'actual study adapter, primer selection and occupied sites remain open.'))
    op('kit_complete','Completehistoricalkitpost-PCRprocessing;internalworkupandfractionsunassembled',S.MAGIC,(cond('kit_postprocessing','Sourcehistoricalkitcompletion'),), state=x.state)
    retained = g.product('final_qc_kept', 'Production library retained for molar normalization', K.MOLECULAR, state=x.state)
    qubit_sample = g.product('final_qubit_sample', 'Library aliquot for Qubit', K.QC)
    tape_sample = g.product('final_tapestation_sample', 'Library aliquot for TapeStation', K.QC)
    g.react('final_qc', 'Withdraw separate analytical samples from the library',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, qubit_sample, tape_sample))
    measurements = []
    for key, sample, instrument, name in (
        ('final_qubit', qubit_sample, 'Qubit', 'DNA quantity measurement'),
        ('final_tapestation', tape_sample, 'TapeStation', 'Fragment size measurement'),
    ):
        device = g.input(key + '_instrument', instrument, K.CONDITION)
        assayed = g.product(key + '_assayed', 'Measured analytical aliquot', K.QC)
        observation = g.product(key + '_observation', name, K.CONDITION)
        g.react(key, name, S.GENERIC, ((sample, R.TEMPLATE), (device, R.CONDITION)),
                (assayed, observation), changes_molecule=False)
        g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical aliquot.'))
        measurements.append((observation, R.CONDITION))
    x = retained
    aliquot('normalized_aliquot', 'Select a library contribution for equimolar pooling',
            'Untransferred production library; amount and subsequent fate unassigned',
            conditions=measurements)
    other=g.input('other_library_stocks','Otherindependentlysource-preparedlibrariesforequimolarsequencingpool;preparation/provenanceoutsidecurrenttechnical-replicategraph',K.LIBRARY);oa=g.product('other_normalized_aliquots','Sourceothernormalizedlibraryaliquots',K.LIBRARY);ore=g.product('other_library_remainder','Untransferredotherlibrarystocks',K.LIBRARY);g.react('other_library_aliquots','Sourceactualother-libraryaliquotselectionforpool',S.SPLIT,((other,R.TEMPLATE),),(oa,ore));g.mark_terminal(Terminal(ore.id,Disposition.UNRESOLVED,'Otherlibrarystockremainder,notsilentlyconsumed.'))
    lib=g.product('library','SourceequimolarpooledNovaSeqsequencinglibrary',K.LIBRARY,state=x.state);g.react('pool','Actualequimolarpoolofselectedownandothersourcealiquots',S.POOL,((x,R.TEMPLATE),(oa,R.TEMPLATE)),(lib,))
    run_source = 'Published PMC11098753 Methods, DPC-seq, line 319'
    instrument = g.input('novaseq', 'Illumina NovaSeq', K.CONDITION, source=run_source)
    submitted = g.product('submitted_pool', 'Pooled DPC-seq libraries at NovaSeq submission',
                          K.LIBRARY, state=lib.state)
    g.react('submit_pool', 'Submit the equimolar pool for paired-end sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_pool', submitted.id), run_source)
    g.sequence(submitted,SequencingPlan(acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 50, 'Read 2': 50}, limitation='Published Illumina NovaSeq paired-end run. Biologicalreplicateincludespooledtechnicaltriplicates;pooltiming/technicalreplicatesindividualcontributionsunassigned,nofabricatedearlypool. Wholeadapter/index/readlandingunassembled. Coverage/DPCratio/readfiltersarecomputational,notphysicalDNAremoval.'))
    g.add_source_item(SourceItem('pending','CitedProtocolExchangev1accessactuallyCloudflareblocked;historicalkitoligos/endsandtechnicalreplicatepooltimingunassembled. Table6CRISPRi/otherassayoligosnotimposedonDPCkit.','Selectedsource-positiveprivatepreparation;noabsence/fullsourceaudit.'));return g
PAGE_FILE = 'dpc-seq-endogenous-crosslinks.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    title = 'DPC-seq endogenous crosslinks'
    workflow = workflow_from_protocol_graph(graph, 'submitted_pool', stop_steps={'library_dna'})
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_dpc-seq-endogenous.html">Research notes</a></p>',
        info('Selected endogenous DPC-derived DNA library preparation. The historical adapter orders and native junctions remain open.'),
        workflow_panel(workflow),
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Inputcontrolisrealextractedmaterial',g.terminals['input_dna'].disposition,Disposition.UNRESOLVED)
    c('Solublequantificationdoesnotconsumeentirestock',g.terminals['soluble_remainder'].disposition,Disposition.UNRESOLVED)
    c('Threeactualreprecipitationwashes',[g.steps['wash'+str(i)].inputs[0].material for i in(1,2,3)],['dpc_pellet','wash1_kept','wash2_kept'])
    c('BSAaddedafterProteinaseK',g.steps['bsa'].inputs[0].material,'proteinase_product')
    c('CollectedDPCDNAsupernatantbeforeRNase',g.steps['rnase'].inputs[0].material,'released_supernatant')
    c('50ngaliquotfromquantifiedDPCfraction',g.steps['library_dna'].inputs[0].material,'qubit_kept')
    c('Firstglycogencarriercontributesmolecularmaterial',[(p.material,p.role)for p in g.steps['precipitate_dna1'].inputs if p.material=='glycogen1'],[('glycogen1',R.STRUCTURAL)])
    c('SYBRGoldcontributesmolecularmaterial',[(p.material,p.role)for p in g.steps['gel_stain'].inputs if p.material=='sybr_gold'],[('sybr_gold',R.STRUCTURAL)])
    c('SpinXgelresidualexplicit',g.terminals['spinx_residual'].disposition,Disposition.UNRESOLVED)
    c('PCRconsumesproducedsame-stockcomponents',[p.material for p in g.steps['pcr'].inputs if p.role==R.STRUCTURAL],['kit_nucleotides','kit_forward','kit_reverse'])
    c('Analytical measurements guide selection of the production aliquot',
      tuple(port.material for port in g.steps['normalized_aliquot'].inputs
            if port.role is R.CONDITION),
      ('final_qubit_observation', 'final_tapestation_observation'))
    c('Poolusesnormalizedownaliquot',g.steps['pool'].inputs[0].material,'normalized_aliquot_used')
    c('Poolusesexplicitotheraliquots',g.steps['pool'].inputs[1].material,'other_normalized_aliquots')
    c('Untransferredownlibraryisretainedasremainder',g.terminals['normalized_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    c('Sourceinitialfragmentationonly',sum(s.kind==S.FRAGMENTATION for s in g.steps.values()),1)
    c('Diluted adapter enters the ligation, not the subsequent recovery',
      [step.id for step in g.steps.values()
       if any(port.material == 'kit_adapter' for port in step.inputs)], ['kit_adapter_ligation'])
    c('Privatepartialscope',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
