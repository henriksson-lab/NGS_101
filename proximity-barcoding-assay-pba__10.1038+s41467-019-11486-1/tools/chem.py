"""Published PBA exosome preparation; private incomplete graph, no MPX inheritance."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from chemdraw import Construct,Scene,Segment,feature,complement_segments,MolecularState,Workflow,workflow_panel
from protocol_model import role,closed_circle
from dataclasses import replace
from pcr import PCRGeometry,PrimerExtension
from circular import CircularizationGeometry
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
TITLE='Proximity barcoding assay: selected exosome route'
AUTHORITY='PublishedPMC6710248 mainMethods163–187/Fig1; publishedSI MOESM1 Note1/Table1 originalp11. Two selected originals; no full linked-source or absence audit.'
# Source Ab1 whole ordering is authoritative; exact feature boundaries are declared separately.
AB1='AAGCGTGTGATTCCTAGTAATGAACAATGG'+'N'*8+'TGCTATTATGATGTCTCAGGT'
PADLOCK='GCTATTATGATGTCTCAGGU'+'N'*15+'AGAUCGGAAGAGCGTCGTGTAGGGAAAGAGTGTCTAGTGCTGGATGATCGTCC'
TEMPLATE='CTGAGACATCATAATAGCGGACGATCATCCAGCACT'
BLOCK='CTAGTGCTGGATGATCGTCC'+'U'*5
UNIVERSAL_1='ACACTCTTTCCCTACACGAC'

def inventory(name):
    sc=Scene()
    if name=='ab1':
        # Table1 original PDFp10 underlines the eight-base proteinTag; p11 names that convention.
        fixed=AB1.split('N')[0]
        parts=[Segment('source_Ab1_common_5',fixed[:-8]),Segment('Ab1 proteinTag',fixed[-8:],feature=feature('pba.ab1.protein','feature_barcode','fixed',note='Underlined source Ab1 proteinTag; actual antibody assignment not selected')),Segment('moleculeTag','N'*8,placeholder=True,feature=feature('pba_molecule','umi','random')),Segment('common_arm',AB1.split('N')[-1])];mod5='thiol-MC6-D'
    elif name=='padlock':parts=[Segment('padlock_start',PADLOCK[:20]),Segment('complexTag','N'*15,placeholder=True,feature=feature('pba_complex','molecular_complex_barcode','random')),Segment('padlock_rest',PADLOCK[35:])];mod5='P'
    else:parts=[Segment(name,{'template':TEMPLATE,'block':BLOCK}[name],note='Five terminalUare2primeO-methylRNA'if name=='block'else'Source ligationtemplate andRCAprimer')];mod5=''
    sc.strand(name,parts,mod5=mod5);return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('exosomes','Sourceisolatedexosomestock; source-specificisolationupstreamunassembled',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,stock,product,extra=(),state=None):
        nonlocal x
        condition=g.input(key+'_stock',stock,K.CONDITION)
        ins=[(x,R.TEMPLATE),(condition,R.CONDITION),*extra];kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,ins,(y,),**kw);x=y
    def wash(key,label,*,state=None):
        nonlocal x
        b=g.input(key+'_buffer',label,K.CONDITION);y=g.product(key+'_kept','Physicalretainedsourcepreparation; composition/recoveryunassigned',K.MOLECULAR,state=state);w=g.product(key+'_waste','Actualsourcewash/cleanupunretainedmaterial',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalworkupnotperfectmolecularselection');x=y
    # Independent reagent preparation; no biological substrate defaults borrowed.
    pad=g.input('padlock','Sourcepadlock15NcomplexTag',K.OLIGO,state=inventory('padlock'),chemical_state={'five_prime':'P','literal_U_positions_1based':(20,39),'scope':'SourceUlettersretained;polymermodificationdetailunassigned'})
    t=g.input('template','Sourceligationtemplate',K.OLIGO,state=inventory('template'));lig=g.input('circle_ligase','SourceT4ligase.01Uul/100nMeach37C30min;buffer/ATP separately inventoried',K.CATALYST);circle=g.product('circle_mix','Sourcecircularizedpadlockplusligationtemplate/unligatedcompanions; closuregeometryunassembled',K.MOLECULAR)
    g.react('circle','Sourcepadlockcircularization',S.CIRCULARIZATION,((pad,R.TEMPLATE),(t,R.STRUCTURAL),(lig,R.CATALYST),(g.input('circle_atp','Source1mM ATP in actual circularization supplies',K.MOLECULAR),R.STRUCTURAL),(g.input('circle_buffer','Source1xphi29buffer10mMMgacetate/66mMKacetate/.1percentTween/1mMDTT',K.CONDITION),R.CONDITION)),(circle,),geometry=CircularizationGeometry.known('splinted single-strand ligation',statement='Publishedmain167ligates5primephosphorylatedpadlockonsuppliedligationtemplate; sourceTable1wholeorderingsknown. Fullpairedclosure/productstateunassembled;noevent/yieldclaim.'))
    exo=g.input('exonucleases','SourceExoI.2Uul/ExoIII2Uul37C30minthen85C20min',K.CATALYST);dig=g.product('circle_enriched','Sourceexonuclease-treatedcirclemixture; actualsurvivingprimers/linearfragmentsunassigned',K.MOLECULAR);g.react('exo','Sourceunligatedpadlockdepletion',S.DIGESTION,((circle,R.TEMPLATE),(exo,R.CATALYST)),(dig,))
    adj=g.input('primer_adjustment','SourceRCAprimersameorderingasligationtemplate adjusted100nM;additionalamountunassigned',K.OLIGO,state=inventory('template'));b=g.input('reanneal_condition','Source37C20min',K.CONDITION);templ=g.product('rca_template','Sourcecirclecomponentafterreannealing',K.MOLECULAR);primer=g.product('retained_rca_primer','Co-retainedsourceRCAprimercomponent;sametube,notphysicalfraction',K.OLIGO,state=inventory('template'));g.react('reanneal','SourceRCAprimeradjustment/reannealing',S.HYBRIDIZATION,((dig,R.TEMPLATE),(adj,R.STRUCTURAL),(b,R.CONDITION)),(templ,primer))
    phi=g.input('phi29','Sourcephi29.1Uul/dAGCU1mM37C10min',K.CATALYST);rca=g.product('rca_reaction','Sourceuracil-containingRCAproductspluscompanions; repeats/geometryunassembled',K.MOLECULAR);g.react('rca','SourceRCA',S.EXTENSION,((templ,R.TEMPLATE),(primer,R.STRUCTURAL),(phi,R.CATALYST),(g.input('rca_nts','Actual d(A,U,G,C)TP1mM substrates; source uracil-containing DNA RCA',K.MOLECULAR),R.STRUCTURAL)),(rca,))
    h=g.input('rca_heat','Source65C10min',K.CONDITION);rcastock=g.product('rca_stock','Sourceheat-terminatedRCAstockkeptminus20C;totalvolumeunassigned',K.MOLECULAR);g.react('rca_stop','SourceRCAheatstop',S.THERMAL_TREATMENT,((rca,R.TEMPLATE),(h,R.CONDITION)),(rcastock,));take=g.product('rca_selected','Source25ulRCAproductat1nM;stockdilution/transferamountunassigned',K.MOLECULAR);rem=g.product('rca_remainder','UntransferredRCAstock;amountunassigned',K.MOLECULAR);g.react('rca_aliquot','SourceRCAstockallocation',S.SPLIT,((rcastock,R.TEMPLATE),),(take,rem));g.mark_terminal(Terminal(rem.id,Disposition.STORED,'Sourcekeptstock;untransferredfraction'))
    probes=g.input('probe_pool','Sourcepreconjugated40probe/38proteinantibodypool20nMeach;SMCC/reduction/dialysisupstreamunassembled',K.MOLECULAR,chemical_state={'pool_protein_identifier':feature('pba.protein','feature_barcode','unknown',note='Source proteinTag meaning known; Ab1 position verified from Table1 underlining, actual antibody/pool assignments unassembled')})
    op('stain','Sourceantibody-exosomebinding4Covernight',S.BINDING,'SourcePBAbufferinclsalmonDNA/BSA','SourceexosomeswithboundandfreeAOCpool',((probes,R.STRUCTURAL),))
    selected=g.product('one_ul','Source1ulstainedstock',K.MOLECULAR);left=g.product('stain_remainder','Untransferredstainedstock;amountunassigned',K.MOLECULAR);g.react('stain_aliquot','Actualsource1ulallocation',S.SPLIT,((x,R.TEMPLATE),),(selected,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Untransferredstocklateruseunassigned'));x=selected
    op('dilute','Source1ulcomplexesdilutedin25ulPBAbuffer aswritten',S.GENERIC,'SourcePBAbuffer','Sourcedilutedcomplexstock;25ultotalvsdiluentnotresolved')
    aliquot=g.product('capture_20ul','Source20ulcaptureinput',K.MOLECULAR);left=g.product('dilution_remainder','Sourceuntransferreddilution;volumeunassigned',K.MOLECULAR);g.react('capture_aliquot','Actualsource20ulallocation',S.SPLIT,((x,R.TEMPLATE),),(aliquot,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Untransferreddilution'));x=aliquot
    ctb=g.input('ctb_wells','SourceSTVcoatedtubewith50ngbiotinCTBovernightthen2washes;preparedcapturestock',K.SELECTION);b=g.input('capture_condition','Source15minRT',K.CONDITION);y=g.product('captured','SourceCTBboundexosomes/AOCs;occupancy/purityunassigned',K.MOLECULAR);w=g.product('uncaptured','Physicalunretainedcapturematerial',K.WASTE);g.react('capture','Sourceexosomecapture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(ctb,R.SELECTION),(b,R.CONDITION)),(y,w));g.discard(w,'Sourcecapturedpreparationnotallvesicles');x=y;wash('wash1','Source2x100ulwashingbuffer')
    block=g.input('block','Source500nMblockingoligo',K.OLIGO,state=inventory('block'),chemical_state={'terminal':'mUmUmUmUmU','scope':'2primeO-methylRNA bases;notordinarydU'})
    bound = proximity_copy_scene(extended=False)
    op('bind_rca','Source25ulRCA1nM/block500nM37C15min',S.HYBRIDIZATION,'Sourcebindingtemperature/buffer','SourceRCA-boundreporterpreparation',((take,R.STRUCTURAL),(block,R.STRUCTURAL)),state=bound)
    wash('wash2','Source2x100ulwashingbuffer',state=bound)
    # Both annealed components already belong to the washed preparation.
    ext=g.input('t4polymerase','Source1.25UT4DNApolymerase/25ulbuffer/dNTP100uMRT15min',K.CATALYST)
    nts=g.input('extension_nts','Actual100uM d(A,T,G,C)TP in25ulT4polymerasebuffer',K.MOLECULAR)
    y=g.product('extended','SourceAOCextensioncopiescomplexTag; someunextendedoligosmayundergo3primeexonucleolysis',K.MOLECULAR,state=proximity_copy_scene(extended=True))
    g.react('extend','Sourceproximityextension on washed RCA–reporter preparation',S.EXTENSION,((x,R.TEMPLATE),(ext,R.CATALYST),(nts,R.STRUCTURAL)),(y,))
    x=y
    wash('wash3', 'Wash the extended reporters before amplification', state=x.state)
    # Explicit components of each single source bulk addition, not extra additions.
    def bulk(key,label,enzyme=False):
        stock=g.input(key+'_bulk',label,K.MOLECULAR)
        f=g.product(key+'_forward','Forwardprimercomponentofsamebulkstock;exactorderingunassembled',K.OLIGO)
        r=g.product(key+'_reverse','Reverseprimercomponentofsamebulkstock;exactorderingunassembled',K.OLIGO)
        b=g.product(key+'_buffer','Actual buffer and co-present dNTP/dye/DMSO molecular inventory from same bulk addition; no fresh duplicate dose or unspecified recipe inferred',K.MOLECULAR)
        outs=[f,r,b];enz=ung=None
        if enzyme:
            enz = g.product(key+'_enzyme', 'Phusion component of the same PCR mix', K.CATALYST)
            ung = g.product(key+'_ung', 'Uracil-DNA glycosylase component of the same PCR mix', K.CATALYST)
            outs.extend((enz, ung))
        g.react(key+'_components','Representsamebulkstockcomponents;notphysicalseparation',S.GENERIC,((stock,R.TEMPLATE),),outs,changes_molecule=False)
        return f,r,b,enz,ung
    f,r,b,enz,ung=bulk('first_mix','Source30ulPhusionHF/Phusion.02Uul/UNG.02Uul/dNTP/SYBR/DMSO/pba-fwd+rev500nMeach;exactoligomappingunassembled',True)
    reporter = Scene()
    reporter.strand('reporter', x.state.strands['reporter'].segs,
                    label='INFERRED — extended Ab1 reporter region', mod5='thiol-MC6-D')
    reporter.strand('RCA-derived material', [
        Segment('Uracil-containing RCA precursor and processing products',
                '[RCA-derived material after UNG]', placeholder=True),
    ], label='Separate RCA-derived material still in the PCR well')
    reporter.note('reporter', 'The copied reporter and the RCA-derived substrate remain separate '
                  'molecules. The site occupancy and extent of processing are open.')
    treated = g.product('ung_treated', 'UNG-treated preparation with extended reporters and RCA companions',
                        K.MOLECULAR, state=reporter)
    carried_forward = g.product('ung_carried_forward', 'Forward primer carried in the same well',
                                K.OLIGO, state=f.state)
    carried_reverse = g.product('ung_carried_reverse', 'Reverse primer carried in the same well',
                                K.OLIGO, state=r.state)
    carried_polymerase = g.product('ung_carried_phusion', 'Phusion carried in the same well',
                                   K.CATALYST)
    carried_mix = g.product('ung_carried_mix', 'Other amplification mix components carried in the same well',
                            K.MOLECULAR)
    g.react('ung_treatment', 'Incubate the assembled PCR mix at 37 °C for 15 minutes',
            S.CHEMICAL_CONVERSION, ((x,R.TEMPLATE),(ung,R.CATALYST),(f,R.STRUCTURAL),
                                    (r,R.STRUCTURAL),(enz,R.CATALYST),(b,R.STRUCTURAL)),
            (treated,carried_forward,carried_reverse,carried_polymerase,carried_mix))
    reporter_parts = tuple(
        replace(segment, inferred=True) for segment in reporter.strands['reporter'].segs
    )

    def amplicon_view(label):
        parts = [role("Upstream PCR-dependent boundary", inferred=True), *reporter_parts,
                 role("Downstream PCR-dependent boundary", inferred=True)]
        view = Scene.duplex(
            parts, on=reporter_parts[0].name, label=label,
            unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()),
        )
        view.strand("reaction companions", [role("Other amplified, parental and RCA-derived populations")],
                    label="Independent co-carried material with unknown recovery")
        return view

    y = g.product('pcr_product', 'Amplified extension products and retained reaction components',
                  K.MOLECULAR, state=amplicon_view('INFERRED — copied Ab1 reporter interval'))
    g.react('pcr', 'Heat at 95 °C for 2 minutes, then run 30 cycles of '
            '95 °C, 60 °C and 72 °C for 15, 30 and 30 seconds, respectively', S.PCR,
            ((treated,R.TEMPLATE),(carried_polymerase,R.CATALYST),
             (carried_forward,R.STRUCTURAL),(carried_reverse,R.STRUCTURAL),
             (carried_mix,R.STRUCTURAL)), (y,),
            geometry=PCRGeometry.unavailable(
                treated.state, reason='The printed primer names and reporter region do not establish native primer contacts.'))
    x = y
    take=g.product('index_1ul','Source1ulwholeamplificationreactionforindexPCR',K.MOLECULAR,state=x.state);left=g.product('pcr_remainder','Sourceuntransferredampliconreactionstock',K.MOLECULAR,state=x.state);g.react('index_aliquot','Actualsource1ulallocation',S.SPLIT,((x,R.TEMPLATE),),(take,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'UntransferredPCRstock'));x=take
    def retained(key):
        nonlocal x
        template=g.product(key+'_template','DNAsubstratecomponentofselectedwholePCRreaction;notaphysicalfraction',K.MOLECULAR,state=x.state)
        enz=g.product(key+'_retained_enzyme','Co-transferredpriorPhusion/UNGcomponent;amountandactivityunassigned,noexternaladdition',K.CATALYST)
        g.react(key+'_carryover_components','Representco-retainedreactioncomponents;notnewstockaddition',S.GENERIC,((x,R.TEMPLATE),),(template,enz),changes_molecule=False);x=template;return enz
    enz=retained('index')
    f,r,b,_,_=bulk('index_mix','Source10ulindexPCRmixcontaining10uMeachfwd-index/rev-index;newpolymeraseidentity/amountnotassigned')
    y=g.product('index_product','Source2cycleindexedPCRreactionincludingco-transferredenzymes;fullproductunassembled',K.MOLECULAR,state=amplicon_view('INFERRED — internal reporter interval after indexing'),chemical_state={'unpositioned_sample_index':feature('pba.sample','sample_index','unknown',note='Source sample indexing step; actual index values, width and whole primer coordinates unassembled')})
    g.react('index', 'Add the index primer pair and amplify for two cycles', S.PCR,
            ((x, R.TEMPLATE), (enz, R.CATALYST), (f, R.STRUCTURAL),
             (r, R.STRUCTURAL), (b, R.STRUCTURAL)), (y,),
            geometry=PCRGeometry.unavailable(
                x.state, reason='The source names both indexing primers. Their actual orders, '
                                'binding sites and indexed product geometry remain unresolved.'))
    x = y
    take=g.product('library_selected','SelectedindexedPCRreactionfor20folddilution;transferamountunassigned',K.MOLECULAR,state=x.state);left=g.product('index_remainder','UntransferredindexedPCRreactionstock;amountunassigned',K.MOLECULAR,state=x.state);g.react('library_aliquot','Actualsourceindexedstockallocation',S.SPLIT,((x,R.TEMPLATE),),(take,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Untransferredindexedstock'));x=take
    enz=retained('library')
    f,r,b,_,_=bulk('library_mix','Sourcefreshmix1xPhusionHFbuffer/dNTP/SYBR/DMSO/library-fwd+rev500nM;buffernameisnotafreshenzymeaddition')
    y=g.product('library_pcr_product','Source20folddilution/15cyclelibraryPCRreaction;fullproducts/catalystactivityunassembled',K.MOLECULAR,state=x.state)
    g.react('library_pcr', 'Dilute the indexed product 20-fold into the library mix and amplify for 15 cycles', S.PCR,
            ((x, R.TEMPLATE), (enz, R.CATALYST), (f, R.STRUCTURAL),
             (r, R.STRUCTURAL), (b, R.STRUCTURAL)), (y,),
            geometry=PCRGeometry.unavailable(
                x.state, reason='The source names the library primer pair. Actual orders, '
                                'contacts and the full library product remain unresolved.'))
    x = y
    # Multiple sample pooling is not expanded into fabricated other samples.
    other=g.input('other_pcr_contributions','Other actual source PCR products contributing to the library pool; identities, amounts and upstream preparations unassigned',K.MOLECULAR)
    pooled=g.product('pool_product','Actual pool of selected product and other study PCR contributions; membership and proportions unassigned',K.MOLECULAR,state=x.state)
    g.react('pool_boundary','Source actual PCR product pooling before QIAquick; no cloning of one product into several samples',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,));x=pooled
    wash('purify','SourceQIAquickPCRpurification',state=x.state)
    lib=g.product('library','SourcePBAsequencinglibrary;wholeprimerlayoutunassembled',K.LIBRARY,state=x.state);g.react('library_identity','Physicallibraryidentity',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False);g.sequence(lib,SequencingPlan(limitation='SourceMiSeqv2 300cyclesorNextSeq75SE;perrunexactread/indexmasksunassigned. Bioinformaticminimumreadfiltersarecomputational,notDNAremoval.'))
    g.add_source_item(SourceItem('selected',AUTHORITY,'Physicalexosome/RCAtemplatecopyingknown;local reporter/complexTag pairing derived from published orderings; whole circle/extension/read geometry unassembled.'));return _publication_coverage(g)

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('WholepublishedAb1',AB1,'AAGCGTGTGATTCCTAGTAATGAACAATGGNNNNNNNNTGCTATTATGATGTCTCAGGT')
    c('Wholepublishedpadlock',PADLOCK,'GCTATTATGATGTCTCAGGUNNNNNNNNNNNNNNNAGAUCGGAAGAGCGTCGTGTAGGGAAAGAGTGTCTAGTGCTGGATGATCGTCC')
    c('Wholepublishedtemplate',TEMPLATE,'CTGAGACATCATAATAGCGGACGATCATCCAGCACT')
    c('WholeoriginalblockingRNA',BLOCK,'CTAGTGCTGGATGATCGTCCUUUUU')
    c('RCAconsumesproducedprimer','retained_rca_primer' in {i.material for i in g.steps['rca'].inputs if i.role in {R.STRUCTURAL,R.SELF_PRIMER}},True)
    c('RCAstockremainderexplicit',g.terminals['rca_remainder'].disposition,Disposition.STORED)
    c('Captureusesproduced20ul',g.steps['capture'].inputs[0].material,'capture_20ul')
    c('Sourcebindthenwashbeforeextension',g.steps['extend'].inputs[0].material,'wash2_kept')
    bound = g.materials['wash2_kept'].state
    extended = g.materials['extended'].state
    c('Reporter extension is a distinct typed operation', g.steps['extend'].kind, S.EXTENSION)
    c('Bound local RCA view retains template through extension',
      extended.strands['rca'].segs, bound.strands['rca'].segs)
    c('Extension retains the complete bound Ab1 prefix',
      extended.strands['reporter'].segs[:-2], bound.strands['reporter'].segs)
    template_features = [part.feature for part in bound.strands['rca'].segs if part.feature]
    c('ComplexTag keeps the template feature identity',
      [extended.strands['reporter'].segs[-2].feature], template_features)
    contact = conditional_universal_contact(g.materials['ung_treated'].state.strands['reporter'].segs)
    c('Local primer footprint is in the copied amplification region',
      contact.site()[0] >= len(contact.template)-len(contact.template.segments[-1]), True)
    c('UNG and Phusion are components of the same PCR mix',
      tuple(g.producer_of(name).id for name in ('first_mix_ung', 'first_mix_enzyme')),
      ('first_mix_components', 'first_mix_components'))
    c('Indexconsumesretainednotnewcatalyst',[(i.material,i.role)for i in g.steps['index'].inputs if i.role==R.CATALYST],[('index_retained_enzyme',R.CATALYST)])
    c('Libraryconsumesretainednotbufferasnewenzyme',[(i.material,i.role)for i in g.steps['library_pcr'].inputs if i.role==R.CATALYST],[('library_retained_enzyme',R.CATALYST)])
    c('Firstbulkprimerscontributemolecules',{i.material for i in g.steps['ung_treatment'].inputs if i.role==R.STRUCTURAL} >= {'first_mix_forward','first_mix_reverse','first_mix_buffer'},True)
    c('Indexedstockremainderexplicit',g.terminals['index_remainder'].disposition,Disposition.STORED)
    c('Source1ulindexingstockremainder',g.terminals['pcr_remainder'].disposition,Disposition.STORED)
    c('Physicalselectionnotreadfilter',g.steps['purify'].kind,S.CLEANUP)
    c('Actual pool consumes independent source contribution',g.steps['pool_boundary'].kind==S.POOL and 'other_pcr_contributions' in {i.material for i in g.steps['pool_boundary'].inputs},True)
    c('Source RCA consumes nucleotide substrates','rca_nts' in {i.material for i in g.steps['rca'].inputs},True)
    from checks import Source,have
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-019-11486-1_supp_41467_2019_11486_MOESM1_ESM.pdf.txt'
    if have(c,Source(source,'https://doi.org/10.1038/s41467-019-11486-1')):
        text=''.join(source.read_text().split())
        for name,seq in (('Ab1',AB1),('padlock',PADLOCK),('ligation template',TEMPLATE),('Universal primer 1',UNIVERSAL_1)):
            c('Original published Table1 whole '+name,seq in text,True)
        c('Original Table1 Ab1 thiol modification',('/5ThioMC6-D/'+AB1)in text,True)
        c('Original blocker retains five methyl-U residues',(BLOCK[:-5]+'mU'*5)in text,True)
    c('Source-qualified publication gate',g.publication_problems(),[]);c.report()


PAGE_FILE='pba.html'
SOURCE_TARGETS=(('Publishedmain167/RCApreparation; sameSI1Note1/Table1originalp11padlock/template. Circleproductgeometry/primeramounts andRCArepeatoccupancyunassembled.', ('padlock', 'template', 'circle_ligase', 'circle_atp', 'circle_buffer', 'circle', 'exonucleases', 'exo', 'primer_adjustment', 'reanneal_condition', 'reanneal', 'phi29', 'rca_nts', 'rca', 'rca_heat', 'rca_stop', 'rca_aliquot')), ('Publishedmain173–179 selectedpreparedisolatedexosome/preconjugatedAOCpool/CTBcapture/RCAblock/proximityextension/washes. Upstreamisolation/AOCmanufacture preparedinputboundaries; noSTV-onlystarredrecipeinheritance.', ('exosomes', 'probe_pool', 'stain_stock', 'stain', 'stain_aliquot', 'dilute_stock', 'dilute', 'capture_aliquot', 'ctb_wells', 'capture_condition', 'capture', 'wash1_buffer', 'wash1', 'block', 'bind_rca_stock', 'bind_rca', 'wash2_buffer', 'wash2', 't4polymerase', 'extension_nts', 'extend', 'wash3_buffer', 'wash3')), ('Publishedmain183–187 actualone30ulUNG/PhusionPCRmix/1ulindexallocation/2cycles/retainedenzymeclass/20folddilution15cyclePCR/actualpool/QIAquick/acquisition. Freshenzyme additions or exactprimer-to-tableassignments notinvented.', ('first_mix_bulk', 'first_mix_components', 'ung_treatment', 'pcr', 'index_aliquot', 'index_carryover_components', 'index_mix_bulk', 'index_mix_components', 'index', 'library_aliquot', 'library_carryover_components', 'library_mix_bulk', 'library_mix_components', 'library_pcr', 'other_pcr_contributions', 'pool_boundary', 'purify_buffer', 'purify', 'library_identity')))

def _publication_coverage(g):
    g.cover_source_item(SourceCoverage('selected','modelled','library'))
    for source,targets in SOURCE_TARGETS:
        for target in targets:
            key='reviewed_'+target
            g.add_source_item(SourceItem(key,'Selected source scope: '+target,source))
            g.cover_source_item(SourceCoverage(key,'modelled',target))
    return g.require_publishable()

def circular_parts():
    return tuple(inventory('padlock').strands['padlock'].segs)


def rca_copy(parts):
    # Phi29 synthesis uses dUTP in place of dTTP.
    return [
        replace(part, top=part.top.replace('T', 'U'), inferred=True)
        for part in complement_segments(parts)
    ]


def proximity_copy_scene(*, extended):
    """Align the Ab1 reporter and blocker to one source-derived RCA repeat."""
    template_tail, template_tag, binding_site = rca_copy(circular_parts())
    blocker_core = Segment('blocker DNA core', BLOCK[:-5])
    blocker_tail = Segment('blocker 3′ modified tail', BLOCK[-5:],
                           note='Five terminal 2′-O-methyl U residues')
    blocker_length = len(blocker_core.top)
    blocker_site = replace(template_tail, name='RCA blocker contact',
                           top=template_tail.top[:blocker_length])
    between = replace(template_tail, name='RCA interval between blocker and complexTag',
                      top=template_tail.top[blocker_length:])
    *reporter, arm = inventory('ab1').strands['ab1'].segs
    footprint = len(binding_site.top)
    # Table 1 has one additional 5′ base in the reporter common arm. Show it
    # outside this template excerpt while retaining the whole source oligo.
    arm_flank = replace(arm, name='common arm outside RCA excerpt', top=arm.top[:-footprint])
    arm_site = replace(arm, name='paired reporter 3′ arm', top=arm.top[-footprint:])
    reporter.extend((arm_flank, arm_site))
    if extended:
        copied_tag, copied_motif = complement_segments((between, template_tag))
        reporter.extend((replace(copied_tag, name='copied complexTag', top=copied_tag.top.upper()),
                         replace(copied_motif, name='copied amplification region', inferred=True)))

    sc = Scene()
    sc.strand('rca', (blocker_site, between, template_tag, binding_site),
              label='INFERRED local RCA DNA')
    sc.anneal('blocker', (blocker_core, blocker_tail), to='rca',
              pair=(blocker_core.name, blocker_site.name),
              label='Source blocking oligo at an inferred repeat contact')
    sc.note('blocker', 'The five 3′ modified residues extend beyond this repeat excerpt.')
    sc.anneal('reporter', reporter, to='rca', pair=(arm_site.name, binding_site.name),
              label='INFERRED Ab1 copy through complexTag' if extended else 'Source Ab1 reporter',
              mod5='thiol-MC6-D')
    if extended:
        sc.mark('reporter', 'copied complexTag', 'Copied complexTag')
        sc.mark('reporter', 'copied amplification region', 'Inferred interval up to the blocker contact')
    else:
        sc.arrow('reporter', 'Copy toward RCA 5′', length=len(template_tag.top))
    return sc


def conditional_universal_contact(reporter):
    primer = Construct((Segment('Table 1 Universal primer 1', UNIVERSAL_1),),
                       name='Table 1 Universal primer 1')
    return PrimerExtension(
        Construct(reporter, name='Inferred extended Ab1 reporter'), primer, len(UNIVERSAL_1),
        'The unstarred Universal primer 1 matches the copied motif. '
        'Its assignment to either Methods PCR primer remains open.',
    )


def molecular_class(kind):
    if kind=='circle':
        return list(closed_circle('INFERRED — source intended padlock circle',circular_parts(),
            closure_label='Source padlock circularization; exact occupied splint closure and yield unassembled').rows())
    sc=Scene()
    if kind=='rca':
        # Source d(A,U,G,C)TP produces uracil-containing DNA, not an RNA transcript.
        repeat=rca_copy(circular_parts())
        sc.strand('rca',[replace(x,name=x.name+' copy '+str(copy))for copy in (1,2)for x in repeat],
                  label='INFERRED RCA DNA · 2 repeats')
        return sc.rows()
    if kind=='library':
        sc.strand('library',[role('historical source indexed library end',inferred=True),
            role('reporter-derived protein / molecule / complex tag interval; whole order unassembled',inferred=True),
            role('opposite source library end',inferred=True)],label='INFERRED library class')
        return sc.rows()
    parts=list(inventory('ab1').strands['ab1'].segs)
    sc.strand('reporter',parts,mod5='thiol-MC6-D',label='Source Ab1 reporter')
    return sc.rows()


def molecular_walkthroughs(g):
    reagent=Workflow(MolecularState('Separate source padlock and ligation template',tuple(inventory('padlock').rows()+inventory('template').rows())),track_graph=False)
    reagent.react('1R · Circularize the 5′-phosphorylated padlock',molecular_class('circle'),
        note='100 nM padlock and 100 nM template, T4 DNA ligase 0.01 U/µl, 1 mM ATP in phi29 buffer; 37°C 30 min. The padlock’s 15 random bases define complexTag. The template is a separate ligation splint and later RCA-primer order, not part of the sealed padlock backbone. Occupied closure and yield remain unassembled.')
    reagent.react('2R · Exonuclease treatment, then primer adjustment and reannealing',molecular_class('circle'),
        note='ExoI 0.2 U/µl and ExoIII 2 U/µl, 37°C 30 min then 85°C 20 min. Susceptible linear oligos are degraded; fragments are not physically purified away by that arrow. Adjust the same template/RCA-primer order to 100 nM and anneal at 37°C for 20 min. Surviving original primer and additional amount remain unassigned.')
    reagent.react('3R · Phi29 RCA makes a repeated uracil-containing DNA template',molecular_class('rca'),
        note='Phi29 0.1 U/µl with source d(A,U,G,C)TP at 1 mM, 37°C 10 min, then 65°C 10 min. Store at −20°C. Repeats are computed reverse complements using U for copied T positions under the source nucleotide mix; they remain DNA. A two-copy excerpt does not assign actual copy count or full molecular geometry. Allocate 25 µl at 1 nM for the binding step; keep remaining stock distinct.')
    assay=Workflow(MolecularState('Prepared antibody–DNA reporter and isolated exosome input',tuple(molecular_class('reporter'))),track_graph=False)
    assay.react('1E · Stain exosomes and capture a selected aliquot through CTB',molecular_class('reporter'),
        note='Prepared pool: 40 probes against 38 proteins, 20 nM each, in PBA buffer at 4°C overnight. Transfer 1 µl, dilute in 25 µl PBA buffer as printed, and select 20 µl for a CTB-coated capture well, 15 min at room temperature. CTB is immobilized through biotin/streptavidin; isolated exosomes and prepared conjugates are the upstream boundary. The nonselected fraction is removed physically; perfect capture is not asserted.')
    assay.react('2E · INFERRED — Bind RCA templates and the extension-blocking oligo; wash',g.materials['wash2_kept'].state.rows(),
        note='After two washes add 25 µl RCA product at 1 nM plus 500 nM blocking oligo; 37°C 15 min, then wash twice. One repeated RCA template can associate with nearby antibody reporters. The blocker prevents extension into adjacent complexTag monomers; its five terminal mU residues are 2′-O-methyl RNA, not a non-nucleotide spacer. Whole occupied complexes and blocking efficiency remain unassembled.')
    assay.react('3E · INFERRED — T4 DNA polymerase extends reporters across complexTag',g.materials['extended'].state.rows(),
        note='25 µl T4 DNA polymerase buffer, 1.25 U enzyme and 100 µM d(A,T,G,C)TP, room temperature 15 min. This copies a shared physical complex identifier onto reporters already carrying a protein identifier and eight-base molecule identifier. It is not ligation of neighboring antibodies or computational installation of a tag. Figure 1c describes copying an amplification motif beyond complexTag. The inferred local view follows the template up to the blocker contact. The source blocker core pairs to the adjacent source-derived RCA window. Exact occupancy, terminal-tail pairing in the full construct, ultimate stop and full product remain unresolved.')
    assay.react('4E · Process uracil templates in the assembled PCR mixture',
        g.materials['ung_treated'].state.rows(),
        note='The single source mix contains UNG, Phusion, PCR primers, nucleotides and buffer. '
        'UNG creates abasic sites in uracil-containing RCA DNA. The RCA-derived material remains in the well.')
    assay.react('5E · Amplify the reporter products with the Phusion already present', molecular_class('library'),
        note='The same reaction proceeds through heat treatment and PCR. The exact native primer contacts remain open.')
    assay.react('6E · Two index cycles, then 20-fold dilution and 15 library-PCR cycles',molecular_class('library'),
        note='Transfer 1 µl amplification reaction into 10 µl indexing mix; two cycles with fwd-index/rev-index. Dilute indexed products 20-fold into the listed library-fwd/rev mix and run 15 cycles. Source downstream mix names do not establish a fresh polymerase addition; retained catalyst amounts/activity remain unassigned. Whole correspondence between main primer names and SI D-index/universal rows remains unresolved, so an index mask is not invented.')
    assay.react('7E · Pool actual PCR contributions, QIAquick-purify and sequence',molecular_class('library'),
        note='Pool the selected PCR product with other actual source contributions and purify. Source reports MiSeq v2 300-cycle kit or NextSeq 75SE. Kit capacity is not the acquired paired/index cycle mask. ProteinTag, moleculeTag and complexTag support computational grouping; actual antibody/sample assignments and complete read-primer landing remain unassembled.')
    return reagent,assay


def render_page():
    from page import head,caveat,table
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection
    g=protocol_graph()
    content=[head('Proximity barcoding assay'),'<main class="wrap" data-protocol-complete="true"><h1>'+'Proximity barcoding assay'+'</h1><p>'+'Antibody–DNA reporters on captured exosomes copy a shared tag from an RCA product. Sequencing these reporter tags links protein measurements to the same physical complex; it does not directly sequence an exosome genome.'+'</p><p><a href="'+'https://doi.org/10.1038/s41467-019-11486-1'+'">Defining published article</a> · <a href="01_chem.html">Research note and source scope</a></p>',caveat('<strong>Source-qualified preparation.</strong> Actual source-known inputs and process order are retained. Unknown occupied molecules, yields and whole library/read geometry remain explicit; local reagent views do not prove a unique reaction product.'),'<h2>Preparation</h2><ol>'+'<li>Prepare the source padlock/RCA reagent, retaining its primer and uracil-containing DNA components. Allocate the selected RCA contribution and keep its stock remainder separate.</li><li>Begin the assay with isolated exosomes and a prepared antibody–DNA pool. Stain, allocate the source 1 µl contribution, dilute and take the actual 20 µl capture input for CTB-coated wells.</li><li>Bind RCA products and blocking oligo, wash, and extend captured reporters with T4 DNA polymerase. The blocker limits extension into adjacent RCA monomers; complete extension products remain unassembled.</li><li>Add the source UNG/Phusion mixture. Allocate 1 µl of amplification reaction for indexing, then dilute indexed product into the library PCR. Carryover enzyme amount/activity remains unassigned; no extra fresh enzyme is invented.</li><li>Pool the selected PCR product with other actual source PCR contributions and purify with QIAquick before sequencing.</li>'+'</ol>','<h2>Known molecular parts</h2>',table(('Part','Role and source limit'),(('Reporter tags', 'Source eight-base molecule tags are molecular identifiers. Original Table1 underlines the Ab1 proteinTag AACAATGG, immediately before the eight-base moleculeTag; actual antibody/pool assignment remains unselected.'), ('RCA complex tag', 'Fifteen random bases identify a source complex. The RCA template is physically copied onto reporters, not a computationally assigned pixel.'), ('Blocking oligo', 'Whole source sequence with five terminal 2′-O-methyl U residues. These are modified nucleotides, not a non-nucleotide spacer.'), ('UNG', 'Uracil-processing and PCR share one actual source bulk addition. Abasic fragments and other companions are not assumed physically removed by enzyme action alone.')))]
    content.extend(['<h2>Step by step</h2><p>INFERRED — reagent circles, finite RCA excerpts and reporter-product classes explain the source reaction order. The reporter 3′ footprint and complexTag copy shown here are computed from the published reagent orderings. Whole occupied closure/copy/stop geometries and complete library molecules remain unresolved.</p>',*(workflow_panel(w,caption=caption)for w,caption in zip(molecular_walkthroughs(g),('Independent uracil-containing RCA reagent preparation','Selected exosome assay: copy a complex tag onto antibody reporters')))])
    contact = conditional_universal_contact(g.materials['ung_treated'].state.strands['reporter'].segs)
    content.append(panel(contact.rows(), caption='INFERRED — conditional primer contact. ' + contact.statement))
    content.extend(panel(inventory(name).rows(),caption='Whole published '+name+' reagent; source modification and identifier meanings retained')for name in ('ab1','padlock','template'))
    content.append(panel(inventory('block').rows(),caption='Whole source blocking oligo; five terminal U residues are 2prime-O-methyl RNA'))
    content.extend(['<h2>Read setup</h2><p>'+'MiSeq Reagent Kit v2, 300-cycle kit, or NextSeq 75SE as reported. The MiSeq kit capacity does not assign an actual read/index mask; selected sample-index values and whole primer landing remain unassembled.'+'</p>','<h2>Source limits</h2><p>'+'The biological input boundary is isolated exosomes plus prepared antibody–DNA conjugates, not a complete exosome-isolation/conjugate-manufacturing graph. The selected exosome route does not use the starred STV-only adapter variants in SI1 Table1. Original Table1 pages10–11 underlines proteinTag/sampleTag positions; Ab1 proteinTag is now structured separately. Main primer names are not silently mapped to unverified table members. Unknown occupied circles, reporter extensions and read geometry remain explicit.'+'</p>','<details><summary>Full workflow, stock fractions and unresolved chemistry</summary>',WorkflowSection('Selected published preparation'),'</details></main>'])
    return assemble_page(g,content)

if __name__=='__main__':selftest()
