"""PHOTON published selected HeLa stress-granule route."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage,DetailView,AnnotationSlot
from chemdraw import Scene,Segment,Construct,revcomp,complement_segments,feature,MolecularState,Workflow,workflow_panel
from protocol_model import molecule,role
from nextera import ADAPTOR_S5,ADAPTOR_S7,S5,S7,S7_RC
from illumina import P5,P7
from seqprimers import NEXTERA
from rt import SMART_HANDLE
from pcr import PCRGeometry,PCRPrimer,PCRStrandContact,StrandPCRGeometry,PrimerExtension
from adapter_ligation import AdapterLigationGeometry
TITLE='PHOTON selected cell route'
AUTHORITY='PublishedPMC12078482 Methods192–222/Fig1; publishedSI MOESM1/Table1 originalp6. Two originals, capped selected pass, not a full linked-source or absence audit.'
RT_WRITTEN='/5Alex546N//iSpPC/G/iNPOM-dT/C/iNPOM-dT/CG/iNPOM-dT/GGGC/iNPOM-dT/CGGAGATGTGTATAAGAGACAG/iBiodT/'
POLYT_WRITTEN='TT TTT TTT TTT TTT TTT TTT TTV N'
TAIL=POLYT_WRITTEN.replace(' ','')
P7_TAIL='CCCATGATCGTCCGA'
SPLINT='CCGAGCCCACGAGACTCGGACGATCATGGG'
XT_SOURCE = ('Illumina Nextera XT 15031942 v07, Tagment Genomic DNA and Amplify Libraries; '
             'Illumina Adapter Sequences 1000000002694 v22, Nextera arms and index primers.')
XT_ARM_5 = Segment('Nextera Read 1 arm', ADAPTOR_S5, inferred=True)
XT_ARM_7 = Segment('Nextera Read 2 arm', ADAPTOR_S7, inferred=True)
XT_INSERT = Segment('Retained cDNA fragment', 'X'*30, placeholder=True)


def xt_reference():
    i5 = Segment('XT i5 example', 'N'*8, placeholder=True,
                 feature=feature('photon.xt.i5', 'sample_index', 'unknown'))
    i7 = Segment('XT i7 example', 'N'*8, placeholder=True,
                 feature=feature('photon.xt.i7', 'sample_index', 'unknown'))
    forward = (Segment('P5', P5, 'p5', inferred=True), i5, Segment('S5', S5, inferred=True))
    reverse = (Segment('P7', P7, 'p7', inferred=True), i7, Segment('S7', S7, inferred=True))
    opposite_index, = complement_segments((i7,), suffix=' complement')
    library = Construct((*forward[:2], XT_ARM_5, XT_INSERT,
                         Segment('Read 2 arm complement', revcomp(XT_ARM_7.top), inferred=True),
                         opposite_index, Segment('P7 complement', revcomp(P7), 'p7', inferred=True)),
                        name='Inferred PHOTON Nextera XT library with example eight-base indexes')
    return forward, reverse, library

def seq(name):
    return {'rt':ADAPTOR_S7+'T'+TAIL,'random':ADAPTOR_S7+'T'+'N'*6,'splint':SPLINT,'p7handle':P7+P7_TAIL,'tso':SMART_HANDLE+'GAATGGG','pcr_tso':SMART_HANDLE,'pcr_p7':P7}.get(name)

def inventory(name):
    sc=Scene()
    if name in {'rt','random'}:
        parts=[Segment('source_RT_handle',ADAPTOR_S7,note='N-POM thymidines at positions2,4,7,12; originalTable1 preserves literal modifications'),Segment('internal_biotin_dT','T',note='/iBiodT/'),Segment('RNA_priming_tail',TAIL if name=='rt' else 'N'*6,placeholder=True,note='Priming degeneracy, not a declared UMI')]
        sc.strand(name,parts,mod5='Alexa546/photocleavable linker')
    elif name=='tso':sc.strand(name,[Segment('TSO_handle',SMART_HANDLE+'GAAT'),Segment('terminal_RNA_Gs','GGG',note='rGrGrG')])
    else:sc.strand(name,[Segment(name,seq(name))])
    return sc

def chemistry(name):
    if name in {'rt','random'}:return {'five_prime':'/5Alex546N//iSpPC/','internal_npom_dT_positions_1based':(2,4,7,12),'internal_biotin_dT_position_1based':len(ADAPTOR_S7)+1,'photoproduct':'SourceFig1/Methods exposes5primephosphate anduncagesfourTs;yieldnotasserted'}
    if name=='tso':return {'terminal':'rGrGrG'}
    return None

def local_interface():
    sc=Scene();sc.strand('splint',[Segment('RT_complement',SPLINT[:15]),Segment('adapter_complement',SPLINT[15:])])
    sc.anneal('cdna',[Segment('RT_handle',ADAPTOR_S7[:15]),Segment('remaining_cDNA','[remaining primer/cDNA unassembled]',placeholder=True)],to='splint',pair=('RT_handle','RT_complement'),mod5='P')
    sc.anneal('adapter',[Segment('P7',P7),Segment('adapter_tail',P7_TAIL)],to='splint',pair=('adapter_tail','adapter_complement'))
    if sc.strands['cdna'].span('RT_handle')[1]!=sc.strands['adapter'].span('adapter_tail')[0]:raise ValueError('Source splint must place cDNA5prime and adapter3prime at adjacent nick')
    sc.ligation_end('adapter','adapter_tail',kind='splinted',polarity='3-prime',owner='adapter',text='SourceP7handle3prime beside uncagedRT5prime phosphate')
    sc.ligation_end('cdna','RT_handle',kind='splinted',polarity='5-prime',owner='substrate',text='SourcephotocleavedRT5primeP')
    return sc


def rt_binding():
    poly_t=TAIL[:-2]
    if set(poly_t)!={'T'} or TAIL[-2:]!='VN':raise ValueError('Unexpected source oligo(dT) anchor')
    sc=Scene();sc.strand('rna',[role('RNA body',inferred=True),Segment('polyA site','A'*len(poly_t),inferred=True)],label='INFERRED — minimal binding reference')
    sc.anneal('rt',[Segment('dual-caged handle',ADAPTOR_S7,note='Four N-POM-dTs; not an available splint site before uncaging'),
                   Segment('internal biotin dT','T',note='/iBiodT/'),Segment('polyT',poly_t),Segment('anchor','VN',placeholder=True)],
              to='rna',pair=('polyT','polyA site'),unpaired=('dual-caged handle','internal biotin dT','anchor'),
              mod5='Alexa546/iSpPC',label='Source NPOM-RT primer')
    return sc


def cdna_class(*,uncaged=False,ligated=False,switched=False,random=False):
    parts=[]
    if ligated:parts=[Segment('P7 PCR arm',P7,'p7',inferred=True),Segment('ligation tail',P7_TAIL,inferred=True)]
    parts += [Segment('RT handle',ADAPTOR_S7,'s7',inferred=True,note='N-POM sites uncaged' if uncaged or ligated else 'Four N-POM-dTs, not an available splint site'),
              Segment('internal biotin dT','T',inferred=True,note='Original primer /iBiodT/; not copied as biotin by PCR'),
              Segment('random priming N6' if random else 'oligo(dT) anchor','N'*6 if random else TAIL,placeholder=True,inferred=True),
              role('RNA-derived cDNA / switch' if switched else 'continuing cDNA',inferred=True)]
    if switched:parts.append(Segment('copied TSO DNA',revcomp(SMART_HANDLE+'GAAT'),'tso',inferred=True))
    sc=Scene();sc.strand('cdna',parts,mod5='' if ligated else 'P' if uncaged else 'Alexa546/iSpPC',label='INFERRED — '+('random-primed' if random else 'polyA-primed')+' cDNA class')
    return sc


def primer_reference(*,random=False):
    con=Construct(list(cdna_class(ligated=True,switched=True,random=random).strands['cdna'].segs))
    geom=PCRGeometry.exact(con,PCRPrimer('PCR_P7',P7,len(P7)),PCRPrimer('PCR_TSO',SMART_HANDLE,len(SMART_HANDLE)),
        statement='Conditional source-ended WTA reference only; actual complete RNA/switch/occupied photoproducts unassembled.')
    expected=geom.forward.sequence+con.top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(geom.reverse.sequence)
    if con.top()!=expected:raise ValueError('PHOTON reference loses a source primer/template contribution')
    return con,geom


def amplified_scene():
    con,_=primer_reference()
    # The molecular bases are copied; /iBiodT/ itself is not copied to new DNA.
    return Scene.duplex(list(con),unpaired=tuple(x.name+"'" for x in con if x.is_role_token()),label='INFERRED — WTA DNA reference')


def walkthrough(graph):
    caged = graph.materials['rt_product']
    workflow = Workflow(MolecularState('INFERRED — caged cell-derived cDNA',
                                       tuple(caged.state.rows())), track_graph=False)
    for action, key, note in (
        ('INFERRED — expose the handle in illuminated regions', 'uncage_product',
         'Uncaging exposes a 5′ phosphate and restores the local splint-binding region.'),
        ('INFERRED — join the splinted handle and retain biotin-bearing cDNA', 'bound',
         'The known P7 handle creates one amplification boundary. Some unligated cDNA can also be retained.'),
        ('INFERRED — add the opposite boundary by template switching', 'ts_product',
         'The source switch oligo supplies the opposite amplification arm.'),
        ('Amplify and recover cDNA', 'pcr_recover_kept',
         'An independent qPCR sample sets the cycle count for the production stock.'),
        ('INFERRED — fragment the cDNA and transfer partial adapter arms', 'xt_stopped',
         'The representative heterotypic Nextera ends supply the two inner read regions. The native occupied junctions remain open.'),
        ('Prepare the indexed sequencing library', 'xtclean_kept',
         'Indexing PCR completes the P5 and P7 ends before SPRI recovery.'),
        ('Deplete unwanted library species', 'dash_product',
         'DASH cleaves targeted ribosomal and mitochondrial library molecules. The illustrated intact class retains both sequencing ends.'),
        ('Recover the intact selected library', 'post_dash_qc_retained',
         'Proteinase treatment and SPRI cleanup precede the final analytical aliquot and transfer to sequencing.'),
    ):
        material = graph.materials[key]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    return workflow


def unknown():
    sc=Scene();sc.strand('unknown',[Segment('unknown','[unassembled]',placeholder=True)]);return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('cells','SourceHeLacellsafterSGinduction; RNAidentityunassigned',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,stock,product,oligos=(),extra=(),*,state=None):
        nonlocal x
        cat=kind in {S.REVERSE_TRANSCRIPTION,S.TEMPLATE_SWITCHING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.DIGESTION} and key!='dash'
        physical=key in {'fix','permeabilize','dilute','xt'}
        c=g.input(key+'_stock',stock,K.MOLECULAR if physical or key in {'rt','ts','pcr5'} else K.CATALYST if cat else K.CONDITION)
        ins=[(x,R.TEMPLATE),*extra]
        if key in {'rt','ts','pcr5'}:
            enz=g.product(key+'_enzyme','Actual source enzyme component of supplied reaction mix',K.CATALYST)
            nts=g.product(key+'_nts','Actual source nucleotide substrates of same reaction mix',K.MOLECULAR)
            buffer=g.product(key+'_buffer','Actual source buffer component of same reaction mix',K.CONDITION)
            components=[enz,nts,buffer]
            if key=='rt':
                inhibitor=g.product(key+'_inhibitor','Actual0.4Uul RNase inhibitor in source RTmix',K.MOLECULAR);components.append(inhibitor);ins.append((inhibitor,R.STRUCTURAL))
            g.react(key+'_components','Copresent source reaction-mix components; no extra fresh doses',S.GENERIC,((c,R.TEMPLATE),),components,changes_molecule=False)
            ins.extend(((enz,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)))
        else:
            ins.append((c,R.STRUCTURAL if physical else R.CATALYST if cat else R.CONDITION))
            if physical and kind in {S.CROSS_LINKING,S.PERMEABILIZATION}:
                env=g.input(key+'_environment','Source exposure/incubation conditions; physical reagent stock separately inventoried',K.CONDITION);ins.append((env,R.CONDITION))
        for i, name in enumerate(oligos):
            oligo_state = (Construct([Segment(name, seq(name))], name=name)
                           if key == 'pcr5' else inventory(name))
            primer = g.input(key + '_oligo_' + str(i), name, K.OLIGO,
                             state=oligo_state, chemical_state=chemistry(name))
            ins.append((primer, R.STRUCTURAL))
        kw={}
        if key == 'pcr5':
            (tso_primer, _), (p7_primer, _) = ins[-2:]
            landing = StrandPCRGeometry(
                x.state,
                (PCRStrandContact('cdna', tso_primer.id, tso_primer.state, len(SMART_HANDLE)),),
                'PCR_TSO contacts the copied switch end on the retained representative cDNA. '
                'Individual transcript junctions, template occupancy and product distributions remain open.')
            first, = landing.bindings()
            second = PrimerExtension(
                first.product('Representative first PCR copy'), p7_primer.state, len(P7),
                'PCR_P7 contacts the reciprocal P7 interval on the first PCR copy.')
            kw['geometry'] = landing
        if kind==S.LIGATION:kw['geometry']=AdapterLigationGeometry.known('splinted',local_interface(),statement='SourceTable1wholeP7/splint and RT5primehandle align adjacent nick; remainingcDNA and sealedproductunassembled.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,ins,(y,),**kw);x=y
        if key == 'pcr5':
            g.annotate(DetailView(key, 'INFERRED — P7 contact on the first PCR copy',
                                  second.statement, state=second.rows()))
    def clean(key,label,*,state=None):
        nonlocal x
        b=g.input(key+'_buffer',label,K.CONDITION);y=g.product(key+'_kept','Physicalretainedsourcepreparation; purity/recoveryunassigned',K.MOLECULAR,state=x.state if state is None else state);w=g.product(key+'_waste','Actualworkupwash/supernatantfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalremovalnotperfectselectivity');x=y
    def analytical_allocation(key,label):
        nonlocal x
        assay=g.product(key+'_assay',label,K.QC)
        kept=g.product(key+'_retained','Actual unassayed production stock; aliquot volume unassigned',K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(kept,assay))
        g.mark_terminal(Terminal(assay.id,Disposition.QC,'Analytical material does not return to production'))
        x=kept
    op('fix','Source.4percentPFA10minRT',S.CROSS_LINKING,'SourcePFA','Fixedcells');clean('pbs1','Source3PBSwashes')
    op('permeabilize','Source.5percentTriton/.4UulRNaseinh15minRT',S.PERMEABILIZATION,'SourceTriton/RNaseinh','Permeabilizedcells');clean('pbs2','Source3PBSwashes')
    op('rt','Source.5uMeachRT/random/Maxima10Uul30minRTthen37Covernight/dark',S.REVERSE_TRANSCRIPTION,'SourceMaxima/dNTP1mM/RTbuffer/RNaseinh','SourcephotocagedRNA-cDNAmixture; wholeproductsunassembled',('rt','random'),state=cdna_class())
    op('uncage','SourceSG405nm2.5mW100usROIdwell',S.CHEMICAL_CONVERSION,'Source405nmlight','IlluminatedRT5P/uncagedTsandunilluminatedcappedmaterial; noselectionperfectionclaim',state=cdna_class(uncaged=True))
    op('release','SourcePK1to50/55C30mindark',S.DEPROTEINIZATION,'SourcePK/reversecrosslinkbuffer','LysedsourceRNA/cDNApreparation',state=x.state);clean('extract','SourceNucleoSpinGelPCRCleanUpXS')
    spl=g.input('splint','splint',K.OLIGO,state=inventory('splint'));p7=g.input('p7handle','p7handle',K.OLIGO,state=inventory('p7handle'));buf=g.input('adapter_buffer','Source10uMeach/STE50ul95C2min→20C1Cmin',K.CONDITION);stock=g.product('adapter_stock','Source50ulannealedsplint/P7stock; bindingoccupancyunassigned',K.ADAPTER)
    g.react('anneal_adapter','Independentsourceadapterstockannealing',S.HYBRIDIZATION,((spl,R.TEMPLATE),(p7,R.STRUCTURAL),(buf,R.CONDITION)),(stock,))
    selected=g.product('adapter_10ul','Source10ulselectedannealedadapterstock',K.ADAPTER);remain=g.product('adapter_40ul','Source40uluntransferredannealedstock',K.ADAPTER);g.react('adapter_aliquot','Source10of50uladapterallocation',S.SPLIT,((stock,R.TEMPLATE),),(selected,remain));g.mark_terminal(Terminal(remain.id,Disposition.STORED,'Untransferredsourceadapterstock; lateruseunassigned'))
    op('ligation','Source30minRTpreincubationthenT4ligase2.5ul/30minRT50ul',S.LIGATION,'SourceT4DNAligase/ligasebuffer/RNaseinh','SourceP7-ligatedcDNAandunligatedcompanions',extra=((selected,R.STRUCTURAL),),state=cdna_class(uncaged=True,ligated=True))
    op('dilute','Sourceadd50ulwater',S.GENERIC,'Sourcewater','Source100ulligationpreparation',state=x.state)
    bead=g.input('beads','Source10ulC1beadswashedthen100ul2xB&T',K.SELECTION);b=g.input('capture_buffer','Source60minRTdarkrotate',K.CONDITION);y=g.product('bound','PhysicalstreptavidinretainedbiotincDNAandcompanions',K.MOLECULAR,state=x.state);w=g.product('capture_unbound','Actualcaptureunretainedfraction',K.WASTE);g.react('capture','Sourcecapture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(bead,R.SELECTION),(b,R.CONDITION)),(y,w));g.discard(w,'Actualremovedsupernatantnotperfectmolecularpartition');x=y;clean('beadwash','Source3B&W-Tand1STEwashes')
    op('ts','SourceMaxima10Uul/TSO2.5uM/50ul30minRTthen42C90min',S.TEMPLATE_SWITCHING,'SourceMaxima/RTbuffer/dNTP1mM','SourcecontinuedcDNAextension/TSOproductplusRNAcontext; wholejunctionunassembled',('tso',),state=cdna_class(ligated=True,switched=True));clean('tswash','Source3STEwashes')
    op('pcr5','Source55ulQ5/5cycles98C10s65C30s72C3min',S.PCR,'SourceQ5HotStartMasterMix/.45uMprimers','Source5cycleamplificationmixture',('pcr_tso','pcr_p7'),state=amplified_scene())
    qc = g.product('qpcr_2_5ul', 'Supernatant aliquot for qPCR', K.MOLECULAR, state=x.state)
    ret = g.product('production_remainder', 'Retained production PCR mixture with beads',
                    K.MOLECULAR, state=x.state)
    g.react('qpcr_split', 'Separate the qPCR supernatant aliquot from the production tube',
            S.SPLIT, ((x, R.TEMPLATE),), (ret, qc), changes_molecule=False)
    qmix = g.input('qpcr_mix', 'Separate 7.5 µl analytical qPCR master mix', K.MOLECULAR)
    qpolymerase = g.product('qpcr_polymerase', 'Q5 contribution from the analytical master mix',
                            K.CATALYST)
    qbase = g.product('qpcr_nucleotides', 'Nucleotides from the analytical master mix',
                      K.MOLECULAR)
    qbuffer = g.product('qpcr_buffer', 'Buffer from the same analytical master mix', K.CONDITION)
    dye = g.product('qpcr_dye', 'SYBR Green from the analytical master mix', K.CONDITION)
    qforward = g.product('qpcr_forward', 'PCR_TSO from the analytical master mix', K.OLIGO,
                         state=inventory('pcr_tso'))
    qreverse = g.product('qpcr_reverse', 'PCR_P7 from the analytical master mix', K.OLIGO,
                         state=inventory('pcr_p7'))
    g.react('qpcr_components', 'Identify the co-present analytical qPCR reagents', S.GENERIC,
            ((qmix, R.TEMPLATE),), (qpolymerase, qbase, qbuffer, dye, qforward, qreverse), changes_molecule=False)
    measured = g.product('qpcr_amplified', 'Analytical qPCR products', K.MOLECULAR, state=x.state)
    g.react('qpcr_amplify', 'Amplify the supernatant aliquot in the analytical qPCR',
            S.PCR, ((qc, R.TEMPLATE), (qforward, R.STRUCTURAL), (qreverse, R.STRUCTURAL),
                    (qpolymerase, R.CATALYST), (qbase, R.STRUCTURAL),
                    (qbuffer, R.CONDITION), (dye, R.CONDITION)), (measured,),
            geometry=PCRGeometry.unavailable(
                qc.state, reason='The assay samples the post-PCR supernatant. Native primer occupancy remains open.'))
    assay = g.product('qpcr_assessment', 'Measured analytical qPCR fraction', K.QC)
    cycles = g.product('additional_cycles', 'Additional production cycles at one-third of saturated qPCR fluorescence', K.CONDITION)
    g.react('qpcr_cycle_choice', 'Use the qPCR curve to set additional production cycles',
            S.GENERIC, ((measured, R.TEMPLATE),), (assay, cycles), changes_molecule=False)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material from the cycle-selection assay.'))
    x = g.product('pcr_extra_product', 'Production WTA mixture after additional cycles',
                  K.MOLECULAR, state=ret.state)
    g.react('pcr_extra', 'Return the retained production tube to the thermocycler',
            S.THERMAL_TREATMENT, ((ret, R.TEMPLATE), (cycles, R.CONDITION)), (x,))
    magnet = g.input('pcr_recovery_magnet', 'Magnetic separation after the second PCR round', K.SELECTION)
    solution = g.product('pcr_recovery_solution', 'Soluble PCR product for AMPure cleanup',
                         K.MOLECULAR, state=x.state)
    removed_beads = g.product('pcr_recovery_beads', 'Magnetically separated beads', K.WASTE)
    g.react('recover_pcr_supernatant', 'Collect the PCR supernatant from the magnetic beads',
            S.CLEANUP, ((x, R.TEMPLATE), (magnet, R.SELECTION)), (solution, removed_beads),
            changes_molecule=False)
    g.discard(removed_beads, 'Outside the collected supernatant.')
    x = solution
    clean('pcr_recover', 'Recover soluble PCR products with 0.8× AMPure XP')
    analytical_allocation('qubit_qc','Actual source Qubit dsDNA HS aliquot after WTA recovery; volume unassigned')
    xt_guide = 'Illumina Nextera XT 15031942 v07, Tagment Genomic DNA and Amplify Libraries'
    stock = g.input('xt_stock', 'Amplicon Tagment Mix from Nextera XT FC-131-1024', K.MOLECULAR)
    enzyme = g.product('xt_transposase', 'Transposase contribution to the tagment mix', K.CATALYST)
    adapters = g.product('xt_loaded_oligos', 'Loaded oligo contribution to the same mix', K.ADAPTER)
    g.react('xt_components', 'Identify co-present transposase and oligo classes',
            S.GENERIC, ((stock, R.TEMPLATE),), (enzyme, adapters), changes_molecule=False, source=xt_guide)
    buffer = g.input('xt_buffer', 'Tagment DNA Buffer', K.CONDITION)
    tagged_view = Scene()
    tagged_view.strand('left', (XT_ARM_5, XT_INSERT, role('opposite junction unresolved')),
                       label='INFERRED — representative tagged fragment')
    copied_insert, = complement_segments((XT_INSERT,))
    tagged_view.anneal('right', (XT_ARM_7, copied_insert, role('other junction unresolved')),
                       to='left', pair=(copied_insert.name, XT_INSERT.name),
                       unpaired=(XT_ARM_7.name, 'other junction unresolved'))
    tagged = g.product('xt_tagged', 'Tagmented host cDNA preparation', K.MOLECULAR,
                       state=tagged_view, inferred=True, source=XT_SOURCE)
    g.react('xt', 'Tagment the recovered host cDNA',
            S.TAGMENTATION, ((x, R.TEMPLATE), (enzyme, R.CATALYST), (adapters, R.STRUCTURAL),
                             (buffer, R.CONDITION)), (tagged,), source=xt_guide)
    stop = g.input('xt_stop_buffer', 'Neutralize Tagment Buffer', K.CONDITION)
    stopped = g.product('xt_stopped', 'Neutralized tagmentation preparation', K.MOLECULAR,
                        state=tagged.state)
    g.react('xt_neutralize', 'Neutralize the tagmentation mixture', S.QUENCHING,
            ((tagged, R.TEMPLATE), (stop, R.CONDITION)), (stopped,), source=xt_guide)
    forward, reverse, library = xt_reference()
    i5 = g.input('xt_i5', 'Nextera XT i5 primer class; specific member open', K.OLIGO,
                 state=molecule('Nextera XT i5 primer family', forward), inferred=True, source=XT_SOURCE)
    i7 = g.input('xt_i7', 'Nextera XT i7 primer class; specific member open', K.OLIGO,
                 state=molecule('Nextera XT i7 primer family', reverse), inferred=True, source=XT_SOURCE)
    pcr_mix = g.input('xt_pcr_mix', 'Nextera PCR Master Mix polymerase contribution', K.CATALYST)
    indexed = Scene.duplex(library.segments, label='INFERRED — indexed cDNA class')
    x = g.product('xt_indexed', 'Indexed host cDNA library before source SPRI recovery', K.MOLECULAR,
                  state=indexed, inferred=True, source=XT_SOURCE)
    g.react('xt_index_pcr', 'Amplify and index the neutralized cDNA preparation', S.PCR,
            ((stopped, R.TEMPLATE), (i5, R.STRUCTURAL), (i7, R.STRUCTURAL), (pcr_mix, R.CATALYST)),
            (x,), geometry=PCRGeometry.unavailable(
                stopped.state, reason='The guide identifies both index primer roles. The selected '
                'primer members and occupied sites remain open.'), source=xt_guide)
    clean('xtclean','Source.7xSPRISelect')
    q=g.product('tapestation_qc','SourceTapeStationanalyticalallocation;volumeunassigned',K.QC);ret=g.product('pre_dash','SourceproductionlibraryafterQC',K.MOLECULAR,state=x.state);g.react('qc','Physicalanalyticalallocation',S.SPLIT,((x,R.TEMPLATE),),(ret,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Actualanalysisnotreturned'));x=ret
    rnp=g.input('cas9_rnp','SourcepreassembledDASHCas9/pooledcrRNA:tracrRNAstock; guidesunassembled',K.CATALYST)
    dash_mixture = Scene.duplex(library.segments, label='INFERRED — intact library class in the DASH mixture')
    dash_mixture.strand('cleaved products', (role('Cleaved target molecules; cut positions open'),),
                        label='Co-present target fragments')
    op('dash','Source20ullibrary10nM+70ulRNP+10ulbuffer37C60min',S.DIGESTION,'Source10ul10xCas9NucleaseReactionBuffer;RNPinputseparate','SourceDASHcleavedtargetandremaininglibrarymixture',extra=((rnp,R.CATALYST),),state=dash_mixture)
    op('dash_release','SourcePK1ul56C10min',S.DEPROTEINIZATION,'SourceproteinaseK','SourceproteinreleasedDASHmixture',state=dash_mixture)
    clean('dashclean','Source.8xSPRISelect',state=indexed)
    analytical_allocation('post_dash_qc','Actual final post-DASH TapeStation concentration/size assay; volume unassigned')
    lib = g.product('library', 'Representative intact PHOTON sequencing library',
                    K.LIBRARY, state=x.state)
    g.react('identity', 'Transfer the retained physical library to sequencing',
            S.GENERIC, ((x, R.TEMPLATE),), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        library=library, primers=(NEXTERA['R1'], NEXTERA['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='Post-DASH libraries were sequenced on either NextSeq 2000 or NovaSeq X Plus. '
                   'The Methods describe paired reads and a downstream quality filter of Q25. '
                   'Exact acquired cycle and index masks remain open. The random RT 6N tract '
                   'has no assigned UMI role.'))
    g.add_source_item(SourceItem('selected',AUTHORITY,'Published upstream contacts and inferred Nextera XT sequencing interface.'));return _publication_coverage(g)

def selftest():
    from checks import Check
    from seqprimers import locate
    c=Check();g=protocol_graph()
    primer_reference();primer_reference(random=True);rt_binding()
    c('WholeP7handle',seq('p7handle'),'CAAGCAGAAGACGGCATACGAGATCCCATGATCGTCCGA')
    c('WholeSplint',seq('splint'),'CCGAGCCCACGAGACTCGGACGATCATGGG')
    c('WholeTSO',seq('tso'),'AAGCAGTGGTATCAACGCAGAGTGAATGGG')
    c('CagedRTbodyafterliteralmodtranslation',seq('rt'),'GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGT'+POLYT_WRITTEN.replace(' ',''))
    c('Sourcecagepositions',chemistry('rt')['internal_npom_dT_positions_1based'],(2,4,7,12))
    c('Adapteraliquotremainder',g.terminals['adapter_40ul'].disposition,Disposition.STORED)
    c('Onlyproducedadapterentersligation',[(i.material,i.role)for i in g.steps['ligation'].inputs if i.role==R.STRUCTURAL],[('adapter_10ul',R.STRUCTURAL)])
    c('TStypedacceptor',g.steps['ts'].kind,S.TEMPLATE_SWITCHING)
    c('AnalyticalPCRnotreturned',g.terminals['qpcr_assessment'].disposition,Disposition.QC)
    c('ContinuedPCRdoesnotaddstockenzyme',[(i.material,i.role)for i in g.steps['pcr_extra'].inputs if i.role==R.CATALYST],[])
    c('Knownlocaladapterend',g.steps['ligation'].geometry.availability,'known')
    c('Distinct source preXT and postDASH analytical allocations',g.steps['qubit_qc'].inputs[0].material=='pcr_recover_kept' and g.steps['post_dash_qc'].inputs[0].material=='dashclean_kept',True)
    c('RT nucleotide class derives from actual source RT mix',g.producer_of('rt_nts').id,'rt_components')
    plan = g.sequencing['library']
    c('Each paired read enters the retained cDNA fragment',
      tuple(locate(plan.library, primer).reads_from for primer in plan.primers),
      (XT_INSERT.name, XT_INSERT.name))
    c('The post-DASH cleanup preserves the indexed intact class',
      g.materials['library'].state is g.materials['xt_indexed'].state, True)
    c('Source-qualified publication gate',g.publication_problems(),[]);c.report()


PAGE_FILE='photon.html'
SOURCE_TARGETS=(('Publishedmain192–200 selectedpreparedHeLaSG/fix/permeabilize/RT/uncaging/release andSI1Table1 originalp6wholemodifiedprimers; fixedcells are sourceinputs, not invented biologicalsequence.', ('cells', 'fix_stock', 'fix_environment', 'fix', 'pbs1_buffer', 'pbs1', 'permeabilize_stock', 'permeabilize_environment', 'permeabilize', 'pbs2_buffer', 'pbs2', 'rt_stock', 'rt_components', 'rt', 'rt_oligo_0', 'rt_oligo_1', 'uncage_stock', 'uncage', 'release_stock', 'release', 'extract_buffer', 'extract')), ('Publishedmain200–214 adapterstock10of50ul/splintedligation/C1capture/continuedTS/5cycleQ5/actualqPCRaliquot/retainedPCR; exactlocalinterface fromsameSI1Table1.', ('splint', 'p7handle', 'adapter_buffer', 'anneal_adapter', 'adapter_aliquot', 'ligation_stock', 'ligation', 'dilute_stock', 'dilute', 'beads', 'capture_buffer', 'capture', 'beadwash_buffer', 'beadwash', 'ts_stock', 'ts_components', 'ts', 'ts_oligo_0', 'tswash_buffer', 'tswash', 'pcr5_stock', 'pcr5_components', 'pcr5', 'pcr5_oligo_0', 'pcr5_oligo_1', 'qpcr_split', 'qpcr_mix', 'qpcr_components', 'qpcr_dye', 'qpcr_amplify', 'qpcr_cycle_choice', 'additional_cycles', 'pcr_extra', 'pcr_recovery_magnet', 'recover_pcr_supernatant', 'pcr_recover_buffer', 'pcr_recover', 'qubit_qc')), ('Publishedmain212–222 NexteraXTmanufacturerinterface/cleanup/TapeStation/selectedDASHRNP/PK/cleanup/acquisition. Historical kitwholeoligos andexactrun masks unassembled, not inheritedfromkitname.', ('xt_stock', 'xt_components', 'xt_buffer', 'xt', 'xt_stop_buffer', 'xt_neutralize', 'xt_i5', 'xt_i7', 'xt_pcr_mix', 'xt_index_pcr', 'xtclean_buffer', 'xtclean', 'qc', 'cas9_rnp', 'dash_stock', 'dash', 'dash_release_stock', 'dash_release', 'dashclean_buffer', 'dashclean', 'post_dash_qc', 'identity')))

def _publication_coverage(g):
    g.cover_source_item(SourceCoverage('selected','modelled','library'))
    for source,targets in SOURCE_TARGETS:
        for target in targets:
            key='reviewed_'+target
            g.add_source_item(SourceItem(key,'Selected source scope: '+target,source))
            g.cover_source_item(SourceCoverage(key,'modelled',target))
    return g.require_publishable()

def render_page():
    from html import escape
    from page import head, table
    from chemdraw import panel
    from protocol_views import assemble_page, WorkflowSection, SequencingReadout

    g = protocol_graph()
    content = [
        head('PHOTON'),
        '<main class="wrap" data-protocol-complete="true"><h1>PHOTON</h1>',
        '<p>PHOTON sequences cDNA from illuminated cellular regions. '
        'The illuminated region supplies the spatial assignment.</p>',
        '<p><a href="https://doi.org/10.1038/s41467-025-59801-3">Defining published article</a></p>',
        '<h2>Retained molecular route</h2>',
        '<p>Illumination exposes the handle on the selected cDNA. Splinted ligation '
        'and template switching provide opposite amplification arms. Whole-transcriptome '
        'amplification supplies cDNA for Nextera XT indexing. The selected route depletes '
        'abundant unwanted library sequences before readout.</p>',
        workflow_panel(walkthrough(g)),
        '<details><summary>Supported splint and WTA primer contacts</summary>',
        panel(local_interface().rows(), caption='Source-known local splinted-handle interface'),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Native source oligo orders</summary>',
        table(('Oligo', 'Written 5′ to 3′'), [
            (name, '<code>'+escape(order)+'</code>') for name, order in (
                ('NPOM-RT', RT_WRITTEN+POLYT_WRITTEN),
                ('NPOM-RT-Random', RT_WRITTEN+'NN NNN N'),
                ('Splint', SPLINT), ('P7 handle', seq('p7handle')),
                ('TSO', SMART_HANDLE+'GAATrGrGrG'), ('PCR_TSO', seq('pcr_tso')), ('PCR_P7', seq('pcr_p7')),
            )
        ]),
        '</details>',
        '<details><summary>Full selected preparation, analyses and material outcomes</summary>',
        WorkflowSection('Selected published preparation'), '</details>',
        SequencingReadout(
            'library', caption='INFERRED — intact indexed library after DASH and cleanup',
            note='Paired reads enter the cDNA from opposite sides on NextSeq 2000 or NovaSeq X Plus. '
                 'The Nextera XT reference uses eight-base example indexes. The study-selected kit, pair and cycle masks remain open. '
                 'The analysis trims adapters and low-quality bases, then excludes reads shorter than 35 bases. '
                 'The random RT hexamer is a priming tract.',
        ),
        '</main>',
    ]
    return assemble_page(g, content)


if __name__ == '__main__':
    selftest()
