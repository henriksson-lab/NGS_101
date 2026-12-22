"""Published2026 BALI, selected single-digit RNA demonstration; source-qualified partial molecular graph."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from chemdraw import Scene,Segment,feature,Construct,revcomp,complement_segments,MolecularState,Workflow,workflow_panel
from protocol_model import role
from illumina import P7,TRUSEQ_READ1,TRUSEQ_READ2,NEBNEXT_UNIVERSAL_PRIMER
import seqprimers as sp
from pcr import PCRGeometry,PCRPrimer,PCRStrandContact,StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
TITLE='BALI published2026 single-digit spatial RNA route'
AUTHORITY='PublishedPNAS2026PMC13214022 main129–141 andSIAppendix321–389/TableS2originalp32. SIjoint450–555 read onlyforpositivealternativeboundary; no2024preprintauthority. Twooriginals, sourceinvestigationclosed.'
READOUT='The RNA branch was sequenced on NovaSeq. Standard TruSeq Read 1, Read 2 and Index 1 primers land on the library assembled from the printed universal and A0XX primers (inferred standard-primer contacts); the source does not print the index-read length. Physical ROI tags differ from sequencing sample indexes and UMIs; barcode alignment and filtering are computational.'
RT_SEQUENCE='TAA'+'AATAACCCTAG'+'N'*8+'ACTG'+'T'*30+'VN'
INDEX_ARM=TRUSEQ_READ2[13:]
# Inferred standard-primer contacts (NovaSeq standard TruSeq primers); not named by the source.
SEQ_PRIMERS=(sp.TRUSEQ['R1'],sp.TRUSEQ['I1'],sp.TRUSEQ['R2'])

def inventory(name):
    sc=Scene()
    if name=='BL621':
        sc.strand(name,[Segment('upstreamphotocleavablecap','TAA',note='Source /iSpPC/ immediatelyafterthese3bases; capnotretainedafterphotocleavage'),Segment('root','AATAACCCTAG'),Segment('RTvariablewindow','N'*8,placeholder=True,feature=feature('bali_rt_n8','inline_barcode','unknown'),note='Source8N; functionalidentityunassignedinselectedscope,notassumedtheterminalindexUMI'),Segment('RTspacer','ACTG'),Segment('polyT','T'*30),Segment('anchor','VN',placeholder=True)]);return sc
    if name=='BL617':sc.strand(name,[Segment('sourceTSOhandle','T'+TRUSEQ_READ1),Segment('sourceRNAguanosines','GGG',note='rGrGrG')]);return sc
    if name in {'BL599','BL601'}:
        sc.strand(name,[Segment('overhang','GGTTATT'),Segment('leftflank','CG'),Segment('spatialcode','ATCTAGGT' if name=='BL599' else 'GGACTCGT',feature=feature('bali_roi','spatial_barcode','fixed')),Segment('rightflank','GC')]);return sc
    if name in {'BL623','BL624'}:
        sc.strand(name,[Segment('PCRarm',INDEX_ARM),Segment('terminalUMI','N'*6,placeholder=True,feature=feature('bali_terminal_umi','umi','random')),Segment('leftflank','GC'),Segment('spatialcode','ACCTAGAT' if name=='BL623' else 'ACGAGTCC',feature=feature('bali_roi','spatial_barcode','fixed')),Segment('rightflank','CG')],mod5='deSBioTEG');return sc
    if name=='universal':sc.strand(name,[Segment('sourceuniversal',NEBNEXT_UNIVERSAL_PRIMER)]);return sc
    if name in {'A012','A0XX'}:
        sc.strand(name,[Segment('P7',P7),Segment('sampleindex','TACAAG' if name=='A012' else 'N'*6,placeholder=name=='A0XX',feature=feature('bali_sample_index','sample_index','fixed' if name=='A012' else 'unknown')),Segment('sourcetruncatedR2body',TRUSEQ_READ2[:-1])]);return sc
    return None

def chemistry(name):
    if name=='BL621':return {'polymer':'DNA','sequence':RT_SEQUENCE,'photocleavable_linker_after':3,'written':'TAA/iSpPC/AATAACCCTAGNNNNNNNNACTG'+'T'*30+'VN','after_uncaging':'Source exposed5primephosphate; conditional retained-prefix reference declared, actual complete occupied cDNA unassembled'}
    if name=='BL617':return {'polymer':'DNA/RNA','rna_positions':tuple(range(len('T'+TRUSEQ_READ1),len('T'+TRUSEQ_READ1)+3))}
    if name in {'BL623','BL624'}:return {'five_prime':'/5deSBioTEG/','source':'PublishedSITableS2p32; desthiobiotinTEGnotordinarybiotin'}
    return None

def paired_index(top_name,bottom_name):
    top=inventory(top_name).strands[top_name];bottom=inventory(bottom_name).strands[bottom_name]
    sc=Scene()
    sc.strand('top',[Segment('topoverhang',top.segs[0].top),Segment('topleftflank',top.segs[1].top),Segment('topcode',top.segs[2].top,feature=top.segs[2].feature),Segment('toprightflank',top.segs[3].top)])
    sc.anneal('bottom',[Segment('bottomPCRarm',bottom.segs[0].top),Segment('bottomUMI',bottom.segs[1].top,placeholder=True,feature=bottom.segs[1].feature),Segment('bottomleftflank',bottom.segs[2].top),Segment('bottomcode',bottom.segs[3].top,feature=bottom.segs[3].feature),Segment('bottomrightflank',bottom.segs[4].top)],to='top',pair=('bottomcode','topcode'),mod5=bottom.mod5)
    sc.ligation_end('top','topoverhang',kind='cohesive',polarity='5-prime',owner='adapter')
    return sc

# Literal curator-reviewed selected published preparation, not graph enumeration.
REVIEWED_INPUTS = '''input equilibrate_stock oct_buffer fix_stock quench_stock pbs_buffer permeabilize_stock perm_wash_buffer acid_stock acid_wash_buffer heat_stock rt_switch_oligo_0 rt_dntp_stock rt_primer_condition rt_switch_oligo_1 rt_switch_enzyme rt_switch_buffer rt_switch_companions rt_wash_buffer stain_stock stain_wash_buffer svz_index_top svz_index_bottom svz_anneal_condition svz_uncage_stock svz_uncage_wash_buffer svz_ligate_stock svz_lig_wash_buffer cortex_index_top cortex_index_bottom cortex_anneal_condition cortex_uncage_stock cortex_uncage_wash_buffer cortex_ligate_stock cortex_lig_wash_buffer lysis_stock minelute_buffer qpcr_forward qpcr_reverse qpcr_mix analytical_eva_green production_eva_green pcr_stock pcr_oligo_0 pcr_oligo_1 ampure_buffer other_libraries'''.split()
REVIEWED_OPERATIONS = '''equilibrate oct fix quench pbs permeabilize perm_wash acid acid_wash heat rt_prepare_primer rt_copy rt_switch rt_wash stain stain_wash svz_index_anneal svz_index_aliquot svz_uncage svz_uncage_wash svz_ligate svz_lig_wash cortex_index_anneal cortex_index_aliquot cortex_uncage cortex_uncage_wash cortex_ligate cortex_lig_wash lysis minelute qpcr_input qpcr_components qpcr qpcr_cycle_choice pcr_cycle_choice unused_lysate pcr_components pcr ampure tapestation pool interface library'''.split()

def universal_pcr_geometry(template, primer):
    return StrandPCRGeometry(
        template, tuple(PCRStrandContact(region, primer.id, primer.state, len(TRUSEQ_READ1))
                        for region in ('SVZ', 'Cortex')),
        'The universal primer pairs with the inferred copied BL617 interval on each selected '
        'ligated cDNA. The indexed A0XX primer then pairs with the copy of the BL623/BL624 PCR '
        'arm made by that extension; the graph checks the universal contact directly.',
    )


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('input','SourcefreshfrozenE16.5embryonicbraincoronalcryosection; selectedRNAbranch',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,stock,product,oligos=(),retained_inputs=(),adapter_geometry=None,catalyst=None,magic_reason=None,state=None):
        nonlocal x
        enzyme=kind in {S.REVERSE_TRANSCRIPTION,S.DEPROTEINIZATION,S.PCR,S.LIGATION,S.DIGESTION}
        if catalyst is not None:enzyme=catalyst
        component_supply=key == 'pcr'
        c=g.input(key+'_stock',stock,K.MOLECULAR if component_supply else K.CATALYST if enzyme else K.CONDITION);ins=[(x,R.TEMPLATE)]
        if component_supply:
            enz=g.product(key+'_enzyme','Q5 polymerase component of actual25ul2xQ5 master mix',K.CATALYST)
            nts=g.product(key+'_nts','Actual source dNTP substrates from the same reaction supplies',K.MOLECULAR)
            buf=g.product(key+'_buffer','Actual source reaction buffer component',K.CONDITION)
            dye=g.input('production_eva_green','Separate EvaGreen dye for production PCR',K.CONDITION)
            g.react(key+'_components','Identify co-present Q5 master mix components',S.GENERIC,((c,R.TEMPLATE),),(enz,nts,buf),changes_molecule=False)
            ins.extend(((enz,R.CATALYST),(nts,R.STRUCTURAL),(buf,R.CONDITION),(dye,R.CONDITION)))
        else:ins.append((c,R.CATALYST if enzyme else R.CONDITION))
        ins.extend(retained_inputs)
        for i,name in enumerate(oligos):
            ordering=inventory(name)
            primer_state=Construct(ordering.strands[name].segs) if name=='universal' else ordering
            primer=g.input(key+'_oligo_'+str(i),name,K.OLIGO,state=primer_state,chemical_state=chemistry(name))
            ins.append((primer,R.STRUCTURAL))
            if name=='universal':
                universal=primer
        kw={}
        if kind==S.PCR:kw['geometry']=universal_pcr_geometry(x.state, universal)
        if kind==S.LIGATION:kw['geometry']=adapter_geometry
        if kind==S.MAGIC:kw['reason']=magic_reason or 'Source-specificcombinedoperation;actualmoleculartransitionunassembled.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        out=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,ins,(out,),**kw);x=out
    def wash(key,label):
        nonlocal x
        c=g.input(key+'_buffer',label,K.CONDITION);y=g.product(key+'_kept','Sourcephysicallyrecoveredpreparation; recovery/carryoverunquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actualsourcewashfractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physicalworkup,notperfectselectivity.');x=y
    def allocation(key,label,disp):
        nonlocal x
        y=g.product(key+'_production','Sourceproductionstockafteractualallocation',K.MOLECULAR,state=x.state);z=g.product(key+'_allocated',label,K.QC if disp==Disposition.QC else K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,z));
        if disp is not None:g.mark_terminal(Terminal(z.id,disp,'Sourceanalyticalmaterialnotreturnedtoproduction.' if disp==Disposition.QC else 'Untransferredsourcepreparationretainedoutsidechosenreaction.'))
        x=y
    op('equilibrate','RT5min→37C5min;papboundarydry5min',S.THERMAL_TREATMENT,'Sourceambient/heat','Sourceequilibratedsection')
    wash('oct','Source500ulPBSremovesOCT')
    op('fix','500ul.5percentPFAexactly5minRT',S.CROSS_LINKING,'SourcePFA','Sourcefixedsection')
    op('quench','1.25Mglycinequickwash+5minRT',S.QUENCHING,'Sourceglycine','Sourcequenchedsection');wash('pbs','TwoPBS5minwashes')
    op('permeabilize','.5percentTritonX100/PBS15minRT',S.PERMEABILIZATION,'SourceTriton','Sourcepermeabilizedsection');wash('perm_wash','ThreePBS5minwashes')
    op('acid','.1NHCl5min',S.CHEMICAL_CONVERSION,'SourceHCl','Sourceacidtreatedsection');wash('acid_wash','PBS2quick+one5minwash')
    op('heat','PrewarmedPBS65C5min→icecoldPBS10min',S.THERMAL_TREATMENT,'Sourceheating/cooling','SourcesectionreadyforlightprotectedRT')
    primer = g.input('rt_switch_oligo_0', '1.5 µL of 100 µM caged RT primer BL621', K.OLIGO,
                     state=inventory('BL621'), chemical_state=chemistry('BL621'))
    dntps = g.input('rt_dntp_stock', '2.5 µL of 10 mM each dNTP', K.MOLECULAR)
    primer_prep = g.input('rt_primer_condition', '14 µL water-based primer mix; 65 °C for 5 min, then ice for more than 2 min', K.CONDITION)
    prepared_primer = g.product('rt_prepared_primer', 'BL621 in the heated and cooled primer mixture',
                                K.OLIGO, state=primer.state, chemical_state=primer.chemical_state)
    nts = g.product('rt_switch_nts', 'dNTPs carried in the same primer preparation', K.MOLECULAR)
    g.react('rt_prepare_primer', 'Heat and cool the BL621 and dNTP preparation', S.THERMAL_TREATMENT,
            ((primer, R.TEMPLATE), (dntps, R.STRUCTURAL), (primer_prep, R.CONDITION)),
            (prepared_primer, nts), changes_molecule=False)
    tso = g.input('rt_switch_oligo_1', '3 µL of 100 µM template-switching oligo BL617', K.OLIGO,
                  state=inventory('BL617'), chemical_state=chemistry('BL617'))
    enzyme = g.input('rt_switch_enzyme', '2.5 µL SuperScript IV', K.CATALYST)
    buffer = g.input('rt_switch_buffer', '10 µL of 5× SSIV buffer in the combined 50 µL reaction, light protected at 42 °C overnight',
                     K.CONDITION)
    companions = g.input('rt_switch_companions', '1 µL RNAsin, 5 µL 5 M betaine, 0.5 µL ETSSB and 2.5 µL 100 mM DTT', K.MOLECULAR)
    cdna = g.product('rt_first_copy', 'Copied cDNA and RNA in the tissue section',
                     K.MOLECULAR, state=population_scene(switched=False), inferred=True)
    carried_tso = g.product('carried_bl617', 'BL617 already present in the combined RT reaction',
                            K.OLIGO, state=tso.state, chemical_state=tso.chemical_state)
    g.react('rt_copy', 'Reverse-transcribe from BL621 with BL617 present', S.REVERSE_TRANSCRIPTION,
            ((x, R.TEMPLATE), (prepared_primer, R.STRUCTURAL), (tso, R.STRUCTURAL),
             (enzyme, R.CATALYST), (nts, R.STRUCTURAL), (buffer, R.CONDITION),
             (companions, R.STRUCTURAL)), (cdna, carried_tso))
    switched = g.product('rt_switch_product', 'Template-switched cDNA and other reaction material', K.MOLECULAR, state=population_scene())
    g.react('rt_switch', 'Copy BL617 by template switching in the same incubation', S.TEMPLATE_SWITCHING,
            ((cdna, R.TEMPLATE), (carried_tso, R.STRUCTURAL), (enzyme, R.CATALYST),
             (nts, R.STRUCTURAL), (buffer, R.CONDITION), (companions, R.STRUCTURAL)), (switched,))
    x = switched
    wash('rt_wash','PBSonce/2xSSCtwice5min');op('stain','Draq5 1:1000in2xSSC10min',S.GENERIC,'SourceDraq5','Sourceimagedsection; histologyguidesROIselection',state=x.state);wash('stain_wash','Two2xSSC5minwashes')
    for region,pair in [('svz',('BL599','BL623')),('cortex',('BL601','BL624'))]:
        top=g.input(region+'_index_top',pair[0],K.OLIGO,state=inventory(pair[0]),chemical_state=chemistry(pair[0]));bottom=g.input(region+'_index_bottom',pair[1],K.OLIGO,state=inventory(pair[1]),chemical_state=chemistry(pair[1]))
        cond=g.input(region+'_anneal_condition','Sourceindexpair45uM2xSSC95C5min→65C5min→4C;.1Csecramps',K.CONDITION)
        ds=g.product(region+'_index_stock','Sourcepreannealedindexstock;wholewrittenstrands/12bppairedstem/7nt5primeoverhangknown',K.ADAPTER,state=paired_index(*pair))
        g.react(region+'_index_anneal','Sourceindexstockannealingbeforeligation',S.HYBRIDIZATION,((top,R.TEMPLATE),(bottom,R.STRUCTURAL),(cond,R.CONDITION)),(ds,))
        used=g.product(region+'_index_used','Sourceindexstockaliquotforfinal3uM50ulligation;exactpreparedstockvolumeunassigned',K.ADAPTER,state=ds.state)
        rest=g.product(region+'_index_rest','Untransferredsourcepairedindexstock;exactvolume/fateunassigned',K.ADAPTER,state=ds.state)
        g.react(region+'_index_aliquot','Sourcepairedindexstockallocatedtochosenligation',S.SPLIT,((ds,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Indexstocknotconsumedinfullwithoutsourceallocation.'))
        roi = 'SVZ' if region == 'svz' else 'Cortex'
        op(region+'_uncage','SP5confocal30mW405nmmaxpower5minselectedROI;200ul2xSSC/coverslip',S.CHEMICAL_CONVERSION,'Sourceillumination','SourceROI5primephosphateexposed; nonilluminatedmaterialnotphysicallyremoved',
           state=modify_roi(x.state, roi))
        wash(region+'_uncage_wash','2xSSCquick+5minwash then1xligasebuffer5min')
        geometry = AdapterLigationGeometry.known(
            'cohesive', used.state, x.state,
            contact_pairs=((used.state.overhangs[0], x.state.overhangs[0]),),
            statement='Supplementary Table S2 pairs the printed index 5′ overhang with the '
                      'representative uncaged root. Main text allows 6- or 7-nt interfaces. '
                      'Complete RNA/cDNA occupancy and other product classes remain unresolved.')
        op(region+'_ligate','50ul3uMannealedindex/T4ligase100Uul25C30min',S.LIGATION,'SourceT4ligase/50mMTrisHCl7.4/10mMMgCl2/10mMDTT/1mMATP; pairannealed45uM2xSSC95C5min→65C5min→4C ramps.1Csec','SourceROIindex/UMI/handle-bearingcDNAplusunreactedclasses',retained_inputs=((used,R.STRUCTURAL),),adapter_geometry=geometry,
           state=modify_roi(x.state, roi, index=used.state))
        wash(region+'_lig_wash','2xSSC+Draq510min→2xSSC+10percentEC5min→2xSSC5min')
    lysate = deepcopy(x.state)
    lysate.strand('other_native_lysate', (role('Unbarcoded, partly processed, and other recovered species'),),
                  label='Possible co-recovered templates and lysate material')
    op('lysis','200ullysisbuffer60C~16h',S.MAGIC,'Sourceprinted.8Uml/RIPAbuffer; activecomponentidentity/typeunassignedinRNAparagraph','Sourcelysatecontainingbarcodedandunbarcodedmaterial;exactdissolutionchemistryunassembled',catalyst=False,magic_reason='PublishedRNAlysisparagraphgives.8Uml/RIPAwithoutenzymeidentity;sourceknownlysisboundaryopaque,noproteaseborrowedfromjointbranch.',state=lysate)
    column = g.input('minelute_buffer', 'QIAGEN MinElute Reaction Cleanup silica column and its binding/wash supplies',
                     K.SELECTION)
    eluate = g.product('minelute_kept', 'Recovered BALI cDNA preparation in 25 µL Buffer EB',
                       K.MOLECULAR, state=x.state)
    discarded = g.product('minelute_waste', 'MinElute flow-through and wash fractions', K.WASTE)
    g.react('minelute', 'Bind DNA to silica, wash, and elute with the study’s 25 µL Buffer EB',
            S.CLEANUP, ((x, R.TEMPLATE), (column, R.SELECTION)), (eluate, discarded))
    g.discard(discarded, 'Removed column fractions; exact composition and cDNA recovery are unresolved.')
    x = eluate
    allocation('qpcr_input','Source2ulqPCRaliquot;Q5/EvaGreen/universal+A012;40cycles98C15s68C20s72C20safter98C3min;thresholdone-thirdplateau',None)
    # qPCR has its own source primer inventory; analytical rather than production output.
    qf=g.input('qpcr_forward','Actual.25ul50uM universal primer',K.OLIGO,state=Construct(inventory('universal').strands['universal'].segs));qr=g.input('qpcr_reverse','Actual.5ul50uM A012 primer',K.OLIGO,state=inventory('A012'));qc=g.input('qpcr_mix','Q5 master mix for the analytical qPCR aliquot',K.MOLECULAR)
    qe=g.product('qpcr_enzyme','Q5 polymerase component of the analytical master mix',K.CATALYST)
    qn=g.product('qpcr_nts','dNTP component of the same analytical master mix',K.MOLECULAR)
    qb=g.product('qpcr_buffer','Buffer component of the same analytical master mix',K.CONDITION)
    qd=g.input('analytical_eva_green','Separate EvaGreen dye for analytical qPCR monitoring',K.CONDITION)
    g.react('qpcr_components','Identify co-present Q5 master mix components',S.GENERIC,
            ((qc,R.TEMPLATE),),(qe,qn,qb),changes_molecule=False)
    qout = g.product('qpcr_product', 'Amplified analytical qPCR aliquot', K.MOLECULAR)
    g.react('qpcr', 'Amplify the separate A012 analytical aliquot', S.PCR,
            ((g.materials['qpcr_input_allocated'], R.TEMPLATE), (qf, R.STRUCTURAL),
             (qr, R.STRUCTURAL), (qe, R.CATALYST), (qn, R.STRUCTURAL),
             (qb, R.CONDITION), (qd, R.CONDITION)), (qout,),
            geometry=universal_pcr_geometry(g.materials['qpcr_input_allocated'].state, qf))
    assay = g.product('qpcr_readout', 'Analytical qPCR measurement', K.QC)
    cycles = g.product('pcr_cycle_choice', 'Production cycle count selected from the qPCR curve', K.CONDITION)
    g.react('qpcr_cycle_choice', 'Use the measured signal to set production cycles',
            S.GENERIC, ((qout, R.TEMPLATE),), (assay, cycles), changes_molecule=False)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical measurement from the A012 aliquot.'))
    allocation('unused_lysate','Source13ulremainingafter2ulQCand10ulproduction; actualstoredfateunassigned',Disposition.UNRESOLVED)
    op('pcr','Source10ulproductionintoQ5/EvaGreenPCR;cyclesfromqPCRthreshold',S.PCR,'Q5 master mix for the production PCR','SourceamplifiedspatialRNApreparation; representative products with separate spatial codes',('universal','A0XX'),retained_inputs=((cycles,R.CONDITION),),state=population_scene(amplified=True))
    wash('ampure','.8xAMPure/elute20ulEB');allocation('tapestation','SourceTapestationD5000andKAPAlibraryquantificationanalyticalallocations',Disposition.QC)
    others = g.input('other_libraries', 'Independent libraries with unresolved pool membership and volumes',
                     K.LIBRARY, primary=True)
    pool = g.product('pooled', 'Physical sequencing pool including the modeled spatial RNA contribution',
                     K.MOLECULAR, state=x.state)
    g.react('pool', 'Pool after library QC', S.POOL, ((x, R.TEMPLATE), (others, R.TEMPLATE)), (pool,))
    lib = g.product('library', 'BALI sequencing stock with representative spatial RNA products',
                    K.LIBRARY, state=pool.state)
    g.react('interface', 'Carry the combined stock into sequencing', S.GENERIC,
            ((pool, R.TEMPLATE),), (lib,), changes_molecule=False)
    readout_library, _ = pcr_reference('BL599', 'BL623')
    g.sequence(lib, SequencingPlan(
        library=readout_library, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 100, 'Read 2': 200},
        read_uses={'Read 1': 'include',
                   'Read 2': 'extract'},
        unassigned_roles=('Index 1 (i7)',), limitation=READOUT))
    g.add_source_item(SourceItem('scope', AUTHORITY,
                                 'Selected source-qualified preparation; no complete chemistry or absence audit.'))
    g.cover_source_item(SourceCoverage('scope','modelled','library'))
    g.declare_reviewed_scope(REVIEWED_INPUTS, AUTHORITY+' Selected actual molecular supplies and prepared-stock boundaries; unknown whole oligos remain unassembled.')
    g.declare_reviewed_scope(REVIEWED_OPERATIONS, AUTHORITY+' Actual selected physical preparation, allocations, QC and sequencing contribution; no assertion of complete occupied products or yield.')
    return g


def root_prefix(*,caged=False):
    """Inferred root-bearing cDNA prefix; source RNA/switch junction unassembled."""
    segs=list(inventory('BL621').strands['BL621'].segs)
    root=segs[1].top
    parts=([segs[0]] if caged else [])+[Segment('ligation root',root[:7]),Segment('root spacer',root[7:]),*segs[2:]]
    return [replace(seg,inferred=True) for seg in parts]


def ligated_prefix(top_name,bottom_name):
    # Only the source index bottom strand joins the recipient cDNA reference.
    # Its paired top strand is the complementary ligation scaffold, not another
    # covalently concatenated index or a second barcode digit.
    paired_index(top_name,bottom_name)  # Reject a mismatched source duplex before assembling a product class.
    top=inventory(top_name).strands[top_name];bottom=inventory(bottom_name).strands[bottom_name]
    if revcomp(top.segs[0].top)!=root_prefix()[0].top:
        raise ValueError('BALI source index overhang does not match the retained root')
    return [replace(seg,inferred=True) for seg in bottom.segs]+root_prefix()


def root_index_complex(top_name='BL599',bottom_name='BL623'):
    sc=paired_index(top_name,bottom_name)
    sc.anneal('recipient',[root_prefix()[0],role('remaining root / cDNA; omitted',inferred=True)],
              to='top',pair=('ligation root','topoverhang'),mod5='5Phos',
              label='INFERRED — uncaged cDNA prefix')
    sc.ligation_end('recipient','ligation root',kind='cohesive',polarity='5-prime',owner='substrate')
    sc.ligation_end('bottom','bottomrightflank',kind='cohesive',polarity='3-prime',owner='adapter')
    sc.note('recipient','Local root window: root 5′P lies next to index-bottom 3′OH; rest of cDNA omitted')
    return sc


def pcr_reference(top_name='BL599',bottom_name='BL623'):
    """Conditional expected product, not the graph's actual occupied RT product."""
    prefix=ligated_prefix(top_name,bottom_name)
    switch=role('cDNA / switch junction',inferred=True)
    tso=inventory('BL617').strands['BL617'].segs[0].top
    template=Construct([*prefix,switch,Segment('copied TSO DNA',revcomp(tso),inferred=True)])
    a0=[replace(seg,inferred=True) for seg in inventory('A0XX').strands['A0XX'].segs]
    sequence=''.join(seg.top for seg in a0)
    # The source primer omits the final T, which remains part of the template.
    foot=INDEX_ARM[:-1]
    geom=PCRGeometry.exact(template,PCRPrimer('A0XX',sequence,len(foot)),
                           PCRPrimer('Universal',NEBNEXT_UNIVERSAL_PRIMER,len(TRUSEQ_READ1)),
                           statement='Conditional source-derived ligated cDNA reference; actual source occupancy/complete RNA and switch junction remain unassigned.')
    result=Construct([*a0,Segment('template-completed Read2 end',INDEX_ARM[len(foot):],inferred=True),
                      *prefix[1:],switch,*complement_segments([Segment('Universal',NEBNEXT_UNIVERSAL_PRIMER,inferred=True)])])
    expected=sequence+template.top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(NEBNEXT_UNIVERSAL_PRIMER)
    if result.top()!=expected:raise ValueError('BALI PCR reference loses a primer/template contribution')
    # Display P5/Read1 on the left, preserving all copied identifier features.
    names={'Universal':'P5 / Read1','sourcetruncatedR2body':'Read2 primer body','template-completed Read2 end':'template T','sampleindex':'sample index','terminalUMI':'UMI','spatialcode':'spatial code','RTvariablewindow':'RT N8 (role not stated)','polyT':'primer polyT','RTspacer':'RT spacer'}
    tags={'Universal':'p5','sourcetruncatedR2body':'r2','template-completed Read2 end':'r2','P7':'p7','sampleindex':'idx','terminalUMI':'umi','spatialcode':'cbc'}
    result=Construct([replace(seg,name=names.get(seg.name,seg.name),tag=tags.get(seg.name,seg.tag)) for seg in result])
    return Construct(complement_segments(list(result))),geom


def pcr_input_scene(index_primer=None):
    """Regional single-stranded products of spatial ligation and template switching."""
    sc = Scene()
    for region, top, bottom in [('SVZ', 'BL599', 'BL623'), ('Cortex', 'BL601', 'BL624')]:
        _, reference = pcr_reference(top, bottom)
        parts = list(reference.template)
        sc.strand(region, parts, label=f'INFERRED {region} ligated cDNA', mod5='deSBioTEG')
        if index_primer is None:
            continue
        p5_footprint = TRUSEQ_READ1
        tail = NEBNEXT_UNIVERSAL_PRIMER[:-len(p5_footprint)]
        # The additional T on the original TSO is outside the chosen footprint.
        sc.anneal(region + ' universal', [
            Segment('universal 5′ tail', tail),
            Segment('universal footprint', p5_footprint),
        ], to=region, pair=('universal footprint', 'copied TSO DNA'),
           unpaired=('universal 5′ tail',), label='Universal primer')
        indexed = inventory(index_primer).strands[index_primer].segs
        footprint = INDEX_ARM[:-1]
        if not indexed[-1].top.endswith(footprint):
            raise ValueError('Indexed primer must end with the copied adapter footprint')
        # Local interval on the founding copy after extension by the universal primer.
        copied = region + ' copy'
        sc.strand(copied, [Segment('copied spatial PCR arm', revcomp(footprint), inferred=True)],
                  label=f'INFERRED {region} complementary-copy interval')
        sc.anneal(copied + ' primer', [
            *indexed[:-1],
            Segment('remaining Read 2 arm', indexed[-1].top[:-len(footprint)]),
            Segment('index primer footprint', footprint),
        ], to=copied, pair=('index primer footprint', 'copied spatial PCR arm'),
           unpaired=('P7', 'sampleindex', 'remaining Read 2 arm'), label=index_primer)
    return sc

def modify_roi(precursor, region, *, index=None):
    """Carry both retained ROI strands through one selected local reaction."""
    scene = Scene()
    for name in ('SVZ', 'Cortex'):
        strand = precursor.strands[name]
        if name != region:
            scene.strand(name, strand.segs, label=strand.label, mod5=strand.mod5)
            if strand.segs[0].name == 'upstreamphotocleavablecap':
                scene.mark(name, strand.segs[0].name, '/iSpPC/ after TAA; protected root')
            elif strand.mod5 == 'deSBioTEG':
                scene.junction(name, 'bottomrightflank', 'ligation root', 'Conditional index–root join')
            continue
        if index is None:
            exposed = strand.segs[1:]
            scene.strand(name, exposed, label='INFERRED — uncaged '+name, mod5='5Phos')
            scene.overhang(name, exposed[0].name, polarity='5-prime', owner='substrate')
        else:
            donor = index.strands['bottom']
            attached = [replace(part, inferred=True) for part in donor.segs]
            scene.strand(name, [*attached, *strand.segs], mod5=donor.mod5,
                         label='INFERRED — representative '+name+' ligated cDNA')
            scene.junction(name, attached[-1].name, strand.segs[0].name, 'Conditional index–root join')
    return scene


def population_scene(svz='caged',cortex='caged',*,amplified=False,annotate=False,switched=True):
    sc=Scene()
    for region,stage,top,bottom in [('SVZ',svz,'BL599','BL623'),('Cortex',cortex,'BL601','BL624')]:
        if amplified:
            con,_=pcr_reference(top,bottom)
            sc.strand(region,list(con),label='INFERRED — '+region+' PCR reference')
            bottom=complement_segments(list(con))
            sc.anneal(region+'_complement',bottom,to=region,pair=(bottom[-1].name,list(con)[0].name),
                      unpaired=tuple(seg.name for seg in bottom if seg.is_role_token()),label=region+' complementary strand')
            sc.note(region+'_complement', region+' duplex')
            if annotate:sc.labels(region)
        else:
            parts=ligated_prefix(top,bottom) if stage=='ligated' else root_prefix(caged=stage=='caged')
            parts=parts+[role('cDNA continuation; unassigned',inferred=True)]
            if switched:
                tso_handle = inventory('BL617').strands['BL617'].segs[0].top
                parts.append(Segment('copied TSO DNA', revcomp(tso_handle), inferred=True))
            sc.strand(region,parts,label='INFERRED — '+region+' '+stage,
                      mod5='deSBioTEG' if stage=='ligated' else '5Phos' if stage=='uncaged' else '')
            if stage=='ligated':sc.junction(region,'rightflank','ligation root','Conditional index 3′OH–root 5′P join')
            if stage=='caged':sc.mark(region,'upstreamphotocleavablecap','/iSpPC/ after TAA; protected root')
    return sc


def walkthrough(graph):
    initial = Scene()
    initial.strand('rna', [role('RNA in the prepared tissue section')], label='E16.5 brain section')
    workflow = Workflow(MolecularState('Prepared tissue section', tuple(initial.rows())),
                        track_graph=False)
    for action, material, label, note in (
        ('Make cDNA with a photocaged ligation root', 'rt_switch_product',
         'INFERRED — caged cDNA prefixes',
         'Reverse transcription copies the RNA and template switching adds the opposite amplification region.'),
        ('Expose the SVZ ligation end and add its spatial code', 'svz_lig_wash_kept',
         'INFERRED — SVZ code and terminal UMI added',
         'Illumination exposes the 5′ phosphate for ligation. The cortex root is still caged.'),
        ('Expose the cortex ligation end and add its spatial code', 'cortex_lig_wash_kept',
         'INFERRED — separately coded SVZ and cortex cDNA',
         'The second illumination and ligation add a different spatial code and terminal UMI. '
         'The first regional code stays attached.'),
        ('Recover the cDNA from the section', 'minelute_kept',
         'Recovered cDNA with possible co-recovered material',
         'Tissue lysis and column cleanup release and recover tagged cDNA for production PCR.'),
        ('Amplify the selected cDNA and recover the library', 'library',
         'INFERRED — indexed library classes carried into the sequencing pool',
         'Production PCR introduces the sample-index region before cleanup and pooling.'),
    ):
        workflow.react(action, graph.materials[material].state.rows(), name=label, note=note)
    return workflow


def written_order(name):
    strand=inventory(name).strands[name]
    if name=='BL621':return chemistry(name)['written']
    if name=='BL617':return strand.segs[0].top+'rGrGrG'
    return ('/5'+strand.mod5+'/' if strand.mod5 else '')+''.join(seg.top for seg in strand.segs)


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    for top,bottom in (('BL599','BL623'),('BL601','BL624')):
        ref,_=pcr_reference(top,bottom)
        expected={seg.feature for seg in root_prefix()+list(inventory(bottom).strands[bottom].segs)+list(inventory('A0XX').strands['A0XX'].segs) if seg.feature}
        c('Conditional PCR preserves source identifier features '+bottom,{seg.feature for seg in ref if seg.feature},expected)
        root_index_complex(top,bottom).rows()
    try:ligated_prefix('BL599','BL624');mismatch_rejected=False
    except ValueError:mismatch_rejected=True
    c('Mismatched spatial-index strands rejected before product assembly',mismatch_rejected,True)
    c('Onlysource2RNAregionsligated',[k for k in g.steps if k.endswith('_ligate')],['svz_ligate','cortex_ligate'])
    c('CortexuncagingfollowsSVZworkup',g.steps['cortex_uncage'].inputs[0].material,'svz_lig_wash_kept')
    c('PCRusesproductionstockafterQC',g.steps['pcr'].inputs[0].material,'unused_lysate_production')
    c('AnalyticalqPCRseparate',g.terminals['qpcr_readout'].disposition,Disposition.QC)
    c('Productionindexunassigned',inventory('A0XX').strands['A0XX'].segs[1].top,'N'*6)
    c('WholeTSOsourceTprefixandRNA3Gs',''.join(s.top for s in inventory('BL617').strands['BL617'].segs),'TACACTCTTTCCCTACACGACGCTCTTCCGATCTGGG')
    c('WholeA012sourcebodyistruncated',''.join(s.top for s in inventory('A012').strands['A012'].segs),'CAAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC')
    c('WholePCrootordering',RT_SEQUENCE,'TAAAATAACCCTAGNNNNNNNNACTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTVN')
    cut=chemistry('BL621')['photocleavable_linker_after'];c('WholePCmodifiedrootfixture',RT_SEQUENCE[:cut]+'/iSpPC/'+RT_SEQUENCE[cut:],'TAA/iSpPC/AATAACCCTAGNNNNNNNNACTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTVN')
    tso=''.join(seg.top for seg in inventory('BL617').strands['BL617'].segs);rnas=set(chemistry('BL617')['rna_positions']);c('WholeRNAmodifiedTSOfixture',''.join(('r'+b)if i in rnas else b for i,b in enumerate(tso)),'TACACTCTTTCCCTACACGACGCTCTTCCGATCTrGrGrG')
    for name,raw in [('BL623','/5deSBioTEG/AGACGTGTGCTCTTCCGATCTNNNNNNGCACCTAGATCG'),('BL624','/5deSBioTEG/AGACGTGTGCTCTTCCGATCTNNNNNNGCACGAGTCCCG')]:
        strand=inventory(name).strands[name];c('Wholemodifiedsourceindex '+name,'/5'+strand.mod5+'/' +''.join(seg.top for seg in strand.segs),raw)
    for region in ('svz','cortex'):
        geo=g.steps[region+'_ligate'].geometry;c('Sourceknowncohesiveindexend '+region,(geo.availability,geo.kind),('known','cohesive'))
        c('Ligationconsumespreparedindexaliquot '+region,[(i.material,i.role)for i in g.steps[region+'_ligate'].inputs if i.role==R.STRUCTURAL],[(region+'_index_used',R.STRUCTURAL)])
    c('RNAlysisdoesnotinheritjointprotease',(g.steps['lysis'].kind,g.materials['lysis_stock'].kind),(S.MAGIC,K.CONDITION))
    c('KnownSSIVretainscatalystrole',[(i.material,i.role)for i in g.steps['rt_switch'].inputs if i.role==R.CATALYST],[('rt_switch_enzyme',R.CATALYST)])
    for key in ('rt_switch','pcr','qpcr'):
        c('Actual same-supply nucleotide component consumed '+key,
          [(i.material,i.role) for i in g.steps[key].inputs if i.material==key+'_nts'],[(key+'_nts',R.STRUCTURAL)])
    for region in ('svz','cortex'):
        c('Selected and remaining index stock retain known paired ends '+region,
          [len(g.materials[region+'_index_'+part].state.ligation_ends) for part in ('used','rest')],[1,1])
    c('Selected reviewed preparation passes normal publication gate',g.publication_problems(),[])
    g.input('unreviewed_addition','Regression-only unreviewed stock',K.CONDITION)
    c('New stock cannot auto-publish',any('unreviewed_addition' in p and 'source-inventory' in p for p in g.publication_problems()),True);c.report()


PAGE_FILE = 'bali.html'
def render_page():
    from page import head,info,caveat,table
    import html
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection,SequencingReadout
    import seqprimers as sp
    g = protocol_graph().require_publishable()
    plan = g.sequencing['library']
    parts = [
      head('BALI — light-directed spatial barcoding'), '<div class="wrap" data-protocol-complete="true"><h1>BALI</h1>',
      '<p>Light exposes a ligatable phosphate in selected tissue regions so a spatial barcode can be added to cDNA.</p>',
      info('<a href="https://doi.org/10.1073/pnas.2527896123">Published BALI study, 2026</a>. '
           'This page follows the single-digit RNA demonstration in E16.5 brain, where the SVZ and cortex receive distinct codes.'),
      '<p><a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
      '<h2>Retained molecular route</h2>',
      workflow_panel(walkthrough(g), cls='long'),
      SequencingReadout(
          'library',
          caption='INFERRED — representative SVZ library with standard TruSeq read and index primers',
          note=('Read 1 approaches cDNA from the template-switch end and supplies transcript sequence. '
                'Read 2 starts with the six-base terminal UMI and then reads the spatial code. '
                'The A0XX sample index identifies the pooled library.'),
          after_html=(
              '<p>BL621 also carries eight random bases (N8); the source does not state their role, '
              'and its read processing extracts only the six-base terminal UMI.</p>'
              + caveat('Standard TruSeq sequencing primers are inferred; the source does not print the '
                       'index-read length or show the complete occupied RT and ligation products. The '
                       'selected RNA pairs in Table S2 have a seven-base overhang. The main text describes '
                       'a generic six-base root and allows either six- or seven-base ligation interfaces.')
              + '<details><summary>SVZ and cortex library duplexes</summary>'
              + panel(g.materials['library'].state.rows(),
                      caption='INFERRED — SVZ and cortex library duplexes with distinct regional barcode sequences.')
              + '</details>')).render(g),
      '<details><summary>Published oligos and conditional molecular contacts</summary>',
      '<p>BL621 contains an internal photocleavable linker after its first three bases. '
      'BL617 has three terminal RNA guanosines. The selected terminal index strands carry '
      'six-base molecular UMIs and 5′ desthiobiotin–TEG.</p>',
    ]
    parts.append(table(('Source oligo','Whole ordering, 5′→3′'),[(name,'<code>'+html.escape(written_order(name))+'</code>') for name in ('BL621','BL617','BL599','BL623','BL601','BL624','universal','A012','A0XX')]))
    parts.append(panel(root_index_complex().rows(),caption='INFERRED — source index duplex paired to the selected uncaged root prefix. Only the seven-base recipient/overhang pairing is checked here; complete RT and source tissue occupancy remain unassembled.'))
    for name in ('BL621','BL617','universal','A012','A0XX'):
        parts.append(panel(inventory(name).rows(),caption='Source '+name+' ordering; modification/sugar details remain in the full preparation.'))
    for top,bottom,label in [('BL599','BL623','SVZ'),('BL601','BL624','Cortex')]:
        parts.append(panel(paired_index(top,bottom).rows(),caption=label+' source index pair: known 12-bp stem and 7-nt 5′ overhang; whole occupied cDNA junction remains unassembled.'))
    parts += [
      '</details>',
      '<details><summary>Full preparation, analytical aliquots and chemistry warnings</summary>',
      info('The RNA supplement specifies 0.8 U/mL in RIPA for overnight lysis and leaves the '
           'active component unnamed in this workflow.'),
      WorkflowSection('Selected spatial RNA demonstration'), '</details>',
      '<p><a href="01_bali.html">Source notes and model limits</a></p></div>',
    ]
    return assemble_page(g, parts, collapse_detail_views=True)
if __name__=='__main__':selftest()
