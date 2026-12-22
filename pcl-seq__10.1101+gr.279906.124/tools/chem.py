"""Published PCL-seq selected fresh-frozen tissue preparation; source-qualified partial molecular model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from chemdraw import Scene,Segment,Construct,feature,revcomp,MolecularState,Workflow,workflow_panel
from protocol_model import role
from illumina import P5,P7,TRUSEQ_READ2
from nextera import ME,ME_RC
from rt import SMART_HANDLE
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from adapter_ligation import AdapterLigationGeometry
TITLE='PCL-seq selected fresh-frozen tissue route'
AUTHORITY='PublishedPMC12401048 mainFig2/Methods159–201; publishedSITable2originalp10 verified. Twooriginalscappedpass; Conditional local ISPCR/P7/S5 geometry; whole occupied products remain open. FFPEpretreatmentnotmixedintoFFroute.'
READOUT=('INFERRED: Supplemental Figure 2B places Nextera Read 1 on the Tn5A end; the TruSeq Read 2 arm of the ligation adapter sits next to the seven-base ROI/sample code and the RT UMI. The study does not report the NovaSeq read or index cycle settings used at Novogene. Sequence filters and barcode correction are computational, not physical DNA removal.')
RT_PREFIX='AGGCCAGAGCATTCG'
LINKER='CGAAUGCUCUGGCCUCTCAAGCACGTGGAT'
BLOCK='ATCCACGTGCTTGAG'
ADAPTER_ARM=SMART_HANDLE+TRUSEQ_READ2

def seq(name):
    return {'rt':RT_PREFIX+'N'*7+'V'+'T'*24+'VN','linker':LINKER,'block':BLOCK,'adapter1':ADAPTER_ARM+'AAACCGG'+BLOCK,'adapter2':ADAPTER_ARM+'CAAGCCT'+BLOCK,'tso':SMART_HANDLE+'GAAT'+'GGG','ispcr':SMART_HANDLE,'me_long':'TCGTCGGCAGCGTC'+ME,'me_short':ME_RC,'p7':P7+'N'*6+TRUSEQ_READ2,'s5':P5+'N'*8+'TCGTCGGCAGCGTC'}.get(name)

def chemistry(name):
    if name=='rt':return {'polymer':'DNA','five_prime':'PC linker','scope':'SourcePCcapidentity;exactchemicalorderingunassembled','source_photoproduct':'MainFig2 exposes5primephosphate','umi_start':len(RT_PREFIX),'umi_length':7}
    if name in {'adapter1','adapter2'}:return {'polymer':'DNA','five_prime':'Biotin'}
    if name=='linker':return {'written':LINKER,'polymer':'Table S2 writes U at positions 0-15 and T after; ribo- versus deoxyuridine not stated by the study','explicit_u_positions':tuple(i for i,b in enumerate(LINKER)if b=='U')}
    if name=='tso':return {'polymer':'DNA/RNA','rna_positions':tuple(range(len(SMART_HANDLE)+4,len(SMART_HANDLE)+7))}
    if name=='me_short':return {'polymer':'DNA','five_prime':'P'}
    return None

def inventory(name):
    text=seq(name)
    if not text:return None
    sc=Scene();parts=[]
    if name=='rt':parts=[Segment('sourceRThandle',RT_PREFIX),Segment('source7NUMI','N'*7,placeholder=True,feature=feature('pcl_umi','umi','random')),Segment('sourceprepolyTV','V',placeholder=True,note='Meaningunassigned; notsilentlyaddedto7NsourceUMI'),Segment('polyT','T'*24),Segment('anchor','VN',placeholder=True)]
    elif name.startswith('adapter'):parts=[Segment('sourcehandles',ADAPTER_ARM),Segment('sourceROI_sample_code','AAACCGG'if name=='adapter1'else'CAAGCCT',feature=feature('pcl_roi_sample','sample_index','fixed'),note='Table2distinct7ntbarcodesto distinguish samples/replicates; notanIlluminaI1index'),Segment('linkerarm',BLOCK)]
    elif name in {'p7','s5'}:
        n=len(P7)if name=='p7'else len(P5);w=6 if name=='p7'else 8
        parts=[Segment('flowcellarm',text[:n]),Segment('sampleindex',text[n:n+w],placeholder=True,feature=feature('pcl_'+name+'_index','sample_index','unknown')),Segment('sourceprimerbody',text[n+w:])]
    elif name=='tso':parts=[Segment('sourceTSOhandle',SMART_HANDLE+'GAAT'),Segment('sourceRNA3Gs','GGG',note='rGrGrG')]
    else:parts=[Segment(name,text,note='Sourceorderingonly; exactsugar/end andassembledgeometrynotinferred')]
    mods=chemistry(name)or{};sc.strand(name,parts,mod5=mods.get('five_prime',''));return sc

SOURCE_ORDERINGS={'adapter_ligate_oligo_1':{'source':'PublishedSupplementalTable2 originalPDFp10, redAAACCGGsamplebarcode','written':'/Biotin/AAGCAGTGGTATCAACGCAGAGTGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAACCGGATCCACGTGCTTGAG'}}
SOURCE_OLIGO_EXCEPTIONS={'adapter_ligate_oligo_1':'PublishedTable2originalp10 wholebiotinadapter1verified; extractioninterleavesrownamebetweenhandleandredbarcode/linkercontinuation. Localwholeorderingfixturepreserveseveryfixedbase/biotin;notanabsenceclaim.'}

def local_adapter_interface():
    """Source Table2 local splint/adapter/cDNA-handle interface, not full product."""
    source=inventory('adapter1').strands['adapter1']
    sc=Scene()
    sc.strand('linker',[Segment('linker_rt_arm',LINKER[:15],note='Table S2 writes U here without an r or dU prefix (the TSO uses rGrGrG), so the study does not say whether these are ribo- or deoxyuridines.'),Segment('linker_adapter_arm',LINKER[15:])],label='Source Linker')
    sc.anneal('cdna',[Segment('cdna_handle',RT_PREFIX),Segment('cdna_remainder','[remaining cDNA unassembled]',placeholder=True)],to='linker',pair=('cdna_handle','linker_rt_arm'),mod5='P',label='Primer-derived cDNA 5prime handle')
    sc.anneal('adapter',[Segment('adapter_handles',source.segs[0].top),Segment('adapter_sample_code',source.segs[1].top,feature=source.segs[1].feature),Segment('adapter_block',source.segs[2].top)],to='linker',pair=('adapter_block','linker_adapter_arm'),mod5=source.mod5,label='Source Biotin adapter1')
    # Coordinates come from the two independently supplied source strands.
    # Adjacent handle and adapter termini are a local nick, not a sealed product.
    if sc.strands['cdna'].span('cdna_handle')[1] != sc.strands['adapter'].span('adapter_block')[0]:
        raise ValueError('Source splint arms must align the cDNA5prime and adapter3prime termini at one nick')
    sc.ligation_end('adapter','adapter_block',kind='splinted',polarity='3-prime',owner='adapter',text='Source adapter3prime terminus beside cDNA5prime phosphate; product unassembled')
    sc.ligation_end('cdna','cdna_handle',kind='splinted',polarity='5-prime',owner='substrate',text='Source illuminated primer-derived cDNA5prime phosphate')
    return sc

def unknown():
    sc=Scene();sc.strand('unassembled',[Segment('geometry','[unassembled]',placeholder=True)]);return sc

def tn5_inventory():
    sc=Scene();sc.strand('loaded_long',[Segment('handle','TCGTCGGCAGCGTC'),Segment('mosaic',ME)])
    sc.anneal('loaded_short',[Segment('mosaic_rc',ME_RC)],to='loaded_long',pair=('mosaic_rc','mosaic'),mod5='P')
    return sc


def rt_binding():
    """Minimal poly(A) binding-site reference, not a full tissue transcript."""
    sc=Scene();sc.strand('rna',[role('RNA body',inferred=True),Segment('polyA site','A'*24,inferred=True)],label='INFERRED — minimum RNA binding site')
    sc.anneal('primer',list(inventory('rt').strands['rt'].segs),to='rna',pair=('polyT','polyA site'),
              unpaired=('sourceRThandle','source7NUMI','sourceprepolyTV','anchor'),mod5='PC linker',label='Source RT-PC primer')
    return sc


def cdna_class(*,uncaged=False,adapter=False,switched=False):
    """Conditional primer-derived prefix; no unknown transcript bases invented."""
    parts=[]
    if adapter:
        source=inventory('adapter1').strands['adapter1'].segs
        parts.extend([Segment('ISPCR arm',SMART_HANDLE,'r1',inferred=True),
                      Segment('Read2 arm',TRUSEQ_READ2,'r2',inferred=True),
                      Segment('inline sample code',source[1].top,'cbc',inferred=True,feature=source[1].feature),
                      Segment('adapter linker arm',BLOCK,inferred=True)])
    parts.extend(Segment(x.name,x.top,placeholder=x.placeholder,inferred=True,feature=x.feature)
                 for x in inventory('rt').strands['rt'].segs)
    parts.append(role('RNA-derived cDNA / switch' if switched else 'continuing cDNA',inferred=True))
    if switched:parts.append(Segment('copied TSO DNA',revcomp(SMART_HANDLE+'GAAT'),inferred=True))
    sc=Scene();sc.strand('cdna',parts,mod5='Biotin' if adapter else 'P' if uncaged else 'PC linker',
                       label='INFERRED — selected cDNA class')
    if adapter:
        sc.junction('cdna', 'adapter linker arm', parts[4].name, 'Retained PCL adapter bond')
    return sc


def primer_reference(stage='wta', *, switched=None):
    """Check source PCR footprints on explicit conditional end references.

    These references are conditional states in the preparation graph. The
    RNA/switch interval and the initial Tn5 integration remain unassembled.
    """
    prefix=list(cdna_class(adapter=True).strands['cdna'].segs)[:-1]
    if stage=='wta':
        template = switched if switched is not None else Construct([
            *prefix, role('RNA-derived cDNA / switch', inferred=True),
            Segment('copied TSO DNA', revcomp(SMART_HANDLE+'GAAT'), inferred=True),
        ])
        geom=PCRGeometry.symmetric(template,PCRPrimer('ISPCR',SMART_HANDLE,len(SMART_HANDLE)),
            statement='Conditional two-ended cDNA reference only; one source primer species, two inward footprints. Complete switched junction and actual occupied cDNA unassembled.')
        result=template
    elif stage=='indexed':
        # Select the adapter-bearing fragment class, not every Tn5 fragment.
        # Table S2 long ME = 14-nt S5 foot + 19-nt mosaic end (33 nt).
        adapter=inventory('adapter1').strands['adapter1'].segs
        prefix=[Segment('Read2 arm',TRUSEQ_READ2,inferred=True),
                Segment('inline sample code',adapter[1].top,inferred=True,feature=adapter[1].feature),
                Segment('adapter linker arm',BLOCK,inferred=True),
                *list(cdna_class().strands['cdna'].segs)[:-1]]
        template=Construct([*prefix,role('retained RNA-derived fragment',inferred=True),
                            Segment('copied source ME-long',revcomp(seq('me_long')),inferred=True)])
        geom=PCRGeometry.exact(template,PCRPrimer('P7xx',seq('p7'),len(TRUSEQ_READ2)),
            PCRPrimer('S5xx',seq('s5'),14),
            statement='Conditional later copied-end reference for an adapter-retaining fragment. Initial Tn5 integration and end repair are not reconstructed.')
        p7=inventory('p7').strands['p7'].segs
        # Complemented S5 contribution is on the right of this chosen strand.
        from chemdraw import complement_segments
        s5=inventory('s5').strands['s5'].segs
        outer=complement_segments(list(s5)[:2])
        result=Construct([Segment(x.name,x.top,placeholder=x.placeholder,inferred=True,feature=x.feature) for x in p7[:2]]+list(template)+outer)
    else:raise ValueError('unknown PCL-seq reference')
    expected=geom.forward.sequence+template.top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(geom.reverse.sequence)
    if result.top().upper()!=expected.upper():raise ValueError('PCL reference loses source primer or template contribution')
    return result,geom


def reference_scene(con, stage):
    return Scene.duplex(list(con),unpaired=tuple(x.name+"'" for x in con if x.is_role_token()),
                        label='INFERRED — '+stage+' primer-arm reference')


def walkthrough(graph):
    sc=Scene();sc.strand('rna',[role('RNA in fresh-frozen tissue')],label='Source tissue RNA')
    w=Workflow(MolecularState('0 · Fresh-frozen tissue section',tuple(sc.rows())),track_graph=False)
    def add(action,state,name,note):w.react(action,state.rows(),name=name,note=note)
    add('1 · Fix, permeabilize and hybridize the RT-PC primer',rt_binding(),
        'INFERRED — minimum poly(A) binding reference',
        'Use the fresh-frozen route:4%formaldehyde10 min,1.25 M glycine5 min,0.5%Triton3 min,0.1 N HCl5 min and1 M Tris pH8 neutralization10 min. Hybridize30 min at room temperature in2×SSC/10%formamide/source-printed50%dextran sulfate/1%RNase inhibitor. Wash three times inSSC and once inRT buffer. The polyT24 portion binds poly(A); the5′handle and seven-base UMI are overhangs. Adjacent V and terminalVN are not added to the source seven-base UMI.')
    add('2 · First reverse transcription; keep the PC-capped handle',graph.materials['rt_product'].state,
        'INFERRED — primer-derived cDNA prefix; RNA occupancy unassembled',
        'Maxima H Minus25 U/µl,100 µM dNTPs and1%RNase inhibitor,42°C90 min. The retained primer is not supplied again after washing. No TSO is present at this first RT. The focused cDNA view does not assert RNA removal, complete extension or a specific transcript sequence.')
    add('3 · Block pre-existing uncaged background ends',graph.materials['block_product'].state,
        'INFERRED — intended capped class retained; background junction unassembled',
        'Hybridize10 µM Linker plus10 µM Block15 min at room temperature, wash withSSC/T4 buffer, then T4 DNA ligase20 U/µl at37°C30 min. The Block lacks the amplification/biotin arms. Wash65%formamide to remove noncovalent partners. This does not imply zero uncaged background or perfect blocking.')
    add('4 · Illuminate the selected ROI, then remove cleaved caps',graph.materials['pc_wash_kept'].state,
        'INFERRED — selected exposed5′phosphate cDNA class',
        'Nikon/Andor Mosaic DMD, source100%UV power10 s, slide facing the objective. Main Fig2 identifies the exposed cDNA5′phosphate. Thorough PBS washing physically removes cap material; intact, damaged and off-target classes/yields are not assigned.')
    add('5 · Align the biotin adapter3′end with the cDNA5′phosphate',local_adapter_interface(),
        'Known source local splinted nick; full cDNA outside this window',
        'Hybridize1 µM Linker and1 µM source biotin adapter15 min at room temperature, rinseSSC thenT4 buffer. Two complementary15nt Linker arms place the source adapter3′end next to the illuminated cDNA5′end. Table S2 writes the linker cDNA arm with U and the adapter arm with T, without stating whether the U positions are ribo- or deoxyuridines.')
    add('6 · Ligate; wash away noncovalent adapters',graph.materials['formamide_kept'].state,
        'INFERRED — sealed adapter1-bearing reference class',
        'T4 DNA ligase20 U/µl,37°C30 min, then65%formamide wash. The adapter contributes5′biotin, ISPCR/Read2 arms, a seven-base inline sample/replicate code and the linker-binding arm. Adapter2 is a distinct source code, not another code added to this reference molecule. Recovery and incomplete ligation products remain unquantified.')
    add('7 · Release tissue material and enrich biotin-bearing cDNA',graph.materials['capture_wash_kept'].state,
        'INFERRED — bead-associated selected cDNA class',
        'Proteinase K1 mg/ml,55°C2 min; collect the lysate and three additional washes from the same slide. Add SDS to1%, incubate55°C overnight, then0.6×AMPure. Bind to prewashed Streptavidin C1 beads30 min at room temperature/1600 rpm in1 M NaCl buffer. Wash once1×SSC/0.1%SDS15 min at room temperature and three times0.1×SSC/0.1%SDS10 min at65°C. Bead capture is physical selection, not a proof of purity.')
    add('8 · Resume extension and template switching on beads',graph.materials['second_rt_ts_product'].state,
        'INFERRED — source-ended cDNA reference; switch interval unassembled',
        'Maxima H Minus2 U/µl,1 mM dNTPs,1 µM TSO and1%RNase inhibitor,42°C90 min. The source TSO ends rGrGrG and supplies the opposite ISPCR arm. The reference includes its copied DNA handle andGAAT; the terminal transfer/switch junction and complete RNA/cDNA occupancy are not reconstructed.')
    add('9 · Amplify both ends using one ISPCR primer species',reference_scene(graph.materials['wta_product'].state, 'WTA'),
        'INFERRED — both inward ISPCR footprints checked',
        'KAPA HiFi HotStart KB2500,0.4 µM ISPCR.98°C3 min;23 cycles98°C20 s/67°C10 s/72°C6 min;72°C5 min. The first extension copies the switched strand. The resulting local pair provides two opposite-facing sites for the same ISPCR primer family. PCR copies DNA sequence, not the starting adapter biotin modification. Purify0.6×AMPure, elute10 µl10 mM Tris pH8 and quantify a separate Qubit aliquot. Source concentration wording is retained above.')
    add('10 · Tagment with the source single adapter type',graph.materials['loaded_tn5a_adapter'].state,
        'Source loaded-stock DNA inventory; actual cut/gap products unassembled',
        'Dilute cDNA to1 ng/µl; Tn5A55°C10 min, quench0.2%SDS, clean1×AMPure. The source long mosaic-end oligo is the 14-nt S5 binding foot joined to the 19-nt mosaic end. The short mosaic end is5′phosphorylated. This inventory is not a full transposome, genomic landing site or gap-filled product.')
    add('11 · Index-amplify adapter-bearing fragments; clean and sequence',reference_scene(graph.materials['index_pcr_product'].state, 'indexed'),
        'INFERRED — one later copied-end indexed-fragment reference',
        'P7xx binds the source Read2 arm on the retained ROI/UMI-bearing side; S5xx binds14nt of the opposite copied Tn5 arm. Their5′tails add P7/six-base index and P5/eight-base index. KAPA HiFi KK2602,0.2 µM each primer:72°C5 min, then15 cycles95°C20 s/55°C30 s/72°C30 s,72°C5 min; AMPure cleanup. Supplemental Figure 2B identifies gap filling and the program starts at 72 °C. Exact native gaps and other fragment classes remain unassembled. The conditional duplex preserves the inline code, UMI and both distinct sample indexes. Source NovaSeq/Novogene sequencing has no assigned run/index mask here.')
    return w

# Literal curator-reviewed selected published preparation, not graph enumeration.
REVIEWED_INPUTS = '''input fix_stock quench_stock permeabilize_stock acid_stock neutralize_stock rt_primer rt_hyb_buffer rt_wash_buffer rt_stock block_stock block_oligo_0 block_oligo_1 block_wash_buffer uncage_stock pc_wash_buffer adapter_ligate_stock adapter_ligate_oligo_0 adapter_ligate_oligo_1 formamide_buffer initial_release_stock slide_rinse_buffer rinse_collection overnight_stock first_ampure_buffer beads capture_buffer capture_wash_buffer second_rt_ts_stock second_rt_ts_oligo_0 wta_stock wta_oligo_0 wta_clean_buffer dilute_stock loaded_tn5a_stock stop_stock tag_clean_buffer index_pcr_stock index_pcr_oligo_0 index_pcr_oligo_1 index_clean_buffer'''.split()
REVIEWED_OPERATIONS = '''fix quench permeabilize acid neutralize rt_hybridize rt_primer_wash rt_components rt block block_wash uncage pc_wash adapter_ligate formamide initial_release recover_slide_washes collect_washes overnight first_ampure capture capture_wash second_rt_ts_components second_rt_ts wta_components wta_first_copy wta wta_clean qubit dilute tn5a_components tag stop tag_clean index_pcr_components index_pcr_initial_extension index_pcr index_clean interface library'''.split()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('input','Sourcefreshfrozentissuecryosection10um; selectedFFroute, actualRNAsequencesunassigned',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,stock,product,oligos=(),retained_inputs=(),*,state=None):
        nonlocal x
        enzyme=kind in {S.REVERSE_TRANSCRIPTION,S.TEMPLATE_SWITCHING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION}
        supplied_components=key in {'rt','second_rt_ts','wta','index_pcr'}
        c=tag_enzyme if key=='tag' else g.input(key+'_stock',stock,K.MOLECULAR if supplied_components else K.CATALYST if enzyme else K.CONDITION);ins=[(x,R.TEMPLATE)]
        if supplied_components:
            cat=g.product(key+'_enzyme','Maxima H Minus component of source supplies'if key in {'rt','second_rt_ts'}else'KAPA HiFi polymerase component of source amplification supplies',K.CATALYST)
            nts=g.product(key+'_nts','Source100uM dNTP substrates'if key=='rt'else'Source1mM dNTP substrates'if key=='second_rt_ts'else'Source printed0.3M dNTP substrates; concentration convention unresolved, no mM repair',K.MOLECULAR)
            buffer=g.product(key+'_buffer','Actual source reaction-buffer component',K.CONDITION)
            parts=[cat,nts,buffer];ins.extend(((cat,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)))
            if key in {'rt','second_rt_ts'}:
                inhibitor=g.product(key+'_inhibitor','Actual source1percent RNase inhibitor contribution',K.MOLECULAR)
                parts.append(inhibitor);ins.append((inhibitor,R.STRUCTURAL))
            g.react(key+'_components','Same source reaction supplies; no extra doses, stock-count or aggregate-packaging assumption',S.GENERIC,((c,R.TEMPLATE),),parts,changes_molecule=False)
        else:ins.append((c,R.CATALYST if enzyme else R.CONDITION))
        ins.extend(retained_inputs)
        primers=[]
        for i,name in enumerate(oligos):
            primer=g.input(key+'_oligo_'+str(i),name,K.OLIGO,state=inventory(name),
                           chemical_state=chemistry(name) if name!='ispcr' else
                           Construct(list(inventory(name).strands[name].segs)))
            primers.append(primer)
            ins.append((primer,R.STRUCTURAL))
        kw={}
        if key=='wta':
            state,geometry=primer_reference('wta', switched=x.chemical_state)
            first=PrimerExtension(
                geometry.template,primers[0].chemical_state,len(SMART_HANDLE),
                'Conditional ISPCR extension on the switched, adapter-bearing source strand.')
            copy=first.product('Representative first ISPCR copy')
            pair=g.product('wta_pair','Inferred pair after first copying of switched cDNA',K.MOLECULAR,
                           state=state,chemical_state=copy,inferred=True)
            g.react('wta_first_copy','INFERRED — first ISPCR extension within WTA',S.EXTENSION,
                    tuple(ins),(pair,),geometry=first)
            ins[0]=(pair,R.TEMPLATE)
            kw['geometry']=geometry
        if key=='index_pcr':
            state,geometry=primer_reference('indexed')
            copied=g.product('index_copied_reference',
                             'Inferred later copied end on the retained adapter-bearing fragment',
                             K.MOLECULAR,state=geometry.template,inferred=True)
            g.react('index_pcr_initial_extension','INFERRED — establish the copied-end reference within indexing PCR',
                    S.EXTENSION,tuple(ins),(copied,),
                    reason='Supplemental Figure 2B identifies gap filling, and Methods starts indexing at 72 °C. The illustrated fragment is conditional on '
                           'copying through the Tn5-derived end during the same PCR. Initial integration, '
                           'gap structure and the precise order of strand completion remain open.')
            ins[0]=(copied,R.TEMPLATE)
            kw['geometry']=geometry
        if key == 'adapter_ligate':
            kw['geometry'] = AdapterLigationGeometry.known(
                'splinted', local_adapter_interface(),
                statement='Publishedmain69/Fig2 andoriginalTable2p10: literal 30 nt U/T Linker joins '
                          'the RT_PREFIX-complement and BLOCK-complement arms. The biotin adapter and '
                          'primer-derived cDNA ends align at a nick that T4 DNA ligase seals. Table S2 '
                          'does not say whether the linker U positions are ribo- or deoxyuridines.')
        if key == 'block':
            linker_stock, block_stock = primers
            linker_order = linker_stock.state.strands['linker'].segs[0].top
            block_window = block_stock.state.strands['block'].segs[0]
            handle = x.state.strands['cdna'].segs[0]
            block_contact = Scene()
            block_contact.strand('linker', [
                Segment('linker cDNA arm', linker_order[:len(handle)]),
                Segment('linker Block arm', linker_order[len(handle):]),
            ])
            block_contact.anneal('cDNA handle', [handle], to='linker',
                                 pair=(handle.name, 'linker cDNA arm'),
                                 label='Conditional handle without the PC group')
            block_contact.anneal('Block', [block_window], to='linker',
                                 pair=(block_window.name, 'linker Block arm'),
                                 label='Non-amplifying Block oligo')
            kw['geometry'] = AdapterLigationGeometry.unavailable(
                'The published Linker places the Block 3′ end directly against the cDNA handle '
                '5′ end, so a sealed product joins BLOCK to RT_PREFIX with no gap. The study does '
                'not measure how much cDNA lacks the PC cap or carries a ligatable 5′ phosphate.',
                x.state, block_contact)
            state = cdna_class()
            recipient = x.state.strands['cdna']
            state.strand('blocked background class', [
                block_window, *recipient.segs,
            ], label='INFERRED — Block-bearing product on a previously uncapped cDNA')
            state.note('blocked background class',
                       'The retained Block arm is shown with the earlier cDNA '
                       'handle. The native seal and occupancy remain unassigned.')
        if key in {'uncage', 'adapter_ligate'}:
            blocked = x.state.strands['blocked background class']
            state.strand('blocked background class', blocked.segs, label=blocked.label)
        if kind==S.GENERIC:kw['changes_molecule']=False
        reference=Construct(list(state.strands['cdna'].segs)) if key=='second_rt_ts' else None
        out=g.product(key+'_product',product,K.MOLECULAR,state=state,chemical_state=reference,
                      inferred=state is not None)
        g.react(key,label,kind,ins,(out,),**kw)
        x=out
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_buffer',label,K.CONDITION);y=g.product(key+'_kept','Sourcephysicallyretainedpreparation; recovery/carryoverunquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actualsourcewash/supernatantfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Actualphysicalworkupnotperfectmolecularselectivity.');x=y
    op('fix','FF4percentformaldehyde10minRT',S.CROSS_LINKING,'Sourceformaldehyde','Sourcefixedsection')
    op('quench','1.25Mglycine5min',S.QUENCHING,'Sourceglycine','Sourcequenchedsection')
    op('permeabilize','.5percentTriton3min',S.PERMEABILIZATION,'SourceTriton','Sourcepermeabilizedsection')
    op('acid','.1NHCl5min',S.CHEMICAL_CONVERSION,'SourceHCl','Sourceacidtreatedsection')
    op('neutralize','1MTrisHCl8.0/10minRT',S.QUENCHING,'SourceTris','Sourceneutralizedsection')
    # Primer binds before enzyme addition and is carried through actual washes, not added twice.
    rtprimer=g.input('rt_primer','rt',K.OLIGO,state=inventory('rt'),chemical_state=chemistry('rt'));hybb=g.input('rt_hyb_buffer','Source2xSSC/10percentformamide/printed50percentdextransulfate/1percentRNaseinh/30minRT',K.CONDITION);hyb=g.product('rt_hybridized','SourceprimerhybridizedtissueRNA; exactbound/unboundclassesunassembled',K.MOLECULAR);g.react('rt_hybridize','SourceRTprimerhybridization',S.HYBRIDIZATION,((x,R.TEMPLATE),(rtprimer,R.STRUCTURAL),(hybb,R.CONDITION)),(hyb,));x=hyb
    washb=g.input('rt_wash_buffer','Three2xSSCwashes/one1xRTbufferwash',K.CONDITION)
    washed=g.product('rt_primer_wash_kept','SourcewashedtissueRNAtemplatecomponent; same-tubeannealedRTprimertrackedseparately,notaphysicalfraction',K.MOLECULAR)
    retained=g.product('retained_rt_primer','SourceannealedRTprimerretainedthroughactualwashes; same-tubecomponent,notnewaddition',K.OLIGO,state=inventory('rt'),chemical_state=chemistry('rt'))
    lost=g.product('rt_wash_waste','Actualsourcewashesincludingunboundmaterial',K.WASTE)
    g.react('rt_primer_wash','Actualwashfollowedbycomponenttrackinginonetube',S.CLEANUP,((x,R.TEMPLATE),(washb,R.CONDITION)),(washed,retained,lost));g.discard(lost,'Actualwashfractions.');x=washed
    op('rt','MainRT42C90min',S.REVERSE_TRANSCRIPTION,'Source1xRTbuffer/100uMdNTP/1percentRNaseinh/MaximaHMinus25Uul','SourceRNA-cDNAhybridswithPCcappedprimerhandles; noTSOaddedatfirstRT',retained_inputs=((retained,R.STRUCTURAL),),state=cdna_class())
    op('block','10uMlinker+10uMblock15minRTfollowedT4ligation30min37C',S.LIGATION,'SourceT4DNAligase20Uul/1xT4buffer;sourcehybridization/washesprecedeenzyme','SourcebackgrounduncagedRTspeciesblockedwithnonamplificationarms; selectivitynotperfect',('linker','block'))
    clean('block_wash','65percentformamideremovesnoncovalentsingle-strandedbindingpartners')
    op('uncage','SourceROI100percentUV10sec;slidefaceup',S.CHEMICAL_CONVERSION,'SourceAndorMosaic/NikonDMDillumination','Sourceilluminated5primephosphatecDNAplusunilluminatedcapped/blockedmaterial',state=cdna_class(uncaged=True))
    clean('pc_wash','SourcethoroughPBSwashincluding3minrinse;cleavedcapremovedphysically')
    op('adapter_ligate','Source1uMlinker/1uMadapterhybrid15minRT;2xSSC/T4washthenligase37C30min',S.LIGATION,'SourceT4DNAligase20Uul/1xT4buffer','SourcebiotinylatedROIadapter-cDNAplusincomplete/unligatedclasses',('linker','adapter1'),state=cdna_class(adapter=True))
    clean('formamide','Source65percentformamidewashbeforetissuelysis')
    release_buffer=g.input('initial_release_stock','Source50mMTris/1mMEDTA/.2MNaCl/ProteinaseK1mgml55C2min',K.CATALYST)
    released=g.product('initial_lysate','Actual initial lysate with the selected adapted cDNA class',
                       K.MOLECULAR,state=x.state,inferred=True)
    residual=g.product('residual_section','Physicalsectionremainingafterinitiallysatecollection;notanindependentDNAinput',K.BIOLOGICAL)
    g.react('initial_release','Sourceinitialproteolysisandlysatecollection55C2min',S.DEPROTEINIZATION,((x,R.TEMPLATE),(release_buffer,R.CATALYST)),(released,residual))
    rinse_buffer=g.input('slide_rinse_buffer','SourcethreeadditionalslidewashadditionswithsamereversecrosslinksolutionincludingProteinaseK1mgml;volumes/timesunassigned',K.CATALYST)
    washes=g.product('slide_washes','Actualthreewashsolutionsrecoveredfromthesameresidualsection;notnewexternalDNAstock',K.MOLECULAR)
    slide=g.product('washed_slide','Physicalslidematerialremainingafterthreewashcollections;laterfate/contentunassigned',K.BIOLOGICAL)
    rinse_condition=g.input('rinse_collection','Sourcethreesuccessivephysicalsliderinsesandcollectionintosametube;noadditionalincubationprogrammeassigned',K.CONDITION)
    g.react('recover_slide_washes','Actualthreewashcollectionsfromretainedsource-sectionmaterial',S.EXTRACTION,((residual,R.TEMPLATE),(rinse_buffer,R.CATALYST),(rinse_condition,R.CONDITION)),(washes,slide));g.mark_terminal(Terminal(slide.id,Disposition.UNRESOLVED,'Unrecoveredslidematerialnotdeclaredemptyordiscarded.'))
    pooled=g.product('collected','Physicalinitiallysateplus3collectedslidewashsolutions',
                     K.MOLECULAR,state=released.state,inferred=True);g.react('collect_washes','Actualsourcecollectedslidewashpool',S.POOL,((released,R.TEMPLATE),(washes,R.TEMPLATE)),(pooled,));x=pooled
    # ProteinaseK remains in the collected solution; no second external enzyme addition.
    op('overnight','SourceaddSDSfinal1percent/55Covernight',S.THERMAL_TREATMENT,'SourceSDS/heat;PKalreadycarriedincollectedmixture','Sourceovernightreversecrosslinkedlysatewithproteolysisproducts',state=x.state)
    clean('first_ampure','Source.6xAMPure')
    beads=g.input('beads','SourcewashedMyOneStreptavidinC1',K.SELECTION);buf=g.input('capture_buffer','Source10mMTris7.5/1mMEDTA/1MNaCl;1600rpm30minRT',K.CONDITION);bound=g.product('bound','SourcebeadassociatedbiotincDNA/RNApreparation; purityunquantified',K.MOLECULAR,state=cdna_class(adapter=True));unbound=g.product('unbound','Actualunretainedphysicalcapturefraction',K.WASTE);g.react('capture','Sourcebiotincapture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION),(buf,R.CONDITION)),(bound,unbound));g.discard(unbound,'Physicalunretainedcapturefraction; notperfectspecificity.');x=bound
    clean('capture_wash','1xSSC/.1percentSDS15minRTonce; .1xSSC/.1percentSDS10min65Cthreetimes')
    op('second_rt_ts','SourcebeadboundcontinuedcDNAextension/templateswitching42C90min;fulljunctionunassembled',S.TEMPLATE_SWITCHING,'Source1xRTbuffer/1mMdNTP/1percentRNaseinh/MaximaHMinus2Uul','SourceTSO-extendedcDNAplusRNA/hybrid/primer/reagentcompanions;combinedRT/TSgeometryunassembled',('tso',),state=cdna_class(adapter=True,switched=True))
    op('wta','INFERRED — amplify the paired ISPCR reference in the published 23-cycle program',S.PCR,'KAPAHIFIHotStartKB2500/1xbuffer/printed.3MdNTP/.2mMMgCl2/.4uMISPCR/1UulHotStartHiFi','SourcewholecDNAampliconpreparation',('ispcr',))
    clean('wta_clean','Source.6xAMPure/elute10ulTris10mMpH8')
    q=g.product('qubit_aliquot','SourceQubitanalyticalaliquot',K.QC);ret=g.product('after_qubit','SourceproductioncDNAstockafteranalyticalallocation',K.MOLECULAR);g.react('qubit','ActualsourceQubitallocation',S.SPLIT,((x,R.TEMPLATE),),(ret,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analyticalmaterialnotreturnedtoproduction.'));x=ret
    op('dilute','SourcecDNAdiluted1ngul',S.GENERIC,'Sourcediluent/volumeunassigned','Source1ngulcDNAstock')
    loaded=g.input('loaded_tn5a_stock','SourceTn5Apreparedloadedreagent; exact protein/adaptersstoichiometryandactiveloadinggeometryunassembled',K.MOLECULAR)
    tag_enzyme=g.product('loaded_tn5a_enzyme','EnzymecomponentofthesamepreloadedTn5Astock; not a separatefreeenzymeaddition',K.CATALYST)
    tag_adapter=g.product('loaded_tn5a_adapter','DNAadaptercomponentofthesamepreloadedTn5Astock; notnewfreeoligoaddition',K.ADAPTER,state=tn5_inventory(),chemical_state={'long':seq('me_long'),'short':seq('me_short'),'short_five_prime':'P','scope':'SourceTable2orderedinventory;completeactivetransposomegeometryunassembled'})
    g.react('tn5a_components','RepresentcontributingcomponentsoftheonepreloadedsourceTn5Astock; notphysicalseparationorassembly',S.GENERIC,((loaded,R.TEMPLATE),),(tag_enzyme,tag_adapter),changes_molecule=False)
    op('tag','SourceTn5A55C10min',S.TAGMENTATION,'SourceTn5A;exactactiveloadinggeometryunassembled','SourcefragmentedNexteraRead1-bearingcDNAmix;endo-gapsealedproductsunassembled',retained_inputs=((tag_adapter,R.STRUCTURAL),))
    op('stop','Source.2percentSDSquenchesTn5',S.QUENCHING,'SourceSDS','Sourcequenchedtagmentationmixture')
    clean('tag_clean','Source1xAMPure')
    op('index_pcr','INFERRED — amplify the paired P7xx/S5xx reference in the published 15-cycle program',S.PCR,'KAPAHIFIKK2602/1xbuffer/printed.3MdNTP/.2mMMgCl2/.2uMP7/.2uMS5/1UulHiFi','Sourceindexedfragmentlibrary',('p7','s5'))
    clean('index_clean','SourceAMPure,ratio/elutionunassigned')
    acquisition_source = 'Published PCL-seq PMC12401048, sequencing library construction, JATS line 199'
    novaseq = g.input('novaseq', 'Illumina NovaSeq at Novogene', K.CONDITION,
                      source=acquisition_source)
    lib = g.product('library','Recovered indexed PCL-seq library for sequencing',
                    K.LIBRARY, state=x.state, inferred=x.inferred)
    g.react('interface','Present recovered indexed cDNA for NovaSeq sequencing',S.GENERIC,
            ((x,R.TEMPLATE),(novaseq,R.CONDITION)),(lib,),changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope((novaseq.id,), acquisition_source)
    import seqprimers as sp
    g.sequence(lib,SequencingPlan(lib.state,(sp.NEXTERA['R1'],sp.TRUSEQ['R2']),
                                  acquisition='unspecified',limitation=READOUT))
    g.add_source_item(SourceItem('scope',AUTHORITY,'Wholeoligosverified;reactiongeometryandlinked-sourceauditincomplete.Noabsenceclaim.'))
    g.cover_source_item(SourceCoverage('scope','modelled','library'))
    g.declare_reviewed_scope(REVIEWED_INPUTS, AUTHORITY+' Selected actual molecular supplies and prepared-stock boundaries; unknown whole oligos remain unassembled.')
    g.declare_reviewed_scope(REVIEWED_OPERATIONS, AUTHORITY+' Actual selected physical preparation, allocations, QC and sequencing contribution; no assertion of complete occupied products or yield.')
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    primer_reference('wta');indexed,_=primer_reference('indexed');rt_binding()
    c('Conditional indexed reference preserves four distinct source identifiers',
      sorted({x.feature.id for x in indexed if x.feature}),
      ['pcl_p7_index','pcl_roi_sample','pcl_s5_index','pcl_umi'])
    c('RTconsumesproducedprimercomponent',[(i.material,i.role)for i in g.steps['rt'].inputs if i.role in {R.STRUCTURAL,R.SELF_PRIMER} and g.materials[i.material].kind==K.OLIGO],[('retained_rt_primer',R.STRUCTURAL)])
    c('RTstockintroducedonlybeforehybridization',sum(i.material=='rt_primer'for st in g.steps.values()for i in st.inputs),1)
    c('BlockprecedesROIillumination',g.steps['uncage'].inputs[0].material,'block_wash_kept')
    c('Formamideremovalbeforetissuelysis',g.steps['initial_release'].inputs[0].material,'formamide_kept')
    c('OvernightincubationdoesnotaddProteinaseKagain',[(i.material,i.role)for i in g.steps['overnight'].inputs if i.role==R.CATALYST],[])
    c('RinseDNAcomesfromsameresidualsection',g.steps['recover_slide_washes'].inputs[0].material,'residual_section')
    c('Remainingwashedslidephysicalfateexplicit',g.terminals['washed_slide'].disposition,Disposition.UNRESOLVED)
    c('SecondRTfollowsactualphysicalbeadwash',g.steps['second_rt_ts'].inputs[0].material,'capture_wash_kept')
    c('SecondreactionusesTSacceptornotnewRTprimer',(g.steps['second_rt_ts'].kind,[(i.material,i.role)for i in g.steps['second_rt_ts'].inputs if i.role in {R.STRUCTURAL,R.SELF_PRIMER} and g.materials[i.material].kind==K.OLIGO]),(S.TEMPLATE_SWITCHING,[('second_rt_ts_oligo_0',R.STRUCTURAL)]))
    c('SourceLinkerUandTpreserved',LINKER,'CGAAUGCUCUGGCCUCTCAAGCACGTGGAT')
    c('WholeBiotinadapter1sourceordering','/'+inventory('adapter1').strands['adapter1'].mod5+'/'+seq('adapter1'),SOURCE_ORDERINGS['adapter_ligate_oligo_1']['written'])
    c('WholeRT-PCsourceordering','/'+inventory('rt').strands['rt'].mod5+'/'+seq('rt'),'/PC linker/AGGCCAGAGCATTCGNNNNNNNVTTTTTTTTTTTTTTTTTTTTTTTTVN')
    c('WholeTSOsourceordering',seq('tso'),'AAGCAGTGGTATCAACGCAGAGTGAATGGG')
    c('WholeP7sourcepattern',seq('p7'),'CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT')
    c('WholeS5sourcepattern',seq('s5'),'AATGATACGGCGACCACCGAGATCTACACNNNNNNNNTCGTCGGCAGCGTC')
    c('Tn5 mosaic end adapter A, Table S2 p10',seq('me_long'),'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG')
    text=seq('tso');rnas=set(chemistry('tso')['rna_positions']);c('WholeRNAmodifiedTSOfixture',''.join(('r'+b)if i in rnas else b for i,b in enumerate(text)),'AAGCAGTGGTATCAACGCAGAGTGAATrGrGrG')
    short=tn5_inventory().strands['loaded_short'];c('Whole5PshortMEfixture','/PHO/'+''.join(seg.top for seg in short.segs)if short.mod5=='P'else 'wrongsourceend','/PHO/CTGTCTCTTATACACATCT')
    interface=local_adapter_interface()
    c('LocalinterfacesourceLinkerretainsliteralUandT',''.join(seg.top for seg in interface.strands['linker'].segs),'CGAAUGCUCUGGCCUCTCAAGCACGTGGAT')
    adapter=interface.strands['adapter'];c('WholelocalBiotinadapterordering','/'+adapter.mod5+'/'+''.join(seg.top for seg in adapter.segs),SOURCE_ORDERINGS['adapter_ligate_oligo_1']['written'])
    c('Localnicksourceendpolarities',[(e.owner,e.polarity,e.kind)for e in interface.ligation_ends],[('adapter','3-prime','splinted'),('substrate','5-prime','splinted')])
    c('KnownROIinterfacedoesnotclaimbackgroundgeometry',(g.steps['adapter_ligate'].geometry.availability,g.steps['block'].geometry.availability),('known','unavailable'))
    for key in ('rt','second_rt_ts','wta','index_pcr'):
        c('Actual same-supply enzyme and nucleotide functions consumed '+key,
          (g.steps[key+'_components'].inputs[0].material,[(i.material,i.role)for i in g.steps[key].inputs if i.material in {key+'_enzyme',key+'_nts'}]),
          (key+'_stock',[(key+'_enzyme',R.CATALYST),(key+'_nts',R.STRUCTURAL)]))
    c('Selected reviewed preparation passes normal publication gate',g.publication_problems(),[])
    g.input('unreviewed_addition','Regression-only unreviewed stock',K.CONDITION)
    c('New stock cannot auto-publish',any('unreviewed_addition' in p and 'source-inventory' in p for p in g.publication_problems()),True);c.report()


PAGE_FILE = 'pcl_seq.html'


def retained_route(graph, library_rows):
    opened = graph.materials['pc_wash_kept']
    workflow = Workflow(MolecularState('Illuminated, uncapped cDNA in the selected region',
                                       tuple(opened.state.rows())), track_graph=False)
    ligated = graph.materials['formamide_kept']
    workflow.react('Attach the selected region’s adapter', ligated.state.rows(),
                   name='Inferred biotin- and ROI-code-bearing cDNA class',
                   note='The adapter seals onto the exposed cDNA end. Its seven-base code is '
                        'separate from the seven-base UMI already introduced by the RT primer.')
    copied = graph.materials['second_rt_ts_product']
    workflow.react('Recover the biotin-bearing cDNA and add the opposite handle', copied.state.rows(),
                   name='Selected source-ended cDNA reference',
                   note='Biotin capture enriches the adapted molecules. Continued extension and '
                        'template switching supply the opposite amplification handle.')
    amplified = graph.materials['wta_clean_kept']
    workflow.react('Amplify the selected cDNA',
                   reference_scene(amplified.state, 'WTA').rows(),
                   name='Inferred amplified cDNA reference',
                   note='The representative cDNA retains the sample or ROI code and RT UMI.')
    workflow.react('Tagment, index and recover the library', library_rows,
                   name='Inferred indexed fragment retaining both inline identifiers',
                   note='The indexing primers add outer flow-cell and sample index regions. '
                        'The shown fragment represents the class retaining the original code and UMI.')
    return workflow_panel(workflow, cls='long')


def render_page():
    from page import head, info
    import seqprimers as sp
    from chemdraw import panel
    from protocol_graph import AnnotationSlot
    from protocol_views import WorkflowSection, assemble_page

    graph = protocol_graph().require_publishable()
    rows = reference_scene(graph.materials['library'].state, 'indexed').rows()
    parts = [
        head('PCL-seq'), '<main class="wrap" data-protocol-complete="true"><h1>PCL-seq</h1>',
        '<p>Assign a region of origin to endogenous transcript cDNA from fresh-frozen tissue. '
        '<a href="https://doi.org/10.1101/gr.279906.124">Published PCL-seq study</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec(
            'Sequencing output', None,
            'Transcript-derived cDNA with a seven-base RT UMI and separate seven-base sample/ROI codes',
            'include'),),
            'The lengths describe stored identifiers. The study does not report the NovaSeq read '
            'and index cycle settings.'),
        panel(rows, caption='Inferred indexed-fragment reference with inline UMI and ROI code. '
                            'The outer P7/S5 indexes are separate identifiers.'),
        '<p>INFERRED: Supplemental Figure 2B identifies the Tn5A end as the Nextera Read 1 side in its '
        'HiSeq 1500 illustration; the standard TruSeq Read 2 primer lands on the adapter Read 2 arm, '
        'next to the ROI/sample code and RT UMI. The fresh-frozen Methods name NovaSeq at Novogene '
        'without cycle settings.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>The initial RT primer supplies the UMI. Illumination uncaps cDNA in the selected '
        'region so it can acquire the biotin adapter and region code.</p>',
        retained_route(graph, rows),
        '<p>The published Methods print 0.3 M dNTPs in both amplification recipes and 50% '
        'dextran sulfate for primer hybridization. The executed formulations remain unresolved.</p>',
        '<details><summary>Full tissue preparation, selection and library workup</summary>',
        WorkflowSection('Complete molecular preparation'),
        '</details>',
        '<details><summary>Detailed fresh-frozen tissue reference</summary>',
        workflow_panel(walkthrough(graph), reference=True),
        '</details>',
        '<details><summary>Source oligos and conditional primer contacts</summary>',
        '<p>The RT primer’s separate V position and poly-T/VN anchor flank the UMI. '
        'The adapter contributes a sample or ROI code distinct from the final sequencing indexes.</p>',
    ]
    for name in ('rt', 'linker', 'block', 'adapter1', 'adapter2', 'tso', 'ispcr', 'p7', 's5'):
        parts.append(panel(inventory(name).rows(), caption='Source ' + name + ' order.'))
    parts.extend((
        panel(local_adapter_interface().rows(), caption='Local splinted contact between the adapter 3′ end '
                                                        'and the exposed cDNA 5′ phosphate.'),
        panel(primer_reference('wta')[1].rows(), caption='Inferred ISPCR primer contacts on the source-ended cDNA reference.'),
        panel(primer_reference('indexed')[1].rows(), caption='Inferred P7xx and S5xx contacts on the copied-end reference.'),
        panel(tn5_inventory().rows(), caption='DNA components of the preloaded source Tn5A stock.'),
        info('Complete occupied products, background blocking, initial tagmentation geometry, '
             'index values and read masks remain open. Table S2 does not state whether the '
             'linker U positions are ribo- or deoxyuridines.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<p class="research-notes"><a href="01_pcl-seq.html">Research notes</a></p></main>',
    ))
    return assemble_page(graph, parts, collapse_detail_views=True)

if __name__=='__main__':selftest()
