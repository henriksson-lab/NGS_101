"""Source-qualified private Nano-C partial model; DNA contacts, native RNA readout."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from protocol_model import molecule, role
from restriction import RestrictionEnzyme
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceCoverage,SourceItem,SequencingPlan
AUTHORITY='PublishedPMC10497529 main231–245/113–121/Fig3PDFp5; SI1actualFigS4p7; Data4MOESM7 originalXLSX A72/B75–B104. Closed3originals.'
LINKER='TTAGA'
SBFI='CCTGCAGG'
SBFI_CUT = RestrictionEnzyme('SbfI', SBFI, 6, 2)
SPACER='TTAGA'
T7='TAATACGACTCACTATAGGGAG'
UP='CTAGGGAGTAAAATACAACAAAGTTGTCAA'
DOWN='ATCGGCTAGAATTTGGCTACACAAACCAGT'
def probe_scene(side='up'):
    if side not in ('up','down'):raise ValueError('Select up/down source probe')
    s=Scene();s.strand('probe',[Segment('First T sourcebiotinylatedbase','T',note='Base biotinylation per Data4A72; terminal5linker chemistry unassigned'),Segment('remaininglinker',LINKER[1:]),Segment('SbfI recognition',SBFI),Segment('spacer',SPACER),Segment('T7 promoter',T7),Segment('30nttargetarm',UP if side=='up'else DOWN)])
    return s
def seq(sc):return ''.join(s.top for st in sc.strands.values()for s in st.segs)
def binding_scene(side='up'):
    s=probe_scene(side);arm=UP if side=='up'else DOWN
    s.anneal('target',[Segment('INFERRED complementary genomic interval',revcomp(arm),inferred=True)],to='probe',pair=('INFERRED complementary genomic interval','30nttargetarm'));return s
def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('Whole molecules unassembled','[unassembled]',placeholder=True)]);return s

def sbfi_product_references():
    """One local duplex cut with defined promoter and bead sides."""
    enzyme = SBFI_CUT
    upstream = Segment('biotin-side linker and site', LINKER + SBFI[:enzyme.bottom_cut],
                       inferred=True)
    promoter = Segment('site remnant and T7 promoter', SBFI[enzyme.top_cut:] + SPACER + T7,
                       inferred=True)
    target_arm = Segment('Representative upstream viewpoint arm (Data 4 B75)', UP, inferred=True)
    top_overhang = Segment('biotin-side 3′ overhang', enzyme.overhang, inferred=True)
    bottom_overhang = Segment('promoter-side 3′ overhang', revcomp(enzyme.overhang),
                              inferred=True)

    bead = Scene()
    bead.strand('linker', [upstream, top_overhang], label='INFERRED biotin-bearing side', mod3='OH')
    bead.anneal('linker complement',
                [Segment('linker complement', revcomp(upstream.top), inferred=True)],
                to='linker', pair=('linker complement', upstream.name), mod5='P')
    bead.overhang('linker', top_overhang.name, polarity=enzyme.end)
    bead.note('linker', 'The source linker begins with a biotinylated T.')

    released = Scene()
    released.strand('promoter', [promoter, target_arm],
                    label='INFERRED — promoter-bearing released DNA', mod5='P')
    released.anneal('promoter complement',
                    [*complement_segments([promoter, target_arm]),
                     bottom_overhang],
                    to='promoter', pair=(promoter.name + "'", promoter.name),
                    unpaired=(bottom_overhang.name,), mod3='OH')
    released.overhang('promoter complement', bottom_overhang.name, polarity=enzyme.end)
    released.note('promoter', 'The endogenous DNA continues beyond the local 3-prime edge.')
    return released, bead

RNA002_RTA_SOURCE = ('Oxford Nanopore SQK-RNA002 sequence-specific protocol, '
                     'Custom-ordered Reverse Transcription Adapter sequence')
RTA_A = 'GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC'
RTA_B_BODY = 'GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCC'


def rta_ligation_reference(rna_parts):
    """Vendor-scoped stem, poly(A) contact, and compatible receiving junction."""
    a_stem = Segment('RTA A stem', RTA_A[:20], inferred=True)
    b_stem = Segment('RTA B stem', RTA_B_BODY[-20:], inferred=True)
    poly_t = Segment('RTA B terminal dT tract', 'T' * 10, inferred=True)
    reference = Scene()
    reference.strand('RTA A', (a_stem, Segment('RTA A 3′ overhang (RMX ligation contact, inferred)', RTA_A[20:], inferred=True)),
                     mod5='P')
    reference.anneal('RTA B', (Segment('RTA B 5′ tail (probable tether site, inferred)', RTA_B_BODY[:-20], inferred=True),
                              b_stem, poly_t), to='RTA A', pair=(b_stem.name, a_stem.name),
                     unpaired=('RTA B 5′ tail (probable tether site, inferred)',))
    reference.anneal('IVT RNA', rna_parts, to='RTA B',
                     pair=(rna_parts[-1].name, poly_t.name), above=True, mod3='OH')
    _, rna_end = reference.strands['IVT RNA'].span(rna_parts[-1].name)
    donor_start, _ = reference.strands['RTA A'].span(a_stem.name)
    if rna_end != donor_start:
        raise ValueError('RNA002 RTA reference requires an adjacent ligation junction')
    reference.stack('IVT RNA', 'RTA A', 'RTA B')
    reference.ligation_end('RTA A', a_stem.name, kind='splinted', polarity='5-prime',
                           owner='adapter')
    reference.ligation_end('IVT RNA', rna_parts[-1].name, kind='splinted',
                           polarity='3-prime', owner='substrate')
    return reference


PAGE_FILE = 'nano-c.html'


def render_page():
    from page import head, info
    from protocol_views import render_annotations, SequencingReadout, SourceRead
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['native_rna_library']
    title = 'Nano-C — direct RNA library schematic'
    states = graph.materials
    route = Workflow(MolecularState('Released promoter-bearing chromatin contact DNA',
                                    tuple(states['ivt_aliquot_used'].state.rows())), track_graph=False)
    route.react('Transcribe the contact DNA with its viewpoint interval',
                states['ivt_product'].state.rows(), name='INFERRED — selected viewpoint-bearing RNA')
    route.react('Add a poly(A) tail to the RNA',
                states['poly_a_product'].state.rows(), name='Conditional poly(A)-tailed contact RNA')
    route.react('Attach the first adapter and copy the adjacent RNA for stabilization',
                states['kit_rt_product'].state.rows(), name='INFERRED — RNA002 adapter-bearing hybrid',
                note='RTA B remains associated from the same first-ligation preparation and primes the cDNA.')
    route.react('Attach the sequencing adapter and recover the loaded RNA library',
                states['native_rna_library'].state.rows(), name='Final direct-RNA sequencing material',
                note='The native RMX receiving strand and exact junction remain open.')
    return '\n'.join((
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p><a href="01_nano-c.html">Research notes</a></p>',
        '<h2>From released contact DNA to the direct-RNA library</h2>',
        workflow_panel(route),
        info('The first adapter contact uses the vendor RNA002 poly(A) reference, drawn as '
             'inferred. Native tail lengths remain open. INFERRED — the RTA A 3′ overhang is the '
             'contact needed to ligate the sequencing adapter (Smith et al. 2019), and the RTA B 5′ tail '
             'matches the tether-hybridisation site of ONT\'s patent adapters. ONT does not publish the '
             'RMX adapter strands, its motor or the sealed junction.'),
        SequencingReadout(
            'native_rna_library',
            note=('Read 1 is a variable-length direct RNA read. The viewpoint match identifies the '
                  'retained transcript, and the rest of the mapped sequence reports chromatin '
                  'contacts. Published Nano-C Methods identify RNA as the input to the pore.'),
            caption=('INFERRED — regional RNA002 library. RNA passes through the pore from 3′ to 5′ '
                     'and the basecalled read is displayed 5′ to 3′.'),
            reads=(SourceRead('Read 1', 'Variable', plan.read_uses['Read 1'], 'include'),),
        ).render(graph),
        '<details><summary>Study-specific RNA002 bead recovery</summary>',
        info('Nano-C Methods use 24 µL of beads and give 40 µL as the kit baseline. '
             'The checked RNA002 revR guide gives 16 µL; the study’s exact guide revision remains open. '
             'The diagram follows the study’s 24 µL allocation.'),
        '</details>',
        '<details><summary>Full chromatin contact and direct-RNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'native_rna_library')), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph('Nano-C Cas9/T7 capture and nativeRNA contact readout',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Actualsource15millioncells; DNAcontactsprimary, exactgenome/allelesunassigned',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(k,label,kind,**kw),role
    def op(k,label,ports=(),kind=S.MAGIC,product='Sourceheterogeneousmixture; wholeproducts/occupancy/offproductsunassembled',*,state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive sourceoperation; fulloccupiedmolecularstates andproductendclassesunassembled, noabsenceclaim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ports),(y,),**kw);x=y
    def clean(k,label):
        nonlocal x
        y=g.product(k+'_kept','Actualretainedfraction; molecularpurity/recoveryunassigned',K.MOLECULAR,state=x.state);w=g.product(k+'_waste','Actualremovedworkupfractions',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label)),(y,w));g.discard(w,'Actualphysicalworkup, notperfectspecificity');x=y
    def components(k,label,spec,prepared=False):
        stock=g.input(k,label,K.MOLECULAR);out=[];ports=[]
        for suffix,kind,role,text in spec:
            m=g.product(k+'_'+suffix,text,kind);out.append(m);ports.append((m,role))
        g.react(k+'_components','Represent co-present components of actual prepared stock' if prepared else 'Inventory decomposition only; packaging/numberofstocks/additionschedule unassigned',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ports)
    def allocate(k,label,remainder):
        nonlocal x
        y=g.product(k+'_used',label,K.MOLECULAR,state=x.state);r=g.product(k+'_rest',remainder,K.MOLECULAR,state=x.state)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));x=y
    host_prep_source = 'Published Nano-C Methods, in situ 3C preparation (PMC10497529, line 231)'
    op('fix', 'Fix the host chromatin with formaldehyde',
       (inp('fix_reagent', 'Source 2% formaldehyde'),), kind=S.CROSS_LINKING,
       product='Fixed host-cell chromatin before quenching', source=host_prep_source)
    op('quench_fixation', 'Add glycine to quench fixation before lysis',
       (inp('fix_quench_glycine', 'Source glycine, 0.125 M final'),), kind=S.QUENCHING,
       product='Quenched fixed cells carried into the two lysis incubations',
       source=host_prep_source)
    g.declare_reviewed_scope(('fix_quench_glycine', 'quench_fixation'), host_prep_source)
    clean('lyse','Source2xlysis20minice:10mMTris8/10mMNaCl/.2percentNP40/proteaseinhibitors; actualfractionsunassigned')
    op('sds','Source.5percentSDS62C10min/1percentTritonquench',(inp('sds_supplies','ActualSDS/Tritonchemicalsupplies; packagingunassigned',K.MOLECULAR,R.STRUCTURAL),))
    op('nla_first','SourceNlaIII400U37C4h',(inp('nla_first_stock','Actualfirst400UNlaIII',K.CATALYST,R.CATALYST),))
    op('nla_second','Sourceanother400UNlaIII37Covernight/62C20mininactivation',(inp('nla_second_stock','Actualsecond400UNlaIIIaddition',K.CATALYST,R.CATALYST),))
    op('proximity_ligate','Source5ulHC-T4ligase/1xbuffer/1percentTriton/10ugulBSAasprinted/16C4h',(inp('t4_ligase','Actual5ulHC-T4DNA ligase',K.CATALYST,R.CATALYST),inp('ligation_buffer','Actual1xligationbuffer/Triton'),inp('ligation_bsa','ActualBSA molecularadditiveatprinted10ugul; stockvolume/packagingunassigned, samerecipe notduplicateaddition',K.MOLECULAR,R.STRUCTURAL)))
    op('de_crosslink','Source50ulproteinaseK65Covernight',(inp('proteinase','Actual50ulproteinaseK',K.CATALYST,R.CATALYST),))
    clean('dna_recover','Sourcephenol-chloroform-IAA/ethanol3CDNArecovery')
    allocate('dna_aliquot','Actual20ug3CDNAcuttinginput','Untransferred3CDNAstock; quantity/fateunassigned')
    guides=g.input('guide_pool','ActualpreparedgRNApanel; each3300ng, selectedmembers/scaffoldwholeRNAunassembled; productionoutsidegraph',K.OLIGO)
    cas=g.input('cas9','ActualCas9V3,33pmolperguide',K.MOLECULAR)
    complex_=g.product('rnp','ActualgRNA-Cas9complexmixture; freecomponents/offtargetbindingunassigned',K.CATALYST)
    g.react('rnp_assemble','Source25ulNEBuffer3.1RT10min; Methods<=12gRNA recommendation',S.BINDING,((guides,R.TEMPLATE),(cas,R.STRUCTURAL),inp('rnp_buffer','ActualNEBuffer3.1/25ultotal')),(complex_,))
    op('cas_cut','Source20ugDNA+RNP/waterto250ul37Covernight/65C30min',((complex_,R.CATALYST),inp('cas_conditions','Actualcuttingtemperature/waterallocation; wholesiteendsunassembled')))
    op('rnase','Source1250URNaseIf37C45min/70C20min',(inp('rnase_stock','Actual1250URNaseIf',K.CATALYST,R.CATALYST),))
    clean('cut_clean','Source1xAMPure/elute55ulwater')
    allocate('repair_aliquot','Actual53.5ulcutDNAforrepair','Nominal1.5ulof55uleluatenottransferred; fateunassigned')
    op('repair','Source53.5DNA+6.5FFPEbuffer+2FFPERepairMix20C15min',(inp('repair_mix','Actual2ulNEBNextFFPERepairMix; compositionunassembled',K.MOLECULAR,R.STRUCTURAL),inp('repair_buffer','Actual6.5ulFFPERepairBuffer')))
    clean('repair_clean','Source3xAMPure; elutionvolumeunassigned')
    allocate('extension_aliquot','Actual28.5ulrepairedDNA','Untransferredrepairedstock; total/remainderamountunassigned')
    ps=g.input('probe_mix','Actual10ulbiotinT7probe mix:.25ul40uMeach/water; actualselectedpanelunassigned',K.MOLECULAR)
    pu=g.product('probe_up','Data4B75representativeupstreamcomponent; notassertedwholepanel',K.OLIGO,state=probe_scene('up'),chemical_state={'biotin':'FirstnucleotideT biotinylated perA72, exactlinkageunassigned'})
    pd=g.product('probe_down','Data4B76representativedownstreamcomponent; notassertedwholepanel',K.OLIGO,state=probe_scene('down'),chemical_state={'biotin':'FirstnucleotideT biotinylated perA72, exactlinkageunassigned'})
    po=g.product('other_probes','Actualpanelmembership/otherprobecomponentsunassembled; representativepairisnotassertedcompletepanel',K.MOLECULAR)
    g.react('probe_components','Representknownsourceprobecomponentclassesofoneactual10ulmix; chosenpanelunassigned',S.GENERIC,((ps,R.TEMPLATE),),(pu,pd,po),changes_molecule=False)
    op('probe_extend','Source28.5DNA+10probe-mix+10buffer+1dNTP+1OneTaq=printed50.5ul;95C8min/cool1Cper15sto65/68C5min/4C',((pu,R.STRUCTURAL),(pd,R.STRUCTURAL),(po,R.STRUCTURAL),inp('onetaq','Actual1ulOneTaq',K.CATALYST,R.CATALYST),inp('extension_nts','Actual1ul10mMdNTP',K.MOLECULAR,R.STRUCTURAL),inp('extension_buffer','Actual10ul5xOneTaqbuffer')),product='Sourcepartiallydouble-strandedbiotinT7fused3CDNA plusresidualprobes/unextended/offtargetclasses; wholeproductsunassembled')
    op('dilute','Sourcediluteto200ulwater',kind=S.GENERIC,ports=(inp('dilution_water','Actualwateradditionto200ul'),))
    stock = g.input('bead_stock', 'MyOne Streptavidin C1 beads, 5 µL per probe', K.MOLECULAR)
    washed_stock = g.product('washed_bead_stock', 'Manufacturer-washed C1 beads', K.MOLECULAR)
    prep_waste = g.product('bead_prewash_waste', 'Separated prewash fractions', K.WASTE)
    g.react('bead_prewash', 'Wash C1 bead stock as directed by the manufacturer', S.CLEANUP,
            ((stock, R.TEMPLATE),), (washed_stock, prep_waste))
    g.discard(prep_waste, 'Separated reagent prewash fractions.')
    beads = g.product('beads', 'Prepared C1 bead suspension', K.SELECTION)
    g.react('prepare_beads', 'Resuspend washed beads in 200 µL Binding & Wash buffer', S.GENERIC,
            ((washed_stock, R.TEMPLATE),
             inp('capture_buffer', '10 mM Tris pH 7, 1 mM EDTA, 2 M NaCl')),
            (beads,), changes_molecule=False)
    bound = g.product('captured', 'C1-bound biotin-containing DNA and probe material', K.MOLECULAR)
    flow = g.product('capture_flow', 'Nonretained capture fraction', K.MOLECULAR)
    g.react('capture', 'Incubate the DNA and prepared beads for 30 min at room temperature',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)), (bound, flow))
    g.mark_terminal(Terminal(flow.id, Disposition.UNRESOLVED, 'Later fate of the nonretained fraction is unresolved.'))
    x = bound
    clean('binding_wash', 'Wash the captured beads three times with 200 µL 1× Binding & Wash buffer')
    clean('bead_wash', 'Wash with water and CutSmart buffer for 20 min at 37 °C')
    released_view, bead_view = sbfi_product_references()
    released = g.product('released_dna', 'Released promoter-bearing 3C DNA mixture',
                         K.MOLECULAR, state=released_view, inferred=True)
    residual = g.product('residual_beads', 'Residual beads with biotin-linked fragments',
                         K.MOLECULAR, state=bead_view, inferred=True)
    g.react('sbfi_release', 'INFERRED local ends — release promoter-bearing DNA by SbfI digestion',
            S.DIGESTION, ((x, R.TEMPLATE), inp('sbfi', 'Actual20USbfI', K.CATALYST, R.CATALYST),
                          inp('sbfi_conditions', '43 µL nuclease-free water and 5 µL CutSmart buffer, 37 °C for 20 min')),
            (released, residual),
            reason='The source probe order leaves biotin and the T7 promoter on opposing sides '
                   'of the cut. The inferred local duplex models cleavage at the intended site.')
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Residual bead material does not feed IVT.'))
    g.declare_reviewed_scope(('sbfi_release', 'sbfi', 'sbfi_conditions'),
                            'Nano-C Methods, Site-specific addition and capture; NEB SbfI cut coordinates')
    x = released
    clean('released_clean','Source1xAMPure/elute11ulwater')
    allocate('ivt_aliquot','Actual10ulreleasedDNAforIVT','Nominal1ulof11uleluateuntransferred; fateunassigned')
    ivt_components=components('ivt_mix','Actual3ulT7EnzymeMix, ONEpreparedstock',[
        ('polymerase',K.CATALYST,R.CATALYST,'PositiveT7polymerasecatalystclasscopresentinactual3ulmix; doseunassigned'),
        ('other',K.MOLECULAR,R.STRUCTURAL,'OthercopresentT7EnzymeMixcomponentsunassembled, notfreshadditions')],prepared=True)
    released_arm = x.state.strands['promoter'].segs[-1]
    viewpoint_rna = Segment('Copied upstream viewpoint interval', released_arm.top.replace('T', 'U'),
                            inferred=True,
                            note='Shared interval downstream of the T7 start on the B75 branch')
    contact_region = Segment('RNA transcribed from the contact DNA', 'X' * 24, placeholder=True,
                             note='Regional width is schematic; native RNA sequence and ends remain open')
    transcript = (viewpoint_rna, contact_region)
    ivt_view = molecule('INFERRED — regional B75-bearing contact RNA', transcript)
    ivt_view.note('molecule', 'The upstream transcript edge and exact T7 start register are outside this regional view.')
    op('ivt','Source10DNA+15twoXT7RiboMAXbuffer+3enzymeMix+2betaine+1inhibitor=31ul/37C60min',ivt_components+(inp('ivt_buffer','Actual15ul2xT7RiboMAXbuffer; stockNTcompositionunassembled',K.MOLECULAR,R.STRUCTURAL),inp('ivt_conditions','Actual2ul5Mbetaine/1ulSUPERaseIn')),product='ActualIVTRNAreportsofDNAcontacts pluscopresentDNA/reagents/offproducts; completeRNAstarts/lengths/yieldunassembled',
       state=ivt_view)
    rna_parts = [*transcript,
                 Segment('Selected 3′ poly(A) interval', 'A' * 10, inferred=True)]
    tailing_supplies = components('tailing_supplies', 'Actual AM1350 poly(A) tailing kit', [
        ('polymerase', K.CATALYST, R.CATALYST, 'Poly(A)-adding enzyme from the named kit'),
        ('nucleotides', K.MOLECULAR, R.STRUCTURAL, 'Adenylate donor from the named kit'),
    ])
    op('poly_a','INFERRED — representative tail from the source poly(A) reaction',
       tailing_supplies,
       kind=S.TAILING, source='Nano-C published Methods, IVT and direct-RNA sequencing (PMC10497529)',
       product='SourcepolyAtail-bearingIVTRNApopulation pluscopresenttemplates/reagents/failedproducts; exacttailunassigned',
       state=molecule('Selected poly(A)-tailed IVT RNA', rna_parts))
    clean('rna_clean','Source100ulRNACleanXP/elute12ulwater')
    qc=g.product('rna_qc','ActualQubitRNAHSQCaliquot; volumeunassigned',K.QC,state=x.state);prod=g.product('rna_production','RemainingactualRNAproductionstock; volumeunassigned',K.MOLECULAR,state=x.state)
    g.react('rna_qc_split','SeparateactualQubitQCfromproduction',S.SPLIT,((x,R.TEMPLATE),),(qc,prod));g.mark_terminal(Terminal(qc.id,Disposition.QC,'ActualQubitRNAHS'));x=prod
    first_supplies=components('rna002_first','ActualhistoricalRNA002firstligation reagentinventory; packagingunassigned',[
        ('adaptor',K.OLIGO,R.STRUCTURAL,'Sourceknownfirstadaptoroligoclass; wholebody/modifications/strandsunassembled'),
        ('ligase',K.CATALYST,R.CATALYST,'T4 DNA ligase in the RNA002 guide; study lot and dose unassigned'),
        ('other',K.MOLECULAR,R.STRUCTURAL,'Remaining actual first-ligation reagents')])
    primer_reference = rta_ligation_reference(rna_parts)
    a_parts = primer_reference.strands['RTA A'].segs
    b_parts = primer_reference.strands['RTA B'].segs
    rta_parts = [*rna_parts, *a_parts]
    rta_sealed = Scene()
    rta_sealed.strand('RNA', rta_parts, label='INFERRED — reference RNA–RTA A junction')
    rta_sealed.anneal('RTA B', b_parts, to='RNA', pair=(b_parts[1].name, a_parts[0].name),
                      unpaired=(b_parts[0].name,), label='Vendor RTA B splint and RT primer')
    rta_sealed.junction('RNA', rna_parts[-1].name, a_parts[0].name,
                       'RNA 3′ hydroxyl to RTA A 5′ phosphate')
    op('kit_first_ligation','INFERRED — RNA002 RTA contact and first seal during the 15-minute ligation',first_supplies,
       kind=S.LIGATION, geometry=AdapterLigationGeometry.known(
           'splinted', primer_reference,
           statement=RNA002_RTA_SOURCE + '. The study uses polyadenylated RNA and RNA002. '
                     'The shown tail width and kit revision are unassigned to the study.'),
       state=rta_sealed)
    rta_b = g.product('copresent_rta_b', 'RTA B priming strand already in the first ligation mixture',
                      K.OLIGO, state=molecule('Conditional RTA B oligo', b_parts),
                      inferred=True, source=RNA002_RTA_SOURCE)
    rt_input = g.product('rna002_rt_input', 'RNA–RTA preparation with its primer already associated',
                         K.MOLECULAR, state=x.state)
    g.react('retain_rta_primer', 'INFERRED — identify the RTA B priming component in the same mixture',
            S.GENERIC, ((x, R.TEMPLATE),), (rt_input, rta_b),
            changes_molecule=False, source=RNA002_RTA_SOURCE)
    x = rt_input
    rt_supplies=components('rna002_rt','ActualhistoricalRNA002RTreagentinventory; packagingunassigned',[
        ('enzyme',K.CATALYST,R.CATALYST,'PositiveRTenzymeclass; actualidentity/doseunassembled'),
        ('nts',K.MOLECULAR,R.STRUCTURAL,'PositivecopresentRTnucleotideclass; dose/stockoriginunassembled, notextraaddition'),
        ('other',K.MOLECULAR,R.STRUCTURAL,'RemainingactualRTsupplies; identities/dosesunassembled')])
    def retained_hybrid():
        view = Scene()
        view.strand('RNA', rta_parts, label='Native RNA with the RTA-associated region')
        copied = Segment('Selected stabilizing cDNA interval', 'X' * len(contact_region),
                         placeholder=True, inferred=True)
        view.anneal('cDNA', (*b_parts, copied), to='RNA',
                    pair=(b_parts[-1].name, rna_parts[-1].name), unpaired=(b_parts[0].name,),
                    label='INFERRED — extended RTA B opposite the RNA')
        view.note('cDNA', 'The copied region is a local view. Its complete span and native endpoints remain open.')
        return view

    hybrid = retained_hybrid()
    op('kit_rt','SourceRNA002RT50C30minplus1ulSUPERaseIn',rt_supplies+((rta_b, R.STRUCTURAL), inp('rt_inhibitor','Actualadditional1ulSUPERaseIn')),
       kind=S.REVERSE_TRANSCRIPTION,
       product='NativeRNAwithstabilizingcDNA/reagents/uncopiedclasses; RNAremainsporesubstrate, wholeduplexunassembled',
       state=hybrid)
    clean('kit_rt_cleanup', 'INFERRED — recover the hybrid with RNAClean XP before RMX ligation')
    second_supplies=components('rna002_second','ActualhistoricalRNA002secondligation reagentinventory; packagingunassigned',[
        ('adaptor',K.OLIGO,R.STRUCTURAL,'RNA002 RMX sequencing adapter reference; study stock preparation and adapter strands remain unassigned'),
        ('ligase',K.CATALYST,R.CATALYST,'T4 DNA ligase in the RNA002 guide; study lot and dose unassigned'),
        ('other',K.MOLECULAR,R.STRUCTURAL,'Remaining actual second-ligation reagents')])
    motor = deepcopy(x.state)
    motor.note('RNA', 'The source adds the RMX sequencing adapter to this recovered hybrid. '
               'The receiving strand and exact sealed junction remain open.')
    op('kit_second_ligation','Ligate the RNA002 sequencing adapter for 15 minutes',second_supplies,
       kind=S.LIGATION, geometry=AdapterLigationGeometry.unavailable(
           'The RNA002 guide applies RMX to the recovered RNA–cDNA preparation. '
           'Native adapter strands and the sealed junction remain unassigned.', x.state),
       state=motor)
    cleanup_source = 'Nano-C published Methods line 245; ONT RNA002 DRS_9080 v2 revR (14 Aug 2019), steps 24–32'
    clean('kit_bead_retain', 'Retain the library on the study’s 24 µL RNAClean XP beads')
    clean('kit_bead_wash', 'INFERRED kit reference — wash the library-bearing beads with WSB')
    clean('kit_cleanup', 'INFERRED kit reference — collect the RNA002 library in ELB')
    g.declare_reviewed_scope(
        ('kit_bead_retain_conditions', 'kit_bead_retain', 'kit_bead_wash_conditions',
         'kit_bead_wash', 'kit_cleanup_conditions', 'kit_cleanup'), cleanup_source,
    )
    lib = g.product('native_rna_library', 'Nano-C direct-RNA library at acquisition',
                    K.LIBRARY, state=x.state)
    flowcell_source = 'Published Nano-C Methods, Direct-RNA sequencing, PMC10497529 line 245'
    flowcell = g.input('minion_flowcell', 'FLO-MIN106 flow cell with R9 chemistry',
                       K.CONDITION, source=flowcell_source)
    device = g.input('minion', 'MinION (MK 2.0) with MinKNOW',
                     K.CONDITION, source=flowcell_source)
    duration = g.input('minion_run_duration', 'Reported 48–72-hour acquisition window',
                       K.CONDITION, source=flowcell_source)
    g.react('load', 'Submit the Nano-C RNA library for direct-RNA sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (flowcell, R.CONDITION),
                        (device, R.CONDITION), (duration, R.CONDITION)), (lib,),
            changes_molecule=False, source=flowcell_source)
    g.annotate(DetailView(
        'load', 'INFERRED — regional RNA002 hybrid retained for acquisition',
        'This view follows the RMX-associated RNA through bead cleanup to sequencing submission. '
        'The copied cDNA span, actual adapter receiving strand and sealed bond remain open.',
        state=x.state))
    g.declare_reviewed_scope((flowcell.id, device.id, duration.id, 'load', lib.id), flowcell_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Find viewpoint-containing reads and align the RNA-derived '
                            'contact sequences to the mouse genome.'},
        limitation='The published Methods specify MinION R9 direct RNA acquisition. ENA '
                   'PRJEB44135 lists the Nano-C libraries as single-read MinION runs. '
                   'For example, the LC8 run ERR5758138 provides a submitted LC8.tar.gz '
                   'archive and no standalone ENA FASTQ. A separate set of Illumina '
                   'runs in the same project represents other assays. SRA labels the '
                   'MinION library source as genomic. The Methods identify '
                   'RNA transcribed in vitro from captured DNA as the sequenced substrate. '
                   'After Guppy basecalling and quality filtering, the authors converted RNA '
                   'read strings for computational alignment. They first identified viewpoint '
                   'matches, then aligned the retained reads to the mouse reference genome. '
                   'Historical RNA002 adapter strands and native read entry remain unresolved.',
    ))
    g.declare_reviewed_scope(
        ('cells', 'fix_reagent', 'fix', 'lyse_conditions', 'lyse', 'sds_supplies', 'sds',
         'nla_first_stock', 'nla_first', 'nla_second_stock', 'nla_second', 't4_ligase',
         'ligation_buffer', 'ligation_bsa', 'proximity_ligate', 'proteinase', 'de_crosslink',
         'dna_recover_conditions', 'dna_recover'),
        'Published Nano-C, PMC10497529 line 231, in-situ 3C preparation of host chromatin.')
    g.declare_reviewed_scope(
        ('dna_aliquot', 'guide_pool', 'cas9', 'rnp_buffer', 'rnp_assemble', 'cas_conditions',
         'cas_cut', 'rnase_stock', 'rnase', 'cut_clean_conditions', 'cut_clean',
         'repair_aliquot', 'repair_mix', 'repair_buffer', 'repair', 'repair_clean_conditions',
         'repair_clean'),
        'Published Nano-C, PMC10497529 line 237, purified host 3C library viewpoint digestion '
        'and workup. Exact occupied ends remain open.')
    g.declare_reviewed_scope(
        ('extension_aliquot', 'probe_mix', 'probe_components', 'extension_buffer', 'extension_nts',
         'onetaq', 'probe_extend', 'dilution_water', 'dilute'),
        'Published Nano-C, PMC10497529 line 239 and Supplementary Data 4, '
        'probe extension in the host 3C library; full active panel remains open.')
    g.declare_reviewed_scope(
        ('bead_stock', 'bead_prewash', 'capture_buffer', 'prepare_beads', 'capture',
         'binding_wash_conditions', 'binding_wash', 'bead_wash_conditions', 'bead_wash',
         'released_clean_conditions', 'released_clean'),
        'Published Nano-C, PMC10497529 line 241, streptavidin recovery, washes and released-library cleanup.')
    g.declare_reviewed_scope(
        ('ivt_aliquot', 'ivt_mix', 'ivt_mix_components', 'ivt_buffer', 'ivt_conditions', 'ivt',
         'tailing_supplies', 'tailing_supplies_components', 'poly_a',
         'rna_clean_conditions', 'rna_clean', 'rna_qc_split'),
        'Published Nano-C, PMC10497529 line 243, reported T7 reaction, poly(A) treatment '
        'and RNA cleanup/Qubit measurement. Proprietary formulations remain open.')
    g.declare_reviewed_scope(
        ('kit_first_ligation', 'rt_inhibitor', 'kit_rt', 'kit_second_ligation'),
        'Published Nano-C, PMC10497529 line 245, SQK-RNA002 operations and study-specific '
        'timing/inhibitor changes. Exact adapter stock and ligation occupancy remain open.')
    g.declare_reviewed_scope(
        ('rna002_first', 'rna002_first_components', 'retain_rta_primer',
         'rna002_rt', 'rna002_rt_components', 'kit_rt_cleanup',
         'kit_rt_cleanup_conditions', 'rna002_second', 'rna002_second_components'),
        'Nano-C published Methods line 245; ONT DRS_9080 v2 revR (14 Aug 2019), '
        'pp. 6–8, RTA ligation, RT-mixture addition, hybrid recovery and RMX ligation. '
        'Scope covers reference stock contributions and the carry-through of the first '
        'adapter-associated preparation. The exact study guide revision remains open.')
    g.add_source_item(SourceItem('probe_modification','Data4A72 firstbasebiotinylated; B75/B76wholeprobes/T7/SbfI/targetarmsknown.','No5primebiotinlinkerchemistryinvented. binding_scene inferredtargetdefault; The local inferred SbfI ends are separate from unresolved whole DNA products and distal termini.'))
    g.add_source_item(SourceItem('source_quantities','Main231printedBSA10ugul;239recipe50.5ul;243IVT31ul.','Retainactualvalueswithoutnormalizingorpublicationerrorclaim.55→53.5,11→10and28.5fromunknownrepairedstockexplicit.'))
    g.cover_source_item(SourceCoverage('probe_modification', 'modelled', 'probe_components',
                                      'The supplied source-written probes retain the documented first-base biotin modification.'))
    g.cover_source_item(SourceCoverage('source_quantities', 'modelled', 'extension_aliquot',
                                      'The graph retains the printed BSA concentration, extension and IVT recipes, and the separately reported allocations.'))
    g.add_source_item(SourceItem(
        'rna002_native_contacts', 'Study-specific RNA002 running adapter and native occupancy',
        'Published Nano-C Methods line 245 and historical ONT DRS_9080 v2 revR pp. 6–8. '
        'The reference assigns the RTA poly(A) side, leaving the study kit revision, '
        'receiving strand and sealed native RMX contact open.'))
    g.cover_source_item(SourceCoverage(
        'rna002_native_contacts', 'modelled', 'kit_second_ligation',
        'Reviewed 2026-12-20 against published Nano-C Methods line 245 and ONT DRS_9080 v2 revR '
        'pp. 6–8. SQK-RNA002 is standard, unmodified Oxford Nanopore direct-RNA chemistry: under '
        'the 2026-12-20 vendor-chemistry rule the RTA contact is drawn as an inferred vendor '
        'reference with the kit named and no exact study-era guide revision is required. The '
        'RMX sequencing adapter strands are not disclosed by the vendor; the graph keeps that '
        'ligation as an explicit unavailable-geometry state rather than inventing a junction.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();p=sources_root()/HERE.parent.name/'s41467-023-41265-y_supp_41467_2023_41265_MOESM7_ESM.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-023-41265-y')):
        t=p.read_text();c('Wholeupstreamsourceprobe',('Upstream probe: '+seq(probe_scene('up')))in t,True);c('Wholedownstreamsourceprobe',('Downstream probe: '+seq(probe_scene('down')))in t,True);c('Actualfirstbasebiotin','The first base in each probe is biotinylated'in t,True)
    for side in ('up','down'):
        sc=binding_scene(side);c('Conditionaltarget '+side,sc.strands['target'].segs[0].inferred,True)
    try:probe_scene('arbitrary');bad=False
    except ValueError:bad=True
    c('Rejectunknownprobeside',bad,True)
    c('SecondNlaIIIisfreshaddition',g.steps['nla_second'].inputs[1].material,'nla_second_stock')
    c('RNaseafterCas9',g.steps['rnase'].inputs[0].material,'cas_cut_product')
    c('Repairuses53.5aliquot',g.steps['repair'].inputs[0].material,'repair_aliquot_used')
    c('Cutstock1.5notwaste',g.terminals['repair_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    c('Extensionuses28.5aliquot',g.steps['probe_extend'].inputs[0].material,'extension_aliquot_used')
    c('Releaseuseswashedbeadfraction',g.steps['sbfi_release'].inputs[0].material,'bead_wash_kept')
    c('ResidualbeadsnotIVT',g.terminals['residual_beads'].disposition,Disposition.UNRESOLVED)
    c('IVTuses10of11',g.steps['ivt'].inputs[0].material,'ivt_aliquot_used')
    c('Viewpoint arm is retained during release and copied to RNA in the native library',
      (g.materials['ivt_aliquot_used'].state.strands['promoter'].segs[-1].top,
       g.materials['native_rna_library'].state.strands['RNA'].segs[0].top),
      (UP, UP.replace('T', 'U')))
    c('RNAQCseparate',g.terminals['rna_qc'].disposition,Disposition.QC)
    c('RT uses the first ligation preparation and its co-present adapter primer',
      (g.steps['retain_rta_primer'].inputs[0].material, g.steps['kit_rt'].inputs[0].material),
      ('kit_first_ligation_product', 'rna002_rt_input'))
    c('Second ligation uses the recovered RT preparation',g.steps['kit_second_ligation'].inputs[0].material,'kit_rt_cleanup_kept')
    adapter = g.materials['kit_first_ligation_product'].state.strands['RTA B']
    stabilizer = g.materials['native_rna_library'].state.strands['cDNA']
    c('RT preserves the complete regional RNA002 B strand and extends its 3′ end',
      (tuple(stabilizer.segs[:-1]), stabilizer.segs[-1].name),
      (tuple(adapter.segs), 'Selected stabilizing cDNA interval'))
    c('OnlynativeRNAproductionsequence',set(g.sequencing),{'native_rna_library'})
    c('NoPCRinvented',all(s.kind!=S.PCR for s in g.steps.values()),True)
    c('T7enzymefromsame3ulmix',g.steps['ivt_mix_components'].inputs[0].material,'ivt_mix')
    c('Firstadaptorclassisexplicit',g.materials['rna002_first_adaptor'].kind,K.OLIGO)
    c('Secondadaptorclassisexplicit',g.materials['rna002_second_adaptor'].kind,K.OLIGO)
    c('BSAismolecular',g.materials['ligation_bsa'].kind,K.MOLECULAR)
    c('Wholeproductsunassembled',g.materials['probe_extend_product'].state,None)
    c('Reviewed graph is publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
