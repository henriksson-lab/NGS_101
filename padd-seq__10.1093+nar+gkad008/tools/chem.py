"""Private source-owned PolII/CPD PADD-seq preparation, selected detailed SI route."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, Workflow, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import NEBNEXT_ARM_READ2, TRUSEQ_READ1, TRUSEQ_READ2
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
TITLE='PADD-seq selected PolII/CPD route with NVP-2'
AUTHORITY='Published PMC10085696 main91–115/129; published SI TableS1 originalp2 and SupplementaryProtocol160–413, PCRtableoriginalp16 viewed; two originals. H3K9ac/cisplatin and Input/ChIP-seq controls separate.'
AD1T=NEBNEXT_ARM_READ2+'A'
AD1B='NNNNNGACTGGTTCCAATTGAAAGTGCTCTTCCGATCT'
O3P=revcomp(NEBNEXT_ARM_READ2)
AD2T=revcomp(TRUSEQ_READ1)
AD2B=TRUSEQ_READ1+'NNNNN'
RAW={'ad1t':'/5Phos/'+AD1T+'/3SpC3/','ad1b':AD1B[:-1]+'*'+AD1B[-1],'o3p':O3P,'ad2t':'/5Phos/'+AD2T+'/3SpC3/','ad2b':AD2B+'/3SpC3/'}
def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[source whole product geometry unassembled]',placeholder=True)]);return sc
def inventory(name):
    seq={'ad1t':AD1T,'ad1b':AD1B,'o3p':O3P,'ad2t':AD2T,'ad2b':AD2B}[name]
    sc=Scene();parts=[Segment('random splint window','N'*5,placeholder=True),Segment('fixed adapter',seq[5:])]if name=='ad1b'else([Segment('fixed adapter',seq[:-5]),Segment('random splint window','N'*5,placeholder=True)]if name=='ad2b'else[Segment('source ordering',seq)])
    sc.strand('oligo',parts,mod5='P'if name in{'ad1t','ad2t'}else'',mod3='C3 spacer'if name in{'ad1t','ad2t','ad2b'}else'');return sc
def adapter_scene(number):
    sc=Scene()
    if number==1:
        n=14
        if AD1T[:n]!=revcomp(AD1B[23:37]):raise ValueError('Source Ad1 terminal stem mismatch')
        sc.strand('top',[Segment('Ad1 stem top',AD1T[:n]),Segment('Ad1 top fork',AD1T[n:])],mod5='P',mod3='C3 spacer')
        sc.anneal('bottom',[Segment('Ad1 random5','N'*5,placeholder=True),Segment('Ad1 bottom fork',AD1B[5:23]),Segment('Ad1 stem bottom',AD1B[23:37]),Segment('Ad1 terminal T',AD1B[-1:])],to='top',pair=('Ad1 stem bottom','Ad1 stem top'),unpaired=('Ad1 random5','Ad1 bottom fork'))
        sc.overhang('bottom','Ad1 terminal T',polarity='3-prime',owner='adapter',text='Computed source Ad1 3primeT; source DNA dA-tailing known')
    else:
        sc.strand('top',[Segment('Ad2 paired donor',AD2T)],mod5='P',mod3='C3 spacer')
        sc.anneal('bottom',[Segment('Ad2 paired splint',TRUSEQ_READ1),Segment('Ad2 random splint','N'*5,placeholder=True)],to='top',pair=('Ad2 paired splint','Ad2 paired donor'),mod3='C3 spacer')
        sc.ligation_end('top','Ad2 paired donor',kind='splinted',polarity='5-prime',owner='adapter')
        sc.note('top','Source random5nt splint pool contacts an unassigned extension-product terminus; no exact occupied splint/substrate junction or UMI meaning asserted.')
    return sc
def ad1_geometry(substrate):
    scene = adapter_scene(1)
    source_tail = substrate.strands["top"].segs[-1]
    scene.anneal("source_dna_3a", [
        Segment("sourceDNAunknownbody", "[source fragment body unassigned]", placeholder=True),
        source_tail,
    ], to="bottom", pair=(source_tail.name, "Ad1 terminal T"), unpaired=("sourceDNAunknownbody",))
    donor, = scene.overhangs
    recipient = next(end for end in substrate.overhangs if end.strand == "top")
    scene.note("source_dna_3a", "Only the source dA-tail/adapter-T contact is asserted. "
                              "The other genomic strand and full sealed product remain unassembled.")
    return AdapterLigationGeometry.known(
        "cohesive", scene, substrate, contact_pairs=((donor, recipient),),
        statement="Ad1 pairing and the dA-tail contact are shown. The full sealed product remains unassembled.")


def eligible_extension_parts():
    """Track an O3P-derived strand with a 3′ end that can occupy the Ad2 splint."""
    return [
        Segment("O3P primer", O3P),
        role("intervening copied DNA", inferred=True),
        Segment("extension terminal five bases", "N" * 5, placeholder=True, inferred=True),
    ]


def extension_scene(*, denatured=True, prior=None):
    scene = Scene()
    parts = eligible_extension_parts() if prior is None else prior.strands["extension"].segs
    scene.strand("extension", parts,
                 label=("eligible denatured O3P extension" if denatured else
                        "representative retained O3P extension backbone"), mod3="OH")
    if not denatured:
        scene.note("extension", "The partner strand and its pairing extent remain unassigned.")
    return scene


def ad2_ligation_geometry(substrate):
    scene = adapter_scene(2)
    scene.anneal("extension", substrate.strands["extension"].segs, to="bottom",
                 pair=("extension terminal five bases", "Ad2 random splint"),
                 above=True, label="eligible O3P extension", mod3="OH")
    _, substrate_end = scene.strands["extension"].span("extension terminal five bases")
    donor_start, _ = scene.strands["top"].span("Ad2 paired donor")
    if substrate_end != donor_start:
        raise ValueError("PADD-seq Ad2 ligation requires an adjacent extension 3′ end")
    scene.stack("extension", "top", "bottom")
    scene.ligation_end("extension", "extension terminal five bases",
                       kind="splinted", polarity="3-prime", owner="substrate")
    return AdapterLigationGeometry.known(
        "splinted", substrate, scene,
        statement="An appropriately complementary Ad2 random-five member places the "
                  "extension 3′OH next to the Ad2T 5′ phosphate. The terminal bases and "
                  "occupancy of individual products are unassigned.")


def sealed_ad2_scene(substrate, *, show_splint=True):
    scene = Scene()
    if show_splint:
        parts = [*substrate.strands["extension"].segs, Segment("Ad2T", AD2T)]
    else:
        parts = substrate.strands["sealed"].segs
    scene.strand("sealed", parts,
                 label="selected Ad2T-sealed extension", mod3="C3 spacer")
    if show_splint:
        scene.anneal("splint", [
            Segment("Ad2B fixed pairing arm", TRUSEQ_READ1),
            Segment("complementary Ad2B random member", "N" * 5, placeholder=True, inferred=True),
        ], to="sealed", pair=("Ad2B fixed pairing arm", "Ad2T"),
            label="representative Ad2B splint", mod3="C3 spacer")
    else:
        scene.note("sealed", "Splint occupancy after cleanup is unresolved.")
    scene.junction("sealed", "extension terminal five bases", "Ad2T",
                   "extension 3′ end sealed to Ad2T")
    return scene


def vendor_i5_contact(sealed):
    """Check only the common i5 priming arm against the source Ad2T junction."""
    strand = sealed.strands['sealed']
    arm = Construct((Segment('E7600 common i5 arm', TRUSEQ_READ1, inferred=True,
                             note='Reference phosphorothioate bond before terminal T'),))
    return PrimerExtension(
        Construct(strand.segs, name='Selected O3P-to-Ad2T strand'), arm,
        len(TRUSEQ_READ1), 'The common E7600 i5 arm pairs with the printed Ad2T body.',
        template_mod3=strand.mod3,
    )


def vendor_i7_interval(first_copy):
    """Draw the verified internal overlap; the primer's 3′ base remains unassigned."""
    overlap = Segment('i7 internal interval', TRUSEQ_READ2[2:-1], inferred=True)
    if first_copy.top()[-len(overlap.top):] != revcomp(overlap.top):
        raise ValueError('The copied O3P interval does not match the E7600 i7 body')
    scene = Scene()
    scene.strand('copied O3P', [Segment('copied O3P interval', first_copy.top()[-len(overlap.top):],
                                        inferred=True)],
                 label='INFERRED — terminal O3P-derived interval on the i5 copy')
    scene.anneal('i7 reference', [overlap], to='copied O3P',
                 pair=(overlap.name, 'copied O3P interval'),
                 label='E7600 i7 internal 31-base interval')
    return scene


PAGE_FILE = 'padd-seq.html'


def render_page():
    from page import head, info
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    materials = graph.materials
    full_library = workflow_from_protocol_graph(graph, 'library', stop_steps={'cpd_clean'})
    library = Workflow(full_library.initial, track_graph=False)
    for key, action, note in (
        ('extend_product', 'Copy toward the lesion',
         'The lesion-stalled copy provides the boundary later used for mapping. Other extension products remain possible.'),
        ('ad2_clean_kept', 'Attach Ad2 to the retained copy',
         'The regional view shows one compatible splinted ligation followed by physical cleanup.'),
        ('pcr_product', 'Amplify the ligated product',
         'This conditional first copy shows a supported primer-arm interval. The complete historical primer geometry remains open.'),
        ('size2_kept', 'Recover the final size-selected library',
         'The first bead cut transfers the supernatant. The second retains and elutes the library from fresh beads.'),
    ):
        material = materials[key]
        library.react(action, material.state.rows(), name=material.label, note=note)

    capture = workflow_from_protocol_graph(graph, 'cpd_clean_kept')
    plan = graph.sequencing['library']
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_padd-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 150, 'One end of the copied DNA fragment.', 'include'),
            read_spec('Read 2', 150, 'The opposite end of the copied DNA fragment.', 'include'),
        ), 'PE150 is the supplementary protocol recommendation for NovaSeq. Exact '
           'mate-specific primer positions and experiment-specific cycle masks remain open.'),
        '<p>The analysis filters reads with 5′ Ad1 before mapping. It infers a CPD lesion '
        'two nucleotides upstream of an aligned read end and checks the expected genomic '
        'dinucleotide. The mapped boundary reports the lesion position.</p>',
        '<p>The separate NHF1 0-hour fibroblast library '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR19560854">SRR19560854</a> stores '
        'paired 150-base reads on NovaSeq 6000. The drawing follows the supplementary '
        'NVP-2 preparation.</p>',
        panel(graph.materials['library'].state.rows(), cls='long',
              caption='INFERRED — retained copied interval in the size-selected PADD-seq library'),
        info('The later E7600 reference supports an i5 footprint and an internal i7 '
             'overlap. It supplies primers at 10 μM. The study supplement prints '
             '10 mM, leaving the historical working concentration open.'),
        '<h2>From the recovered lesion-bearing template to the size-selected library</h2>',
        workflow_panel(library),
        '<details><summary>Paired-read settings and computational filters</summary>',
        '<p>' + plan.limitation + '</p>',
        '<p>The published data-availability section lists '
        '<a href="https://www.ncbi.nlm.nih.gov/bioproject/PRJNA844235">PRJNA844235</a>.</p>',
        '</details>',
        '<details><summary>Full retained library preparation</summary>',
        workflow_panel(full_library),
        '</details>',
        '<details><summary>Protein ChIP and CPD-fragment purification</summary>',
        workflow_panel(capture), '</details>',
        '<details><summary>Analytical ligation quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'qc_assayed', stop_steps={'qc'}),
                       reference=True), '</details>',
        '<details><summary>Conditional PCR contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Source three15cmdishes~3e7humanfibroblasts; selected PolII/CPD+NVP-2 route',K.BIOLOGICAL,primary=True)
    def inp(key,text,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,text,kind,**kw),role)
    def condition(key,text):return inp(key,text,K.CONDITION,R.CONDITION)
    def op(key,label,kind,ins=(),product='Source reaction mixture with residual substrates/free reagents retained until workup',geometry=None,state=None):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(key,label,*,state=None,conditions=None):
        nonlocal x
        c=g.input(key+'_condition',conditions or label,K.CONDITION);a=g.product(key+'_kept','Physically retained source fraction; recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_waste','Source discarded workup fraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Source physically removes this fraction; no ideal molecular specificity.');x=a
    def split(key,label,rest,disp=Disposition.UNRESOLVED):
        nonlocal x
        a=g.product(key+'_used',label,K.MOLECULAR);r=g.product(key+'_rest',rest,K.QC if disp==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,disp,rest));x=a
    def ready_adapter(n):
        names=('ad1t','ad1b')if n==1 else('ad2t','ad2b');a,b=[g.input(name,'Source '+RAW[name],K.OLIGO,state=inventory(name),chemical_state={'source_ordering':RAW[name],'polymer':'DNA','phosphorothioate_after':(len(AD1B)-2,)if name=='ad1b'else()})for name in names]
        c=g.input(f'ad{n}_anneal_condition','Source100uM each oligo in50ul0.5mMTris8/100mMNaCl/0.05mMEDTA,boil2min/naturalcool/store-20C; selectedaliquot stock concentration bridge unassigned',K.CONDITION)
        bulk=g.product(f'ad{n}_annealed_stock','Source complete prepared adapter stock before aliquot; dilution to40uM statedligationstock unassembled',K.MOLECULAR,state=adapter_scene(n));g.react(f'ad{n}_anneal','Source independent adapter annealing',S.HYBRIDIZATION,((a,R.TEMPLATE),(b,R.STRUCTURAL),(c,R.CONDITION)),(bulk,))
        y=g.product(f'ad{n}_ready','Source selected '+('50pmol/1.25ul40uM'if n==1 else'40pmol/1ul40uM')+' adapter aliquot; preparedstock dilution bridge unassembled',K.ADAPTER,state=adapter_scene(n));rest=g.product(f'ad{n}_remainder','Untransferred prepared adapter stock; quantity and laterfate unassigned',K.MOLECULAR);g.react(f'ad{n}_aliquot','Source actual adapter aliquot, not entire50ulannealingstock',S.SPLIT,((bulk,R.TEMPLATE),),(y,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source stores prepared stock at-20C; remaining stock quantity/lateruseunassigned.'));return y
    ad1=ready_adapter(1);ad2=ready_adapter(2)
    op('nvp','Source250nMNVP-2 5minbeforeUV; recovery time afterUV selected byexperiment, unassigned here',S.GENERIC,(condition('nvp_condition','Source NVP-2 medium'),))
    op('uv','Source remove medium,20Jm2 254nmUV-C,restoreNVP-medium andsourceincubation',S.CHEMICAL_CONVERSION,(condition('uv_condition','Source UV irradiation'),),product='Source UV-damaged cells; lesion positions/occupancy unassigned')
    op('crosslink','Source1percentformaldehydeRT10min',S.CROSS_LINKING,(condition('formaldehyde','Source formaldehyde'),))
    op('quench','Source150mMglycineRT5min',S.QUENCHING,(condition('glycine','Source glycine'),))
    clean('cell_wash','Source twiceicePBS,collectcells andpellet; source supernatantsdiscarded')
    clean('lysis1','Source2.1mllysisbuffer1/ice10min/850g10min4C; retainpellet anddiscard supernatant')
    clean('lysis2','Source2.1mllysisbuffer2/ice10min/850g10min4C; retainpellet anddiscard supernatant')
    op('lysis3','Source630ul1.5percentSDS-RIPA/proteaseinhibitors,ice30min',S.PERMEABILIZATION,(condition('lysis3_condition','Source statedSDS-RIPA'),),product='Source mixed lysate with soluble/insoluble material retained together throughsonication; no physical separation untilclarification')
    op('sonicate','Source~140ulaliquots Q80030percentamplitude4.5min30son/off4C,combine;target300–600bp',S.FRAGMENTATION,(condition('sonicate_condition','Source Q800 programme'),))
    clean('clarify','Source20000g10min4C; transferchromatin supernatant, separatedpellet')
    split('qubit_chromatin','Productionchromatinretained','Source1ulQubitBR analyticalaliquot',Disposition.QC)
    split('chip_aliquot','Source167ugchromatinselected;14volSDS-freeRIPA gives0.1percentSDS','Remainingchromatin; allocation toindependentInput/Damagecontrols unassigned')
    ab=inp('rpb1','SourceSI25ulantiRPB1A304-405A; main97gives25ug, stock concentration relation unassigned',K.SELECTION,R.SELECTION)
    op('rpb_bind','Source0.1percentBSA/0.1ugultRNA/proteaseinhibitors+antiRPB1,4Crotation1–2h',S.BINDING,(ab,condition('rpb_condition','Source blocking/incubationconditions')))
    # Prepared bead stock is made independently, not added as fresh stock twice.
    pa=g.input('protein_a','Source60ulProteinAagarose slurry',K.MOLECULAR);pc=g.input('protein_a_condition','Sourcepellet/two1mlRIPAwashes;470ulRIPA+20.8ulinhibitor+17.2ul3percentBSA+1.7ul20ugultRNA,4C~1h',K.CONDITION);pready=g.product('protein_a_ready','Prepared sourceProteinAbeads inblockingmixture',K.SELECTION);pw=g.product('protein_a_waste','Discardedsourcebeadstock/washsupernatants',K.WASTE)
    g.react('protein_a_prepare','Source independent washed/blockedProteinAstock',S.CLEANUP,((pa,R.TEMPLATE),(pc,R.CONDITION)),(pready,pw));g.discard(pw,'Source explicitlyremoves wash supernatants.')
    op('chip_capture','Source transferblockedProteinAmixture toantibody/chromatin,4Covernight',S.BINDING,((pready,R.SELECTION),),product='Source ProteinA/antiRPB1/chromatin bindingmixture withunboundchromatin beforepelleting')
    clean('chip_wash','Source750g5min/discardsupernatant;3x1mlRIPA,3xRIPA500,3xLiCl,1xTE; retainedProteinAcomplexes')
    op('chip_elute','Source240uldirectelutionbuffer10mMTris8.8/5mMEDTA/300mMNaCl/1percentSDS65C15min1500rpm',S.GENERIC,(condition('chip_elute_condition','Source directelutionbuffer'),))
    clean('chip_separate','Source20000g1minRT; transferDNA-containingeluateawayfrombeads')
    op('rnase','Source9.6ulRNaseA37C30min',S.DIGESTION,(inp('rnase_a','SourceRNaseA'),))
    op('proteinase','Source6ulProteinaseK55C2h',S.DEPROTEINIZATION,(inp('pk','SourceProteinaseK'),))
    op('reverse_crosslink','Source65C~10hovernightreversecrosslink',S.THERMAL_TREATMENT,(condition('reverse_condition','Source heatprogramme'),))
    clean('chip_clean','Sourcephenol/chloroform+ethanolprecipitation afterreversecrosslink')
    split('chip_dna_aliquot','Source50–100ngChIPDNAselected (SIminimum25ng)','OtherChIPDNA inclQubitHS analyticalallocation unassigned')
    insert = Construct([Segment('Unassigned ChIP DNA duplex interval', 'XXXXXXXX', placeholder=True)])
    substrate = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=False),
                                label='Selected A-tailed ChIP DNA duplex')
    op('endprep', 'Repair and A-tail ChIP DNA in the Ultra II end-prep reaction',
       S.END_REPAIR, (inp('endprep_enz', 'NEBNext Ultra II End Prep mix'),), state=substrate)
    op('ligate1', 'Ligate Ad1 to the end-prepared DNA',
       S.LIGATION, ((ad1, R.STRUCTURAL), inp('ligase1', 'NEB ligation mix; 50 pmol Ad1, overnight at 4 °C')),
       geometry=ad1_geometry(substrate))
    clean('ad1_clean','Source0.8xFragSelectcleanup/elute12.2ul0.1xTE')
    op('denature1','Sourceadd5ul8Murea,98C2min/ice1min',S.THERMAL_TREATMENT,(condition('denature1_condition','Sourceurea/heat'),))
    beads=g.input('cpd_bead_stock','Source1.25ulProteinGDynabeads+1.25ulanti-rabbitDynabeads',K.MOLECULAR);anti=g.input('cpd_antibody_stock','Source0.5ulantiCPD+0.5ulrabbitanti-mouseIgG,source50percentglycerolstocks',K.SELECTION);bc=g.input('cpd_prepare_condition','Source2x190ulIPbufferwashes,5ulbuffer+0.25ulboiledsalmonDNA,4Covernight,1wash,resuspend5ulbuffer+0.5ulboiledsalmonDNA',K.CONDITION);br=g.product('cpd_beads_ready','Source5.5ulblockedantiCPDbeadpreparation',K.SELECTION);bw=g.product('cpd_prepare_waste','Source removedbeadloadingwashfractions',K.WASTE)
    g.react('cpd_prepare','Source independentblockedantiCPDbeadpreparation',S.CLEANUP,((beads,R.TEMPLATE),(anti,R.SELECTION),(bc,R.CONDITION)),(br,bw));g.discard(bw,'Source physicalbeadstock/loadingwash fractions.')
    op('cpd_bind','Sourceadd2.5ul8xIPbuffer+5.5ulpreparedantiCPDbeads,4Covernightrotation',S.BINDING,((br,R.SELECTION),),product='Source damage-antibodybindingmixture, notperfectlesionselection')
    clean('cpd_wash','Source magneticcapture;sequentialwashU/I/II/III/IV/TEatRT, physicallyretainCPDbeads')
    op('cpd_elute','Source100ul1percentSDS/TE65C10min1100rpm',S.GENERIC,(condition('cpd_elution_condition','SourceSDSelution'),))
    clean('cpd_clean','Sourceisolateeluate/phenolchloroform/ethanol;dissolve6ul0.1xTE')
    op('extend','Source6ulDNA+7.5ulQ5mix+1.5ul30pmolO3P;98C50s65C5min',S.EXTENSION,(inp('o3p','SourceO3P '+O3P,K.OLIGO,R.STRUCTURAL,state=inventory('o3p')),inp('q5_extension','SourcefreshNEBNextUltraIIQ5')),product='SourceO3Pextensionstrands, lesion-stalledandfulllength/unextendedclasses plusoriginaldamagedtemplates; no perfectstopfrequency or fragment disappearance',
       state=extension_scene(denatured=False))
    op('exoi','Source1ulExoI37C15min; nucleaseactionnotphysicalcleanup',S.DIGESTION,(inp('exoi_enzyme','SourceExoI;SIprintsExo1,mainExoI'),), state=x.state)
    clean('extension_clean','Sourceadd25ulTE,1.1xFragSelect45.6ul/elute100ul;ethanolconcentrate6.5ul',
          state=x.state)
    op('denature2','INFERRED eligible strand — denature O3P extension products',S.THERMAL_TREATMENT,
       (condition('denature2_condition','Source 98 °C for 3 min, then 1 min on ice'),),state=extension_scene(prior=x.state))
    op('ligate2','INFERRED eligible strand — ligate Ad2 to the denatured extension',S.LIGATION,
       ((ad2,R.STRUCTURAL),inp('ligase2','Source 1 µL of 40 µM Ad2 plus 7.5 µL of 2× Instant Sticky-Ends Ligase, 4 °C overnight')),
       geometry=ad2_ligation_geometry(x.state),state=sealed_ad2_scene(x.state))
    clean('ad2_clean','Sourceadd35ulTE,1.1xFragSelect55ul/elute15.5ul',state=sealed_ad2_scene(x.state, show_splint=False))
    production = g.product('qc_used', 'Source 15 µL production ligation product',
                           K.MOLECULAR, state=x.state)
    analytical = g.product('qc_rest', 'Source 0.3 µL for analytical Q5 PCR and PAGE',
                           K.QC, state=x.state)
    unused = g.product('qc_unused', 'Nominal 0.2 µL of untransferred ligation eluate',
                       K.MOLECULAR, state=x.state)
    qc_source = 'Published PADD-seq supplementary protocol, steps 52–53'
    g.react('qc', 'Allocate the recovered Ad2 ligation stock to production and quality control',
            S.SPLIT, ((x, R.TEMPLATE),), (production, analytical, unused), source=qc_source)
    g.mark_terminal(Terminal(unused.id, Disposition.UNRESOLVED,
                             'Untransferred nominal eluate remainder.'))
    i5 = inp('i5', 'Source NEB multiplex i5 primer; exact order and index unassigned',
             K.OLIGO, R.STRUCTURAL)
    i7 = inp('i7', 'Source NEB multiplex i7 primer; exact order and index unassigned',
             K.OLIGO, R.STRUCTURAL)
    qc_mix = inp('qc_pcr_mix', 'Separate 5 µL analytical NEBNext Ultra II Q5 Master Mix aliquot')
    qc_water = inp('qc_pcr_water', 'Reported 3.7 µL distilled water for analytical PCR',
                   K.CONDITION, R.CONDITION)
    qc_amplified = g.product('qc_amplified', 'Analytical amplicon preparation', K.QC)
    g.react('qc_pcr', 'Amplify the small analytical aliquot for 22 cycles', S.PCR,
            ((analytical, R.TEMPLATE), i5, i7, qc_mix, qc_water), (qc_amplified,),
            geometry=PCRGeometry.unavailable(
                analytical.state, reason='The assay uses the source i5/i7 stocks. Exact '
                'primer orders, contacts and whole analytical products remain open.'),
            source=qc_source)
    gel = inp('qc_page_condition', '5% polyacrylamide gel', K.CONDITION, R.CONDITION)
    qc_assayed = g.product('qc_assayed', 'Analytical gel material', K.QC)
    g.react('qc_page', 'Check analytical product length and quantity on the gel', S.GENERIC,
            ((qc_amplified, R.TEMPLATE), gel), (qc_assayed,),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(qc_assayed.id, Disposition.QC, 'Separate analytical branch.'))
    g.declare_reviewed_scope(('qc', 'i5', 'i7', 'qc_pcr_mix', 'qc_pcr_water', 'qc_pcr',
                              'qc_page_condition', 'qc_page'), qc_source)
    x = production
    i5_reference = vendor_i5_contact(production.state)
    copied_region = i5_reference.product('Expected local first copy of the retained O3P-to-Ad2T strand')
    pcr_view = Scene()
    pcr_view.strand('conditional copy', copied_region.segments, label='INFERRED — first copied interval')
    pcr_view.note('conditional copy', 'The selected parent supplies the O3P and Ad2T regions. '
                  'Only the common comparator i5 arm is used here. Both actual indexed arms remain open.')
    pcr_conditions = condition('production_pcr_conditions',
                               'Supplementary Protocol step 53. Fifteen cycles. The printed '
                               'primer stock concentration is 10 mM; applicability unresolved.')
    op('pcr','Amplify the selected ligation products with the source Q5 mix',S.PCR,
       (i5, i7, inp('q5_pcr','SourcefreshNEBNextUltraIIQ5'), pcr_conditions),state=pcr_view,geometry=PCRGeometry.unavailable(
        x.state, reason='The production aliquot retains the local O3P-to-Ad2T strand, represented for '
        'one compatible ligation class. Supplementary Protocol step 53 gives the i5/i7 roles and '
        'Q5 mix. The specific primer orders and contacts on the selected fibroblast preparation remain open.'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — common E7600 i5 arm on the Ad2T body',
        i5_reference.statement + ' E7600 v6.0 (June 2024) is a vendor reference. '
        'The study i5 stock, i7 contact and full PCR geometry remain open.',
        i5_reference.rows(),
    ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — internal E7600 i7 interval on the first i5 copy',
        'The vendor arm contains the 31-base reverse complement of the copied O3P interval. '
        'The vendor i7 3′ T would face the first unassigned insert base. '
        'Its pairing and productive extension remain unresolved.',
        vendor_i7_interval(copied_region).rows(),
    ))
    c=g.input('size1_condition','Sourceadd50ulTEthen40ulbeads,RT>=5min/magnet',K.CONDITION);sup=g.product('size1_supernatant','Source transferredsupernatant afterfirstsizebinding',K.MOLECULAR,state=x.state);big=g.product('size1_beads','Separatedfirstbead-boundfraction;laterfateunassigned',K.MOLECULAR)
    g.react('size1','Source firstsizecut retainsSUPERNATANT',S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(sup,big));g.mark_terminal(Terminal(big.id,Disposition.UNRESOLVED,'Source transferssupernatant; firstboundfractionlaterfateunassigned.'));x=sup
    clean('size2', 'Recover the final size-selected library from fresh beads', state=x.state,
          conditions='The second bead cut retains the bead-bound library; target 300–1000 bp. '
                     'The protocol washes the beads with ethanol and elutes into Tris.')
    quant_source = 'Published PADD-seq supplementary protocol, final library quantification and sequencing'
    aliquot = g.product('qubit_aliquot', 'Size-selected library aliquot for Qubit', K.QC)
    retained = g.product('qubit_retained', 'Size-selected stock reserved for sequencing',
                         K.LIBRARY, state=x.state)
    g.react('allocate_qubit', 'Reserve analytical material for library quantification',
            S.SPLIT, ((x,R.TEMPLATE),), (aliquot,retained),
            changes_molecule=False, source=quant_source)
    assay = g.input('qubit_hs', 'Qubit High Sensitivity assay', K.CONDITION, source=quant_source)
    measured = g.product('qubit_assayed', 'Assayed analytical material', K.QC)
    g.react('measure_library_concentration', 'Quantify the analytical library aliquot',
            S.GENERIC, ((aliquot,R.TEMPLATE),(assay,R.CONDITION)), (measured,),
            changes_molecule=False, source=quant_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'No study-specific loading calculation is stated.'))
    lib = g.product('library', 'Physically size-selected PADD library', K.LIBRARY, state=retained.state)
    run_source = 'Published PADD-seq Methods line 99 and Supplementary Protocol Step 56'
    instrument = g.input('novaseq', 'Illumina NovaSeq', K.CONDITION, source=run_source)
    g.react('load', 'Submit the reserved stock for sequencing',
            S.GENERIC, ((retained, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('allocate_qubit', assay.id, 'measure_library_concentration'),
                             quant_source)
    g.declare_reviewed_scope((instrument.id, 'load', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        read_length_basis='recommended',
        read_uses={'Read 1': 'Sequence the copied DNA insert.',
                   'Read 2': 'Sequence the copied DNA insert.'},
        limitation='The published Methods report paired NovaSeq acquisition. PE150 is the '
                   'supplementary protocol setting. In data processing, Cutadapt excludes reads '
                   'with a 5′ Ad1 sequence. Damage sites are then inferred two nucleotides upstream '
                   'of aligned reads. Exact sequencing-primer placement remains open.'))
    g.declare_reviewed_scope(
        ('cells', 'nvp_condition', 'nvp', 'uv_condition', 'uv', 'formaldehyde', 'crosslink',
         'glycine', 'quench', 'cell_wash_condition', 'cell_wash', 'lysis1_condition', 'lysis1',
         'lysis2_condition', 'lysis2', 'lysis3_condition', 'lysis3', 'sonicate_condition',
         'sonicate', 'clarify_condition', 'clarify', 'qubit_chromatin'),
        'Published PADD-seq Methods, selected Pol II–CPD route, PMC10085696 lines 93–95, '
        'and Supplementary protocol cell and chromatin preparation.',
    )
    g.declare_reviewed_scope(
        ('chip_aliquot', 'rpb1', 'rpb_condition', 'rpb_bind', 'protein_a',
         'protein_a_condition', 'protein_a_prepare', 'chip_capture', 'chip_wash_condition',
         'chip_wash', 'chip_elute_condition', 'chip_elute', 'chip_separate_condition',
         'chip_separate', 'rnase_a', 'rnase', 'pk', 'proteinase', 'reverse_condition',
         'reverse_crosslink', 'chip_clean_condition', 'chip_clean', 'chip_dna_aliquot'),
        'Published PADD-seq Methods, PMC10085696 lines 97–99, and supplementary Pol II–CPD '
        'immunoprecipitation and recovery. The main and supplement report different antibody '
        'quantity units. The stock concentration remains unassigned.',
    )
    g.declare_reviewed_scope(
        ('ad1t', 'ad1b', 'ad1_anneal_condition', 'ad1_anneal', 'ad1_aliquot', 'endprep_enz',
         'endprep', 'ligase1', 'ligate1', 'ad1_clean_condition', 'ad1_clean',
         'o3p', 'q5_extension', 'extend', 'exoi_enzyme', 'exoi', 'extension_clean_condition',
         'extension_clean', 'ad2t', 'ad2b', 'ad2_anneal_condition', 'ad2_anneal', 'ad2_aliquot',
         'denature2_condition', 'denature2', 'ligase2', 'ligate2', 'ad2_clean_condition', 'ad2_clean'),
        'Published PADD-seq Methods, PMC10085696 line 99, Supplementary Table S1 and '
        'supplementary Pol II–CPD protocol through step 51. The scope covers the printed '
        'orders and proceeding operations, while the complete sealed geometry remains open.',
    )
    g.declare_reviewed_scope(
        ('denature1', 'denature1_condition', 'cpd_antibody_stock', 'cpd_bead_stock',
         'cpd_prepare_condition', 'cpd_prepare', 'cpd_bind', 'cpd_wash_condition',
         'cpd_wash', 'cpd_elution_condition', 'cpd_elute', 'cpd_clean_condition', 'cpd_clean'),
        'Published PADD-seq Methods and Supplementary Protocol, denaturation after Ad1 '
        'ligation, anti-CPD bead preparation, immunoprecipitation and recovery.',
    )
    g.declare_reviewed_scope(
        ('pcr', 'q5_pcr', 'production_pcr_conditions', 'size1_condition', 'size1',
         'size2_condition', 'size2'),
        'Published PADD-seq Supplementary Protocol steps 53–55, '
        'production PCR and two-stage size selection. The printed primer concentration '
        'and native PCR occupancy remain unresolved.',
    )
    g.add_source_item(SourceItem(
        'ad2_reference', 'One compatible Ad2-ligated O3P product shown in the inferred regional view',
        'Published Table S1 and supplementary Protocol. The five terminal bases, splint '
        'members, product populations and whole geometry remain unassigned.',
    ))
    g.cover_source_item(SourceCoverage('ad2_reference', 'modelled', 'ligate2',
                                       'Scope is the local splinted geometry and selected product.'))
    g.add_source_item(SourceItem('pending','Full historical kit and UDI/read geometry, exact native Ad2 junctions, antibody stock and printed 10 mM primer units remain unresolved.','Source-positive selectedscope; no confirmedabsence/fullreactionreview.'));return g
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('ChIP beforedamageIP',g.steps['cpd_bind'].inputs[0].material,'denature1_product')
    c('Reversecrosslinkbeforelibraryprep',g.steps['chip_clean'].inputs[0].material,'reverse_crosslink_product')
    c('PreparedProteinAonlyonce',sum(p.material=='protein_a_ready'for s in g.steps.values()for p in s.inputs),1)
    c('CPDcaptureusespreparedstock',[p.material for p in g.steps['cpd_bind'].inputs if p.role==R.SELECTION],['cpd_beads_ready'])
    c('O3Paddedonce',sum(p.material=='o3p'for s in g.steps.values()for p in s.inputs),1)
    c('ExoIfollowsextension',g.steps['exoi'].inputs[0].material,'extend_product')
    c('Heatbeforesecondligation',g.steps['ligate2'].inputs[0].material,'denature2_product')
    c('Ad2sourceblockingretained',inventory('ad2b').strands['oligo'].mod3,'C3 spacer')
    c('FirstsizefractionisdiscardedNOTsilently',g.terminals['size1_beads'].disposition,Disposition.UNRESOLVED)
    c('Secondsizecutreceivesfirstsupernatant',g.steps['size2'].inputs[0].material,'size1_supernatant')
    c('Analytical PCR uses the dedicated aliquot', g.steps['qc_pcr'].inputs[0].material, 'qc_rest')
    c('Analytical gel stays separate from production PCR', g.terminals['qc_assayed'].disposition, Disposition.QC)
    c('UnusedeluateisnotQC',g.terminals['qc_unused'].disposition,Disposition.UNRESOLVED)
    for n in(1,2):c('Adapterselectedfrompreparedstock '+str(n),g.steps[f'ad{n}_aliquot'].inputs[0].material,f'ad{n}_annealed_stock')
    src=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkad008_supp_gkad008_supplemental_file.pdf.txt'
    if have(c,Source(src,'https://doi.org/10.1093/nar/gkad008')):
        text=''.join(src.read_text().split())
        for name,s in RAW.items():c('Wholemodifiedsourceordering '+name,s in text,True)
    c('Privateincompletescope',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
