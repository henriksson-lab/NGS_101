"""Private source-owned PolII/CPD PADD-seq preparation, selected detailed SI route."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import NEBNEXT_ARM_READ2, P5, P7, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot,SourceClaim,SourceDiscrepancy
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
TITLE='PADD-seq selected PolII/CPD route with NVP-2'
AUTHORITY='Published PMC10085696 main91–115/129; published SI TableS1 originalp2 and SupplementaryProtocol160–413, PCRtableoriginalp16 viewed; two originals. H3K9ac/cisplatin and Input/ChIP-seq controls separate.'
AD1T=NEBNEXT_ARM_READ2+'A'
AD1B='NNNNNGACTGGTTCCAATTGAAAGTGCTCTTCCGATCT'
# Table S1 prints the 32-nt O3P: the Ad1T complement plus the 3' T that faces the dA tail.
O3P=revcomp(NEBNEXT_ARM_READ2)+'T'
if O3P!=TRUSEQ_READ2[2:]:raise ValueError('O3P must equal the TruSeq Read 2 body without its 5′ GT')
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


KIT_SCOPE = ('The study names NEBNext Multiplex Oligos for Illumina and separate i5 and i7 '
             'primers. The drawn primer bodies are the standard NEBNext dual-index i5/i7 '
             'structure, compared with E7600 v6.0. The index set and identities are not stated.')
I5_INDEX = Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                   feature=feature('padd.nebnext.i5', 'sample_index', 'fixed'))
I7_INDEX = Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                   feature=feature('padd.nebnext.i7', 'sample_index', 'fixed'))
I5_PRIMER = Construct((
    Segment('P5', P5, 'p5', inferred=True), I5_INDEX,
    Segment('i5 Read 1 arm', TRUSEQ_READ1, 'r1', inferred=True,
            note='Vendor order has a phosphorothioate bond before the 3′ T.'),
), name='NEBNext i5 primer family')
I7_PRIMER = Construct((
    Segment('P7', P7, 'p7', inferred=True), I7_INDEX,
    Segment('i7 Read 2 arm', TRUSEQ_READ2, 'r2', inferred=True,
            note='Vendor order has a phosphorothioate bond before the 3′ T.'),
), name='NEBNext i7 primer family')
# The i5 arm pairs with all of Ad2T; the i7 arm's 3′ 32 nt are the printed O3P.
I5_ANNEAL = len(AD2T)
I7_ANNEAL = len(O3P)
if revcomp(AD2T) != TRUSEQ_READ1 or not TRUSEQ_READ2.endswith(O3P):
    raise ValueError('NEBNext i5/i7 arms must match the printed Ad2T and O3P bodies')


def sealed_construct(sealed):
    strand = sealed.strands['sealed']
    return Construct(strand.segs, name='Ad2T-sealed O3P extension'), strand.mod3


def i5_extension(sealed):
    template, mod3 = sealed_construct(sealed)
    return PrimerExtension(template, I5_PRIMER, I5_ANNEAL,
                           'The NEBNext i5 Read 1 arm pairs with all 33 printed Ad2T bases.',
                           template_mod3=mod3)


def i7_extension(sealed):
    first = i5_extension(sealed).product('First i5-primed copy')
    return PrimerExtension(first, I7_PRIMER, I7_ANNEAL,
                           'The 3′ 32 bases of the NEBNext i7 Read 2 arm are the printed O3P, '
                           'so the i7 primer pairs with the O3P complement on the first copy.')


def final_library(sealed):
    """Indexed duplex shown with P5 at the left, derived from both verified contacts."""
    first = i5_extension(sealed).product('First i5-primed copy')
    tail = [Segment('i7 arm 5′ AC', revcomp(TRUSEQ_READ2[:2]), 'r2', inferred=True),
            Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                    feature=I7_INDEX.feature),
            Segment('P7', P7_RC, 'p7', inferred=True)]
    parts = []
    for part in first.segments:
        if part.top.upper() == revcomp(O3P):
            part = Segment('O3P-derived Read 2 site', part.top, 'r2', inferred=True)
        elif part.is_role_token():
            part = Segment('copied genomic insert', '[copied genomic insert]',
                           placeholder=True, inferred=True)
        elif part.placeholder and len(part.top) == 5:
            part = Segment('insert bases at the Ad2 junction', 'N' * 5,
                           placeholder=True, inferred=True)
        parts.append(part)
    library = Construct((*parts, *tail), name='Size-selected PADD-seq library')
    expected = revcomp(I7_PRIMER.top()).upper()
    if not library.top().upper().endswith(expected.replace('N', 'N')):
        raise ValueError('library end does not carry the i7 primer complement')
    return library


PAGE_FILE = 'padd-seq.html'
MAIN = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10085696/'


def render_page():
    from chemdraw import protocol_graph_panels
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    readout = SequencingReadout(
        'library',
        caption='INFERRED — size-selected PADD-seq library with NEBNext i5/i7 ends',
        note='The library ends are inferred from the standard NEBNext dual-index primers that '
             'the study names. Index identities and index-read acquisition are not reported. '
             'The copied insert and its Ad2 junction bases vary between molecules.',
        reads=(
            SourceRead('Read 1', 150, 'Starts at the Ad2 junction and reads the template '
                       'sequence next to the end of the lesion-stalled copy.', 'include'),
            SourceRead('Read 2', 150, 'Starts at the O3P-derived site and reads the copied '
                       'genomic interval from the Ad1 end.', 'include'),
        ),
        after_html=(
            '<p>Before mapping, the analysis discards reads that begin with Ad1 sequence. '
            'It places the CPD two nucleotides upstream of the aligned read end and checks '
            'for the expected dipyrimidine. PE150 is the supplementary protocol '
            'recommendation for the NovaSeq run. The separate NHF1 0-hour library '
            '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR19560854">SRR19560854</a> stores '
            'paired 150-base reads; it is not the NVP-2 preparation drawn here.</p>'),
    ).render(graph)
    return assemble_page(graph, (
        head(TITLE),
        '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>PADD-seq</h1>',
        info(f'<a href="https://doi.org/10.1093/nar/gkad008">Zhu et al. (2023)</a>, '
             'selected Pol II–CPD route with NVP-2 from the detailed Supplementary Protocol.'),
        '<p class="research-notes"><a href="01_padd-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>PADD-seq first immunoprecipitates Pol II-bound chromatin, then captures the '
        'CPD-containing strands from that DNA. A primer on the first adapter is extended '
        'until the polymerase stalls at the lesion. The 3′ end of that copy is joined to a '
        'second adapter. The read starting at this junction locates the lesion.</p>',
        info('The ends of the indexed library are INFERRED from the standard NEBNext '
             'i5/i7 primers named by the study; index identities are not reported. The Ad2 '
             'junction shows one compatible member of the random splint pool.'),
        '<h2>From recovered CPD-bearing DNA to the size-selected library</h2>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(('library', 'cpd_clean_kept'),)),
        '<details><summary>Published discrepancies: antibody amount and primer stock unit</summary>',
        AnnotationSlot.INTRO,
        '</details>',
        '<details><summary>NEBNext primer contacts on the Ad2 product</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        readout,
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Human skin fibroblasts, three 15 cm dishes (about 3×10⁷ cells)',K.BIOLOGICAL,primary=True)
    def inp(key,text,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,text,kind,**kw),role)
    def condition(key,text):return inp(key,text,K.CONDITION,R.CONDITION)
    def op(key,label,kind,ins=(),product='Reaction mixture; residual substrates and free reagents remain until workup',geometry=None,state=None):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(key,label,conditions,*,state=None,kept='Retained fraction; recovery and carryover unassigned'):
        nonlocal x
        c=g.input(key+'_condition',conditions,K.CONDITION);a=g.product(key+'_kept',kept,K.MOLECULAR,state=state);w=g.product(key+'_waste','Discarded workup fraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'The protocol physically removes this fraction; specificity is not assumed ideal.');x=a
    def split(key,label,used,rest,disp=Disposition.UNRESOLVED):
        nonlocal x
        a=g.product(key+'_used',used,K.MOLECULAR);r=g.product(key+'_rest',rest,K.QC if disp==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,disp,rest));x=a
    def ready_adapter(n):
        names=('ad1t','ad1b')if n==1 else('ad2t','ad2b');a,b=[g.input(name,name.upper()[:3].replace('AD','Ad')+name[3:].upper()+' oligo '+RAW[name],K.OLIGO,state=inventory(name),chemical_state={'source_ordering':RAW[name],'polymer':'DNA','phosphorothioate_after':(len(AD1B)-2,)if name=='ad1b'else()})for name in names]
        c=g.input(f'ad{n}_anneal_condition','100 µM of each oligo in 50 µL hybridization buffer (0.5 mM Tris-HCl pH 8.0, 100 mM NaCl, 0.05 mM EDTA); boil 2 min, cool naturally, store at −20 °C',K.CONDITION)
        bulk=g.product(f'ad{n}_annealed_stock',f'Prepared Ad{n} stock; dilution to the 40 µM working stock is not described',K.MOLECULAR,state=adapter_scene(n));g.react(f'ad{n}_anneal',f'Anneal the two Ad{n} oligos',S.HYBRIDIZATION,((a,R.TEMPLATE),(b,R.STRUCTURAL),(c,R.CONDITION)),(bulk,))
        y=g.product(f'ad{n}_ready',f'Ad{n} ligation aliquot ('+('50 pmol, 1.25 µL of 40 µM'if n==1 else'40 pmol, 1 µL of 40 µM')+')',K.ADAPTER,state=adapter_scene(n));rest=g.product(f'ad{n}_remainder',f'Remaining Ad{n} stock; quantity and later use unassigned',K.MOLECULAR);g.react(f'ad{n}_aliquot',f'Take the Ad{n} ligation aliquot',S.SPLIT,((bulk,R.TEMPLATE),),(y,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Stored at −20 °C; remaining quantity and later use unassigned.'));return y
    ad1=ready_adapter(1);ad2=ready_adapter(2)
    op('nvp','Treat the cells with NVP-2 before irradiation',S.GENERIC,(condition('nvp_condition','250 nM NVP-2 for 5 min before UV; the post-UV recovery time is chosen per experiment'),))
    op('uv','Irradiate the cells with UV-C to form CPDs',S.CHEMICAL_CONVERSION,(condition('uv_condition','Medium removed; 254 nm UV-C at 2 J/m²/s for 10 s (20 J/m²); NVP-2 medium restored and cells incubated'),),product='UV-damaged cells; lesion positions and occupancy unassigned')
    op('crosslink','Crosslink proteins to DNA with formaldehyde',S.CROSS_LINKING,(condition('formaldehyde','1% formaldehyde, 10 min, room temperature'),))
    op('quench','Quench the formaldehyde with glycine',S.QUENCHING,(condition('glycine','150 mM glycine, 5 min, room temperature'),))
    clean('cell_wash','Wash and pellet the cells','Two ice-cold PBS washes; cells scraped and pelleted; supernatants discarded')
    clean('lysis1','Lyse the cells and keep the pellet','2.1 mL lysis buffer 1, 10 min on ice; 850 g, 10 min, 4 °C')
    clean('lysis2','Wash the pellet in lysis buffer 2','2.1 mL lysis buffer 2, 10 min on ice; 850 g, 10 min, 4 °C')
    op('lysis3','Solubilize the chromatin in SDS-RIPA',S.PERMEABILIZATION,(condition('lysis3_condition','630 µL 1.5% SDS-RIPA with protease inhibitors, 30 min on ice'),),product='Lysate; soluble and insoluble material stay together until clarification')
    op('sonicate','Fragment the chromatin by sonication',S.FRAGMENTATION,(condition('sonicate_condition','Q800, about 140 µL aliquots, 30% amplitude, 4.5 min of 30 s on/off at 4 °C; target 300–600 bp'),))
    clean('clarify','Clarify the lysate and keep the chromatin supernatant','20,000 g, 10 min, 4 °C; supernatant transferred')
    split('qubit_chromatin','Reserve a chromatin aliquot for Qubit','Chromatin for immunoprecipitation','1 µL Qubit BR analytical aliquot',Disposition.QC)
    split('chip_aliquot','Select chromatin for Pol II immunoprecipitation','Selected chromatin (167 µg) diluted with 14 volumes SDS-free RIPA to 0.1% SDS','Remaining chromatin; use for separate controls unassigned')
    ab=inp('rpb1','Anti-RPB1 antibody (Bethyl A304-405A); see the antibody-amount discrepancy',K.SELECTION,R.SELECTION)
    op('rpb_bind','Bind Pol II chromatin with anti-RPB1',S.BINDING,(ab,condition('rpb_condition','0.1% BSA, 0.1 µg/µL tRNA and protease inhibitors; antibody 1–2 h at 4 °C with rotation')))
    pa=g.input('protein_a','Protein A agarose bead slurry (60 µL)',K.MOLECULAR);pc=g.input('protein_a_condition','Pelleted, washed twice with 1 mL RIPA; blocked about 1 h at 4 °C in 470 µL RIPA with inhibitor, 17.2 µL 3% BSA and 1.7 µL 20 µg/µL tRNA',K.CONDITION);pready=g.product('protein_a_ready','Washed and blocked Protein A beads',K.SELECTION);pw=g.product('protein_a_waste','Discarded bead storage and wash supernatants',K.WASTE)
    g.react('protein_a_prepare','Wash and block the Protein A beads',S.CLEANUP,((pa,R.TEMPLATE),(pc,R.CONDITION)),(pready,pw));g.discard(pw,'The protocol removes the wash supernatants.')
    op('chip_capture','Capture the antibody complexes on Protein A beads',S.BINDING,((pready,R.SELECTION),condition('chip_capture_condition','Overnight at 4 °C with rotation')),product='Protein A, anti-RPB1 and chromatin binding mixture; unbound chromatin remains until pelleting')
    clean('chip_wash','Wash the captured complexes','750 g, 5 min; three washes each with 1 mL RIPA, RIPA-500 and LiCl buffer, then one TE wash')
    op('chip_elute','Elute the ChIP material',S.GENERIC,(condition('chip_elute_condition','240 µL direct elution buffer (10 mM Tris-HCl pH 8.8, 5 mM EDTA, 300 mM NaCl, 1% SDS), 65 °C, 15 min, 1500 rpm'),))
    clean('chip_separate','Separate the eluate from the beads','20,000 g, 1 min, room temperature; eluate transferred')
    op('rnase','Digest RNA with RNase A',S.DIGESTION,(inp('rnase_a','RNase A'),condition('rnase_condition','9.6 µL RNase A, 37 °C, 30 min')))
    op('proteinase','Digest protein with proteinase K',S.DEPROTEINIZATION,(inp('pk','Proteinase K'),condition('pk_condition','6 µL proteinase K, 55 °C, 2 h')))
    op('reverse_crosslink','Reverse the formaldehyde crosslinks',S.THERMAL_TREATMENT,(condition('reverse_condition','65 °C for about 10 h (overnight)'),))
    clean('chip_clean','Purify the ChIP DNA','Phenol–chloroform extraction and ethanol precipitation')
    split('chip_dna_aliquot','Select ChIP DNA for library preparation','Selected ChIP DNA (50–100 ng; at least 25 ng)','Other ChIP DNA, including the Qubit HS aliquot; allocation unassigned')
    insert = Construct([Segment('Unassigned ChIP DNA duplex interval', 'XXXXXXXX', placeholder=True)])
    substrate = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=False),
                                label='Selected A-tailed ChIP DNA duplex')
    op('endprep', 'Repair and A-tail ChIP DNA in the Ultra II end-prep reaction',
       S.END_REPAIR, (inp('endprep_enz', 'NEBNext Ultra II End Prep mix'),), state=substrate)
    op('ligate1', 'Ligate Ad1 to the end-prepared DNA',
       S.LIGATION, ((ad1, R.STRUCTURAL), inp('ligase1', 'NEBNext Ultra II ligation module'),
                    condition('ligate1_condition', '50 pmol Ad1, 4 °C overnight')),
       geometry=ad1_geometry(substrate))
    clean('ad1_clean','Recover the Ad1 ligation products on beads','0.8× FragSelect XP beads; elute in 12.2 µL 0.1× TE')
    op('denature1','Denature the adapter-ligated DNA',S.THERMAL_TREATMENT,(condition('denature1_condition','5 µL 8 M urea; 98 °C 2 min, then 1 min in ice water'),))
    beads=g.input('cpd_bead_stock','Protein G Dynabeads and anti-rabbit Dynabeads (1.25 µL each)',K.MOLECULAR);anti=g.input('cpd_antibody_stock','Anti-CPD antibody (Cosmo Bio NMDND001) and rabbit anti-mouse IgG, 0.5 µL each of 50% glycerol stocks',K.SELECTION);bc=g.input('cpd_prepare_condition','Two 190 µL IP buffer washes; 5 µL IP buffer with 0.25 µL boiled salmon sperm DNA and antibodies overnight at 4 °C; one wash; resuspended in 5 µL IP buffer with 0.5 µL salmon sperm DNA',K.CONDITION);br=g.product('cpd_beads_ready','Blocked anti-CPD bead preparation (5.5 µL)',K.SELECTION);bw=g.product('cpd_prepare_waste','Removed bead buffer and wash fractions',K.WASTE)
    g.react('cpd_prepare','Prepare blocked anti-CPD beads',S.CLEANUP,((beads,R.TEMPLATE),(anti,R.SELECTION),(bc,R.CONDITION)),(br,bw));g.discard(bw,'Physical bead buffer and wash fractions.')
    op('cpd_bind','Capture CPD-containing strands with anti-CPD beads',S.BINDING,((br,R.SELECTION),condition('cpd_bind_condition','2.5 µL 8× IP buffer; overnight at 4 °C with rotation')),product='Damage-antibody binding mixture; lesion selection is not assumed perfect')
    clean('cpd_wash','Wash the anti-CPD beads','Wash buffers U, I, II, III and IV, then TE, at room temperature')
    op('cpd_elute','Elute the CPD-containing DNA',S.GENERIC,(condition('cpd_elution_condition','100 µL 1% SDS in TE, 65 °C, 10 min, 1100 rpm'),))
    clean('cpd_clean','Purify the recovered CPD-containing DNA','Eluate isolated; phenol–chloroform extraction and ethanol precipitation; dissolved in 6 µL 0.1× TE',
          kept='Recovered CPD-containing DNA from Pol II ChIP')
    op('extend','Copy from O3P until the polymerase stops at the lesion',S.EXTENSION,(inp('o3p','O3P extension primer '+O3P,K.OLIGO,R.STRUCTURAL,state=inventory('o3p')),inp('q5_extension','NEBNext Ultra II Q5 Master Mix'),condition('extend_condition','6 µL DNA, 7.5 µL Q5 master mix and 30 pmol (1.5 µL) O3P; 98 °C 50 s, then 65 °C 5 min')),product='O3P extension products: lesion-stalled and full-length copies, unextended primer and the damaged templates',
       state=extension_scene(denatured=False))
    op('exoi','Digest the excess single-stranded primer with exonuclease I',S.DIGESTION,(inp('exoi_enzyme','Exonuclease I (printed Exo1 in the supplement)'),condition('exoi_condition','1 µL, 37 °C, 15 min')), state=x.state)
    clean('extension_clean','Recover the extension products on beads and concentrate them','25 µL 0.1× TE added; 1.1× FragSelect XP beads (45.6 µL); elute in 100 µL; ethanol precipitate into 6.5 µL 0.1× TE',
          state=x.state)
    op('denature2','INFERRED eligible strand — denature O3P extension products',S.THERMAL_TREATMENT,
       (condition('denature2_condition','98 °C for 3 min, then 1 min in ice water'),),state=extension_scene(prior=x.state))
    op('ligate2','INFERRED eligible strand — ligate Ad2 to the denatured extension',S.LIGATION,
       ((ad2,R.STRUCTURAL),inp('ligase2','Instant Sticky-end Ligase Master Mix'),
        condition('ligate2_condition','1 µL of 40 µM Ad2 and 7.5 µL 2× ligase master mix, 4 °C overnight')),
       geometry=ad2_ligation_geometry(x.state),state=sealed_ad2_scene(x.state))
    clean('ad2_clean','Recover the Ad2 ligation products on beads','35 µL 0.1× TE added; 1.1× FragSelect XP beads (55 µL); elute in 15.5 µL 0.1× TE',state=sealed_ad2_scene(x.state, show_splint=False))
    production = g.product('qc_used', 'Production ligation product (15 µL)',
                           K.MOLECULAR, state=x.state)
    analytical = g.product('qc_rest', 'Analytical aliquot for Q5 PCR and PAGE (0.3 µL)',
                           K.QC, state=x.state)
    unused = g.product('qc_unused', 'Nominal 0.2 µL of untransferred ligation eluate',
                       K.MOLECULAR, state=x.state)
    qc_source = 'Published PADD-seq supplementary protocol, steps 52–53'
    g.react('qc', 'Allocate the recovered Ad2 ligation stock to production and quality control',
            S.SPLIT, ((x, R.TEMPLATE),), (production, analytical, unused), source=qc_source)
    g.mark_terminal(Terminal(unused.id, Disposition.UNRESOLVED,
                             'Untransferred nominal eluate remainder.'))
    i5 = inp('i5', 'NEBNext i5 primer (INFERRED standard body; index unassigned)',
             K.OLIGO, R.STRUCTURAL, state=I5_PRIMER)
    i7 = inp('i7', 'NEBNext i7 primer (INFERRED standard body; index unassigned)',
             K.OLIGO, R.STRUCTURAL, state=I7_PRIMER)
    def contacts(template):
        return StrandPCRGeometry(template, (PCRStrandContact('sealed', 'i5', I5_PRIMER, I5_ANNEAL),),
                                 KIT_SCOPE + ' The i5 arm pairs with the Ad2T body of the sealed '
                                 'strand. The i7 contact forms on the first i5 copy.')
    qc_mix = inp('qc_pcr_mix', 'Separate 5 µL analytical NEBNext Ultra II Q5 Master Mix aliquot')
    qc_water = inp('qc_pcr_water', '3.7 µL distilled water; 0.5 µL each of the i5 and i7 primers '
                   '(printed as 10 mM); 22 cycles of 98 °C 10 s and 65 °C 75 s',
                   K.CONDITION, R.CONDITION)
    qc_amplified = g.product('qc_amplified', 'Analytical amplicon preparation', K.QC)
    g.react('qc_pcr', 'Amplify the small analytical aliquot', S.PCR,
            ((analytical, R.TEMPLATE), i5, i7, qc_mix, qc_water), (qc_amplified,),
            geometry=contacts(analytical.state), source=qc_source)
    gel = inp('qc_page_condition', '5% polyacrylamide gel', K.CONDITION, R.CONDITION)
    qc_assayed = g.product('qc_assayed', 'Analytical gel material', K.QC)
    g.react('qc_page', 'Check analytical product length and quantity on the gel', S.GENERIC,
            ((qc_amplified, R.TEMPLATE), gel), (qc_assayed,),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(qc_assayed.id, Disposition.QC, 'Separate analytical branch.'))
    g.declare_reviewed_scope(('qc', 'i5', 'i7', 'qc_pcr_mix', 'qc_pcr_water', 'qc_pcr',
                              'qc_page_condition', 'qc_page'), qc_source)
    x = production
    library_state = final_library(production.state)
    pcr_conditions = condition('production_pcr_conditions',
                               '15 µL ligated DNA, 5 µL each of the i5 and i7 primers (printed as '
                               '10 mM) and 25 µL Ultra II Q5 master mix; 98 °C 30 s; 15 cycles of '
                               '98 °C 10 s and 65 °C 75 s; 65 °C 5 min')
    op('pcr','Add indexed P5 and P7 ends with the NEBNext i5 and i7 primers',S.PCR,
       (i5, i7, inp('q5_pcr','NEBNext Ultra II Q5 Master Mix'), pcr_conditions),
       product='Indexed PCR library (INFERRED NEBNext ends)', state=library_state,
       geometry=contacts(production.state))
    g.annotate(DetailView(
        'pcr', 'INFERRED — NEBNext i5 arm on the Ad2T-sealed strand',
        KIT_SCOPE, i5_extension(production.state).rows()))
    g.annotate(DetailView(
        'pcr', 'INFERRED — NEBNext i7 arm on the O3P complement of the first copy',
        'The 3′ 32 bases of the i7 Read 2 arm are identical to the printed O3P. The i7 primer '
        'therefore pairs, including its 3′ T, with the O3P-derived end of the i5 copy.',
        i7_extension(production.state).rows()))
    g.annotate(SourceDiscrepancy(
        'pcr', 'Printed i5/i7 primer concentration',
        (SourceClaim('Published Supplementary Protocol steps 52A and 53A (p. 16)',
                     'i5 and i7 primers are added from 10 mM stocks.'),
         SourceClaim('NEBNext Multiplex Oligos for Illumina manual E7600 v6.0, pp. 11–12',
                     'The vendor supplies the i5 and i7 primers at 10 μM.')),
        'The model keeps the printed volumes and the primer roles and does not use a '
        'working concentration.',
        'The printed unit is 1000-fold above the vendor stock concentration for the named '
        'NEB primers.',
        'The actual working concentration in the study is not stated.'))
    g.annotate(SourceDiscrepancy(
        'rpb_bind', 'Anti-RPB1 antibody amount',
        (SourceClaim('Published Methods, ChIP paragraph (PMC10085696)',
                     '25 μg of anti-RPB1 antibody per 167 μg of chromatin.'),
         SourceClaim('Published Supplementary Protocol step 19 (p. 14)',
                     '25 μl of anti-RPB1 antibody per 167 μg of chromatin.')),
        'The model names the antibody and leaves the amount unassigned.',
        'The two published statements use different units for the same antibody step.',
        'Neither source gives the stock concentration that would reconcile mass and volume.'))
    c=g.input('size1_condition','50 µL 0.1× TE, then 40 µL FragSelect XP beads, at least 5 min at room temperature; magnet',K.CONDITION);sup=g.product('size1_supernatant','Supernatant from the first bead cut',K.MOLECULAR,state=x.state);big=g.product('size1_beads','First bead-bound fraction; later fate unassigned',K.MOLECULAR)
    g.react('size1','Remove long fragments on the first bead cut and keep the supernatant',S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(sup,big));g.mark_terminal(Terminal(big.id,Disposition.UNRESOLVED,'The protocol transfers the supernatant; the fate of the first bead-bound fraction is unassigned.'));x=sup
    clean('size2', 'Recover the final size-selected library from fresh beads',
          '50 µL fresh beads; the bead-bound library is kept (target 300–1000 bp), washed twice '
          'with 70% ethanol and eluted in 16 µL 10 mM Tris-Cl pH 8.0', state=x.state)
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
    lib = g.product('library', 'Size-selected PADD-seq library', K.LIBRARY, state=retained.state)
    run_source = 'Published PADD-seq Methods line 99 and Supplementary Protocol Step 56'
    instrument = g.input('novaseq', 'Illumina NovaSeq', K.CONDITION, source=run_source)
    g.react('load', 'Submit the reserved stock for sequencing',
            S.GENERIC, ((retained, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('allocate_qubit', assay.id, 'measure_library_concentration'),
                             quant_source)
    g.declare_reviewed_scope((instrument.id, 'load', lib.id), run_source)
    from seqprimers import standard_primers
    g.sequence(lib, SequencingPlan(
        library=lib.state, primers=standard_primers(lib.state),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        read_length_basis='recommended',
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        limitation='The published Methods report paired NovaSeq acquisition; PE150 is the '
                   'supplementary protocol setting. The standard Illumina primer contacts '
                   'follow from the inferred NEBNext ends. Index-read acquisition, index '
                   'identities and cycle masks are not reported. Cutadapt excludes reads '
                   'with a 5′ Ad1 sequence, and damage sites are inferred two nucleotides '
                   'upstream of aligned reads.'))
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
         'chip_capture_condition', 'rnase_condition', 'pk_condition',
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
         'endprep', 'ligase1', 'ligate1_condition', 'ligate1', 'ad1_clean_condition', 'ad1_clean',
         'o3p', 'q5_extension', 'extend_condition', 'extend', 'exoi_enzyme', 'exoi_condition',
         'exoi', 'extension_clean_condition',
         'extension_clean', 'ad2t', 'ad2b', 'ad2_anneal_condition', 'ad2_anneal', 'ad2_aliquot',
         'denature2_condition', 'denature2', 'ligase2', 'ligate2_condition', 'ligate2', 'ad2_clean_condition', 'ad2_clean'),
        'Published PADD-seq Methods, PMC10085696 line 99, Supplementary Table S1 and '
        'supplementary Pol II–CPD protocol through step 51. The scope covers the printed '
        'orders and proceeding operations, while the complete sealed geometry remains open.',
    )
    g.declare_reviewed_scope(
        ('denature1', 'denature1_condition', 'cpd_antibody_stock', 'cpd_bead_stock',
         'cpd_prepare_condition', 'cpd_prepare', 'cpd_bind_condition', 'cpd_bind', 'cpd_wash_condition',
         'cpd_wash', 'cpd_elution_condition', 'cpd_elute', 'cpd_clean_condition', 'cpd_clean'),
        'Published PADD-seq Methods and Supplementary Protocol, denaturation after Ad1 '
        'ligation, anti-CPD bead preparation, immunoprecipitation and recovery.',
    )
    g.declare_reviewed_scope(
        ('pcr', 'q5_pcr', 'production_pcr_conditions', 'size1_condition', 'size1',
         'size2_condition', 'size2'),
        'Published PADD-seq Supplementary Protocol steps 53–55 and Methods line 99 '
        '(NEBNext Multiplex Oligos for Illumina), production PCR and two-stage size '
        'selection. Primer bodies follow the standard NEBNext i5/i7 design; the printed '
        '10 mM unit is a declared discrepancy.',
    )
    g.add_source_item(SourceItem(
        'ad2_reference', 'One compatible Ad2-ligated O3P product shown in the inferred regional view',
        'Published Table S1 and supplementary Protocol. The five terminal bases, splint '
        'members, product populations and whole geometry remain unassigned.',
    ))
    g.cover_source_item(SourceCoverage('ad2_reference', 'modelled', 'ligate2',
                                       'Scope is the local splinted geometry and selected product.'))
    g.add_source_item(SourceItem(
        'pending', 'Historical kit and UDI/read geometry, native Ad2 junctions, antibody amount '
        'and printed 10 mM primer units',
        'Published Methods line 99 and Supplementary Protocol steps 19, 43–56; Damage-seq '
        'SI (Hu et al. 2016) adapter section; NEB E7600 v6.0 pp. 11–12.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'pcr',
        'Standard NEBNext dual-index i5/i7 primers are drawn as inferred (2026-12-20 vendor '
        'rule); index identities and index-read acquisition stay unassigned. The Ad2 junction '
        'is a representative member of a random splint pool whose bases vary by molecule. '
        'The antibody amount and 10 mM primer unit are declared source discrepancies.'))
    return g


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
        c('O3P is the complete printed 32-nt order', 'O3P'+O3P+'Ad2T' in text, True)
        c('Supplement prints 10 mM i5/i7 stocks (declared discrepancy)',
          text.count('10mMi5Primer'), 2)
    lib=g.materials['library'].state
    c('Final library carries both NEBNext index windows',
      [p.name for p in lib.segments if p.feature is not None], ['i5 index', 'i7 index'])
    c('PCR template is the Ad2T-sealed production strand', g.steps['pcr'].inputs[0].material, 'qc_used')
    c('Two published discrepancies declared',
      sorted(a.target for a in g.annotations if isinstance(a, SourceDiscrepancy)), ['pcr', 'rpb_bind'])
    c('Graph is publishable', g.publication_problems(), [])
    c.report()
if __name__=='__main__':selftest()
