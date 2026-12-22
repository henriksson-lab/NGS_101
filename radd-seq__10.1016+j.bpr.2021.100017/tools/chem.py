"""Protocol-owned RADD oxidation damage preparation; private partial model."""
TITLE='RADD-seq selected oxidation-damage route'
AUTHORITY='Published PMC8651515 main76–108/130–141; DocumentS1 FigS1–S5captions only;2originals. TruSeq Nano DNA Library Prep Guide 15041110 Rev. D downstream end prep and ligation.'
INITIAL='Source2.2ug extracted U2OSgenomicDNA after50mMKBrO3 1h andPBSwash; damage sample selected, independent1hrepairedsample and negativecontrols separate'
CELL_INPUT=False
READOUT = ('The Methods report 50-base single-end reads on HiSeq 2500. The immediate-damage '
           'U2OS run SRR13576545 contains 72,344,889 single reads of 51 bases. The source '
           'does not reconcile the reported and archived lengths. Read coverage is compared '
           'among damage, repair and input preparations. The archived run has no index stream.')
DEFERRED='Exact study TruSeq Nano adapter/primer orders and GenElute/QIAquick kit originals remain open. Main30ulrepair→120ulhydratedsonicationtransfer→500ulIP-input volume/mass bridge unassigned, not a fabricated inaccessible disclosure document. No confirmed missing claim.'
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DepositedReadLayout,DetailView,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from pcr import PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
import illumina as il
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role

PAGE_FILE = "radd-seq.html"
KIT_GUIDE="Illumina TruSeq Nano DNA Library Prep Reference Guide 15041110 Rev. D, June 2015"
READ_ARMS = 'Illumina Adapter Sequences 1000000002694 v22, TruSeq DNA/RNA CD and Single Indexes, pp. 78–80'
RADD_RUN = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR13576545&rettype=full&retmode=xml'


RADD_INSERT = Construct([
    Segment('RADD-enriched genomic insert', 'N' * 24, placeholder=True,
            note='Schematic span. Insert length and biotin-dU positions are unresolved.'),
], name='Representative RADD-enriched fragment')


I7_FEATURE = feature('radd_i7', 'sample_index', 'unknown')
UNIVERSAL = il.NEBNEXT_UNIVERSAL_PRIMER          # TruSeq Universal Adapter, 3′ T
INDEXED_HEAD = il.CANONICAL_ARM_READ2            # indexed adapter 5′ part after the insert dA
UNPAIRED_ARMS = ('P5 universal arm', 'indexed arm', 'i7 index', 'P7 arm complement')
STANDARD_BASIS = ('The study names the TruSeq Nano kit without an adapter member. Under the '
                  '2026-12-20 standard-chemistry rule the TruSeq single-index Y adapter and the '
                  'P5/P7 PCR primer cocktail are drawn from Illumina Adapter Sequences, inferred.')


def adapter_arms():
    universal = [Segment('P5 universal arm', UNIVERSAL[:-13], 'p5', inferred=True),
                 Segment('universal stem', UNIVERSAL[-13:-1], 'r1', inferred=True),
                 Segment('adapter dT', 'T', 'r1', inferred=True)]
    indexed = [Segment('indexed stem', INDEXED_HEAD[:12], 'r2', inferred=True),
               Segment('indexed arm', INDEXED_HEAD[12:], 'r2', inferred=True),
               Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
               Segment('P7 arm complement', revcomp(il.P7), 'p7', inferred=True)]
    return universal, indexed


def y_adapter():
    universal, indexed = adapter_arms()
    sc = Scene()
    sc.strand('universal', universal, label='INFERRED — TruSeq universal adapter strand')
    sc.anneal('indexed', indexed, to='universal', pair=('indexed stem', 'universal stem'),
              label='INFERRED — TruSeq indexed adapter strand', mod5='p',
              unpaired=('indexed arm', 'i7 index', 'P7 arm complement'))
    sc.ligation_end('universal', 'adapter dT', kind='cohesive', polarity='3-prime', owner='adapter')
    return sc


def adapted_duplex(insert):
    """Y adapters sealed at both dA-tailed ends of the retained duplex."""
    universal, indexed = adapter_arms()
    opposite, = complement_segments([insert], suffix=' complement')
    top = [*universal, insert, Segment('insert dA', 'A', inferred=True), *indexed]
    bottom = [*universal, opposite, Segment('opposite insert dA', 'A', inferred=True), *indexed]
    state = Scene()
    state.strand('top', top, label='INFERRED — TruSeq Y adapters at both ends')
    state.anneal('bottom', bottom, to='top', pair=(opposite.name, insert.name), unpaired=UNPAIRED_ARMS)
    state.junction('top', 'adapter dT', insert.name, 'Adapter dT joined to the insert')
    state.junction('top', 'insert dA', 'indexed stem', 'Insert dA joined to the indexed strand')
    return state


def final_library(insert):
    lib = Construct([
        Segment('P5 and Read 1 arm', UNIVERSAL, 'r1', inferred=True), insert,
        Segment('insert dA', 'A', inferred=True),
        Segment('Index 1 / Read 2 arm', INDEXED_HEAD, 'r2', inferred=True),
        Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
        Segment('P7 arm complement', revcomp(il.P7), 'p7', inferred=True),
    ], name='INFERRED — TruSeq single-indexed RADD-seq library')
    primers = sequencing_primers()
    problems = sp.verify(lib, primers, tuple(p.role for p in primers))
    if problems:
        raise ValueError('invalid RADD-seq library: ' + '; '.join(problems))
    return lib


def sequencing_primers():
    return (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


def render_page():
    from chemdraw import MolecularState, Workflow
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    materials = graph.materials
    start = materials['nano_tailed']
    route = Workflow(MolecularState('Enriched RADD fragments after end repair and dA tailing',
                                   tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('nano_ligated', 'INFERRED — attach TruSeq Y adapters',
         'Each adapter dT pairs with an insert dA; the forked arms stay unpaired.'),
        ('nano_amplified', 'INFERRED — amplify with P5/P7 primers',
         'PCR copies the ligated strands into the single-indexed library.'),
    ):
        state = materials[key].state
        rows = state.rows() if hasattr(state, 'rows') else Scene.duplex(list(state.segments), label=state.name).rows()
        route.react(title, rows, note=note)
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>RADD-seq</h1>',
        info('RADD-seq (repair-assisted damage detection) excises oxidative lesions with OGG and '
             'Endo IV, fills the gaps with biotin-dUTP, captures the biotin-marked fragments with '
             'anti-biotin beads and sequences them to map damage. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — ' + STANDARD_BASIS + ' Genomic insert bases are placeholders.'),
        AnnotationSlot.INTRO,
        '<details><summary>Lesion repair labelling and biotin capture</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'nano_tailed')),
        '</details>',
        '<h2>From the enriched fragments to the sequenced library</h2>',
        workflow_panel(route),
        '<details><summary>Complete repair, capture and library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('submitted_library', note=(
            'Read 1 maps the enriched DNA to the human genome to measure coverage near lesions, '
            'compared with repair and input libraries. The archived run has no index stream.'),
            caption='INFERRED — TruSeq single-indexed library and read direction'),
        '<p class="research-notes"><a href="01_radd-seq.html">Research notes</a></p>',
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL if CELL_INPUT else K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        ins=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        kw={}
        if kind==S.MAGIC:kw['reason']='Source-specific compound transition or molecular geometry remains unassembled in this selected model.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR);g.react(key,label,kind,ins,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
    def qiaquick(key, label):
        nonlocal x
        column = g.input(key + '_condition', 'QIAquick PCR Purification silica spin column and supplies',
                         K.SELECTION)
        eluate = g.product(key + '_kept', 'Recovered DNA eluate', K.MOLECULAR, state=x.state)
        excluded = g.product(key + '_waste', 'Excluded column flow-through and wash fractions', K.WASTE)
        g.react(key, label, S.CLEANUP,
                ((x,R.TEMPLATE), (column,R.SELECTION)), (eluate,excluded))
        g.discard(excluded, 'Physical column fractions; exact DNA and reagent carryover remain open.')
        x = eluate
    def split(key,label,rest_label,disposition=Disposition.UNRESOLVED):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR);r=g.product(key+'_rest',rest_label,K.QC if disposition==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,disposition,rest_label));x=y
    op('ogg','Source20ul:2.2ugDNA/2ul10xNEBuffer4/2ulBSA1mgml/1ulhOGG10.5mgml,37C30min',S.DIGESTION,'Source hOGG1','Source excision-generated AP-sites, released lesion bases and incompletely processedDNA; no instantaneous lesionremoval fromphysicaltube')
    op('endoiv','Source add1ulEndoIV10000Uml,37C30min',S.DIGESTION,'Source EndonucleaseIV','Source AP-incised sites/source-described gaps plus uncleavedAP/lesionDNA; exact sugar-remnant/end chemistry unassembled')
    bs=g.input('bst','Source0.5ulBstDNApolymeraseLargeFragment8000Uml',K.CATALYST);ta=g.input('taq','Source0.5ulTaqDNApolymerase5000Uml',K.CATALYST);li=g.input('taq_ligase','Source0.4ulTaqDNA Ligase40000Uml',K.CATALYST)
    nts=g.input('repair_nts','Source0.3ul1mMdNTPmixture A/G/C plusbiotinylateddUTP (no source dTTP substitution)',K.MOLECULAR,chemical_state={'nucleotides':('dATP','dGTP','dCTP','biotin-dUTP'),'biotinylated_base':'U'})
    rc=g.input('repair_condition','Source total30ul,add0.5ul10xbuffer4/0.5ul1mgmlBSA/1.2ul50mMNAD+/water;65C30min',K.CONDITION)
    marked=g.product('repair_product','Source Bst-displacement/Taq-exonucleolysis-extension/Taq-ligation mixture with biotin-dU-incorporated repairedDNA, unprocessedlesion/AP/nickedDNA and free reagents; no exact completedrepair guarantee',K.MOLECULAR)
    g.react('repair','Source simultaneous Bst/Taq/Taqligase thirdreaction, not invented serialenzymeadditions',S.EXTENSION,((x,R.TEMPLATE),(bs,R.CATALYST),(ta,R.CATALYST),(li,R.CATALYST),(nts,R.STRUCTURAL),(rc,R.CONDITION)),(marked,));x=marked
    op('hydrate','Source hydratedDNA preparation before120ultransfer;30→120ulvolume/mass bridge unassigned',S.GENERIC,'Source aqueous preparation; hydrationamount/wholemass relationunassigned','Source hydrated DNA preparation; no added DNA molecules assumed')
    split('sonication_aliquot','Source120ulhydratedDNA transferredtoCovarismicrotube','Untransferred preparation mass/fateunassigned')
    op('sonicate','SourceCovarisS22010min175W20percentduty200cycles/burst,prechilled4C;target~150bp',S.FRAGMENTATION,'Source sonication','Source fragmented biotin-marked/unmarked DNA and free nucleotides/reagents; nominal150bp not exactgeometry')
    qiaquick('post_shear_clean', 'After sonication, bind DNA to silica, wash away excess nucleotides and recover the eluate')
    op('ip_volume_bridge','Source DNApreparation for500ulIP; columneluate-to500ulvolume/mass bridge unassigned',S.GENERIC,'Source aqueousIPpreparation; exactmass/hydrationunassigned','Source500ulscaleIP-input preparation')
    split('ip_aliquot','Source500ulfragmentedDNA selectedforpreclear','Any untransferred DNA stock; amount/fateunassigned')
    # Independent preparation of source70ul ProteinG, with real50/20ul physical subdivision.
    pg = g.input('protein_g_stock', 'Protein G bead stock, 70 µL', K.MOLECULAR)
    ip_buffer = g.input('protein_g_wash_condition', 'IP buffer (10 mM Tris pH 7, 1 mM EDTA, 150 mM NaCl)', K.CONDITION)
    washed = g.product('washed_protein_g', 'Washed Protein G beads', K.MOLECULAR)
    wash_waste = g.product('protein_g_waste', 'Separated bead wash fractions', K.WASTE)
    g.react('protein_g_wash', 'Wash the Protein G beads twice with 70 µL IP buffer',
            S.CLEANUP, ((pg, R.TEMPLATE), (ip_buffer, R.CONDITION)), (washed, wash_waste))
    g.discard(wash_waste, 'Separated wash fractions.')
    resuspended = g.product('resuspended_protein_g', 'Protein G beads suspended in IP buffer', K.MOLECULAR)
    g.react('protein_g_resuspend', 'Resuspend washed beads in 70 µL IP buffer', S.GENERIC,
            ((washed, R.TEMPLATE), (ip_buffer, R.CONDITION)), (resuspended,),
            changes_molecule=False)
    pg50=g.product('protein_g_50','Source50ulProteinGportion foranti-biotinloading',K.MOLECULAR);pg20=g.product('protein_g_20','Source20ulProteinGportion forDNApreclear',K.SELECTION)
    g.react('protein_g_split','Physical source70ul→50ulantibodytube1+20ulprecleartube2',S.SPLIT,((resuspended,R.TEMPLATE),),(pg50,pg20))
    ab=g.input('antibiotin','Source5ug anti-biotinantibody from1mgmlstock',K.SELECTION);ac=g.input('antibody_condition','Source tube1incubation2h4Crotation/vibration',K.CONDITION);abmix=g.product('antibody_loading_mix','Source antibody/ProteinG binding mixture; includesunboundantibody',K.MOLECULAR)
    g.react('antibody_load','Source independent anti-biotin loadingon50ulProteinG',S.BINDING,((pg50,R.TEMPLATE),(ab,R.SELECTION),(ac,R.CONDITION)),(abmix,))
    mag=g.input('antibody_magnet_condition','Source tube1magneticpulldown',K.CONDITION);loaded=g.product('antibody_beads','Source prepared anti-biotinProteinGbeads fromtube1',K.SELECTION);super1=g.product('antibody_supernatant','Source tube1supernatant afterloading',K.WASTE)
    g.react('antibody_magnet','Source removeantibodyloading supernatant',S.CLEANUP,((abmix,R.TEMPLATE),(mag,R.CONDITION)),(loaded,super1));g.discard(super1,'Source explicitlydiscardstube1supernatant beforeDNAtransfer.')
    preclear_source = 'Published RADD-seq Methods, Immunoprecipitation (PMC8651515)'
    pc = g.input('preclear_condition', 'Tube 2 incubation: fragmented DNA with its 20 µL Protein G portion',
                 K.CONDITION, source=preclear_source)
    preclear_mix = g.product('preclear_mixture', 'Tube 2 after incubation, with free DNA and bead-associated material',
                             K.MOLECULAR)
    g.react('preclear', 'Incubate fragmented DNA with the independent preclear bead portion',
            S.BINDING, ((x, R.TEMPLATE), (pg20, R.SELECTION), (pc, R.CONDITION)),
            (preclear_mix,), source=preclear_source)
    preclear_magnet = g.input('preclear_magnet', 'Tube 2 magnetic separation', K.CONDITION,
                              source=preclear_source)
    capture_candidate = Scene.duplex(list(RADD_INSERT), label='Representative candidate duplex interior')
    capture_candidate.note('top', 'The repair-associated biotin mark is carried on the DNA. '
                           'Its positions are unresolved.')
    capture_candidate.strand('other candidates', [role('Other marked and unmarked fragments in the input')])
    free = g.product('precleared_dna', 'Tube 2 supernatant DNA transferred to tube 1',
                     K.MOLECULAR, state=capture_candidate)
    prebound = g.product('preclear_beads', 'Separated preclear beads and associated material',
                         K.MOLECULAR)
    g.react('recover_preclear_supernatant', 'Recover tube 2 supernatant after magnetic pull-down',
            S.CLEANUP, ((preclear_mix, R.TEMPLATE), (preclear_magnet, R.CONDITION)),
            (free, prebound), source=preclear_source)
    g.mark_terminal(Terminal(prebound.id, Disposition.UNRESOLVED,
                             'The separated bead fraction has no assigned downstream use.'))
    g.declare_reviewed_scope(('preclear', 'preclear_magnet', 'recover_preclear_supernatant'),
                             preclear_source)
    bc=g.input('capture_condition','Source transferDNA-supernatant2toantibodybeads1;overnight4Crotation/vibration',K.CONDITION);bound=g.product('ip_bound','Source anti-biotin-capturedDNA/beads with imperfectrecovery/specificity',K.MOLECULAR);unbound=g.product('ip_unbound','Source noncapturedDNA fraction afterIP; laterfateunassigned',K.MOLECULAR)
    g.react('capture','Source captureonpreparedanti-biotinProteinG, no fresh antibody/bead addition',S.AFFINITY_CAPTURE,((free,R.TEMPLATE),(loaded,R.SELECTION),(bc,R.CONDITION)),(bound,unbound));g.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,'Source workup transfersretainedbeads; exact noncaptured fractionfate unassigned.'));x=bound
    clean('ip_wash','Source seven700ulIPbufferwashes5min4Crotation/vibration; capturedbeadsretained')
    op('elute_digest','Source40ulelutionbuffer10mMTE/1mgmlProteinaseK/0.5percentSDS50C3h900rpm',S.DEPROTEINIZATION,'SourceProteinaseK','Source releasedDNA/proteinfragments/SDS andbeads in same tube beforemagneticseparation')
    recovered_insert = Scene.duplex(list(RADD_INSERT), label='Representative enriched duplex interior')
    recovered_insert.note('top', 'Native termini and the positions of biotin-dU are omitted.')
    ec=g.input('elution_magnet','Source postelutionmagneticpulldown',K.CONDITION);eluate=g.product('eluate','Source recoveredDNA-containing eluate',K.MOLECULAR,state=recovered_insert);eb=g.product('elution_beads','Source co-separatedspentbeads/residualDNA; laterfateunassigned',K.MOLECULAR)
    g.react('elution_separate','Source separateDNAeluatefrombeads',S.CLEANUP,((x,R.TEMPLATE),(ec,R.CONDITION)),(eluate,eb));g.mark_terminal(Terminal(eb.id,Disposition.UNRESOLVED,'No assumed completeDNArelease or beadrecycling.'));x=eluate
    qiaquick('ip_clean', 'Recover immunoenriched DNA by silica binding, wash and elution')
    interior = Construct(x.state.strands['top'].segs, name='Selected recovered RADD duplex interval')
    blunt = blunt_duplex_scene(interior, label="Representative blunt end-repaired DNA")
    blunt.note('top', 'The study omits the kit size selection; no sized fraction is asserted here.')
    end_mix=g.input('nano_end_mix','TruSeq Nano end repair mix',K.CATALYST,source=KIT_GUIDE)
    repaired=g.product('nano_end_repaired','End-repaired DNA represented by a blunt duplex',
                       K.MOLECULAR,state=blunt,inferred=True,source=KIT_GUIDE)
    g.react('library_kit','INFERRED — TruSeq Nano blunt end repair',
            S.END_REPAIR,((x,R.TEMPLATE),(end_mix,R.CATALYST)),(repaired,))
    tail_mix=g.input('nano_tail_mix','TruSeq Nano A-tailing mix',K.CATALYST,source=KIT_GUIDE)
    tail_state=dA_tailed_scene(EndPreparedDuplex(repaired.state.strands['top'].segs, None, "A",
                                                overhang_inferred=True),
                               label="Representative duplex with opposed 3′ dA overhangs")
    tailed=g.product('nano_tailed','End-repaired DNA with opposite 3′ dA overhangs',
                     K.MOLECULAR,state=tail_state,inferred=True,source=KIT_GUIDE)
    g.react('nano_a_tail','INFERRED — add 3′ dA overhangs',S.TAILING,
            ((repaired,R.TEMPLATE),(tail_mix,R.CATALYST)),(tailed,))
    adapter_input=g.input('nano_adapter','INFERRED — TruSeq single-index Y adapter',K.ADAPTER,
                          state=y_adapter(),inferred=True,source=KIT_GUIDE)
    ligase=g.input('nano_ligase','TruSeq Nano ligation mix',K.CATALYST,source=KIT_GUIDE)
    adapted=adapted_duplex(interior.segments[0])
    ligated=g.product('nano_ligated','Source library precursor with adapter-bearing DNA',
                      K.MOLECULAR,state=adapted,inferred=True,source=KIT_GUIDE)
    g.react('nano_ligate','INFERRED — add the kit adapter to the recovered dA-tailed DNA',
            S.LIGATION,((tailed,R.TEMPLATE),(adapter_input,R.STRUCTURAL),(ligase,R.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.known(
                'cohesive', tailed.state, adapter_input.state,
                statement='The TruSeq Y adapter 3′ dT pairs with each insert dA (standard Illumina '
                          'chemistry, inferred); the indexed strand 5′ phosphate seals to the dA.'))
    ligation_workup = KIT_GUIDE + ', Ligate Adapters and Clean Up Ligated Fragments, pp. 19–20'
    stop = g.input('nano_ligation_stop_buffer', 'TruSeq Nano Stop Ligation Buffer',
                   K.CONDITION, source=ligation_workup)
    stopped = g.product('nano_stopped_ligation', 'Stopped ligation mixture, including companion species',
                        K.MOLECULAR, state=adapted, inferred=True, source=ligation_workup)
    g.react('nano_stop_ligation', 'INFERRED — stop the adapter ligation', S.QUENCHING,
            ((ligated, R.TEMPLATE), (stop, R.CONDITION)), (stopped,), source=ligation_workup)
    first_beads = g.input('nano_recovery_beads_1', 'Fresh Sample Purification Beads for round 1',
                          K.SELECTION, source=ligation_workup)
    second_beads = g.input('nano_recovery_beads_2', 'Fresh Sample Purification Beads for round 2',
                           K.SELECTION, source=ligation_workup)
    recovered = stopped
    for number, beads in enumerate((first_beads, second_beads), start=1):
        kept = g.product(f'nano_recovered_{number}', f'Ligated DNA eluate from cleanup round {number}',
                         K.MOLECULAR, state=adapted, inferred=True, source=ligation_workup)
        waste = g.product(f'nano_recovery_waste_{number}', f'Cleanup round {number} excluded fractions',
                          K.WASTE)
        g.react(f'nano_recover_{number}', f'INFERRED — recover the ligated DNA eluate, round {number}',
                S.CLEANUP, ((recovered, R.TEMPLATE), (beads, R.SELECTION)), (kept, waste),
                source=ligation_workup)
        g.discard(waste, 'Physical kit workup with unquantified recovery and carryover.')
        recovered = kept
    g.declare_reviewed_scope(
        ('nano_ligation_stop_buffer', 'nano_stop_ligation', 'nano_recovery_beads_1',
         'nano_recover_1', 'nano_recovery_beads_2', 'nano_recover_2'), ligation_workup)
    primer_mix=g.input('nano_primer_mix','INFERRED — TruSeq PCR Primer Cocktail (P5/P7)',K.MOLECULAR,
                       source=KIT_GUIDE, inferred=True)
    first=g.product('nano_forward','P5 primer of the cocktail',K.OLIGO,
                    state=Construct([Segment('P5 primer', il.P5, 'p5', inferred=True)]))
    other=g.product('nano_reverse','P7 primer of the cocktail',K.OLIGO,
                    state=Construct([Segment('P7 primer', il.P7, 'p7', inferred=True)]))
    g.react('nano_primer_components','Identify the two primers of the kit cocktail',
            S.GENERIC,((primer_mix,R.STRUCTURAL),),(first,other),changes_molecule=False)
    pcr_mix=g.input('nano_pcr_mix','TruSeq Nano enhanced PCR mix',K.CATALYST,source=KIT_GUIDE)
    amplified=g.product('nano_amplified','Indexed library copies among PCR products',
                        K.MOLECULAR,state=final_library(interior.segments[0]),
                        inferred=True,source=KIT_GUIDE)
    g.react('nano_amplify','INFERRED — amplify the adapter-bearing DNA with P5/P7 primers',S.PCR,
            ((recovered,R.TEMPLATE),(first,R.STRUCTURAL),(other,R.STRUCTURAL),(pcr_mix,R.CATALYST)),(amplified,),
            geometry=StrandPCRGeometry(
                recovered.state, (PCRStrandContact('top', other.id, other.state, len(il.P7)),),
                'INFERRED — the P7 primer pairs with the 3′ end of the indexed arm on each ligated '
                'strand; the P5 primer pairs with the copy of the universal arm.', template_id=recovered.id))
    post_pcr_beads=g.input('nano_amplified_cleanup_beads','TruSeq Nano post-PCR purification beads',
                          K.SELECTION,source=KIT_GUIDE)
    library=g.product('library','Recovered sequencing library',K.LIBRARY,state=amplified.state,
                       inferred=True,source=KIT_GUIDE)
    post_pcr_waste=g.product('nano_amplified_cleanup_waste','Post-PCR purification fractions',K.WASTE)
    g.react('nano_amplified_cleanup','INFERRED — recover the amplified library by kit cleanup',
            S.CLEANUP,((amplified,R.TEMPLATE),(post_pcr_beads,R.SELECTION)),(library,post_pcr_waste))
    g.discard(post_pcr_waste,'Physical kit workup with unquantified recovery and carryover.')
    qc_input = g.product('nano_qc_aliquot', 'Conditional aliquot for library sizing or quantification',
                         K.QC, inferred=True)
    acquisition_stock = g.product('nano_acquisition_stock', 'Recovered library stock for sequencing',
                                  K.LIBRARY, state=library.state, inferred=True)
    g.react('allocate_nano_validation', 'INFERRED — separate a library-validation aliquot',
            S.SPLIT, ((library,R.TEMPLATE),), (acquisition_stock,qc_input),
            changes_molecule=False,source=KIT_GUIDE + ', Validate Libraries p. 24')
    g.mark_terminal(Terminal(qc_input.id,Disposition.QC,
                             'Guide references qualitative sizing and distinct quantification. Actual study assays remain open.'))
    run_source = 'Published RADD-seq Methods, DNA sequencing, PMC8651515 line 108'
    platform = g.input('hiseq_2500', 'Illumina HiSeq 2500', K.CONDITION, source=run_source)
    submitted = g.product('submitted_library', 'Recovered RADD-seq library submitted for sequencing',
                          K.LIBRARY, state=acquisition_stock.state, inferred=True)
    g.react('submit_library', 'Submit the reserved library to HiSeq 2500',
            S.GENERIC, ((acquisition_stock,R.TEMPLATE),(platform,R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((platform.id, 'submit_library', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        library=submitted.state, primers=sequencing_primers(), unassigned_roles=('Index 1 (i7)',),
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        deposited_reads=(DepositedReadLayout('SRR13576545', (('Read 1', 51),), RADD_RUN),),
        read_uses={'Read 1': 'include'},
        limitation=READOUT))
    g.declare_reviewed_scope(
        ('input', 'ogg', 'ogg_stock', 'endoiv', 'endoiv_stock', 'repair', 'bst', 'taq',
         'taq_ligase', 'repair_nts', 'repair_condition', 'hydrate', 'hydrate_stock',
         'sonication_aliquot', 'sonicate', 'sonicate_stock', 'post_shear_clean',
         'post_shear_clean_condition', 'ip_volume_bridge', 'ip_volume_bridge_stock'),
        'Published PMC8651515, DNA extraction through DNA fragmentation, lines 76–96.')
    g.declare_reviewed_scope(
        ('ip_aliquot', 'protein_g_stock', 'protein_g_wash', 'protein_g_wash_condition',
         'protein_g_resuspend', 'protein_g_split', 'antibiotin', 'antibody_condition',
         'antibody_load', 'antibody_magnet', 'antibody_magnet_condition', 'preclear_condition',
         'capture', 'capture_condition', 'ip_wash', 'ip_wash_condition', 'elute_digest',
         'elute_digest_stock', 'elution_magnet', 'elution_separate', 'ip_clean', 'ip_clean_condition'),
        'Published PMC8651515, Immunoprecipitation, lines 98–100.')
    g.declare_reviewed_scope(
        ('nano_end_mix', 'library_kit', 'nano_tail_mix', 'nano_a_tail', 'nano_adapter',
         'nano_ligase', 'nano_ligate', 'nano_primer_mix', 'nano_primer_components',
         'nano_pcr_mix', 'nano_amplify', 'nano_amplified_cleanup_beads',
         'nano_amplified_cleanup', 'allocate_nano_validation'),
        KIT_GUIDE + '; shared end intervals from ' + READ_ARMS + '.')
    g.add_source_item(SourceItem('pending',DEFERRED,
                    'Selected source scope only; incomplete linked-source and native geometry review.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'nano_amplify', reason=PENDING_REVIEW))
    return g


PENDING_REVIEW = (
    'Reviewed 2026-12-21: published PMC8651515 Methods lines 76–108 and Document S1 figure '
    'captions. The study names TruSeq Nano without an adapter member or primer orders; under the '
    '2026-12-20 standard-chemistry rule the TruSeq single-index Y adapter and P5/P7 PCR cocktail '
    'are drawn inferred. GenElute and QIAquick are standard silica cleanups whose guides add no '
    'molecular geometry. The volume/mass bridge between repair, sonication and IP is an '
    'unassigned quantity recorded in the graph, not a missing reaction; the index member and the '
    '50 vs 51 read length remain read limitations.')

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('EndoIV follows actual hOGG1stage',g.steps['endoiv'].inputs[0].material,'ogg_product')
    c('Repair consumes incised preparation',g.steps['repair'].inputs[0].material,'endoiv_product')
    c('Bst/Taq/Taqligase added in one reaction',[p.material for p in g.steps['repair'].inputs if p.role==R.CATALYST],['bst','taq','taq_ligase'])
    c('Source nucleotide pool retains biotin-dU',g.materials['repair_nts'].chemical_state['nucleotides'],('dATP','dGTP','dCTP','biotin-dUTP'))
    c('Physical free-nucleotide cleanup after sonication',g.steps['post_shear_clean'].inputs[0].material,'sonicate_product')
    c('ProteinG50/20 from same washedstock',g.steps['protein_g_split'].inputs[0].material,'resuspended_protein_g')
    c('Preclear uses only20ulportion',[p.material for p in g.steps['preclear'].inputs if p.role==R.SELECTION],['protein_g_20'])
    c('Antibody50ulportion prepared independently',g.steps['antibody_load'].inputs[0].material,'protein_g_50')
    c('Antibody supernatant explicitly discarded',g.terminals['antibody_supernatant'].disposition,Disposition.DISCARD)
    c('IP receives transferred preclear supernatant',g.steps['capture'].inputs[0].material,'precleared_dna')
    c('IP consumes produced antibodybeads',[p.material for p in g.steps['capture'].inputs if p.role==R.SELECTION],['antibody_beads'])
    c('No fresh antibody added during DNAcapture',sum(p.material=='antibiotin'for st in g.steps.values()for p in st.inputs),1)
    c('Nonspecific bead-bound DNA fate explicit',g.terminals['preclear_beads'].disposition,Disposition.UNRESOLVED)
    c('Proteinase precedes physicalelution',g.steps['elution_separate'].inputs[0].material,'elute_digest_product')
    c('TruSeq receives physically purified eluate',g.steps['library_kit'].inputs[0].material,'ip_clean_kept')
    c('No second fragmentation or size-selection transition',sum(st.kind==S.FRAGMENTATION for st in g.steps.values()),1)
    c('PCR fallback renders the recovered ligation precursor',
      g.steps['nano_amplify'].geometry.template is g.materials['nano_recovered_2'].state, True)
    c('Post-PCR recovery consumes amplified DNA',
      g.steps['nano_amplified_cleanup'].inputs[0].material, 'nano_amplified')
    c('The library PCR contact is on the ligated top strand',
      g.steps['nano_amplify'].geometry.contacts[0].strand, 'top')
    lib = g.materials['submitted_library'].state
    c('Library keeps the TruSeq read arms and the A:T junction',
      (lib.segments[0].top.endswith(il.TRUSEQ_READ1), lib.segments[2].top, lib.segments[3].top),
      (True, 'A', il.CANONICAL_ARM_READ2))
    c('Deposited length remains distinct from the paper',
      (g.sequencing['submitted_library'].read_lengths,
       g.sequencing['submitted_library'].deposited_reads[0].reads),
      ({'Read 1': 50}, (('Read 1', 51),)))
    c('Graph passes the publication contract',g.publication_problems(),[])
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
if __name__=='__main__':selftest()
