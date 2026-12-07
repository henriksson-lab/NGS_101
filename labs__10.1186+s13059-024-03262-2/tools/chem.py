"""Source-owned private partial LABS preparation; no historical kit inheritance."""
TITLE='LABS selected extracted-cfDNA route'
AUTHORITY='Published PMC11177480 main129/211–237,SI FigS1caption and TableS1cfDNAcomparison rows;published source and follow-up June 2023 Roche KK8541 guide.'
INITIAL='Source extracted cfDNA; plasma extraction/cfDNA nativefragment lengths not equated with150–400bp fragmentedgDNA comparison'
CELL_INPUT=False
READOUT='PublishedTableS1cfDNAcomparison rows specify SE75. No NextSeq500 SR80 assumption inherited from separately described MethylC/EpiGnome comparators. DNA uracil chemistry afterbisulfite is distinct from RNA U and sequencedDNA T; complete kit/index/primer landing geometry remains unassembled.'
DEFERRED='Historical guides for KAPA HyperPrep KK8504, MethylCode MECOV50, EpiMark M0490S and HiScribe E2040S remain to review. Exact LABS RNA-library adapter/index, PCR primers and cycle count remain open.'
T7_RAW='/5Phos/iMe-dC/iMe-dC/iMe-dC/TATAGTGAGT/iMe-dC/GTATTAATTT/iMe-dC/G/iMe-dC/GGGG/iMe-dC/T'
T7='CCCTATAGTGAGTCGTATTAATTTCGCGGGGCT'
HELPER='CGACTCACTATAGGGT'
T7_PRIMER='AGCCCCGCGAAATTAATACGACTCACTATAGGG'
OLIGOS={
 'Source methylatedT7 long strand':{'segments':lambda:[Segment('source methylated T7 adapter',T7)],'mod5':'P','chemistry':{'polymer':'DNA','five_prime':'P','modified_bases':tuple((i,'5mC')for i,b in enumerate(T7)if b=='C')}},
 'Source3P short helper':{'segments':lambda:[Segment('source helper',HELPER)],'mod3':'P','chemistry':{'polymer':'DNA','three_prime':'P'}},
 'Source T7 extension primer':{'segments':lambda:[Segment('source T7 primer',T7_PRIMER)],'chemistry':{'polymer':'DNA'}}}

from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import Construct, Scene, Segment
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_model import molecule, role

def scene(label):
    item=OLIGOS.get(label)
    if item is None:return None
    sc=Scene();sc.strand('oligo',item['segments'](),mod5=item.get('mod5',''),mod3=item.get('mod3',''));return sc

def chemistry(label):return OLIGOS.get(label,{}).get('chemistry')
RNA_KIT = "Roche KAPA RNA HyperPrep Technical Data Sheet, June 2023, KK8541, steps 2–9"


def rna_library_duplex(*, prior=None, tailed=False, adapters=False):
    """Retain the two cDNA strands and the compatible local end classes."""
    if prior is None:
        first = Segment("representative first-strand cDNA", "X" * 36, placeholder=True)
        marked = Segment("representative dUTP-marked second strand", "x" * 36, placeholder=True)
    else:
        first = prior.strands["first strand"].segs[0]
        marked = prior.strands["second strand"].segs[0]
    top = [first]
    bottom = [marked]
    if tailed:
        top.append(Segment("first-strand 3′ dA", "A", inferred=True))
        bottom.append(Segment("second-strand 3′ dA", "A", inferred=True))
    if adapters:
        first_tail = prior.strands["first strand"].segs[-1]
        second_tail = prior.strands["second strand"].segs[-1]
        top = [
            role("adapter arm A", inferred=True),
            Segment("Adapter-derived dT opposite the second-strand dA", "T", inferred=True),
            first, first_tail, role("adapter arm B", inferred=True),
        ]
        bottom = [
            role("opposite adapter arm B", inferred=True),
            Segment("Adapter-derived dT opposite the first-strand dA", "T", inferred=True),
            marked, second_tail, role("opposite adapter arm A", inferred=True),
        ]
    scene = Scene()
    scene.strand("first strand", top, label="first-strand cDNA")
    scene.anneal("second strand", bottom, to="first strand", pair=(marked.name, first.name),
                 label="dUTP-marked second strand",
                 unpaired=tuple(part.name for part in (*top, *bottom) if part.is_role_token()))
    if tailed:
        for strand in ("first", "second"):
            scene.ligation_end(f"{strand} strand", f"{strand}-strand 3′ dA",
                               polarity="3-prime", kind="cohesive", owner="substrate")
    if adapters:
        scene.junction("first strand", top[3].name, top[4].name, "Selected 3′ dA ligation boundary")
        scene.junction("second strand", bottom[3].name, bottom[4].name, "Selected 3′ dA ligation boundary")
        scene.note("first strand", "INFERRED local A:T junctions of the kit reference. "
                   "Adapter footprints and index sequences are unassigned.")
        scene.note("second strand", "The dUTP-marked strand is suppressed by the kit amplification polymerase.")
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL if CELL_INPUT else K.MOLECULAR,primary=True)
    def stock(key,label):return g.input(key,label,K.OLIGO,state=scene(label),chemical_state=chemistry(label))
    def op(key,label,kind,reagent,product,oligos=(),*,state=None,source=""):
        nonlocal x
        enzyme=kind in {S.REVERSE_TRANSCRIPTION,S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        ins=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,o in enumerate(oligos):ins.append((stock(key+'_oligo_'+str(i),o),R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Source-specific compound transition or molecular geometry remains unassembled in this selected model.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR,state=state,source=source);g.react(key,label,kind,ins,(y,),source=source,**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
    def split(key,label,rest_label,disposition=Disposition.UNRESOLVED):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR);r=g.product(key+'_rest',rest_label,K.QC if disposition==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,disposition,rest_label));x=y
    def external_anneal(key,primer,label,enzyme,programme,product,rt=False):
        nonlocal x
        p=stock(key+'_primer',primer);c=g.input(key+'_anneal_condition',label,K.CONDITION)
        t=g.product(key+'_template','Same-tube template component after annealing; external primer tracked separately, not an isolated fraction',K.MOLECULAR)
        retained=g.product(key+'_retained_primer','Same-tube co-retained external primer component, not a second stock addition or intramolecular geometry',K.OLIGO,state=scene(primer),chemical_state=chemistry(primer))
        g.react(key+'_anneal',label,S.THERMAL_TREATMENT,((x,R.TEMPLATE),(p,R.STRUCTURAL),(c,R.CONDITION)),(t,retained))
        e=g.input(key+'_enzyme',enzyme,K.CATALYST);y=g.product(key+'_product',product,K.MOLECULAR)
        g.react(key,programme,S.REVERSE_TRANSCRIPTION if rt else S.EXTENSION,((t,R.TEMPLATE),(retained,R.STRUCTURAL),(e,R.CATALYST)),(y,));x=y

    long=stock('t7_long','Source methylatedT7 long strand');short=stock('t7_helper','Source3P short helper');cond=g.input('adapter_anneal_condition','Source10mMTrispH8/0.1mMEDTA/50mMNaCl;95C5min -0.25Cmin to4C;50uMequimolarthen15uM/-20C',K.CONDITION)
    adapter_view = Scene()
    adapter_view.strand('methylated T7 strand',
                        [Segment('T7 paired interval', T7[:len(HELPER) - 1]),
                         Segment('T7 unpaired arm', T7[len(HELPER) - 1:])],
                        mod5='p', label='Source long strand with methylated cytosines')
    adapter_view.anneal('short helper',
                        [Segment('Helper paired interval', HELPER[:-1]), Segment('Helper terminal dT', HELPER[-1:])],
                        to='methylated T7 strand', pair=('Helper paired interval', 'T7 paired interval'),
                        mod3='p', label='Source 3′-phosphorylated helper')
    adapter_view.overhang('short helper', 'Helper terminal dT', polarity='3-prime', owner='adapter')
    adapter = g.product('t7_adapter', 'Preannealed T7 adapter with a 3′-phosphorylated helper',
                        K.ADAPTER, state=adapter_view)
    g.react('adapter_anneal', 'Anneal the long T7 strand and short helper',
            S.HYBRIDIZATION, ((long, R.TEMPLATE), (short, R.STRUCTURAL), (cond, R.CONDITION)), (adapter,))
    insert = Construct([Segment('Unassigned cfDNA duplex interval', 'XXXXXXXX', placeholder=True)])
    substrate_view = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=False),
                                    label='Selected A-tailed cfDNA')
    op('endprep', 'Repair and A-tail cfDNA in one HyperPrep reaction', S.END_REPAIR,
       'KAPA HyperPrep enzyme mix and buffer, 20 °C for 30 min then 65 °C for 30 min',
       'Selected end-prepared cfDNA and other reaction material', state=substrate_view)
    ligase = g.input('ligase', 'Source KAPA ligase, buffer and water', K.CATALYST)
    joined = Scene()
    tail = substrate_view.strands['top'].segs[-1]
    long_arm = adapter_view.strands['methylated T7 strand'].segs
    joined.strand('Selected sealed strand', (*insert.segments, tail, *long_arm),
                  label='INFERRED — one T7 adapter attached to cfDNA')
    joined.anneal('T7 helper', adapter_view.strands['short helper'].segs,
                  to='Selected sealed strand', pair=('Helper paired interval', 'T7 paired interval'),
                  mod3='p')
    opposite = substrate_view.strands['bottom'].segs
    joined.anneal('Other genomic strand', opposite, to='Selected sealed strand',
                  pair=(opposite[0].name, insert.segments[0].name))
    joined.overhang('Other genomic strand', opposite[-1].name,
                    polarity='3-prime', owner='substrate')
    joined.junction('Selected sealed strand', tail.name, long_arm[0].name,
                    'DNA 3′ hydroxyl to phosphorylated T7 strand')
    joined.note('T7 helper', 'The 3′ phosphate blocks ligation through the helper tip. '
                'The donor cytosines are methylated. This is a one-end intermediate view; the study reports adapters at both ends of the completed fragment.')
    lig = g.product('ligate_product', 'T7-adapter-ligated DNA and incomplete reaction classes',
                    K.MOLECULAR, state=joined, inferred=True)
    geometry = AdapterLigationGeometry.known(
        'cohesive', x.state, adapter.state,
        statement='The printed strands anneal over 15 bases, leaving a 3′ dT on the helper. '
                  'This contact is compatible with the DNA dA tail. The helper is 3′ phosphorylated; '
                  'whole sealed junctions remain unresolved.',
    )
    g.react('ligate', 'Ligate the prepared T7 adapter at 20 °C for 4 h', S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (lig,), geometry=geometry)
    x = lig
    clean('ligate_clean','Source1.4xAMPure postligationcleanup')
    op('bisulfite','Source MethylCodeMECOV50 conversion;9–20uleluate',S.CHEMICAL_CONVERSION,'Source MethylCodekit formulation/thermal programme unreviewed','Source converted DNA with unmodifiedC→U and protected5mC; damaged/nicked fragments and incompleteconversion remain possible')
    op('extend','Source EpiMarkHotStartTaq/T7primer extension; thermal programme notassigned',S.EXTENSION,'Source EpiMarkHotStartTaqM0490S','Source T7promoter-duplex-bearing DNA templates; source-specific extent/end geometry unassembled',('Source T7 extension primer',))
    op('protease','SourceQiagenprotease50C2h75C30min',S.DEPROTEINIZATION,'Source Qiagenprotease19155','Source protease-treated extendedDNA/reagents; no unreported intermediate cleanup')
    op('ivt','SourceHiScribeT7HighYield+SUPERaseIn37C12–16h',S.TRANSCRIPTION,'Source HiScribeT7RNApolymerase/nucleotidekit andRNaseinhibitor','Source linear RNA copies and templateDNA/proteolysis products; no exact amplification yield')
    op('dnase','SourceDNaseI/buffer37C10min',S.DIGESTION,'Source NEBDNaseIM0303S','Source RNA and DNA digestion products; digestion is notphysicalDNAremoval')
    clean('rna_clean','SourceRNACleanandConcentratorR1013')
    quant_source = "Published LABS Methods, PMC11177480, line 237"
    quant_sample = g.product('rna_quant_rest', 'Separate purified-RNA concentration sample', K.QC)
    production = g.product('rna_quant_used', 'Purified RNA retained for library construction',
                           K.MOLECULAR, state=x.state)
    g.react('rna_quant', 'Separate a sample for RNA yield measurement', S.SPLIT,
            ((x, R.TEMPLATE),), (production, quant_sample), source=quant_source)
    kit = g.input('rna_qubit_kit', 'Qubit 2.0 RNA HS Assay Kit (Q32855)', K.CONDITION,
                  source=quant_source)
    measurement = g.product('rna_quant_measurement', 'Measured purified-RNA yield', K.QC)
    rna_yield = g.product('rna_available_mass', 'Measured RNA yield for input allocation', K.CONDITION)
    g.react('measure_rna_yield', 'Measure purified RNA yield by Qubit',
            S.GENERIC, ((quant_sample, R.TEMPLATE), (kit, R.CONDITION)),
            (measurement, rna_yield), changes_molecule=False, source=quant_source)
    g.mark_terminal(Terminal(measurement.id, Disposition.QC, 'Separate analytical sample.'))
    selected = g.product('rna_aliquot_used', 'Up to 100 ng RNA for KAPA library preparation',
                         K.MOLECULAR, state=production.state)
    remainder = g.product('rna_aliquot_rest', 'RNA outside the selected library preparation',
                          K.MOLECULAR, state=production.state)
    g.react('rna_aliquot', 'Allocate up to 100 ng of the quantified RNA',
            S.SPLIT, ((production, R.TEMPLATE), (rna_yield, R.CONDITION)),
            (selected, remainder), source=quant_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Residual RNA amount and fate unassigned.'))
    g.declare_reviewed_scope(('rna_quant', 'rna_qubit_kit', 'measure_rna_yield', 'rna_aliquot'), quant_source)
    x = selected
    op('rna_fragmentation','Prepare RNA fragments for random priming',S.FRAGMENTATION,
       'KAPA fragmentation, priming and elution buffer','IVT RNA fragments',
       state=molecule("IVT RNA", (role("transcribed bisulfite-derived RNA fragment"),)),source=RNA_KIT)
    random=g.product('rna_random_primers','random primers carried in the vendor priming mix',
                     K.OLIGO,source=RNA_KIT)
    primed=g.product('rna_primed_template','fragmented RNA and co-present priming mixture',
                     K.MOLECULAR,state=x.state,source=RNA_KIT)
    g.react('rna_priming_inventory','Track RNA and random-primer components of the same preparation',
            S.GENERIC,((x,R.TEMPLATE),),(primed,random),changes_molecule=False,source=RNA_KIT)
    script=g.input('rna_library_stock','KAPA Script first-strand master mix',K.CATALYST,source=RNA_KIT)
    cDNA=g.product('rna_library_product','First-strand cDNA/RNA hybrid',K.MOLECULAR,
                   state=molecule("first-strand cDNA", (role("antisense cDNA copying IVT RNA"),)),
                   source=RNA_KIT)
    g.react('rna_library','Random-prime first-strand cDNA from the IVT RNA',S.REVERSE_TRANSCRIPTION,
            ((primed,R.TEMPLATE),(random,R.STRUCTURAL),(script,R.CATALYST)),(cDNA,),source=RNA_KIT)
    x=cDNA
    finish_mix = g.input('rna_second_and_atail_stock',
                         'Single KAPA Second Strand Synthesis & A-Tailing master mix',
                         K.CATALYST, source=RNA_KIT)
    duplex = g.product('rna_second_strand_product', 'Selected duplex with a dUTP-marked second strand',
                       K.MOLECULAR, state=rna_library_duplex(), source=RNA_KIT)
    g.react('rna_second_strand', 'Copy the first cDNA strand in the shared second-strand and A-tailing mixture',
            S.EXTENSION, ((x,R.TEMPLATE),(finish_mix,R.CATALYST)), (duplex,), source=RNA_KIT)
    x = g.product('rna_second_and_atail_product', 'dA-tailed duplex with a dUTP-marked second strand',
                  K.MOLECULAR, state=rna_library_duplex(prior=duplex.state, tailed=True), source=RNA_KIT)
    g.react('rna_second_and_atail', 'Add terminal dA in the same reaction mixture',
            S.TAILING, ((duplex,R.TEMPLATE),(finish_mix,R.CATALYST)), (x,), source=RNA_KIT)
    adapter_end = molecule("compatible adapter end class", (role("unassigned adapter"), Segment("3′ dT", "T", inferred=True)))
    adapter_end.ligation_end("molecule", "3′ dT", polarity="3-prime", kind="cohesive", owner="adapter")
    adapter=g.input('rna_adapter','Separately supplied RNA-library adapter family',K.ADAPTER,
                    state=adapter_end,source=RNA_KIT)
    ligase=g.input('rna_adapter_ligase','KAPA DNA Ligase mix',K.CATALYST,source=RNA_KIT)
    adapted=g.product('rna_adapter_product','Adapter-ligated duplex with marked second strand',
                      K.MOLECULAR,state=rna_library_duplex(prior=x.state, adapters=True),source=RNA_KIT)
    g.react('rna_adapter_ligation','Ligate compatible 3′ dT adapters to the dA-tailed cDNA',
            S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(adapted,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', adapter.state, x.state,
                statement="The delegated KAPA guide defines dA/dT ligation; LABS does not assign an adapter order."),
            source=RNA_KIT)
    x=adapted
    clean('rna_adapter_clean1','First post-ligation bead cleanup (0.63× in vendor guide)')
    clean('rna_adapter_clean2','Second post-ligation bead cleanup (0.7× in vendor guide)')
    primers=g.input('rna_pcr_mix','Library Amplification Primer Mix or compatible custom pair',
                    K.MOLECULAR,source=RNA_KIT)
    forward=g.product('rna_pcr_forward','forward functional component of the primer pair',K.OLIGO)
    reverse=g.product('rna_pcr_reverse','reverse functional component of the primer pair',K.OLIGO)
    g.react('rna_pcr_primer_inventory','Track the pair of primer components',S.GENERIC,
            ((primers,R.TEMPLATE),),(forward,reverse),changes_molecule=False,source=RNA_KIT)
    ready_mix = g.input('rna_pcr_readymix', 'KAPA HiFi HotStart ReadyMix',
                        K.MOLECULAR, source=RNA_KIT)
    polymerase = g.product('rna_pcr_polymerase', 'Uracil-sensitive polymerase from that ReadyMix',
                           K.CATALYST)
    dntps = g.product('rna_pcr_dntps', 'Nucleotides from that ReadyMix', K.MOLECULAR)
    buffer = g.product('rna_pcr_buffer', 'Buffer from that ReadyMix', K.CONDITION)
    g.react('rna_pcr_mix_inventory', 'Identify the co-present PCR ReadyMix components',
            S.GENERIC, ((ready_mix, R.TEMPLATE),), (polymerase, dntps, buffer),
            source=RNA_KIT, changes_molecule=False)
    amplified_view = Scene.duplex([
        Segment("Adapter-derived arm A", "X" * 10, placeholder=True),
        Segment("DNA copied from first-strand cDNA", "X" * 36, placeholder=True),
        Segment("Adapter-derived arm B", "X" * 10, placeholder=True),
    ], label="Representative unmarked PCR duplex")
    amplified_view.strand("reaction companions", [
        role("Original PCR template classes and carryover; recovery unassigned"),
    ])
    amplified=g.product('rna_pcr_product','DNA copies derived from the first cDNA strand',
                        K.MOLECULAR,state=amplified_view,source=RNA_KIT)
    g.react('rna_pcr','Amplify adapter-ligated cDNA; suppress the dUTP-marked strand',
            S.PCR,((x,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(polymerase,R.CATALYST),
                   (dntps,R.STRUCTURAL),(buffer,R.CONDITION)),(amplified,),
            geometry=PCRGeometry.unavailable(
                x.state,reason="The recovered adapter-ligated duplex carries a dUTP-marked second strand. "
                               "The vendor ReadyMix favors copying the unmarked first strand. "
                               "KK8541 accepts separately chosen adapters and custom primers. "
                               "The adapter selection, PCR primer footprints and cycles for LABS remain open."),
            source=RNA_KIT)
    g.declare_reviewed_scope((ready_mix.id, 'rna_pcr_mix_inventory', primers.id, 'rna_pcr_primer_inventory', 'rna_pcr'),
                             RNA_KIT + ', step 9; scoped stock roles and strand-selective PCR only')
    x=amplified
    clean('rna_pcr_cleanup','Post-amplification bead cleanup (1× in vendor guide)')
    library=g.product('library','Source sequencing preparation; exact adapter geometry unassigned',
                      K.LIBRARY,state=x.state)
    sequencing_source = 'Published PMC11177480, Methods line 237 and Supplementary Table S1, cfDNA LABS row'
    provider = g.input('genomics_core', 'University of Chicago Genomics Core Facility',
                       K.CONDITION, source=sequencing_source)
    g.react('loading','Submit the recovered cfDNA-derived sequencing library to the Genomics Core',S.GENERIC,
            ((x,R.TEMPLATE),(provider,R.CONDITION)),(library,),changes_molecule=False,source=sequencing_source)
    g.declare_reviewed_scope((provider.id, 'loading', library.id), sequencing_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 75},
        read_uses={'Read 1': 'Trim adapters and low-quality bases with Trim Galore. Align to '
                               'hg19 and call CpG methylation after deduplication with Bismark.'},
        limitation=READOUT))
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected source scope only; incomplete linked-source/whole molecular review, no accepted absence claim.'))
    return g

PAGE_FILE = 'labs.html'


def render_page():
    import html
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page
    from seqprimers import unresolved_read_content_table

    graph = protocol_graph()
    title = 'LABS extracted human cfDNA'
    parts = [
        head(title),
        '<main class="wrap"><h1>' + html.escape(title) + '</h1>',
        info('Private preview. Source review and molecular verification are still open.'),
        info('This view follows the human cfDNA library. The source reports single-end 75 for that library. The historical adapter geometry and the study-specific primer placement remain open.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
    ]
    for endpoint, plan in graph.sequencing.items():
        parts.extend((
            '<h2>' + html.escape(graph.materials[endpoint].label) + '</h2>',
            workflow_panel(workflow_from_protocol_graph(graph, endpoint)),
            unresolved_read_content_table(
                plan.library, plan.limitation, plan.read_lengths, plan.acquired_roles,
                declared_only=True, read_uses=plan.read_uses,
                read_length_basis=plan.read_length_basis,
            ),
        ))
    parts.extend((
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '<p><a href="01_labs.html">Research notes and remaining sources</a></p></main>',
    ))
    return assemble_page(graph, parts)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Source methylated full T7 ordering',T7,'CCCTATAGTGAGTCGTATTAATTTCGCGGGGCT')
    c('Source helper full ordering',HELPER,'CGACTCACTATAGGGT')
    c('Source T7primer whole ordering',T7_PRIMER,'AGCCCCGCGAAATTAATACGACTCACTATAGGG')
    c('Helper blocking retained',chemistry('Source3P short helper')['three_prime'],'P')
    c('Ligation uses prepared adapter not newstock',g.steps['ligate'].inputs[1].material,'t7_adapter')
    c('Bisulfite follows postligation cleanup',g.steps['bisulfite'].inputs[0].material,'ligate_clean_kept')
    c('Extension before protease',g.steps['protease'].inputs[0].material,'extend_product')
    c('Protease before T7 IVT',g.steps['ivt'].inputs[0].material,'protease_product')
    c('RNAphysicalcleanup after DNase',g.steps['rna_clean'].inputs[0].material,'dnase_product')
    c('Kit receives allocated RNA',g.steps['rna_fragmentation'].inputs[0].material,'rna_aliquot_used')
    c("Library PCR uses the cleaned adapter-ligated duplex",
      g.steps["rna_pcr"].geometry.template is g.materials["rna_adapter_clean2_kept"].state, True)
    c('Untransferred RNA explicit',g.terminals['rna_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    src=Source(sources_root()/Path(__file__).resolve().parents[1].name/'s13059-024-03262-2_PMC11177480.xml.txt','Publishedmain219 originalT7ordering doi10.1186/s13059-024-03262-2')
    if have(c,src,label='source whole modified T7 ordering'):
        import re
        text=src.path.read_text();c('Source complete modified ordering present',T7_RAW in text,True)
        normalized=re.sub(r'/5Phos/','',T7_RAW).replace('iMe-dC','C').replace('/','')
        c('Normalized whole modified T7 ordering',T7,normalized)
        c('All source methylated Cs retained',chemistry('Source methylatedT7 long strand')['modified_bases'],tuple((i,'5mC')for i,b in enumerate(normalized)if b=='C'))
    c('Private partial graph remains incomplete',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
