"""Source-owned private partial LABS preparation; no historical kit inheritance."""
TITLE='LABS selected extracted-cfDNA route'
AUTHORITY='Published PMC11177480 main129/211–237,SI FigS1caption and TableS1cfDNAcomparison rows;published source and follow-up June 2023 Roche KK8541 guide.'
INITIAL='Source extracted cfDNA; plasma extraction/cfDNA nativefragment lengths not equated with150–400bp fragmentedgDNA comparison'
READOUT = ('Supplementary Table S1 reports single-end 75-base reads for the human cfDNA '
           'comparison. Exact instrument primer and index positions remain open.')
H01_GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7426135'
H01_SRA = 'https://www.ncbi.nlm.nih.gov/sra/SRX20503525'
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
from dataclasses import replace
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import Construct, Scene, Segment, complement_segments
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_model import molecule, role

def scene(label):
    item=OLIGOS.get(label)
    if item is None:return None
    sc=Scene();sc.strand('oligo',item['segments'](),mod5=item.get('mod5',''),mod3=item.get('mod3',''));return sc

def chemistry(label):return OLIGOS.get(label,{}).get('chemistry')
RNA_KIT = "Roche KAPA RNA HyperPrep Technical Data Sheet, June 2023, KK8541, steps 2–9"


def rna_library_duplex(prior, *, tailed=False, adapters=False):
    """Retain the two cDNA strands and the compatible local end classes."""
    first = prior.strands["first strand"].segs[0]
    if "second strand" in prior.strands:
        marked = prior.strands["second strand"].segs[0]
    else:
        marked = replace(complement_segments((first,))[0],
                         name="representative dUTP-marked second strand")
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
    prep_source = "Published LABS Fig. 1A and PMC11177480 Methods line 235"
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True)
    def stock(key,label):return g.input(key,label,K.OLIGO,state=scene(label),chemical_state=chemistry(label))
    def op(key,label,kind,reagent,product,*,state,chemical_state=None,source):
        nonlocal x
        enzyme = kind in {S.DIGESTION, S.END_REPAIR, S.DEPROTEINIZATION, S.TRANSCRIPTION}
        stock_kind = K.CATALYST if enzyme else K.CONDITION
        stock_role = R.CATALYST if enzyme else R.CONDITION
        reagent_stock = g.input(key + '_stock', reagent, stock_kind)
        output = g.product(key + '_product', product, K.MOLECULAR, state=state,
                           chemical_state=chemical_state, source=source)
        g.react(key, label, kind, ((x, R.TEMPLATE), (reagent_stock, stock_role)),
                (output,), source=source)
        x = output
    def clean(key,label,*,state=None):
        nonlocal x
        retained = x.state if state is None else state
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR,state=retained);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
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
    substrate_view = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None),
                                    label='Selected A-tailed cfDNA')
    op('endprep', 'Repair and A-tail cfDNA in one HyperPrep reaction', S.END_REPAIR,
       'KAPA HyperPrep enzyme mix and buffer, 20 °C for 30 min then 65 °C for 30 min',
       'Selected end-prepared cfDNA and other reaction material', state=substrate_view, source=prep_source)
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
    converted_insert = replace(insert.segments[0], name='Bisulfite-converted cfDNA',
                               note='Unmodified C can become dU. The original 5mC can remain C.')
    conversion_view = Scene()
    conversion_view.strand('T7-tagged DNA', (converted_insert, tail, *long_arm),
                           label='Selected converted DNA strand with intact methylated T7 adapter')
    template = Construct(conversion_view.strands['T7-tagged DNA'].segs,
                         name='Selected converted LABS strand')
    op('bisulfite', 'Convert unmodified cytosines in the T7-tagged DNA', S.CHEMICAL_CONVERSION,
       'MethylCode kit MECOV50', 'Converted DNA with protected 5mC and possible damaged or unconverted DNA',
       state=conversion_view, chemical_state=template, source=prep_source)
    primer = g.input('extend_oligo_0', 'Source T7 extension primer', K.OLIGO,
                     state=scene('Source T7 extension primer'),
                     chemical_state=Construct((Segment('T7 primer', T7_PRIMER),)))
    polymerase = g.input('extend_stock', 'EpiMark Hot Start Taq M0490S', K.CATALYST)
    extension = PrimerExtension(template, primer.chemical_state, len(T7_PRIMER),
                                'The whole printed primer pairs to the intact source T7 adapter. '
                                'The selected extension represents a copy across the available converted DNA.')
    extended = extension.product('Conditional extended T7 primer')
    extended_view = Scene()
    extended_view.strand('T7-tagged DNA', template.segments, label=template.name)
    extended_view.anneal('Extended T7 primer', extended.segments, to='T7-tagged DNA',
                         pair=(extended.segments[-1].name, converted_insert.name),
                         label='INFERRED — extended T7 primer and duplex promoter')
    promoter_duplex = g.product('extend_product', 'Selected duplex promoter on converted DNA',
                               K.MOLECULAR, state=extended_view, chemical_state=extended, inferred=True)
    g.react('extend', 'Extend the complementary T7 primer into the converted insert', S.EXTENSION,
            ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (polymerase, R.CATALYST)),
            (promoter_duplex,), geometry=extension, source=prep_source)
    x = promoter_duplex
    op('protease','SourceQiagenprotease50C2h75C30min',S.DEPROTEINIZATION,'Source Qiagenprotease19155',
       'Protease-treated extended DNA and reagents', state=x.state, source=prep_source)
    copied_tail, copied_insert = extended.segments[-2:]
    rna_insert = replace(copied_insert, name='RNA copy of the converted genomic interval')
    rna_parts = (replace(copied_tail, name='Copied RNA at the adapter junction',
                         top=copied_tail.top.replace('T', 'U'), inferred=True), rna_insert)
    transcription_view = Scene()
    transcription_view.strand('RNA copy', rna_parts,
                              label='INFERRED — junction and genomic region within a T7 transcript')
    transcription_view.note('RNA copy', 'The transcription start and full transcript length remain open.')
    transcription_view.strand('Retained treated DNA template', x.state.strands['T7-tagged DNA'].segs,
                              label='Independent original DNA template')
    transcription_view.anneal('Retained complementary DNA', x.state.strands['Extended T7 primer'].segs,
                              to='Retained treated DNA template',
                              pair=(copied_insert.name, converted_insert.name))
    op('ivt', 'Transcribe RNA copies from the duplex-promoter DNA', S.TRANSCRIPTION,
       'HiScribe T7 High Yield and SUPERaseIn', 'RNA copies and retained DNA templates',
       state=transcription_view, source=prep_source)
    digestion_view = Scene()
    digestion_view.strand('RNA copy', x.state.strands['RNA copy'].segs,
                           label='Retained transcribed RNA copy')
    digestion_view.strand('DNA fragments', (role('DNA digestion fragments; extent unassigned'),))
    op('dnase', 'Digest the original DNA after transcription', S.DIGESTION,
       'NEB DNase I M0303S and digestion buffer', 'RNA and DNA digestion products',
       state=digestion_view, source=prep_source)
    recovered_rna = molecule("Retained RNA copy", rna_parts)
    clean('rna_clean','SourceRNACleanandConcentratorR1013', state=recovered_rna)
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
    transcript_interval = x.state.strands['molecule'].segs[-1]
    op('rna_fragmentation','Prepare RNA fragments for random priming',S.FRAGMENTATION,
       'KAPA fragmentation, priming and elution buffer','IVT RNA fragments',
       state=molecule("Selected internal IVT RNA fragment", (transcript_interval,)),source=RNA_KIT)
    random=g.product('rna_random_primers','random primers carried in the vendor priming mix',
                     K.OLIGO,source=RNA_KIT)
    primed=g.product('rna_primed_template','fragmented RNA and co-present priming mixture',
                     K.MOLECULAR,state=x.state,source=RNA_KIT)
    g.react('rna_priming_inventory','Track RNA and random-primer components of the same preparation',
            S.GENERIC,((x,R.TEMPLATE),),(primed,random),changes_molecule=False,source=RNA_KIT)
    script=g.input('rna_library_stock','KAPA Script first-strand master mix',K.CATALYST,source=RNA_KIT)
    copied_rna, = primed.state.strands['molecule'].segs
    first_cdna = replace(complement_segments((copied_rna,))[0],
                         name='First-strand cDNA copied from the retained RNA region')
    first_view = Scene()
    first_view.strand('RNA template', (copied_rna,), label='Selected RNA fragment')
    first_view.anneal('first strand', (first_cdna,), to='RNA template',
                      pair=(first_cdna.name, copied_rna.name), label='First-strand cDNA')
    cDNA=g.product('rna_library_product','First-strand cDNA/RNA hybrid',K.MOLECULAR,
                   state=first_view, source=RNA_KIT)
    g.react('rna_library','Random-prime first-strand cDNA from the IVT RNA',S.REVERSE_TRANSCRIPTION,
            ((primed,R.TEMPLATE),(random,R.STRUCTURAL),(script,R.CATALYST)),(cDNA,),source=RNA_KIT)
    x=cDNA
    finish_mix = g.input('rna_second_and_atail_stock',
                         'Single KAPA Second Strand Synthesis & A-Tailing master mix',
                         K.CATALYST, source=RNA_KIT)
    duplex = g.product('rna_second_strand_product', 'Selected duplex with a dUTP-marked second strand',
                       K.MOLECULAR, state=rna_library_duplex(cDNA.state), source=RNA_KIT)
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
    retained_cdna = x.state.strands['first strand'].segs[2]
    amplified_view = Scene.duplex([
        Segment("Adapter-derived arm A", "X" * 10, placeholder=True),
        retained_cdna,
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
    g.declare_reviewed_scope((
        'input', 'endprep', 'endprep_stock', 'ligase', 'ligate', 'ligate_clean', 'ligate_clean_condition',
        'bisulfite', 'bisulfite_stock', 'extend', primer.id, 'extend_stock', 'protease', 'protease_stock',
        'ivt', 'ivt_stock', 'dnase', 'dnase_stock', 'rna_clean', 'rna_clean_condition',
    ), prep_source)
    g.declare_reviewed_scope((long.id, short.id, cond.id, 'adapter_anneal'),
                             'Published LABS Methods line 219, source adapter design and orderings')
    g.declare_reviewed_scope((
        'rna_fragmentation', 'rna_fragmentation_stock', 'rna_priming_inventory', script.id,
        'rna_library', finish_mix.id, 'rna_second_strand', 'rna_second_and_atail',
        adapter.id, 'rna_adapter_ligase', 'rna_adapter_ligation', 'rna_adapter_clean1',
        'rna_adapter_clean1_condition', 'rna_adapter_clean2', 'rna_adapter_clean2_condition',
        'rna_pcr_cleanup', 'rna_pcr_cleanup_condition',
    ), RNA_KIT + '; assigned kit steps and local A:T contact only')
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected source scope only; incomplete linked-source/whole molecular review, no accepted absence claim.'))
    return g

PAGE_FILE = 'labs.html'


def retained_route(graph):
    from chemdraw import MolecularState, Workflow, workflow_panel

    start = graph.materials['endprep_product']
    workflow = Workflow(MolecularState('End-repaired and dA-tailed human cfDNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('ligate_product', 'Attach the methylated T7 adapter to the DNA',
         'The methylated long strand seals to the cfDNA. The blocked helper provides the dT contact.'),
        ('bisulfite_product', 'Convert unmodified cytosines in the insert',
         'Bisulfite changes susceptible C to dU. The methylated adapter remains available for priming.'),
        ('extend_product', 'Restore a duplex T7 promoter',
         'The printed T7 primer binds the intact adapter. Its extension copies the converted strand.'),
        ('ivt_product', 'Make RNA copies of the converted genomic interval',
         'The promoter-bearing DNA serves as the transcription template and remains in the reaction.'),
        ('rna_clean_kept', 'Recover the transcribed RNA',
         'DNase digests the DNA templates. Physical cleanup recovers the RNA used for library construction.'),
        ('rna_second_and_atail_product', 'Copy RNA into cDNA and prepare the ends',
         'Random priming copies the selected RNA interval. The second DNA strand carries dUTP, '
         'and the duplex gains two dA ends.'),
        ('rna_adapter_product', 'Add the sequencing adapter ends',
         'The KAPA guide specifies a dT contact to each dA-tailed cDNA end. The LABS adapter orders '
         'remain open.'),
        ('library', 'Recover the amplified first-strand-derived library',
         'The selected library retains the cDNA interval. The kit polymerase suppresses '
         'amplification from the marked second strand.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    return '\n'.join((
        head('LABS'), '<main class="wrap"><h1>LABS</h1>',
        '<p><a href="01_labs.html">Research notes</a></p>',
        '<p>LABS reads methylation in human cell-free DNA after bisulfite conversion '
        'and linear RNA amplification.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', plan.read_lengths['Read 1'],
                                   'Converted genomic interval for alignment and CpG methylation calls',
                                   'include'),), plan.limitation),
        '<p>Aligned cytosines in the converted genomic interval support methylation calls. '
        'Cytosines converted to uracil are represented as T in genomic orientation after copying.</p>',
        '<h2>From the end-prepared cfDNA to the sequencing library</h2>', retained_route(graph),
        '<details><summary>Full cfDNA and RNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>T7 adapter preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 't7_adapter')), '</details>',
        '<details><summary>Clinical cfDNA archive example</summary>',
        f'<p>The separate clinical sample <a href="{H01_GEO}">GSM7426135 (H01)</a> '
        f'was deposited as <a href="{H01_SRA}">SRR24725545</a> on NextSeq 500. '
        'The archive stores one 83-base read per spot. The acquired cycle count remains open.</p>',
        '</details></main>',
    ))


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
    geometry = g.steps['extend'].geometry
    c('Whole T7 primer binds the actual bisulfite-converted template',
      (geometry.template is g.materials['bisulfite_product'].chemical_state, geometry.anneal_nt),
      (True, len(T7_PRIMER)))
    c('The same RNA copy survives DNA digestion and RNA recovery',
      g.materials['rna_clean_kept'].state.strands['molecule'].segs,
      g.materials['ivt_product'].state.strands['RNA copy'].segs)
    c('Sequencing duplex retains the first-strand cDNA interval',
      g.materials['library'].state.strands['top'].segs[1],
      g.materials['rna_library_product'].state.strands['first strand'].segs[0])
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
