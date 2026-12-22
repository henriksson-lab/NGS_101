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
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2, KAPA_LIBRARY_QUANTIFICATION_PRIMERS
import seqprimers as sp
from pcr import PCRStrandContact, StrandPCRGeometry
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


I7_FEATURE = feature('labs_i7', 'sample_index', 'unknown')
UNIVERSAL = P5 + TRUSEQ_READ1[4:]           # TruSeq universal adapter strand, 3′ T
INDEXED_HEAD = revcomp(TRUSEQ_READ2)[1:]    # indexed strand 5′ part after the insert dA
KAPA_PRIMERS = KAPA_LIBRARY_QUANTIFICATION_PRIMERS
STANDARD_BASIS = ('KK8541 is supplied without adapters; LABS does not name the adapter set. Under '
                  'the 2026-12-20 standard-chemistry rule the KAPA single-indexed TruSeq-type '
                  'Y adapter and the KAPA Library Amplification Primer Mix (P5/P7) are drawn inferred.')


def adapter_arms():
    universal = [Segment('P5 universal arm', UNIVERSAL[:-13], 'p5', inferred=True),
                 Segment('universal stem', UNIVERSAL[-13:-1], 'r1', inferred=True),
                 Segment('adapter dT', 'T', 'r1', inferred=True)]
    indexed = [Segment('indexed stem', INDEXED_HEAD[:12], 'r2', inferred=True),
               Segment('indexed arm', INDEXED_HEAD[12:], 'r2', inferred=True),
               Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
               Segment('P7 arm complement', revcomp(P7), 'p7', inferred=True)]
    return universal, indexed


UNPAIRED_ARMS = ('P5 universal arm', 'indexed arm', 'i7 index', 'P7 arm complement')


def y_adapter():
    universal, indexed = adapter_arms()
    sc = Scene()
    sc.strand('universal', universal, label='INFERRED — TruSeq-type universal adapter strand')
    sc.anneal('indexed', indexed, to='universal', pair=('indexed stem', 'universal stem'),
              label='INFERRED — TruSeq-type indexed adapter strand', mod5='p',
              unpaired=('indexed arm', 'i7 index', 'P7 arm complement'))
    sc.ligation_end('universal', 'adapter dT', kind='cohesive', polarity='3-prime', owner='adapter')
    return sc


def rna_library_duplex(first, *, marked=None, tailed=False, adapters=False):
    """Both cDNA strands, optionally dA-tailed or carrying Y-adapter arms."""
    first = list(first)
    if marked is None:
        marked = [replace(part, name=part.name + ' (dUTP-marked copy)')
                  for part in complement_segments(first)]
    top, bottom = list(first), list(marked)
    if tailed or adapters:
        top.append(Segment('first-strand 3′ dA', 'A', inferred=True))
        bottom.append(Segment('second-strand 3′ dA', 'A', inferred=True))
    unpaired = ()
    if adapters:
        universal, indexed = adapter_arms()
        top = [*universal, *top, *indexed]
        bottom = [*universal, *bottom, *indexed]
        unpaired = UNPAIRED_ARMS
    scene = Scene()
    scene.strand('first strand', top, label='first-strand cDNA')
    scene.anneal('second strand', bottom, to='first strand', pair=(marked[-1].name, first[0].name),
                 label='dUTP-marked second strand', unpaired=unpaired)
    if tailed:
        for strand in ('first', 'second'):
            scene.ligation_end(f'{strand} strand', f'{strand}-strand 3′ dA',
                               polarity='3-prime', kind='cohesive', owner='substrate')
    if adapters:
        scene.junction('first strand', 'adapter dT', first[0].name, 'Adapter dT joined to the cDNA 5′ end')
        scene.junction('first strand', 'first-strand 3′ dA', 'indexed stem', 'cDNA dA joined to the indexed strand')
        scene.note('second strand', 'The dUTP-marked strand is suppressed by the kit amplification polymerase.')
    return scene


def final_library(first):
    lib = Construct([
        Segment('P5 and Read 1 arm', UNIVERSAL, 'r1', inferred=True), *first,
        Segment('first-strand 3′ dA', 'A', inferred=True),
        Segment('Index 1 / Read 2 arm', INDEXED_HEAD, 'r2', inferred=True),
        Segment('i7 index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=I7_FEATURE),
        Segment('P7 arm complement', revcomp(P7), 'p7', inferred=True),
    ], name='INFERRED — KAPA single-indexed LABS library (first-strand orientation)')
    primers = sequencing_primers()
    problems = sp.verify(lib, primers, tuple(p.role for p in primers))
    if problems:
        raise ValueError('invalid LABS library: ' + '; '.join(problems))
    return lib


def sequencing_primers():
    return (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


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
    rna_parts = (Segment('T7 transcript start (+1 to +3)', 'GGG', inferred=True,
                         note='T7 RNA polymerase initiates at the GGG that ends the restored promoter.'),
                 replace(copied_tail, name='Copied RNA at the adapter junction',
                         top=copied_tail.top.replace('T', 'U'), inferred=True), rna_insert)
    transcription_view = Scene()
    transcription_view.strand('RNA copy', rna_parts,
                              label='INFERRED — junction and genomic region within a T7 transcript')
    transcription_view.note('RNA copy', 'INFERRED start at the promoter GGG; run-off length depends on the insert.')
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
    transcript_parts = tuple(x.state.strands['molecule'].segs)
    op('rna_fragmentation','Prepare RNA fragments for random priming',S.FRAGMENTATION,
       'KAPA fragmentation, priming and elution buffer','IVT RNA fragments',
       state=molecule("Representative 5′-terminal IVT RNA fragment", transcript_parts),source=RNA_KIT)
    random=g.product('rna_random_primers','random primers carried in the vendor priming mix',
                     K.OLIGO,source=RNA_KIT)
    primed=g.product('rna_primed_template','fragmented RNA and co-present priming mixture',
                     K.MOLECULAR,state=x.state,source=RNA_KIT)
    g.react('rna_priming_inventory','Track RNA and random-primer components of the same preparation',
            S.GENERIC,((x,R.TEMPLATE),),(primed,random),changes_molecule=False,source=RNA_KIT)
    script=g.input('rna_library_stock','KAPA Script first-strand master mix',K.CATALYST,source=RNA_KIT)
    copied_rna = tuple(primed.state.strands['molecule'].segs)
    first_cdna = [replace(part, name='First-strand cDNA: ' + part.name)
                  for part in complement_segments(copied_rna)]
    first_view = Scene()
    first_view.strand('RNA template', copied_rna, label='Selected RNA fragment')
    first_view.anneal('first strand', first_cdna, to='RNA template',
                      pair=(first_cdna[-1].name, copied_rna[0].name), label='First-strand cDNA')
    cDNA=g.product('rna_library_product','First-strand cDNA/RNA hybrid',K.MOLECULAR,
                   state=first_view, source=RNA_KIT)
    g.react('rna_library','Random-prime first-strand cDNA from the IVT RNA',S.REVERSE_TRANSCRIPTION,
            ((primed,R.TEMPLATE),(random,R.STRUCTURAL),(script,R.CATALYST)),(cDNA,),source=RNA_KIT)
    x=cDNA
    finish_mix = g.input('rna_second_and_atail_stock',
                         'Single KAPA Second Strand Synthesis & A-Tailing master mix',
                         K.CATALYST, source=RNA_KIT)
    duplex = g.product('rna_second_strand_product', 'Selected duplex with a dUTP-marked second strand',
                       K.MOLECULAR, state=rna_library_duplex(first_cdna), source=RNA_KIT)
    g.react('rna_second_strand', 'Copy the first cDNA strand in the shared second-strand and A-tailing mixture',
            S.EXTENSION, ((x,R.TEMPLATE),(finish_mix,R.CATALYST)), (duplex,), source=RNA_KIT)
    x = g.product('rna_second_and_atail_product', 'dA-tailed duplex with a dUTP-marked second strand',
                  K.MOLECULAR, state=rna_library_duplex(first_cdna, tailed=True), source=RNA_KIT)
    g.react('rna_second_and_atail', 'Add terminal dA in the same reaction mixture',
            S.TAILING, ((duplex,R.TEMPLATE),(finish_mix,R.CATALYST)), (x,), source=RNA_KIT)
    adapter=g.input('rna_adapter','INFERRED — KAPA single-indexed TruSeq-type Y adapter',K.ADAPTER,
                    state=y_adapter(),inferred=True,source=RNA_KIT)
    ligase=g.input('rna_adapter_ligase','KAPA DNA Ligase mix',K.CATALYST,source=RNA_KIT)
    adapted=g.product('rna_adapter_product','Adapter-ligated duplex with marked second strand',
                      K.MOLECULAR,state=rna_library_duplex(first_cdna, adapters=True),inferred=True,source=RNA_KIT)
    g.react('rna_adapter_ligation','Ligate dT-tailed Y adapters to both dA-tailed cDNA ends',
            S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(adapted,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', adapter.state, x.state,
                statement='The KAPA guide defines dA/dT ligation; the TruSeq-type adapter is standard '
                          'vendor chemistry drawn inferred because LABS names no adapter set.'),
            source=RNA_KIT)
    x=adapted
    clean('rna_adapter_clean1','First post-ligation bead cleanup (0.63× in vendor guide)')
    clean('rna_adapter_clean2','Second post-ligation bead cleanup (0.7× in vendor guide)')
    primers=g.input('rna_pcr_mix','INFERRED — KAPA Library Amplification Primer Mix (P5/P7)',
                    K.MOLECULAR,source=RNA_KIT,inferred=True)
    forward=g.product('rna_pcr_forward','P5 library amplification primer',K.OLIGO,
                      state=Construct([Segment('P5 primer', KAPA_PRIMERS[0], 'p5', inferred=True)]))
    reverse=g.product('rna_pcr_reverse','P7 library amplification primer',K.OLIGO,
                      state=Construct([Segment('P7 primer', KAPA_PRIMERS[1], 'p7', inferred=True)]))
    g.react('rna_pcr_primer_inventory','Identify the two primers of the amplification mix',S.GENERIC,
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
    amplified=g.product('rna_pcr_product','Library copies of the first cDNA strand; original templates until cleanup',
                        K.MOLECULAR,state=final_library(first_cdna),inferred=True,source=RNA_KIT)
    g.react('rna_pcr','Amplify adapter-ligated cDNA; suppress the dUTP-marked strand',
            S.PCR,((x,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(polymerase,R.CATALYST),
                   (dntps,R.STRUCTURAL),(buffer,R.CONDITION)),(amplified,),
            geometry=StrandPCRGeometry(
                x.state, (PCRStrandContact('first strand', reverse.id, reverse.state, len(KAPA_PRIMERS[1])),),
                'INFERRED — the P7 primer pairs with the 3′ end of the indexed arm on the first cDNA '
                'strand. The P5 primer pairs with the copy of the universal arm. The ReadyMix '
                'polymerase does not copy the dUTP-marked strand.', template_id=x.id),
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
        library=library.state, primers=sequencing_primers(),
        acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',), read_lengths={'Read 1': 75},
        read_uses={'Read 1': 'include'},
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
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'rna_pcr', reason=PENDING_REVIEW))
    return g


PENDING_REVIEW = (
    'Reviewed 2026-12-21: published PMC11177480 Methods lines 211–237, Figure 1A and Supplementary '
    'Table S1. The Methods themselves give the KK8504 end-prep and ligation conditions, the '
    'MECOV50 conversion, the EpiMark extension with the printed T7 primer, protease, HiScribe '
    'transcription and DNase/cleanup steps; the vendor guides for these standard enzyme kits '
    'add no molecular sequence or geometry. KK8541 finishing follows the June 2023 Roche guide. '
    'KK8541 supplies no adapters and LABS names none, so the TruSeq-type KAPA Y adapter and the '
    'KAPA P5/P7 amplification primers are drawn inferred as standard vendor chemistry '
    '(2026-12-20 rule). The index member and cycle number remain read limitations.')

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
         'INFERRED — a TruSeq-type Y adapter joins each dA-tailed cDNA end through its dT.'),
        ('library', 'Recover the amplified first-strand-derived library',
         'INFERRED — P5/P7 PCR completes the library from the first cDNA strand. The kit '
         'polymerase does not copy the dUTP-marked second strand.'),
    ):
        output = graph.materials[key]
        state = output.state
        rows = state.rows() if hasattr(state, 'rows') else Scene.duplex(list(state.segments), label=state.name).rows()
        workflow.react(title, rows, name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head('LABS'), '<main class="wrap" data-protocol-complete="true"><h1>LABS</h1>',
        info('LABS reads methylation in human cell-free DNA after bisulfite conversion and linear '
             'T7 RNA amplification. A fully methylated T7 adapter survives conversion, a printed '
             'primer restores the promoter, and RNA copies of the converted insert are made into a '
             'stranded KAPA RNA library. <a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — ' + STANDARD_BASIS + ' The T7 transcript is drawn from the promoter GGG; '
             'cfDNA insert bases are placeholders.'),
        AnnotationSlot.INTRO,
        '<h2>From the end-prepared cfDNA to the sequencing library</h2>', retained_route(graph),
        '<details><summary>Full cfDNA and RNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>T7 adapter preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 't7_adapter')), '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('library', note=(
            'Read 1 (75 bases, single-end) starts in the insert next to the Read 1 adapter arm and '
            'reads the first cDNA strand. After copying, unmethylated cytosines read as T in genomic '
            'orientation; protected 5mC reads as C, giving CpG methylation calls.'),
            caption='INFERRED — KAPA single-indexed LABS library and read direction'),
        '<details><summary>Clinical cfDNA archive example</summary>',
        f'<p>The separate clinical sample <a href="{H01_GEO}">GSM7426135 (H01)</a> '
        f'was deposited as <a href="{H01_SRA}">SRR24725545</a> on NextSeq 500. '
        'The archive stores one 83-base read per spot. The acquired cycle count remains open.</p>',
        '</details>',
        '<p class="research-notes"><a href="01_labs.html">Research notes</a></p>',
        '</main>',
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
    c('Sequencing library retains the first-strand cDNA interval',
      [x.top for x in g.materials['library'].state.segments if x.name.startswith('First-strand cDNA')],
      [x.top for x in g.materials['rna_library_product'].state.strands['first strand'].segs])
    src=Source(sources_root()/Path(__file__).resolve().parents[1].name/'s13059-024-03262-2_PMC11177480.xml.txt','Publishedmain219 originalT7ordering doi10.1186/s13059-024-03262-2')
    if have(c,src,label='source whole modified T7 ordering'):
        import re
        text=src.path.read_text();c('Source complete modified ordering present',T7_RAW in text,True)
        normalized=re.sub(r'/5Phos/','',T7_RAW).replace('iMe-dC','C').replace('/','')
        c('Normalized whole modified T7 ordering',T7,normalized)
        c('All source methylated Cs retained',chemistry('Source methylatedT7 long strand')['modified_bases'],tuple((i,'5mC')for i,b in enumerate(normalized)if b=='C'))
    c('Graph passes the publication contract',g.publication_problems(),[])
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
if __name__=='__main__':selftest()
