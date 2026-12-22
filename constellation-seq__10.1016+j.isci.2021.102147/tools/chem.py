from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, panel, workflow_from_protocol_graph, workflow_panel
from page import head,info
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import illumina as il
import nextera as nx
from protocol_graph import DepositedReadLayout,ProtocolGraph,SourceCoverage,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition

# Inherited components, scope: the Transparent Methods state that Drop-seq library
# preparation was "performed as described previously (Macosko et al., 2015)" and that the
# Constellation branch continues "the standard Drop-Seq protocol for library preparation with
# PCR amplification and tagmentation".  Only Macosko Table S6 bead oligo, P5-TSO_Hybrid,
# Nextera N7 primer structure and Read1CustomSeq are taken from the Drop-seq owner module.
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'drop-seq__10.1016+j.cell.2015.05.002'/'tools'))
import drop_seq as ds  # noqa: E402
BEAD = ds.DRAWN_BEAD  # SeqB; the study does not name its bead batch (inferred)
I7 = feature('constellation.i7', 'sample_index', 'unknown', note='Nextera N7xx member not reported')


def unknown_scene(label='Unassembled whole molecular product'):
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[unassembled]',placeholder=True)]);return sc

def add(g,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):
    return (g.input(key,label,kind,**kw),role)
def condition(g,key,label):return add(g,key,label,K.CONDITION,R.CONDITION)
def opaque(g,key,label,x,ins=(),kind=S.MAGIC,state=None):
    y=g.product(key+'_product',label+'; whole molecular identities/junctions unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source-positive operation; whole kit composition, substrate context or product geometry unassembled, not publication absence.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);return y
def cleanup(g,key,label,x,conditions=None):
    y=g.product(key+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_removed','Source workup fraction',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),condition(g,key+'_condition',conditions or label)),(y,w));g.discard(w,'Physical workup, not perfect molecular selectivity.');return y
def aliquot(g,key,label,x,remainder_label='Untransferred source stock; later fate unassigned',state=None):
    y=g.product(key+'_chosen',label,K.MOLECULAR,state=state);r=g.product(key+'_remainder',remainder_label,K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder_label));return y
def qc(g,key,label,x):
    analytical = g.product(key+'_analytical', label, K.QC, state=x.state)
    retained = g.product(key+'_kept', 'Recovered library stock for tagmentation',
                         K.MOLECULAR, state=x.state)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (analytical, retained),
            changes_molecule=False)
    g.mark_terminal(Terminal(analytical.id, Disposition.QC, 'Analytical material outside tagmentation.'))
    return retained
TITLE='Constellation-Seq: selected published Drop-seq library branch'
AUTHORITY='Published mainPMC7900351 Results91/97/111; transparentMethods mmc1 lines761–813; published TableS2 mmc3 CDS52 whole orderings. The Drop-seq reference supplies the conditional SMART PCR continuation.'
HANDLE='TATCAACGCAGAGT'
DROPSEQ_SMART = 'AAGCAGTGGTATCAACGCAGAGT'  # McCarroll Lab protocol v3.1, p. 3.
CONSTELLATION_DEPOSITS = tuple(
    DepositedReadLayout(run, (('Read 1', 20), ('Read 2', 50)),
        f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={run}&rettype=full&retmode=xml')
    for run in ('ERR5295457', 'ERR5295458')
)
SOURCE_PRIMERS=[('LDHB', 'TATCAACGCAGAGTGGTGTGAATGTGGCAGGTGTT'), ('IL7R', 'TATCAACGCAGAGTTGTCTGAGCCTCTGTCTGTTACTG'), ('S100A9', 'TATCAACGCAGAGTGCAACATAGAGACCATCATCAACA'), ('LYZ', 'TATCAACGCAGAGTGATGTCCGTCAGTATGTTCAAGGT'), ('CD79A', 'TATCAACGCAGAGTGAAACGATGGCAGAACGA'), ('MS4A1', 'TATCAACGCAGAGTTGAACGGTGAGGTGTCAGGTC'), ('CCL5', 'TATCAACGCAGAGTGAGAAGAAATGGGTTCGGGAGTA'), ('GZMK', 'TATCAACGCAGAGTAGTTACTACAACGGCGACCCTTT'), ('FCGR3A', 'TATCAACGCAGAGTAGCCGTAGTGGAATTAACAGGAA'), ('LST1', 'TATCAACGCAGAGTTCCCTGATCCCTGACCTAATGTT'), ('GZMB', 'TATCAACGCAGAGTGAGCCGACCCAGCAGTTTATC'), ('PRF1', 'TATCAACGCAGAGTCCAACGCAAATTCGCAAACTTTCT'), ('FCER1A', 'TATCAACGCAGAGTAGTGAACCTGTGTACCTGGAAGTC'), ('CLEC10A', 'TATCAACGCAGAGTTCACGACCTCCTCGCAAGAC'), ('CD207', 'TATCAACGCAGAGTCATCAGAACCGTGACAGGACAG'), ('CD1A', 'TATCAACGCAGAGTGCCTCCTCGTCACCCTTCTC'), ('HLA-DRB1', 'TATCAACGCAGAGTTGGAATGGAGAGCACGGTCT'), ('CD74', 'TATCAACGCAGAGTGGCTCTTTCGTCACCCTTGGA'), ('CD86', 'TATCAACGCAGAGTGGATGAATGGAAGGAGGCTTAGGA'), ('CD274', 'TATCAACGCAGAGTGTCATCACTACACAGCCCTCCTAA'), ('PSME1', 'TATCAACGCAGAGTAGCAGGAGAAGGAAGACAAGGA'), ('STAT3', 'TATCAACGCAGAGTACAGGTGAGGCAGAACAGC'), ('SQSTM1', 'TATCAACGCAGAGTCCCTGTCCCTCCTAACAAGTGTA'), ('NFKB1', 'TATCAACGCAGAGTGCTCCGAGACAGTGACAGTG'), ('SOCS5', 'TATCAACGCAGAGTGCAAAATGGGGATTGAAGGGACTT'), ('IRF4', 'TATCAACGCAGAGTAGTGAAATGAGCAGCCCTTACAG'), ('SOCS1', 'TATCAACGCAGAGTACGCACTTCCGCACATTCC'), ('SOCS3', 'TATCAACGCAGAGTGGAGGAGACGGGACATCTTTCA'), ('SOCS6', 'TATCAACGCAGAGTTCACACTACCAGCAATAGACAGTT'), ('IDO1', 'TATCAACGCAGAGTGCCAGCAGCCAAAGGAGAA'), ('MYC', 'TATCAACGCAGAGTTCTCAGACGACGGTAGGAATCAG'), ('CCL22', 'TATCAACGCAGAGTAGGAGGCAAAGAGTAGGGTGTAAT'), ('IL10RA', 'TATCAACGCAGAGTTGCCAAGACAGTATCAGACACAGC'), ('CD80', 'TATCAACGCAGAGTAAAGCAGTAGTCAAGGAGGAAAGG'), ('CD70', 'TATCAACGCAGAGTGCAAGTAGACGCCCAGGAG'), ('IRF1', 'TATCAACGCAGAGTATCACGAGGTCAGGAGATCAAGA'), ('CYBB', 'TATCAACGCAGAGTACTTAGGTCCAGCCTGTTCACA'), ('CD207', 'TATCAACGCAGAGTCATCAGAACCGTGACAGGACAG'), ('CD1A', 'TATCAACGCAGAGTGCCTCCTCGTCACCCTTCTC'), ('HLA-DRB1', 'TATCAACGCAGAGTTGGAATGGAGAGCACGGTCT'), ('CD74', 'TATCAACGCAGAGTGGCTCTTTCGTCACCCTTGGA'), ('CD86', 'TATCAACGCAGAGTGGATGAATGGAAGGAGGCTTAGGA'), ('CD274', 'TATCAACGCAGAGTGTCATCACTACACAGCCCTCCTAA'), ('LYN', 'TATCAACGCAGAGTTGATTGCCTGAACACCTGAACATC'), ('MALT1', 'TATCAACGCAGAGTAAGCAGGAAGGCAGAGCATCA'), ('BIRC2', 'TATCAACGCAGAGTCCTTGTGGTCATCTGGTAGTATGC'), ('HLA-DQA1', 'TATCAACGCAGAGTATCGCCATCTACAGGAGCAGAAG'), ('HLA-DPA1', 'TATCAACGCAGAGTATCGCCATCTACAGGAGCAGAAG'), ('NFKBIZ', 'TATCAACGCAGAGTTGATCCTCCTACCTGAGCCTTCT'), ('MLANA', 'TATCAACGCAGAGTCGAACCTTGACCGACATGAACT'), ('TYRP1', 'TATCAACGCAGAGTAGTCTCAGGTTCAAGGCTACAACA'), ('IGFBP7', 'TATCAACGCAGAGTGCTGTGAGGTCATCGGAATCC')]
def primer_inventory():
    sc=Scene()
    for i,(name,seq) in enumerate(SOURCE_PRIMERS):sc.strand('primer_'+str(i),[Segment('handle_'+str(i),HANDLE),Segment('target_'+str(i),seq[len(HANDLE):])])
    return sc

def bead_cdna():
    scene = Scene()
    scene.strand('bead cDNA', [*ds.bead_primer(BEAD), Segment('antisense cDNA', 'X' * 20, placeholder=True)],
                 label='Bead oligo with first-strand cDNA (no template switch)', mod5='bead')
    return scene


def linear_product_segments():
    name, ordering = SOURCE_PRIMERS[0]
    bead = [part for part in ds.bead_primer(BEAD) if part.name != 'bead linker']
    copied_bead = [Segment('copied ' + part.name, part.top.upper() if part.placeholder else part.top, part.tag, part.placeholder, True,
                           feature=part.feature) for part in complement_segments(bead)]
    return [Segment('Common SMART-derived tract', HANDLE),
            Segment(name + ' primer-derived tract', ordering[len(HANDLE):]),
            Segment('Copied sense cDNA', 'X' * 20, placeholder=True), *copied_bead]


def representative_linear_product():
    name = SOURCE_PRIMERS[0][0]
    scene = Scene()
    scene.strand(name + ' intended linear extension product', linear_product_segments(),
                 label='INFERRED — LDHB primer copy through the Drop-seq bead oligo')
    return scene


def smart_geometry():
    template = Construct(amplicon_segments(), name='LDHB SMART amplicon')
    return PCRGeometry.symmetric(
        template, PCRPrimer('SMART PCR primer', DROPSEQ_SMART, len(DROPSEQ_SMART), inferred=True),
        statement='The single SMART PCR primer first pairs with the copied bead SMART tract and, on the '
                  'complementary copy, with the 14-base SMART tract of the targeting primer; its 5′ '
                  'extension then gives full SMART sites at both amplicon ends.')


def amplicon_segments():
    return [Segment('SMART primer 5′ extension', DROPSEQ_SMART[:len(DROPSEQ_SMART) - len(HANDLE)],
                    'tso', inferred=True), *linear_product_segments()]


def amplified_cdna():
    segs = amplicon_segments()
    scene = Scene.duplex(segs, label='INFERRED — SMART-amplified LDHB targeted cDNA')
    return scene


def bead_end_fragment():
    return ds.selected_tagmented_strand(34, BEAD)


def final_segments():
    return [ds.seg('P5', il.P5, 'p5'), ds.seg('spacer', ds.SPACER, 'r1'), *bead_end_fragment(),
            Segment("i7 index'", 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
            ds.seg('P7 reverse complement', il.P7_RC, 'p7')]


def final_library():
    return Construct(final_segments(), name='INFERRED — Constellation Drop-seq library (bead end)')


def n7_primer():
    s = Scene()
    s.strand('primer', [ds.seg('P7', il.P7, 'p7'),
                        Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
                        ds.seg('s7', nx.S7, 's7')])
    return s


def smart_copy_reference(linear_product):
    # The source LDHB order provides the short tract. The historical Drop-seq
    # bead supplies the other end only if linear extension copied through it.
    parts = next(iter(linear_product.strands.values())).segs
    template = Construct(tuple(parts), name='LDHB linear extension product')
    primer = Construct((Segment('Reference SMART PCR primer', DROPSEQ_SMART, inferred=True),),
                       name='Drop-seq v3.1 SMART PCR primer')
    first = PrimerExtension(template, primer, len(DROPSEQ_SMART),
                            'Conditional first copy initiated at the complementary bead tract.')
    reciprocal = PrimerExtension(first.product('Conditional SMART first daughter'),
                                 primer, len(HANDLE),
                                 'Conditional reciprocal copy at the targeting-primer-derived tract.')
    return first, reciprocal


def render_page():
    from protocol_views import SequencingReadout

    graph = protocol_graph()
    first, reciprocal = smart_copy_reference(graph.materials['linear_extension_product'].state)
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return '\n'.join((
        head(TITLE), f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p><a href="01_constellation-seq.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>Constellation-Seq filters a Drop-seq experiment to a panel of target genes. Reverse '
        'transcription on the barcoded beads is run without a template-switching oligo. Target '
        'primers carrying the last 14 bases of the SMART sequence then copy the bead cDNA linearly, '
        'so only targeted copies gain a second SMART site for the standard Drop-seq PCR, Nextera '
        'tagmentation and bead-end library PCR. The page follows the LDHB primer from Table S2.</p>',
        info('INFERRED: the bead oligo (SeqB), P5-TSO_Hybrid, Nextera N7 primer and Read1CustomSeqB '
             'come from the Drop-seq method the study cites for its library preparation (Macosko et al. '
             '2015, Table S6). The study does not name its bead batch or index member.'),
        '<h2>From bead cDNA to the targeted library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '<details><summary>First and reciprocal SMART primer contacts</summary>',
        info('The first SMART primer contact is the copied bead tract at the end of the linear '
             'product. Its daughter then supplies the targeting primer tract for the reciprocal contact.'),
        panel(first.rows(), caption='INFERRED — SMART binds the copied bead-side tract'),
        panel(reciprocal.rows(), caption='INFERRED — SMART binds the first daughter at the targeting-primer tract'),
        '</details>',
        SequencingReadout('library', caption='INFERRED — bead-end library with Drop-seq read primers',
                          note='Read 1 (20 bases, custom primer) reads the 12-base cell barcode and '
                               '8-base UMI; Read 2 (50 bases) reads the targeted transcript from '
                               'the Tn5 end.').render(graph),
        '</main>',
    ))


PAGE_FILE = 'constellation-seq.html'


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    stock=g.input('bead_stock','Source extracted/purified Drop-seq beads after no-TSO reverse transcription; prior bead oligo/RNA/RT product geometry unassembled',K.BIOLOGICAL,primary=True)
    x=aliquot(g,'bead_aliquot','Take an aliquot of about 2000 beads (~100 STAMPs)',stock,state=bead_cdna())
    pool=add(g,'target_primers','Source52-target TableS2 hybrid-primer pool;10uM pool wording retained without stock/final concentration inference',K.OLIGO,R.STRUCTURAL,state=primer_inventory())
    mix=g.input('linear_ready_mix','Source25ul2x KAPA HiFi HotStart ReadyMix in50ul amplification preparation',K.MOLECULAR)
    enzyme=g.product('retained_kapa','Same-addition KAPA enzyme component',K.CATALYST);nt=g.product('retained_nt','Same-addition ReadyMix nucleotide component; dose unassigned',K.MOLECULAR);buf=g.product('retained_buffer','Same-addition ReadyMix buffer component',K.CONDITION)
    g.react('linear_mix_components','Identify enzyme, nucleotides and buffer in the one ReadyMix addition',S.GENERIC,((mix,R.STRUCTURAL),),(enzyme,nt,buf),changes_molecule=False)
    x=opaque(g,'linear_extension','Target primers copy the bead cDNA by linear extension',x,(pool,(enzyme,R.CATALYST),(nt,R.STRUCTURAL),(buf,R.CONDITION),condition(g,'linear_water','50 µL with 25 µL 2× KAPA HiFi HotStart ReadyMix, 10 µM primer pool and 24.6 µL water; 20 rounds of single-primer linear amplification at 60 °C, no SMART PCR primer at this stage')),S.EXTENSION,state=representative_linear_product())
    guide = 'McCarroll Lab Drop-seq protocol v3.1, pp. 3 and 16–17'
    reference_primer = Scene()
    reference_primer.strand('SMART PCR primer',
                            (Segment('Full SMART PCR primer', DROPSEQ_SMART, inferred=True),))
    primer = g.input('smart_pcr_primer', 'Reference SMART PCR primer species',
                     K.OLIGO, state=reference_primer, inferred=True, source=guide)
    master_mix = g.input('smart_pcr_mix', 'Reference KAPA HiFi PCR ReadyMix',
                         K.CATALYST, inferred=True, source=guide)
    amplified = g.product('standard_pcr_product', 'Amplified cDNA from the selected preparation',
                          K.MOLECULAR, state=amplified_cdna())
    g.react('standard_pcr', 'INFERRED — continue with the single-species SMART PCR',
            S.PCR, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (master_mix, R.CATALYST)),
            (amplified,), source=guide, geometry=smart_geometry())
    x = amplified
    x=cleanup(g,'ampure1','Purify the amplified cDNA with AMPure XP beads',x,'AMPure XP 1:0.6, first purification');x=cleanup(g,'ampure2','Purify again with AMPure XP beads',x,'AMPure XP 1:0.6, second purification');x=qc(g,'bioanalyzer','Check an aliquot on the Bioanalyzer before tagmentation',x)
    x=g.materials['bioanalyzer_kept']
    g.declare_reviewed_scope((
        'bead_stock', 'bead_aliquot', 'target_primers', 'linear_ready_mix', 'linear_mix_components',
        'linear_water', 'linear_extension', 'ampure1', 'ampure1_condition', 'ampure2',
        'ampure2_condition', 'bioanalyzer',
    ), 'Published Transparent Methods, Constellation-Seq of DropSeq libraries, and Table S2. '
       'The starting bead stock remains a source-defined boundary.')
    g.declare_reviewed_scope(
        ('smart_pcr_mix', 'smart_pcr_primer', 'standard_pcr'),
        'Published Transparent Methods refer to the standard Drop-seq continuation. ' + guide
        + ' supplies the conditional single-primer reference.',
    )
    finish_source = ('Published PMC7900351 Results and Transparent Methods, DropSeq and '
                     'Constellation-Seq of DropSeq libraries')
    loaded = g.input('tagment_preparation', 'Nextera XT tagmentation reagent (standard Illumina chemistry)',
                     K.MOLECULAR, source=finish_source)
    transposase = g.product('tagmentase_component', 'Transposase in the loaded reagent', K.CATALYST)
    adapter = g.product('loaded_adapter_component', 'Adapter contribution of the loaded reagent',
                        K.ADAPTER)
    g.react('tagment_inventory', 'Represent the two molecular roles of the tagmentation reagent',
            S.GENERIC, ((loaded,R.TEMPLATE),), (transposase,adapter), changes_molecule=False,
            source=finish_source)
    bead_end = Scene()
    bead_end.strand('bead end', list(bead_end_fragment()),
                    label='INFERRED — bead-end fragment with an s7-side Tn5 end')
    tagged = g.product('tagmented_cdna', 'Tagmented cDNA; the bead-end fragment is the selectable class',
                       K.MOLECULAR, state=bead_end, inferred=True)
    g.react('tagmentation', 'Tagment the recovered cDNA', S.TAGMENTATION,
            ((x,R.TEMPLATE),(transposase,R.CATALYST),(adapter,R.STRUCTURAL)), (tagged,),
            source=finish_source)
    finishing_stock = g.input(
        'library_amplification_stock', 'Nextera XT library PCR supplies with unresolved revision',
        K.MOLECULAR, source=finish_source)
    polymerase = g.product('finishing_polymerase', 'Source library amplification catalyst', K.CATALYST)
    forward = g.product('finishing_forward', 'P5-TSO_Hybrid (Macosko Table S6)', K.OLIGO,
                        state=Construct(ds.p5_hybrid(), name='P5-TSO_Hybrid'), inferred=True)
    reverse = g.product('finishing_reverse', 'Nextera N7xx index primer (member not reported)', K.OLIGO,
                        state=n7_primer(), inferred=True)
    g.react('library_pcr_inventory', 'Identify the catalyst and primer roles of the library PCR',
            S.GENERIC, ((finishing_stock, R.TEMPLATE),), (polymerase, forward, reverse),
            changes_molecule=False, source=finish_source)
    final = final_library()
    final_view = Scene.duplex(final_segments(), label='INFERRED — indexed Constellation Drop-seq library')
    x = g.product('library_finishing_product', 'Amplified tagmentation library',
                  K.MOLECULAR, state=final_view, inferred=True)
    g.react('library_finishing', 'PCR-amplify the tagmented cDNA for sequencing',
            S.PCR, ((tagged, R.TEMPLATE), (polymerase, R.CATALYST),
                    (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL)), (x,),
            geometry=PCRGeometry.exact(
                bead_end_fragment(),
                PCRPrimer('P5-TSO_Hybrid', il.P5 + ds.SPACER + ds.rt.SMART_HANDLE + ds.BEAD_CONSTANT['SeqB'],
                          len(ds.rt.SMART_HANDLE) + len(ds.BEAD_CONSTANT['SeqB']), inferred=True),
                PCRPrimer('Nextera N7xx', il.P7 + 'N' * 8 + nx.S7, len(nx.S7), inferred=True),
                statement='As in Drop-seq, P5-TSO_Hybrid ends in the bead SMART tract plus AC and the '
                          'N7xx primer binds the s7 Tn5 end, so the bead-end fragment amplifies.'),
            source=finish_source)
    g.declare_reviewed_scope((loaded.id, 'tagment_inventory', 'tagmentation',
                              'library_amplification_stock', 'library_pcr_inventory', 'library_finishing'), finish_source)
    run_source = 'Published Supplemental Methods, DropSeq and Constellation-Seq of DropSeq libraries'
    instrument = g.input('nextseq', 'Illumina NextSeq sequencing', K.CONDITION,
                         source=run_source)
    lib = g.product('library', 'Selected Constellation Drop-seq sequencing library',
                    K.LIBRARY, state=x.state)
    g.react('loading', 'Submit the selected Constellation Drop-seq library for sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'loading', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        library=final, primers=ds.seq_primers(BEAD), unassigned_roles=('Index 1 (i7)',),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 20, 'Read 2': 50},
        read_uses={'Read 1': 'extract', 'Read 2': 'include'},
        deposited_reads=CONSTELLATION_DEPOSITS,
        limitation='The native human targeted records ERR5295457 and ERR5295458 store '
                   'fixed 20- and 50-base NextSeq 500 mates. Read primers follow the delegated '
                   'Drop-seq method (Read1CustomSeqB, Nextera Read 2; inferred). The bead batch, '
                   'index member and Table S2 panel-to-run correspondence are not reported.'))
    g.add_source_item(SourceItem('unassembled','The reference SMART primer is identified. Its selected occupancy, full precursor, kit version and whole library geometry remain open. Selected no-TSO branch only.','Capped positive preparation scope; not absence or full chemistry audit.'))
    g.cover_source_item(SourceCoverage('unassembled','modelled','library_finishing'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Targeted linear extension precedes SMART PCR',list(g.steps).index('linear_extension')<list(g.steps).index('standard_pcr'),True)
    c('The SMART PCR uses one species for two intended sites',
      g.steps['standard_pcr'].geometry.symmetric_species, True)
    c('Linear amplification is not declared PCR',g.steps['linear_extension'].kind,S.EXTENSION)
    c('No TSO addition borrowed',any('tso' in x.id.lower()for x in g.materials.values()),False)
    c('Actual bead stock remainder retained','bead_aliquot_remainder'in g.terminals,True)
    c('Same ReadyMix supplies structural nucleotides',any(p.material=='retained_nt'and p.role==R.STRUCTURAL for p in g.steps['linear_extension'].inputs),True)
    first, reciprocal = smart_copy_reference(g.materials['linear_extension_product'].state)
    c('Conditional SMART copies begin at the full bead tract and the 14-base primer tract',
      (first.anneal_nt, reciprocal.anneal_nt), (23, 14))
    c('Only the reciprocal contact leaves a SMART primer 5′ extension',
      (len(first.primer) - first.anneal_nt, len(reciprocal.primer) - reciprocal.anneal_nt),
      (0, 9))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.isci.2021.102147_supp_mmc3.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.isci.2021.102147')):
        source=p.read_text()
        for i,(name,seq)in enumerate(SOURCE_PRIMERS):c('Whole original TableS2 row '+str(i+4)+' '+name,seq in source,True)
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
