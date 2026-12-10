from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, panel, workflow_from_protocol_graph, workflow_panel
from page import head,info
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition

def unknown_scene(label='Unassembled whole molecular product'):
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[unassembled]',placeholder=True)]);return sc

def add(g,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):
    return (g.input(key,label,kind,**kw),role)
def condition(g,key,label):return add(g,key,label,K.CONDITION,R.CONDITION)
def opaque(g,key,label,x,ins=(),kind=S.MAGIC,state=None):
    y=g.product(key+'_product',label+'; whole molecular identities/junctions unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source-positive operation; whole kit composition, substrate context or product geometry unassembled, not publication absence.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);return y
def cleanup(g,key,label,x):
    y=g.product(key+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR);w=g.product(key+'_removed','Source workup fraction',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),condition(g,key+'_condition',label)),(y,w));g.discard(w,'Physical workup, not perfect molecular selectivity.');return y
def aliquot(g,key,label,x,remainder_label='Untransferred source stock; later fate unassigned'):
    y=g.product(key+'_chosen',label,K.MOLECULAR);r=g.product(key+'_remainder',remainder_label,K.MOLECULAR)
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

def representative_linear_product():
    name, ordering = SOURCE_PRIMERS[0]
    scene = Scene()
    scene.strand(name + ' intended linear extension product', [
        Segment('Common SMART-derived tract', HANDLE),
        Segment(name + ' primer-derived tract', ordering[len(HANDLE):]),
        Segment('Copied cDNA', '[copied cDNA]', placeholder=True),
    ])
    return scene


def smart_copy_reference(linear_product):
    # The source LDHB order provides the short tract. The historical Drop-seq
    # bead supplies the other end only if linear extension copied through it.
    parts = next(iter(linear_product.strands.values())).segs
    template = Construct((*parts, Segment('Copied bead-side SMART tract', revcomp(DROPSEQ_SMART),
                                          inferred=True)),
                         name='Conditional full-span targeting-primer copy')
    primer = Construct((Segment('Reference SMART PCR primer', DROPSEQ_SMART, inferred=True),),
                       name='Drop-seq v3.1 SMART PCR primer')
    first = PrimerExtension(template, primer, len(DROPSEQ_SMART),
                            'Conditional first copy initiated at the complementary bead tract.')
    reciprocal = PrimerExtension(first.product('Conditional SMART first daughter'),
                                 primer, len(HANDLE),
                                 'Conditional reciprocal copy at the targeting-primer-derived tract.')
    return first, reciprocal


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    first, reciprocal = smart_copy_reference(graph.materials['linear_extension_product'].state)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_constellation-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '20 stored', 'Drop-seq cell barcode and molecular identifier', 'extract'),
            read_spec('Read 2', '50 stored', 'Transcript-derived sequence for targeted expression counts', 'include'),
        ), plan.limitation),
        info('Private preview of the source no-TSO Drop-seq branch. The intended '
             'linear extension product shows the 5′ end contributed by one Table S2 '
             'primer. INFERRED — the reference PCR contact requires a copy containing '
             'the complementary handle. Exact occupied sites and complete read geometry remain open.'),
        '<h2>Copy the selected transcript interval from bead cDNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'linear_extension_product',
                                                    stop_steps={'bead_aliquot'})),
        '<details><summary>Conditional first and reciprocal SMART copies</summary>',
        info('This comparison applies if the targeting-primer extension reached the bead-side '
             'SMART tract. The first daughter then supplies the opposite site. The study '
             'does not establish the full-span template for the selected reaction.'),
        panel(first.rows(), caption='INFERRED — SMART binds the complementary bead-side tract'),
        panel(reciprocal.rows(), caption='INFERRED — SMART binds the first daughter at the targeting-primer tract'),
        '</details>',
        '<details><summary>Full selected library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '</main>',
    ))


PAGE_FILE = 'constellation-seq.html'


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    stock=g.input('bead_stock','Source extracted/purified Drop-seq beads after no-TSO reverse transcription; prior bead oligo/RNA/RT product geometry unassembled',K.BIOLOGICAL,primary=True)
    x=aliquot(g,'bead_aliquot','Source aliquot of 2000 beads, approximately100 STAMPs',stock)
    pool=add(g,'target_primers','Source52-target TableS2 hybrid-primer pool;10uM pool wording retained without stock/final concentration inference',K.OLIGO,R.STRUCTURAL,state=primer_inventory())
    mix=g.input('linear_ready_mix','Source25ul2x KAPA HiFi HotStart ReadyMix in50ul amplification preparation',K.MOLECULAR)
    enzyme=g.product('retained_kapa','Same-addition KAPA enzyme component',K.CATALYST);nt=g.product('retained_nt','Same-addition ReadyMix nucleotide component; dose unassigned',K.MOLECULAR);buf=g.product('retained_buffer','Same-addition ReadyMix buffer component',K.CONDITION)
    g.react('linear_mix_components','Declared co-present components of one ReadyMix addition, not physical fractionation',S.GENERIC,((mix,R.STRUCTURAL),),(enzyme,nt,buf),changes_molecule=False)
    x=opaque(g,'linear_extension','Source20 rounds of single-primer linear amplification at60C; no SMART reverse-primer PCR at this stage',x,(pool,(enzyme,R.CATALYST),(nt,R.STRUCTURAL),(buf,R.CONDITION),condition(g,'linear_water','Source24.6ulwater/50ul final; primer dosing convention unassigned')),S.EXTENSION,state=representative_linear_product())
    guide = 'McCarroll Lab Drop-seq protocol v3.1, pp. 3 and 16–17'
    reference_primer = Scene()
    reference_primer.strand('SMART PCR primer',
                            (Segment('Full SMART PCR primer', DROPSEQ_SMART, inferred=True),))
    primer = g.input('smart_pcr_primer', 'Reference SMART PCR primer species',
                     K.OLIGO, state=reference_primer, inferred=True, source=guide)
    master_mix = g.input('smart_pcr_mix', 'Reference KAPA HiFi PCR ReadyMix',
                         K.CATALYST, inferred=True, source=guide)
    amplified = g.product('standard_pcr_product', 'Amplified cDNA from the selected preparation',
                          K.MOLECULAR)
    g.react('standard_pcr', 'INFERRED — continue with the single-species SMART PCR',
            S.PCR, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (master_mix, R.CATALYST)),
            (amplified,), source=guide, geometry=PCRGeometry.unavailable(
                x.state, symmetric_species=True,
                reason='The cited Drop-seq reference PCR uses one primer species on both '
                       'sides. The conditional first and reciprocal copies show complementary tracts from '
                       'the bead oligo and targeting primer. '
                       'Both occupied sites and the complete library remain unassigned.'))
    x = amplified
    x=cleanup(g,'ampure1','Source AMPureXP1:0.6 first purification',x);x=cleanup(g,'ampure2','Source AMPureXP1:0.6 second purification',x);x=qc(g,'bioanalyzer','Source Bioanalyser aliquot before tagmentation',x)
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
    loaded = g.input('tagment_preparation', 'Nextera XT library preparation family; exact revision unassigned',
                     K.MOLECULAR, source=finish_source)
    transposase = g.product('tagmentase_component', 'Transposase in the loaded reagent', K.CATALYST)
    adapter = g.product('loaded_adapter_component', 'Adapter contribution of the loaded reagent',
                        K.ADAPTER)
    g.react('tagment_inventory', 'Represent the two molecular roles of the tagmentation reagent',
            S.GENERIC, ((loaded,R.TEMPLATE),), (transposase,adapter), changes_molecule=False,
            source=finish_source)
    tagged = g.product('tagmented_cdna', 'Tagmented cDNA preparation; exact ends unassigned',
                       K.MOLECULAR, state=unknown_scene())
    g.react('tagmentation', 'Tagment the recovered cDNA', S.TAGMENTATION,
            ((x,R.TEMPLATE),(transposase,R.CATALYST),(adapter,R.STRUCTURAL)), (tagged,),
            source=finish_source)
    finishing_stock = g.input(
        'library_amplification_stock', 'Nextera XT library PCR supplies with unresolved revision',
        K.MOLECULAR, source=finish_source)
    polymerase = g.product('finishing_polymerase', 'Source library amplification catalyst', K.CATALYST)
    forward = g.product('finishing_forward', 'Primer contribution for one tagmented end', K.OLIGO)
    reverse = g.product('finishing_reverse', 'Primer contribution for the other tagmented end', K.OLIGO)
    g.react('library_pcr_inventory', 'Identify the catalyst and primer roles of the library PCR',
            S.GENERIC, ((finishing_stock, R.TEMPLATE),), (polymerase, forward, reverse),
            changes_molecule=False, source=finish_source)
    x = g.product('library_finishing_product', 'Amplified tagmentation library',
                  K.MOLECULAR)
    g.react('library_finishing', 'PCR-amplify the tagmented cDNA for sequencing',
            S.PCR, ((tagged, R.TEMPLATE), (polymerase, R.CATALYST),
                    (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL)), (x,),
            geometry=PCRGeometry.unavailable(
                tagged.state, reason='The Results identify Nextera XT finishing. '
                'The revision, primer orders and occupied contacts on the tagmented DNA remain open.'),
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
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'extract', 'Read 2': 'include'},
        deposited_reads=CONSTELLATION_DEPOSITS,
        limitation='The native human targeted records ERR5295457 and ERR5295458 store '
                   'fixed 20- and 50-base NextSeq 500 mates, respectively first and second. '
                   'The Drop-seq reference supplies the identifier and transcript read roles. '
                   'The exact Table S2 panel-to-run correspondence, acquisition cycles, '
                   'index reads and occupied library contacts remain open.'))
    g.add_source_item(SourceItem('unassembled','The reference SMART primer is identified. Its selected occupancy, full precursor, kit version and whole library geometry remain open. Selected no-TSO branch only.','Capped positive preparation scope; not absence or full chemistry audit.'));return g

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
    c('Private partial graph remains incomplete',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
