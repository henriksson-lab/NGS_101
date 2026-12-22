"""Source-owned private partial scEdU preparation; no complete validation claim."""
TITLE='scEdU-seq selected single-pulse RPE-1 route'
AUTHORITY=('Published PMC11239516 Methods and Supplementary Tables 2 and 3; cited adapter original '
           'Zeller et al. 2023 (sortChIC, PMC9925381) Methods and Supplementary Note adapter design; '
           'Click-iT EdU imaging kit manual MP10338; Dynabeads MyOne Streptavidin C1 MAN0008450 Rev. B.0; '
           'matched read evidence from SRR21016688.')
INITIAL='Source RPE-1 cells for single15min10uM EdU pulse; other labeling/recovery and FUCCI enrichment branches separate'
CELL_INPUT=True
ARCHIVE_RUN = 'SRR21016688'
ARCHIVE_URL = 'https://www.ncbi.nlm.nih.gov/sra/SRR21016688'
READOUT = ('The Methods report 100 cycles per mate on NextSeq 500 or 2000, with cell '
           'index and UMI on Read 1 and the sample index on Read 2. The matched single-pulse '
           'NextSeq 500 run SRR21016688 stores mates of up to 151 bases. In a 10,000-pair '
           'sample, Read 1 begins with the three-base UMI, the eight-base Table 2 cell index '
           'and the dA-tail T before genomic sequence. Read 2 begins in the random-primed '
           'end. Read-through past the RT-primer arm in Read 1 shows the RPI20 index. The '
           'sequencing primers and the index read are not reported; the primers drawn are '
           'compatible candidates.')
RP1 = 'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA'
RPI1 = 'CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
RPI20 = 'CAAGCAGAAGACGGCATACGAGATGGCCACGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
TABLE2_RP1_FOOTPRINT = 'GAGTTCTACAGTCCGA'
# Supplementary Table 2, well A1 (representative of the 384 adapters).
TABLE2_TOP_A1 = 'GGTGATGCCGGTAATACGACTCACTATAGGGAGTTCTACAGTCCGACGATCNNNACACACTAT'
TABLE2_BOTTOM_A1 = 'TAGTGTGTNNNGATCGTCGGACTGTAGAACTCCCTATAGTGAGTCGTATTACCGGCGAGCTT'
TABLE2_FORK = 6
# Illumina Adapter Sequences #1000000002694 v22, "Small RNA Sequencing Primer".
SMALL_RNA_READ1 = 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC'
VENDOR_ADAPTERS = 'Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA and Small RNA v1.5 sections'
OLIGOS={
 'Published RP1': {'segments': lambda: [Segment('RP1', RP1)], 'chemistry': {'polymer': 'DNA'}},
 'Published RPI20 matched-run primer': {'segments': lambda: rpi_segments(RPI20, 'RPI20'), 'chemistry': {'polymer': 'DNA'}},
 'Source T7 promoter T-overhang adapter with cell barcode and UMI': {'scene': lambda: adapter_scene(), 'chemistry': {'polymer': 'DNA'}},
 'Source Klenow reconstitution primer':{'segments':lambda:[Segment('source adapter primer','ATGCCGGTAATACGACTCAC')],'chemistry':{'polymer':'DNA'}},
 'Source random-hexamer RT primer':{'segments':lambda:[Segment('source RT fixed arm','G'+revcomp(TRUSEQ_SMALL_RNA_RA3)),Segment('random priming hexamer','N'*6,placeholder=True,note='Random priming, not a source-assigned UMI')],'chemistry':{'polymer':'DNA'}}}

from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SourceClaim,SourceDiscrepancy,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp,
                      complement_segments, workflow_from_protocol_graph, workflow_panel)
from illumina import P7, TRUSEQ_SMALL_RNA_RA3
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role


def rpi_segments(order=RPI20, name='RPI20'):
    prefix, barcode, tail = order[:len(P7)], order[len(P7):len(P7) + 6], order[len(P7) + 6:]
    if prefix != P7:
        raise ValueError(name + ' must begin with the published P7 prefix')
    return [
        Segment(name + ' P7 prefix', prefix),
        Segment(name + ' sample index', barcode, feature=feature('scedu.sample', 'sample_index', 'fixed')),
        Segment('RPIx shared arm', tail),
    ]


def adapter_parts():
    """Split the Table 2 A1 forked adapter into its documented features."""
    top, bottom = TABLE2_TOP_A1, TABLE2_BOTTOM_A1
    umi_at = top.index('NNN')
    barcode = top[umi_at + 3:-1]
    stem = top[TABLE2_FORK:umi_at]
    if revcomp(barcode) != bottom[:len(barcode)] or top[-1] != 'T':
        raise ValueError('Table 2 cell index must pair with the bottom strand before the 3′ T')
    if bottom[len(barcode) + 3:-TABLE2_FORK] != revcomp(stem):
        raise ValueError('Table 2 adapter stem must pair between the fork and the UMI')
    return top[:TABLE2_FORK], stem, barcode, bottom[-TABLE2_FORK:]


def adapter_scene():
    fork_top, stem, barcode, fork_bottom = adapter_parts()
    umi = Segment('Molecular UMI', 'NNN', placeholder=True, feature=feature('scedu.umi', 'umi', 'random'))
    cell = Segment('Cell index', barcode, feature=feature('scedu.cell', 'cell_barcode', 'whitelist',
                                                           whitelist='Supplementary Table 2 top oligos'))
    stem_seg = Segment('T7 promoter and RP1 stem', stem)
    top = [Segment('Top fork arm', fork_top), stem_seg, umi, cell, Segment('Adapter 3′ T overhang', 'T')]
    bottom = [Segment('Cell index′', revcomp(barcode)), Segment('Molecular UMI′', 'NNN', placeholder=True),
              Segment('T7 promoter and RP1 stem′', revcomp(stem)), Segment('Bottom fork arm', fork_bottom)]
    sc = Scene()
    sc.strand('Adapter top', top, label='Table 2 A1 top oligo')
    sc.anneal('Adapter bottom', bottom, to='Adapter top', pair=('T7 promoter and RP1 stem′', stem_seg.name),
              unpaired=('Bottom fork arm',), mod5='5Phos', label='Table 2 A1 bottom oligo')
    return sc


def adapter_bottom_segments():
    """The bottom oligo, which the substrate 3′ dA joins in the selected ligation."""
    _, stem, barcode, fork_bottom = adapter_parts()
    return [Segment('Cell index′', revcomp(barcode)),
            Segment('Molecular UMI′', 'NNN', placeholder=True, feature=feature('scedu.umi', 'umi', 'random')),
            Segment('T7 promoter and RP1 stem′', revcomp(stem)), Segment('Bottom fork arm', fork_bottom)]

def cell_identifier_window():
    """Adapter-derived interval of the T7 transcript, from the +1 GG to the dA-tail T."""
    _, stem, barcode, _ = adapter_parts()
    start = stem.index('TATAGG') + len('TATA')
    if stem[start + 2:] != TABLE2_RP1_FOOTPRINT + 'CGATC':
        raise ValueError('The RP1 footprint must follow the T7 +1 GG in the Table 2 stem')
    return (
        Segment('T7 transcription start', stem[start:start + 2]),
        Segment('Common RP1-derived region', TABLE2_RP1_FOOTPRINT),
        Segment('Pre-barcode linker', 'CGATC'),
        Segment('Molecular UMI', 'N' * 3, placeholder=True,
                feature=feature('scedu.umi', 'umi', 'random')),
        Segment('Cell index', barcode,
                feature=feature('scedu.cell', 'cell_barcode', 'whitelist',
                                whitelist='Supplementary Table 2 top oligos')),
        Segment('dA-tail complement', 'T'),
    )

def scene(label):
    item=OLIGOS.get(label)
    if item is None:return None
    if 'scene' in item:return item['scene']()
    sc=Scene();sc.strand('oligo',item['segments'](),mod5=item.get('mod5',''),mod3=item.get('mod3',''));return sc

def chemistry(label):return OLIGOS.get(label,{}).get('chemistry')
def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled geometry','[source geometry unassembled]',placeholder=True)]);return sc

def t7_local_join(tailed):
    ready = deepcopy(tailed)
    genomic_parts = ready.strands['top'].segs
    a_tail = genomic_parts[-1]
    t_tip = Segment('adapter 3′ dT', 'T')
    ready.anneal('T7 adapter tip', [t_tip], to='top', pair=(t_tip.name, a_tail.name),
                 label='Local tip of the source T7 adapter')
    recipient = next(end for end in ready.overhangs
                     if end.owner == 'substrate' and end.strand == 'top')
    donor = ready.ligation_end('T7 adapter tip', t_tip.name, kind='cohesive',
                               polarity='3-prime', owner='adapter')
    geometry = AdapterLigationGeometry.known(
        'cohesive', ready, contact_pairs=((donor, recipient),),
        statement='The 3′ T of the Table 2 top oligo pairs with the substrate dA. The '
                  '5′-phosphorylated bottom oligo is joined to the substrate 3′ end. '
                  'Joining the top oligo would also need a substrate 5′ phosphate.')
    product = Scene()
    arm = adapter_bottom_segments()
    product.strand('joined DNA', [*genomic_parts, *arm],
                   label='INFERRED — genomic strand joined to the Table 2 bottom oligo')
    product.junction('joined DNA', a_tail.name, arm[0].name, 'DNA 3′ hydroxyl to adapter 5′ phosphate')
    return geometry, product


TABLE2_BOTTOM_WINDOW = 'GATCGTCGGACTGTAGAACTCCCTATAGTGAGTCGTATTACCGGCGAGCTT'
KLENOW_FOOTPRINT = 18


def reconstitution_geometry():
    """The printed bottom adapter supports only the primer's terminal contact."""
    primer, = OLIGOS['Source Klenow reconstitution primer']['segments']()
    footprint = revcomp(primer.top[-KLENOW_FOOTPRINT:])
    start = TABLE2_BOTTOM_WINDOW.index(footprint)
    end = start + len(footprint)
    template = Construct([
        Segment('Adapter sequence copied after extension', TABLE2_BOTTOM_WINDOW[:start]),
        Segment('Terminal primer contact', footprint),
        Segment('Remaining adapter strand', TABLE2_BOTTOM_WINDOW[end:]),
    ], name='Conditional released bottom-adapter interval')
    return PrimerExtension(template, Construct([primer]), KLENOW_FOOTPRINT,
                           'Supplementary Table 2 bottom adapter supports an 18-base 3′ contact. '
                           'The two 5′ primer bases are outside this exact match.')


def reconstituted_window(geometry):
    template = geometry.template.segments
    primer = geometry.primer.segments[0]
    head = Segment('Unpaired primer 5′ end', primer.top[:-geometry.anneal_nt])
    footprint = Segment('Paired primer bases', primer.top[-geometry.anneal_nt:])
    copied = Segment('Copied toward adapter interior', revcomp(template[0].top), inferred=True)
    local = Scene()
    local.strand('released adapter window', template, label='Conditional released strand interval')
    local.anneal('new DNA copy', [head, footprint, copied], to='released adapter window',
                 pair=(footprint.name, template[1].name), unpaired=(head.name,),
                 label='INFERRED — locally reconstituted DNA before transcription')
    return local


PAGE_FILE = 'scedu-seq.html'


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    states = graph.materials
    route = Workflow(MolecularState('NlaIII fragment from one EdU-labelled cell after end repair and dA tailing',
                                    tuple(states['atail_product'].state.rows())),
                     track_graph=False)
    for key, title, note in (
        ('ligate_product', 'Join the forked T7 adapter carrying the UMI and cell index',
         'The 5′-phosphorylated bottom oligo is sealed to the fragment 3′ end. It carries the '
         'complements of the eight-base cell index and the three-base UMI.'),
        ('complement_strand', 'Capture EdU-biotin DNA and release the unlabelled strand',
         'Streptavidin holds the biotinylated EdU strand. Heat releases its partner, which carries '
         'the bottom-oligo sequence at its 3′ end.'),
        ('reconstitute_product', 'Rebuild the T7 promoter duplex',
         'The reconstitution primer pairs with the last 18 bases of the bottom-oligo sequence. '
         'Klenow copies back across the identifiers into the genomic interval.'),
        ('ivt_product', 'Transcribe the duplex to copy the identifiers into RNA',
         'T7 RNA polymerase starts at the GG after the promoter. Each RNA carries the RP1 site, UMI, '
         'cell index and the adapter T before genomic sequence.'),
        ('rna_fragment_product', 'Keep the RNA fragment carrying the identifiers',
         'Heat fragmentation leaves many RNA ends; the drawn class keeps the adapter-derived 5′ end.'),
        ('rnase_product', 'Copy the identifier-bearing RNA into cDNA',
         'The random hexamer primes cDNA synthesis; the full copy ends with the adapter-derived sequence.'),
        ('library', 'Amplify with RP1 and RPI20',
         'RP1 pairs at the copied adapter sequence and adds P5. RPI20 pairs at the RT-primer arm and '
         'adds the sample index and P7.'),
    ):
        state = states[key].state
        route.react(title, state.rows(), name=states[key].label, note=note)
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>scEdU-seq sequences DNA synthesised during an EdU pulse in single cells. Click chemistry '
        'attaches biotin to EdU. Single cells are sorted into wells and their DNA is cut with NlaIII. '
        'A barcoded T7 adapter is joined in each well. After pooling, streptavidin capture selects '
        'labelled DNA and the unlabelled partner strand is amplified by T7 transcription and PCR. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        info('<a href="https://doi.org/10.1038/s41592-024-02308-4">van den Berg et al. (2024)</a>. '
             'The drawing shows the RPE-1 single-pulse preparation matched to run '
             f'<a href="{ARCHIVE_URL}">{ARCHIVE_RUN}</a>, with the Table 2 well A1 adapter as the '
             'example cell index. Steps marked INFERRED and the sequencing primers are reconstructed '
             'from the published oligos and the matched reads.'),
        AnnotationSlot.INTRO,
        '<h2>From the labelled genomic fragment to the indexed library</h2>',
        workflow_panel(route, cls='long'),
        '<details><summary>Full single-pulse preparation, from EdU labelling to sequencing</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Adapter, reconstitution and PCR primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library', caption='INFERRED — RPI20 library with the A1 cell index and candidate primer contacts',
            note='Read 1 reads the UMI, the cell index and the adapter T before genomic sequence. '
                 'Read 2 starts at the random-primed end. The sample index lies between the RPIx arm and P7.',
        ),
        '<details><summary>Read processing and archive details</summary>',
        f'<p>{READOUT}</p>',
        '<p>The analysis assigns molecules by cell index, UMI, library, strand and NlaIII-site position. '
        'The author pipeline trims both mates with Cutadapt and maps the pairs with BWA.</p>',
        '</details>',
        '<p class="research-notes"><a href="01_scedu-seq.html">Research notes</a></p>',
        '</main>',
    ))


def sequencing_primers():
    """Compatible candidate primers; the study does not report its sequencing primers."""
    import seqprimers as sp
    arm = rpi_segments()[2].top
    return (
        sp.custom('Read 1', 'Illumina Small RNA Sequencing Primer (compatible)', SMALL_RNA_READ1,
                  VENDOR_ADAPTERS, 'Its 3′ end matches RP1 and the adapter CGATC; matched Read 1 '
                  'starts with the UMI.'),
        sp.custom('Index 1 (i7)', 'Candidate index primer (RPIx arm complement)', revcomp(arm),
                  'Derived from Supplementary Table 3', 'Reads the RPIx sample index; the index read is not reported.'),
        sp.custom('Read 2', 'Candidate Read 2 primer (RPIx arm)', arm,
                  'Derived from Supplementary Table 3', 'Matched Read 2 has no fixed prefix, consistent '
                  'with a primer ending at the RT-primer arm.'),
    )


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL if CELL_INPUT else K.MOLECULAR,primary=True)
    def stock(key,label):return g.input(key,label,K.OLIGO,state=scene(label),chemical_state=chemistry(label))
    def op(key,label,kind,reagent,product,oligos=(),symmetric=False,geometry=None,state=None,inferred=False,cond=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        ins=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,o in enumerate(oligos):ins.append((stock(key+'_oligo_'+str(i),o),R.STRUCTURAL))
        if cond:ins.append((g.input(key+'_conditions',cond,K.CONDITION),R.CONDITION))
        kw={}
        if kind==S.MAGIC:kw['reason']='Source-specific compound transition or molecular geometry remains unassembled in this selected model.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.LIGATION:kw['geometry']=geometry
        if kind==S.PCR:kw['geometry']=geometry or PCRGeometry.unavailable(x.state or unknown_scene(),reason='Source amplification known; whole source-specific primer landing and product geometry unassembled.',symmetric_species=symmetric)
        y=g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred);g.react(key,label,kind,ins,(y,),**kw);x=y
    def clean(key,label,cond=None):
        nonlocal x
        c=g.input(key+'_condition',cond or label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
    def split(key,label,rest_label,disposition=Disposition.UNRESOLVED):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR);r=g.product(key+'_rest',rest_label,K.QC if disposition==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,disposition,rest_label));x=y
    def external_anneal(key,primer,label,enzyme,programme,product,rt=False,*,contact=None,state=None,titles=None):
        nonlocal x
        p=stock(key+'_primer',primer);c=g.input(key+'_anneal_condition',label,K.CONDITION)
        anneal_title,step_title=titles
        t=g.product(key+'_template','Same-tube template component after annealing; external primer tracked separately, not an isolated fraction',K.MOLECULAR,state=contact)
        retained=g.product(key+'_retained_primer','Same-tube co-retained external primer component, not a second stock addition or intramolecular geometry',K.OLIGO,state=scene(primer),chemical_state=chemistry(primer))
        g.react(key+'_anneal',anneal_title,S.THERMAL_TREATMENT,((x,R.TEMPLATE),(p,R.STRUCTURAL),(c,R.CONDITION)),(t,retained))
        e=g.input(key+'_enzyme',enzyme,K.CATALYST);y=g.product(key+'_product',product,K.MOLECULAR,state=state)
        prog=g.input(key+'_program',programme,K.CONDITION)
        g.react(key,step_title,S.REVERSE_TRANSCRIPTION if rt else S.EXTENSION,((t,R.TEMPLATE),(retained,R.STRUCTURAL),(e,R.CATALYST),(prog,R.CONDITION)),(y,));x=y

    op('edu','Label newly replicated DNA with EdU in the cells',S.MAGIC,'In-cell EdU incorporation during replication','EdU-labelled cells; label occupancy unassigned',cond='10 µM EdU for 15 min')
    clean('pulse_wash','Detach and wash the labelled cells','Trypsinization and PBS wash')
    op('fix','Fix the labelled cells',S.GENERIC,'Ice-cold ethanol fixation','Fixed EdU-labelled cells; longer storage-buffer branch separate',cond='75% ice-cold ethanol; stored at −20 °C up to 24 h')
    clean('block','Pellet and block the fixed cells','BSA-precoated Protein LoBind tubes; pellet at 600g for 3 min; 0.25% BSA in PBS at 4 °C for 30 min')
    azide=g.input('azide_biotin','Azide–PEG3–biotin in place of the kit azide-647',K.MOLECULAR)
    copper=g.input('click_catalyst','Copper catalyst from the Click-iT EdU imaging kit (CuSO4 with reaction buffer additive) and THPTA',K.CATALYST,source='Methods; Click-iT EdU Imaging Kits manual MP10338')
    click=g.product('click_product','Fixed cells with biotin linked to EdU in new DNA; conversion yield unassigned',K.MOLECULAR)
    click_cond=g.input('click_conditions','50 µl in-situ reaction; 2 mM azide–PEG3–biotin; 6 mM THPTA',K.CONDITION)
    g.react('click','Attach biotin to EdU by copper-catalysed click chemistry',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(azide,R.STRUCTURAL),(copper,R.CATALYST),(click_cond,R.CONDITION)),(click,));x=click
    clean('click_wash','Wash, stain and filter the clicked cells','PBS wash; 0.25% BSA in PBS with 10 µg/ml DAPI; 20 µm mesh')
    sorter=g.input('sort_stock','Source FACS gating and oil-covered wells',K.CONDITION)
    sorted_wells=g.product('sort_product','Source selected indexed well collection',K.MOLECULAR)
    outside=g.product('sort_outside','Cells and material outside the selected wells',K.MOLECULAR)
    g.react('sort','Index-sort selected cells into individual wells',S.PARTITION,
            ((x,R.TEMPLATE),(sorter,R.CONDITION)),(sorted_wells,outside),changes_molecule=False)
    g.mark_terminal(Terminal(outside.id,Disposition.UNRESOLVED,'Fate outside the selected wells is unassigned.'))
    x=sorted_wells
    split('chosen_cell','Follow one sorted single-cell well','Other sorted wells/uncollected cells remain outside selected route; not implicitly discarded')
    op('lysis','Lyse the cell and digest proteins',S.DEPROTEINIZATION,'Proteinase K in CutSmart buffer','Released cell DNA with proteolysis products',cond='100 nl lysis mix; 55 °C for 2 h, then 80 °C for 20 min')
    op('digest','Cut the genome at NlaIII sites',S.DIGESTION,'NlaIII in CutSmart buffer','NlaIII-cut DNA fragments with 3′ CATG overhangs',cond='100 nl NlaIII mix; 37 °C for 4 h, then 65 °C for 30 min')
    insert = Segment('Unassigned genomic duplex interval', 'XXXXXXXX', placeholder=True)
    blunt = Scene.duplex([insert], label='Selected blunt end-repaired fragment')
    op('endprep', 'INFERRED — make blunt ends by removing the NlaIII overhangs', S.END_REPAIR,
       'Klenow large fragment and T4 polynucleotide kinase end-repair mix',
       'Selected end-repaired fragments and other reaction material', state=blunt, inferred=True,
       cond='100 nl end-repair mix; 37 °C for 30 min, then 75 °C for 20 min')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphate=None,
                                             overhang_inferred=True),
                             label='Selected dA-tailed genomic fragment')
    op('atail', 'INFERRED — add a 3′ dA to each fragment end', S.TAILING,
       'AmpliTaq 360 with dATP',
       'Selected A-tailed fragments and other reaction material', state=tailed, inferred=True,
       cond='100 nl A-tailing mix with KCl, PEG8000 and BSA; 72 °C for 15 min')
    ligation_geometry, ligated = t7_local_join(x.state)
    op('ligate','Join the forked T7 adapter to the dA-tailed fragment',S.LIGATION,'T4 DNA ligase mix','Adapter-ligated fragments carrying the cell index and UMI; all ligation classes retained',('Source T7 promoter T-overhang adapter with cell barcode and UMI',),
       geometry=ligation_geometry,state=ligated,
       cond='50 nl of 5 mM adapter (as printed) and 150 nl ligation mix; 4 °C for 20 min, 16 °C for 16 h, 65 °C for 20 min')
    peers=g.input('other_ligated_wells','Other separately indexed and ligated wells',
                  K.MOLECULAR)
    reservoir=g.input('pool_reservoir','Mineral-oil-coated collection reservoir',
                      K.CONDITION)
    collected=g.product('pool_cells_product','Pooled aqueous reaction contents and residual mineral oil',
                        K.MOLECULAR,state=x.state)
    g.react('pool_cells','Collect the indexed wells into the oil-coated reservoir',S.POOL,
            ((x,R.TEMPLATE),(peers,R.TEMPLATE),(reservoir,R.CONDITION)),(collected,),
            changes_molecule=False)
    x=collected
    clean('oil_remove','Separate the pooled aqueous phase from the mineral oil','Centrifugation')
    c=g.input('streptavidin','MyOne Streptavidin C1 beads in high-salt binding and washing buffer',K.SELECTION,source='Methods; Dynabeads MyOne Streptavidin C1 MAN0008450 Rev. B.0')
    bound=g.product('edu_bound','Physical source bead-associated EdU-biotin DNA preparation; nonspecific carryover unassigned',K.MOLECULAR);unbound=g.product('edu_unbound','Source noncaptured DNA/reagents; exact fate unassigned in selected main',K.MOLECULAR)
    g.react('edu_capture','Capture EdU-biotin DNA on streptavidin beads',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(c,R.SELECTION)),(bound,unbound));g.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,'No ideal perfect biotin capture or unreported discard asserted.'))
    reconstitution = reconstitution_geometry()
    released_window = Scene()
    released_window.strand('released adapter window', reconstitution.template.segments,
                           label='Conditional released bottom-adapter interval')
    heat=g.input('release_heat','Heat denaturation at 95 °C',K.CONDITION);free=g.product('complement_strand','Source retrieved non-EdU complementary DNA strand preparation; not the biotinylated strand',K.MOLECULAR,state=released_window);beads=g.product('released_beads','Co-separated bead-associated EdU-biotin strands and residualDNA/reagents; exact laterfate unassigned',K.MOLECULAR)
    g.react('complement_release','Release the unlabelled partner strand from the beads',S.STRAND_SEPARATION,((bound,R.TEMPLATE),(heat,R.CONDITION)),(free,beads));g.mark_terminal(Terminal(beads.id,Disposition.UNRESOLVED,'Bound EdU strands are not silently sequenced.'));x=free
    external_anneal('reconstitute','Source Klenow reconstitution primer','INFERRED contact — anneal while cooling from 95 °C to 20 °C at 0.1 °C/s in 20 mM Tris pH 8, 1 mM MgCl₂ and 100 mM NaCl','Klenow large fragment, 0.5 U','1× NEBuffer 2 with 50 mM dNTPs (as printed); 25 °C for 45 min, then 75 °C for 20 min','Rebuilt adapter duplex; exact ends and annealing occupancy open',
                    contact=reconstitution.rows(), state=reconstituted_window(reconstitution),
                    titles=('INFERRED — anneal the reconstitution primer to the released strand','Extend the primer with Klenow to rebuild the T7 promoter duplex'))
    clean('dna_clean','Purify the rebuilt duplex','AMPure XP 1:1; elute in 7 µl water')
    id_window = cell_identifier_window()
    transcript_view = Scene()
    transcript_view.strand('Selected RNA copy', [
        *(Segment(part.name, part.top.replace('T', 'U'), placeholder=part.placeholder,
                  feature=part.feature, inferred=True) for part in id_window),
        role('Transcribed genomic interval'),
    ], label='INFERRED — RNA carrying the Table 2 cell-index and UMI intervals')
    ivt_source = 'Published scEdU-seq Methods, Library amplification by in-vitro transcription and PCR'
    ivt_stock = g.input('ivt_stock', 'MEGAscript T7 enzyme', K.CATALYST, source=ivt_source)
    amplified = g.product('ivt_product', 'New RNA copies of the adapter-bearing DNA',
                          K.MOLECULAR, state=transcript_view, inferred=True)
    parental = g.product('ivt_parental_dna', 'Parental adapter-bearing duplex after IVT',
                         K.MOLECULAR, state=x.state, inferred=True)
    g.react('ivt', 'Transcribe the adapter-bearing duplex with T7 RNA polymerase',
            S.TRANSCRIPTION, ((x, R.TEMPLATE), (ivt_stock, R.CATALYST)),
            (amplified, parental), source=ivt_source)
    dnase = g.input('dnase_stock', 'Source TURBO DNase', K.CATALYST, source=ivt_source)
    digested = g.product('dnase_product', 'Amplified RNA with DNA hydrolysis products',
                         K.MOLECULAR, state=amplified.state, inferred=True)
    g.react('dnase', 'Digest the parental DNA in the IVT mixture', S.DIGESTION,
            ((parental, R.TEMPLATE), (amplified, R.STRUCTURAL), (dnase, R.CATALYST)),
            (digested,), source=ivt_source)
    x = digested
    fragment_view = Scene()
    fragment_view.strand('Selected RNA fragment', transcript_view.strands['Selected RNA copy'].segs,
                         label='INFERRED — retained fragment class with the identifier-bearing end')
    fragment_view.note('Selected RNA fragment', 'The represented class retains the full adapter-derived interval. '
                       'Other fragment ends and their retention remain open.')
    op('rna_fragment','Fragment the amplified RNA',S.FRAGMENTATION,
       'Tris-acetate, KOAc and MgOAc fragmentation buffer','Fragmented RNA with DNA digestion remnants',
       cond='94 °C for 2 min, then on ice',
       state=fragment_view,inferred=True)
    op('fragment_stop','Stop fragmentation with EDTA',S.QUENCHING,'EDTA','Quenched RNA mixture',state=x.state,cond='50 mM EDTA')
    clean('rna_clean','Purify the RNA fragments','RNAClean XP 1:1; elute in 12 µl water')
    split('rt_aliquot','Take part of the RNA for reverse transcription','Untransferred RNA remainder; not implicitly discarded')
    external_anneal('rt','Source random-hexamer RT primer','5 µl of 12 µl RNA; 0.5 µl 10 mM dNTPs and 1 µl 20 µM primer; 65 °C for 5 min, then on ice','SuperScript II with first-strand buffer, DTT and RNaseOUT','25 °C for 10 min, 42 °C for 60 min, 70 °C for 20 min','cDNA/RNA hybrids with unextended RNA and primer',rt=True,
                    titles=('Anneal the random-hexamer RT primer to the RNA','Reverse transcribe the RNA into cDNA'))
    primer_segments = OLIGOS['Source random-hexamer RT primer']['segments']()
    conditional_cDNA = Construct([
        *primer_segments, Segment('Copied genomic RNA interval', 'X' * 24, placeholder=True),
        *complement_segments(id_window),
    ], name='Selected cDNA that retained the transcribed adapter region')
    cDNA_view = Scene()
    cDNA_view.strand('RNase-treated cDNA', conditional_cDNA.segments,
                     label='INFERRED — cDNA retaining the transcribed cell-index and UMI region')
    cDNA_view.note('RNase-treated cDNA', 'This selected class includes the complete upstream adapter-derived interval.')
    op('rnase','Digest the RNA with RNase A',S.DIGESTION,'RNase A',
       'Single-stranded cDNA with RNA digestion products',state=cDNA_view,
       inferred=True,cond='0.5 µl RNase A; 37 °C for 30 min')
    rp1 = Construct([Segment('RP1', RP1)], name='Published RP1')
    first = PrimerExtension(conditional_cDNA, rp1,
        len(TABLE2_RP1_FOOTPRINT), 'The RP1 terminal 16 bases pair if reverse transcription reaches '
        'the Table 2 adapter-derived sequence.')
    copied = first.product('Conditional RP1-extended DNA')
    rt_arm = primer_segments[0].top[1:]
    rpi = Construct(rpi_segments(RPI20, 'RPI20'), name='Published RPI20 matched-run primer')
    second = PrimerExtension(copied, rpi, len(rt_arm),
        'The shared RPIx arm pairs to the copied RT primer arm. Read-through in the matched run '
        'shows the RPI20 index.')
    g.annotate(DetailView(x.id, 'INFERRED — RP1 contact on an adapter-reaching cDNA',
                          first.statement, state=first.rows()))
    g.annotate(DetailView(x.id, 'INFERRED — RPI20 contact on the RP1 copy',
                          second.statement, state=second.rows()))
    pcr_source = ('Published Library amplification by in-vitro transcription and PCR; '
                  'NEBNext Ultra II Q5 Master Mix M0544 manufacturer product page')
    mix = g.input('pcr_stock', '25 µL NEBNext Ultra II Q5 Master Mix', K.MOLECULAR, source=pcr_source)
    enzyme = g.product('pcr_polymerase', 'Q5 polymerase in the same master mix', K.CATALYST)
    dntps = g.product('pcr_dntps', 'dNTPs in the same master mix', K.MOLECULAR)
    buffer = g.product('pcr_buffer', 'Magnesium and buffer in the same master mix', K.CONDITION)
    g.react('pcr_stock_components', 'Identify the co-present master mix components', S.GENERIC,
            ((mix, R.TEMPLATE),), (enzyme, dntps, buffer), changes_molecule=False, source=pcr_source)
    water = g.input('pcr_water', '11 µL study water addition', K.CONDITION, source=pcr_source)
    forward = g.input('pcr_oligo_0', 'Published RP1', K.OLIGO, state=rp1)
    index_primer = g.input('pcr_oligo_1', rpi.name, K.OLIGO, state=rpi,
                           source='Supplementary Table 3 RPI20; index assigned from SRR21016688 Read 1 read-through')
    daughter = second.product('Conditional RPIx daughter')
    library_view = Scene.duplex(list(daughter), label='INFERRED — indexed duplex retaining the captured identifier intervals')
    amplified = g.product('pcr_product', 'Source amplified Illumina library classes', K.MOLECULAR,
                          state=library_view, inferred=True)
    g.react('pcr', 'Amplify cDNA with RP1 and the RPI20 index primer', S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (index_primer, R.STRUCTURAL),
             (enzyme, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION), (water, R.CONDITION)),
            (amplified,), source=pcr_source, geometry=StrandPCRGeometry(
                x.state, (PCRStrandContact('RNase-treated cDNA', forward.id, rp1,
                                           len(TABLE2_RP1_FOOTPRINT)),),
                'INFERRED — the represented first strand retains the Table 2 RP1 contact. '
                'RPI20 then pairs to the copied RT-primer arm of the RP1 product.'))
    g.annotate(DetailView('pcr', 'INFERRED — separate RPI20 founding copy',
                          'A complete copy of the representative RP1 strand carries the RPI20 '
                          'index between the RPIx arm and P7.',
                          daughter))
    x = amplified
    clean('final_clean1','Purify the PCR product','AMPure XP, sample to beads 0.8:1')
    clean('final_clean2','Purify the PCR product a second time','AMPure XP, sample to beads 0.8:1; elute in 10 µl water')
    qc_source = 'Published scEdU-seq Methods, Library amplification by in-vitro transcription and PCR.'
    retained = g.product('final_qc_retained', 'Purified production library after analytical sampling',
                         K.MOLECULAR, state=x.state)
    qubit_sample = g.product('final_qubit_sample', 'Analytical aliquot for abundance measurement',
                             K.QC, state=x.state)
    bioanalyzer_sample = g.product('final_bioanalyzer_sample', 'Analytical aliquot for quality assessment',
                                   K.QC, state=x.state)
    g.react('final_qc', 'Withdraw samples for Qubit and Bioanalyzer', S.SPLIT,
            ((x, R.TEMPLATE),), (retained, qubit_sample, bioanalyzer_sample), source=qc_source)
    for key, aliquot, apparatus, description in (
        ('qubit', qubit_sample, 'Qubit', 'Assess final library abundance'),
        ('bioanalyzer', bioanalyzer_sample, 'Bioanalyzer', 'Assess final library quality'),
    ):
        instrument = g.input('final_' + key, apparatus, K.CONDITION, source=qc_source)
        assessed = g.product('final_' + key + '_assayed', 'Analytical aliquot after the assay',
                             K.QC, state=aliquot.state)
        report = g.product('final_' + key + '_report', description, K.QC)
        g.react('measure_final_' + key, description, S.GENERIC,
                ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (assessed, report),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(assessed.id, Disposition.QC, 'Separate analytical aliquot.'))
        g.mark_terminal(Terminal(report.id, Disposition.QC, 'Analytical result.'))
    g.declare_reviewed_scope(('final_qc', 'measure_final_qubit', 'measure_final_bioanalyzer'), qc_source)
    run_source = 'Published PMC11239516 Methods, Sequencing, line 188'
    run = g.input('nextseq_run', 'NextSeq 500 or NextSeq 2000, reported v2.5 chemistry',
                  K.CONDITION, source=run_source)
    library = g.product('library', 'Retained library at sequencing submission',
                        K.LIBRARY, state=retained.state)
    g.react('loading', 'Submit the retained library to the reported NextSeq run',
            S.GENERIC, ((retained, R.TEMPLATE), (run, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((run.id, 'loading', library.id), run_source)
    g.sequence(library, SequencingPlan(
        library=daughter, primers=sequencing_primers(),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 151, 'Read 2': 151},
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'include',
                   'Index 1 (i7)': 'demultiplex'},
        unassigned_roles=('Index 1 (i7)',),
        limitation=READOUT + ' The author workflow trims both mates with Cutadapt and '
                   'maps both with BWA.'))
    g.declare_reviewed_scope((
        'input', 'edu', 'edu_stock', 'pulse_wash', 'pulse_wash_condition', 'fix', 'fix_stock',
        'block', 'block_condition', 'azide_biotin', 'click_catalyst', 'click', 'click_wash',
        'click_wash_condition', 'sort_stock', 'sort', 'chosen_cell',
        'edu_conditions', 'fix_conditions', 'click_conditions',
    ), 'Published scEdU-seq Methods, selected RPE-1 single-pulse treatment through index sorting')
    g.declare_reviewed_scope((
        'lysis', 'lysis_stock', 'digest', 'digest_stock', 'endprep', 'endprep_stock',
        'atail', 'atail_stock', 'ligate', 'ligate_oligo_0', 'ligate_stock', 'pool_cells',
        'pool_reservoir', 'other_ligated_wells', 'oil_remove', 'oil_remove_condition',
        'dna_clean', 'dna_clean_condition', 'edu_capture', 'streptavidin',
        'reconstitute_primer', 'reconstitute_anneal', 'reconstitute_anneal_condition',
        'reconstitute', 'reconstitute_enzyme', 'release_heat', 'complement_release',
        'lysis_conditions', 'digest_conditions', 'endprep_conditions', 'atail_conditions',
        'ligate_conditions', 'reconstitute_program',
    ), 'Published scEdU-seq Methods, library preparation and enrichment, and Supplementary Table 2')
    g.declare_reviewed_scope((
        'ivt', 'ivt_stock', 'dnase', 'dnase_stock', 'rna_fragment', 'rna_fragment_stock',
        'fragment_stop', 'fragment_stop_stock', 'rna_clean', 'rna_clean_condition',
        'rt_aliquot', 'rt_primer', 'rt_anneal', 'rt_anneal_condition', 'rt', 'rt_enzyme',
        'rnase', 'rnase_stock', 'pcr', 'pcr_stock', 'pcr_stock_components', 'pcr_water',
        'pcr_oligo_0', 'pcr_oligo_1', 'final_clean1', 'final_clean1_condition', 'final_clean2',
        'final_clean2_condition', 'final_bioanalyzer', 'final_qubit',
        'rna_fragment_conditions', 'fragment_stop_conditions', 'rt_program', 'rnase_conditions',
    ), 'Published scEdU-seq Methods, Library amplification by in-vitro transcription and PCR, and Supplementary Table 3')
    for item, label, source, target in (
        ('adapter_assembly', 'Forked T7 adapter with UMI and cell index',
         'Supplementary Table 2 (384 top and bottom orders) and the cited sortChIC Supplementary '
         'Note, Adaptor design: fork, T7 promoter, RA5 site, three-base UMI, eight-base cell '
         'barcode and 3′ T overhang.', 'ligate_oligo_0'),
        ('index_assignment', 'Sample index of the matched single-pulse library',
         'Supplementary Table 3 RPI orders; SRR21016688 Read 1 read-through past the RT-primer '
         'arm reports the RPI20 index.', 'pcr_oligo_1'),
        ('click_kit', 'Copper-catalysed click formulation',
         'Methods: EdU-Click 647 imaging kit with azide–PEG3–biotin and THPTA. Click-iT EdU '
         'Imaging Kits manual MP10338 (revised 29 July 2011): CuSO4 component with the '
         'reaction buffer additive.', 'click'),
        ('streptavidin_workup', 'Streptavidin capture of EdU-biotin DNA',
         'Methods: MyOne Streptavidin C1 according to the manufacturer. MAN0008450 Rev. B.0, '
         'Immobilize nucleic acids: 1 M NaCl binding and 1X B&W washes.', 'edu_capture'),
        ('pcr_geometry', 'T7 adapter to RP1/RPIx library geometry',
         'Table 2 adapter, Methods reconstitution and RT primers, Table 3 RP1 and RPI20; '
         'sortChIC Methods steps 28–42 for the same IVT, RT and PCR route.', 'pcr'),
        ('end_repair', 'End-repair enzymes',
         'Methods line 176 lists Klenow and two PNK reaction-buffer entries; Results line 54 '
         'and GEO GSM6447783 name Klenow and polynucleotide kinase.', 'endprep'),
        ('sequencing_readout', 'Read layout of the matched run',
         'Methods Sequencing; SRR21016688 SRA statistics and a 10,000-pair ENA read sample; '
         'author trimming script a569f552.', 'library'),
    ):
        g.add_source_item(SourceItem(item, label, source))
        g.cover_source_item(SourceCoverage(item, 'modelled', target))
    g.annotate(SourceDiscrepancy('endprep', 'End-repair mix lists PNK buffer twice',
        (SourceClaim('Methods, End-repair and A-tailing (PMC11239516 text line 176)',
                     '1.6 nl of T4 polynucleotide kinase reaction buffer and 23.3 nl of 10× polynucleotide '
                     'kinase reaction buffer, then heat inactivation of “both enzymes”'),
         SourceClaim('Results, first section (text line 54); GEO GSM6447783 construction protocol',
                     'end repair with large Klenow fragment and polynucleotide kinase')),
        'Model Klenow and T4 polynucleotide kinase as the two enzymes. Klenow removes the '
        'NlaIII 3′ overhangs; the kinase can phosphorylate the fragment 5′ ends.',
        'Both printed statements were read in the published Methods and Results and the GEO record.',
        'Which buffer entry stands for the kinase is not stated. The drawn bottom-oligo ligation '
        'does not depend on the fragment 5′ phosphate.'))
    g.annotate(SourceDiscrepancy('ligate', 'Adapter concentration differs from the cited original',
        (SourceClaim('scEdU-seq Methods, End-repair and A-tailing (text line 176)',
                     '50 nl of 5 mM T7 promoter containing adapters'),
         SourceClaim('Zeller et al. 2023 sortChIC Methods, step 17 (PMC9925381)',
                     '50 nl of 5 μM adapter in 50 mM Tris pH 7')),
        'Keep the scEdU-seq value as printed in the reaction conditions; the drawn molecules do not '
        'depend on it.',
        'Both Methods sections were read; scEdU-seq cites the sortChIC adapters (ref. 15).',
        'The thousandfold difference may be a unit error, but scEdU-seq does not say so.'))
    g.annotate(SourceDiscrepancy('loading', 'Reported read layout differs from the matched run',
        (SourceClaim('scEdU-seq Methods, Sequencing (text line 188)',
                     '100 cycles for read 1 (cell index and UMI) and 100 cycles for read 2 (sample index)'),
         SourceClaim('SRR21016688 SRA statistics and a 10,000-pair ENA sample',
                     'two mates averaging 150.58 bases (mostly 151); Read 1 starts with UMI and cell index, '
                     'Read 2 starts in the random-primed end and the RPI20 index appears only in read-through')),
        'Draw the matched run: 151-base mates, identifiers at the start of Read 1 and the sample '
        'index between the RPIx arm and P7, read by a separate index read.',
        'The SRA record and the sampled reads were inspected directly against Supplementary Tables 2 and 3.',
        'Other runs may have used 100 cycles. The index read and the sequencing primers are not reported.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Click precedes single-cell sorting',g.steps['click_wash'].inputs[0].material,'click_product')
    c('Click reagent structurally incorporated',[(p.material,p.role)for p in g.steps['click'].inputs if p.material=='azide_biotin'],[('azide_biotin',R.STRUCTURAL)])
    c('Complement released from captured material',g.steps['complement_release'].inputs[0].material,'edu_bound')
    c('Bead-bound EdU strand not silently sequenced',g.terminals['released_beads'].disposition,Disposition.UNRESOLVED)
    c('Reconstituted DNA precedes T7 IVT',g.steps['ivt'].inputs[0].material,'dna_clean_kept')
    c('DNase precedes RNA fragmentation',g.steps['rna_fragment'].inputs[0].material,'dnase_product')
    c('Only allocated RNA enters RT',g.steps['rt_anneal'].inputs[0].material,'rt_aliquot_used')
    c('RNA remainder explicit',g.terminals['rt_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    for key in ['reconstitute','rt']:
        c(key+' uses produced external primer as STRUCTURAL',[(p.material,p.role)for p in g.steps[key].inputs if p.role in {R.STRUCTURAL,R.SELF_PRIMER}],[(key+'_retained_primer',R.STRUCTURAL)])
        c(key+' stock added once',sum(p.material==key+'_primer'for st in g.steps.values()for p in st.inputs),1)
    c('Reconstitution source primer transcription',''.join(s.top for s in scene('Source Klenow reconstitution primer').strands['oligo'].segs),'ATGCCGGTAATACGACTCAC')
    contact = reconstitution_geometry()
    c('Exact Table 2 primer match leaves two 5′ bases unpaired',
      (contact.anneal_nt, contact.primer.top()[:-contact.anneal_nt]), (18, 'AT'))
    table2 = Source(sources_root() / 'scedu-seq__10.1038+s41592-024-02308-4'
                    / 's41592-024-02308-4_supp_41592_2024_2308_MOESM4_ESM.xlsx.txt',
                    'Published Supplementary Table 2, Bottom primer sheet')
    if have(c, table2):
        source_text = table2.path.read_text()
        ordering = next(line.rsplit('	', 1)[-1] for line in source_text.splitlines()
                        if line.startswith('A1	A/T_IVT_forked_bottom_1	'))
        source_bases = ''.join(ordering.removeprefix('/5Phos/').split())
        c('Representative reconstitution window is the printed bottom order suffix',
          source_bases.endswith(TABLE2_BOTTOM_WINDOW), True)
        top_orders = [''.join(line.rsplit('\t', 1)[-1].split())
                      for line in source_text.splitlines() if '\tA/T_IVT_forked_top_' in line]
        c('The complete Table 2 top family shares the RP1 linker before the three-base UMI and nine-base index',
          (len(top_orders), {order[-33:-9] for order in top_orders}),
          (384, {TABLE2_RP1_FOOTPRINT + 'CGATCNNN'}))
    table3 = Source(table2.path.with_name('s41592-024-02308-4_supp_41592_2024_2308_MOESM5_ESM.xlsx.txt'),
                    'Published Supplementary Table 3, 48 RPI orders')
    if have(c, table3):
        source_orders = [''.join(line.rsplit('\t', 1)[-1].removeprefix('5’').split())
                         for line in table3.path.read_text().splitlines() if line.startswith('RNA PCR Primer, Index')]
        primer = g.materials['pcr_oligo_1'].state
        prefix, barcode, terminal = primer.segments
        c('The 48 printed RPI orders share the modelled prefix and terminal sequence',
          (len(source_orders), {order[:len(prefix.top)] + order[len(prefix.top) + len(barcode.top):]
                                 for order in source_orders}), (48, {prefix.top + terminal.top}))
    c('The selected library retains all three distinct identifier roles',
      {segment.feature.id for segment in g.materials['library'].state.strands['top'].segs if segment.feature},
      {'scedu.cell', 'scedu.umi', 'scedu.sample'})
    c('Recovered reconstituted window feeds IVT',
      g.materials['dna_clean_kept'].state is g.materials['reconstitute_product'].state, True)
    c('Indexed library state survives both final cleanups and QC allocation',
      g.materials['library'].state is g.materials['pcr_product'].state, True)
    c('RT full primer pattern transcription',''.join(s.top for s in scene('Source random-hexamer RT primer').strands['oligo'].segs),'GCCTTGGCACCCGAGAATTCCANNNNNN')
    c('Reviewed source items account for the graph',g.publication_problems(),[])
    if have(c, table2):
        rows = table2.path.read_text().splitlines()
        tops = [''.join(r.rsplit('\t', 1)[-1].split()) for r in rows if '\tA/T_IVT_forked_top_' in r]
        bottoms = [''.join(r.rsplit('\t', 1)[-1].removeprefix('/5Phos/').split())
                   for r in rows if '\tA/T_IVT_forked_bottom_' in r]
        c('Every Table 2 top oligo ends in T after an eight-base cell index paired by its bottom oligo',
          (all(t[-1] == 'T' and revcomp(t[-9:-1]) == b[:8] for t, b in zip(tops, bottoms)),
           len({t[-9:-1] for t in tops})), (True, 384))
        c('Table 2 well A1 orders', (tops[0], bottoms[0]), (TABLE2_TOP_A1, TABLE2_BOTTOM_A1))
    if have(c, table3):
        c('Printed RPI20 order', any(''.join(r.rsplit('\t', 1)[-1].removeprefix('5’').split()) == RPI20
                                     for r in table3.path.read_text().splitlines() if '(RPI20)' in r), True)
    methods = Source(table2.path.with_name('s41592-024-02308-4_PMC11239516.xml.txt'), 'Published Methods')
    if have(c, methods):
        text = ''.join(methods.path.read_text().split())
        c('Methods print PNK buffer twice and the 5 mM adapter value',
          ('1.6nlofT4polynucleotidekinasereactionbuffer' in text,
           '23.3nlof10×polynucleotidekinasereactionbuffer' in text,
           '50nlof5mMT7promotercontainingadapters' in text), (True, True, True))
    sortchic = Source(sources_root() / 'doi_10.1038+s41588-022-01260-3' / 's41588-022-01260-3_PMC9925381.xml.txt',
                      'Cited sortChIC Methods (Zeller et al. 2023)')
    if have(c, sortchic):
        c('Cited original prints a 5 μM adapter', '50nlof5μMadapter' in ''.join(sortchic.path.read_text().split()), True)
    note = Source(sortchic.path.with_name('s41588-022-01260-3_supp_41588_2022_1260_MOESM1_ESM.pdf.txt'),
                  'sortChIC Supplementary Note, Adaptor design')
    if have(c, note):
        c('Cited adapter design gives an eight-base cell barcode after the three-base UMI',
          'the 8 bases afterwards in italics represent the cell barcode' in ' '.join(note.path.read_text().split()), True)
    vendor = Source(sources_root() / 'sureplex' / 'illumina_1000000002694_22_ilmn-adapter-sequences.pdf.txt',
                    VENDOR_ADAPTERS)
    if have(c, vendor):
        c('Vendor Small RNA Sequencing Primer', '5\' ' + SMALL_RNA_READ1 in vendor.path.read_text(), True)
    click = Source(table2.path.with_name('mp10338.pdf.txt'), 'Click-iT EdU Imaging Kits manual MP10338')
    if have(c, click):
        c('Click kit supplies CuSO4', 'CuSO4 (Component E)' in click.path.read_text(), True)
    c('DNase consumes the parental DNA left after IVT',
      g.steps['dnase'].inputs[0].material, 'ivt_parental_dna')
    c.report()
if __name__=='__main__':selftest()
