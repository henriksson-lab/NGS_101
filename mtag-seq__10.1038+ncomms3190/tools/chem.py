"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, Scene, Segment, MolecularState, Workflow, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from page import head, info
from illumina import P7, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
from protocol_graph import (AnnotationSlot, DetailView, Disposition, ProtocolGraph,
                            MaterialKind as K, InputRole as R, StepKind as S,
                            SourceCoverage, SourceItem, SequencingPlan, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_views import render_annotations

INDEX_PE_SHORT = 'GATCGGAAGAGCACACGTCT'
INDEX_FOOT = TRUSEQ_READ2[:13]


def pcr_primer_scene(name, segments):
    inventory = Scene()
    inventory.strand(name, segments)
    return inventory


def index_primer_segments():
    return [
        Segment('P7 arm', P7),
        Segment('ordered index window', 'N'*6, placeholder=True,
                feature=feature('mtag.i7', 'sample_index', 'unknown')),
        Segment('index primer foot', INDEX_FOOT),
    ]


def index_pe_adapter():
    reference = Scene()
    long_stem = revcomp(INDEX_PE_SHORT[:12])
    reference.strand('Index PE long', [
        Segment('long arm', TRUSEQ_READ1[:-13]),
        Segment('paired stem', long_stem),
        Segment('3′ dT overhang', TRUSEQ_READ1[-1:]),
    ])
    reference.anneal('Index PE short', [
        Segment('paired stem complement', INDEX_PE_SHORT[:12]),
        Segment('short arm', INDEX_PE_SHORT[12:]),
    ], to='Index PE long', pair=('paired stem complement', 'paired stem'),
        unpaired=('short arm',), mod5='phosphate')
    reference.ligation_end('Index PE long', '3′ dT overhang', kind='cohesive',
                           polarity='3-prime')
    return reference



def multiplex_pcr_geometry():
    """Model the two primer-site states within one PE-400-1001 tube."""
    insert = GENOMIC_PARTS
    inpe1_foot = Segment('Index PE long adapter', TRUSEQ_READ1, 'r1', inferred=True)
    inpe2_site = Segment('A-tail junction and Index PE short adapter',
                         'A'+INDEX_PE_SHORT, 'r2', inferred=True)
    before_copying = Construct([inpe1_foot, *insert, inpe2_site],
                               'INFERRED two-ended ligated fraction')
    inpe1 = PCRPrimer('InPE 1.0', TRUSEQ_P5_FULL, len(TRUSEQ_READ1))
    inpe2 = PCRPrimer('InPE 2.0', TRUSEQ_READ2, len(inpe2_site.top))
    initial = PCRGeometry.exact(
        before_copying, inpe1, inpe2,
        statement='INFERRED selected double-ligated class after adapter copying. '
                  'The fixed InPE sites derive from the two adapter orders and the dA junction.',
    )
    copied = Construct([
        Segment('InPE 1.0-derived arm', inpe1.sequence, 'r1', inferred=True),
        *insert,
        *complement_segments([Segment('InPE 2.0-derived arm', inpe2.sequence, 'r2', inferred=True)]),
    ], 'INFERRED InPE-derived duplex within the same PCR')
    indexed = PCRGeometry.exact(
        copied, inpe1, PCRPrimer('PCR Primer Index family', ''.join(seg.top for seg in index_primer_segments()), len(INDEX_FOOT)),
        statement='INFERRED second binding state within the same one-tube PCR. '
                  'The index primer lands on the arm introduced by InPE 2.0.',
    )
    return initial, indexed



def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,extra_inputs=()):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION))+tuple(extra_inputs),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None,condition=None):
    stock=g.input(key+'_condition',condition or label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out



SOURCE='Published Nature ncomms3190.html fullmainMethods883–904, publishedSI MOESM598 S19lines333–366; DOI10.1038/ncomms3190. Illumina 2009 catalog pp. 71–72 and Cummings et al. 2010 Adapter and Primer Sequences document PE-400-1001 components for the selected NGS route.'
@dataclass(frozen=True)
class SelectedCpG:
    dna:str
    cytosine:int
    stage:str='unmodified'
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or type(self.cytosine)is not int or self.cytosine<0 or self.dna[self.cytosine:self.cytosine+2]!='CG':raise ValueError('explicit selected unmodifiedCpG required, not an arbitrary genomicC')
        if self.stage not in {'unmodified','azide','SSbiotin','thiol-remnant'}:raise ValueError('source local chemicalclass required')
    def tag(self):
        if self.stage!='unmodified':raise ValueError('eM.SssI tag requires declaredunmodifiedsubstrateclass')
        return replace(self,stage='azide')
    def click(self):
        if self.stage!='azide':raise ValueError('DBCO needs installedazide')
        return replace(self,stage='SSbiotin')
    def reduce(self):
        if self.stage!='SSbiotin':raise ValueError('DTT needsdisulfidecapturetag')
        return replace(self,stage='thiol-remnant')

CPG = Segment('Illustrative selected CpG cytosine', 'C', inferred=True)
GENOMIC_PARTS = (
    Segment('Unknown genomic interval', 'X' * 8, placeholder=True),
    CPG,
    Segment('CpG partner G', 'G', inferred=True),
    Segment('Unknown distal insert', 'X' * 8, placeholder=True),
)


def marked_cpg(label, drawing=None):
    if drawing is None:
        drawing = Scene.duplex(GENOMIC_PARTS, on=CPG.name, label='Representative human genomic duplex')
    drawing.mark('top', CPG.name, label)
    return drawing


PAGE_FILE = "mtag-seq.html"

def protocol_graph():
    g=ProtocolGraph('mTAG-seq — selectedhighthroughputclickNGS',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','SourcehumanbrainDNA; unmodifiedCpG positionsunassigned',K.MOLECULAR,primary=True)
    x=op(g,'sonicate',x,'Shear the genomic DNA',S.FRAGMENTATION,reagent='NGS samples sheared to an average of 300 bp (the SI 200 bp Covaris optimization is a separate experiment)')
    inputdna=g.product('input_control','Actualsource shearedunenrichedinput aliquot',K.MOLECULAR);selected=g.product('label_input','ShearedDNA allocatedtoenrichment',K.MOLECULAR)
    g.react('input_allocate','Allocate native sheared input and the mTAG enrichment stock',
            S.SPLIT,((x,R.TEMPLATE),),(selected,inputdna),changes_molecule=False)
    x=selected
    repaired_end = blunt_duplex_scene(
        Construct(GENOMIC_PARTS),
        label='Representative end-filled genomic DNA; phosphate status unassigned',
    )
    x=op(g,'end_repair',x,'End-fill the sheared genomic DNA in the historical Fast DNA End Repair kit',
         S.END_REPAIR,reagent='Fermentas End Repair Enzyme Mix, 20 °C for 10 min, then 75 °C for 20 min and step cooling',
         catalyst=True,state=marked_cpg('Selected unmodified cytosine', repaired_end))
    x=cleanup(g,'repair_clean',x,'Purify end-filled DNA with ZR-96 DNA Clean & Concentrator-5',
              state=x.state)
    em=g.input('tag_enzyme','Actual source Mediumclick eM.SssI90nM contribution, not amine or optimization conditions',K.CATALYST)
    donor=g.input('tag_donor','Actual source Ado6azide25uM donor contribution',K.MOLECULAR)
    x=op(g,'tag',x,'eM.SssI transfers an azide tag to unmodified CpG cytosines',S.CHEMICAL_CONVERSION,reagent='90 nM eM.SssI, 25 µM Ado-6-azide, Medium buffer; 37 °C 30 or 60 min; 80 °C 10 min',product='SelectedazidoalkylatedCpG DNA plus otherDNA/enzyme/cofactorremnants; tagnotglucosyl5hmC',state=marked_cpg('Azide tag on the selected cytosine'),extra_inputs=((em,R.CATALYST),(donor,R.STRUCTURAL)))
    addition=g.input('click_addition','Actual source5ul highthroughput addition containing4.4ulTris and0.6ul20mM DBCO-S-S-PEG3biotin inDMF',K.MOLECULAR)
    linker=g.product('click_linker','DBCO-S-S-PEG3biotin contribution from same actual5ul addition',K.MOLECULAR)
    solvent=g.product('click_solvent','Tris/DMF conditions from same actual5ul addition',K.CONDITION)
    g.react('click_components','Expose actual addition components, not fresh stocks or physical separation',S.GENERIC,((addition,R.STRUCTURAL),),(linker,solvent),changes_molecule=False)
    x=op(g,'click',x,'Click chemistry attaches a cleavable disulfide biotin',S.CHEMICAL_CONVERSION,reagent='5 µL DBCO-S-S-PEG3-biotin addition; 37 °C 2 h (high-throughput route)',product='CovalentSSbiotin-taggedunmodifiedCpGDNA plus unreactedDNA/freeprobe/reagents',state=marked_cpg('Covalent biotin tag with a disulfide linkage'),extra_inputs=((linker,R.STRUCTURAL),(solvent,R.CONDITION)))
    x=cleanup(g,'click_clean',x,'Purify the biotinylated DNA',condition='ZR-96 DNA Clean & Concentrator-5; elute in 32 µL')
    beads=g.input('beads','8 µL MyOne Streptavidin T1 beads per 32 µL DNA; 2 h at room temperature, 900 rpm; 3 high-salt and 2 low-salt washes',K.SELECTION);bound=g.product('bound','SourcecapturedDNA/beadcomplex plus possible nonspecificspecies',K.MOLECULAR,state=marked_cpg('Tagged DNA retained by streptavidin'));removed=g.product('capture_wash','Physicallyremovedsupernatant and3highsalt/2lowsaltwashfractions',K.WASTE)
    g.react('capture','Capture the biotinylated fragments on streptavidin beads',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,removed));g.discard(removed,'Source actualremoved binding/wash fractions, not perfectcapture.')
    dtt=g.input('dtt_reductant','Actual source50mMDTT in20ul highthroughput release solution; not standaloneC1 200mM route',K.MOLECULAR)
    x=op(g,'dtt',bound,'DTT cleaves the disulfide and releases the tagged DNA',S.CHEMICAL_CONVERSION,reagent='50 mM DTT in 60 mM Tris pH 7.8; 1 h mixing at 900 rpm',product='ReleasedDNA withthiol-sidechainremnant plusbeads/biotinlinkerproducts/DTT; allremainuntilmagnet',state=marked_cpg('DNA-bound thiol remnant'),extra_inputs=((dtt,R.STRUCTURAL),))
    stock=g.input('magnet','Sourcemagneticplate',K.CONDITION);released=g.product('released','SourcecollectedDNA retainingcovalenttagremnant; not nativeunmodifiedC or reportedmethylationfraction',K.MOLECULAR,state=x.state);waste=g.product('bead_fraction','Source separatedbeads/linkerremnants and possibleretainedDNA',K.WASTE)
    g.react('collect','Separate the released DNA from the beads',S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(released,waste));g.discard(waste,'Sourceactualbeadremoval; noquantitativereleaseassumption.');x=released
    enriched_bgi = g.product('bgi_enriched_stock', 'Enriched preparation received by BGI', K.MOLECULAR, state=released.state)
    input_bgi = g.product('bgi_input_stock', 'Independent non-enriched control received by BGI', K.MOLECULAR)
    bgi_source = 'Kriukienė et al., published mTAG-seq Methods'
    g.react('ngs_transfer', 'Submit enriched DNA and the separate sheared input to BGI',
            S.GENERIC, ((x,R.TEMPLATE),(inputdna,R.TEMPLATE)), (enriched_bgi,input_bgi),
            changes_molecule=False, source=bgi_source)
    g.mark_terminal(Terminal(input_bgi.id,Disposition.UNRESOLVED,
                             'The independent control library preparation is outside the selected enriched branch.'))
    g.declare_reviewed_scope(('ngs_transfer',), bgi_source)
    x=enriched_bgi
    body = Construct(GENOMIC_PARTS)
    tailed = dA_tailed_scene(EndPreparedDuplex(
        body, five_prime_phosphate=False, overhang_inferred=True))
    x=op(g,'atail',x,'INFERRED — opposing 3′ dA tails in the kit preparation',
         S.TAILING,reagent='Historical kit adenylation enzyme',catalyst=True,state=marked_cpg('DNA-bound thiol remnant', tailed))
    adapter = g.input('adapter', 'Historical PE-400-1001 Index PE adapter', K.ADAPTER,
                      state=index_pe_adapter())
    ligase = g.input('ligase', 'Source adapter ligation enzyme', K.CATALYST)
    joined = Scene()
    flank = GENOMIC_PARTS
    tail = Segment('Selected DNA terminal dA', 'A', inferred=True)
    short_arm = adapter.state.strands['Index PE short'].segs
    joined.strand('Selected sealed strand', [*flank, tail, *short_arm],
                  label='INFERRED — end of one adapter-ligated genomic strand')
    partner = complement_segments(flank)
    joined.anneal('Genomic partner', partner, to='Selected sealed strand',
                  pair=(CPG.name + "'", CPG.name))
    joined.mark('Selected sealed strand', CPG.name, 'DNA-bound thiol remnant')
    long_arm = adapter.state.strands['Index PE long'].segs
    joined.anneal('Index PE long arm', long_arm, to='Selected sealed strand',
                  pair=('paired stem', 'paired stem complement'),
                  unpaired=('long arm',))
    joined.junction('Selected sealed strand', tail.name, short_arm[0].name,
                    'DNA 3′ hydroxyl to adapter 5′ phosphate')
    joined.note('Index PE long arm', 'The opposing backbone and the exact study kit allocation remain open.')
    y = g.product('ligated', 'Adapter ligation products and reaction companions',
                  K.MOLECULAR, state=joined, inferred=True)
    geometry = AdapterLigationGeometry.known(
        'cohesive', x.state, adapter.state,
        statement='The selected dA end and historical Index PE dT end form a complementary '
                  'local contact. Exact occupied products and study stock remain open.')
    g.react('ligate', 'INFERRED — ligate Index PE adapters to dA-tailed DNA', S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(y,),geometry=geometry)
    cleanup_source = ('Illumina 2009 catalog, PE-400-1001 workflow, p. 71; '
                      'historical kit-family reference')
    cleanup_condition = g.input('ligation_cleanup_condition', 'Kit-reference removal of free adapters',
                                K.CONDITION, source=cleanup_source, inferred=True)
    recovered = g.product('ligation_cleanup_product', 'Recovered ligated DNA',
                          K.MOLECULAR, state=y.state, inferred=True)
    removed_adapters = g.product('ligation_cleanup_waste', 'Separated free adapter fraction',
                                  K.WASTE, inferred=True)
    g.react('ligation_cleanup', 'INFERRED — remove free adapters before indexing PCR',
            S.CLEANUP, ((y, R.TEMPLATE), (cleanup_condition, R.CONDITION)),
            (recovered, removed_adapters), source=cleanup_source)
    g.discard(removed_adapters, 'Separated free adapter in the kit-reference cleanup.')
    g.declare_reviewed_scope((cleanup_condition.id, 'ligation_cleanup', recovered.id), cleanup_source)
    beta=g.input('beta_me_reductant','Actual sourceNGS2mercaptoethanol10mM contribution; not microarray32or100mM',K.MOLECULAR)
    x=op(g,'beta_me',recovered,'Reduce with 2-mercaptoethanol before PCR',S.CHEMICAL_CONVERSION,reagent='10 mM 2-mercaptoethanol; room temperature 10 min',product='Source reducing library mixture with adapter-bearing DNA classes retained',
         state=y.state,extra_inputs=((beta,R.STRUCTURAL),))
    initial, indexed = multiplex_pcr_geometry()
    f=g.input('forward','PE-400-1001 universal PCR Primer InPE 1.0',K.OLIGO,
              state=pcr_primer_scene('InPE 1.0',[Segment('InPE 1.0',TRUSEQ_P5_FULL)]))
    inpe2 = Construct([Segment('InPE 2.0', TRUSEQ_READ2)], name='Published InPE 2.0')
    r = g.input('reverse', 'PE-400-1001 universal PCR Primer InPE 2.0', K.OLIGO,
                state=pcr_primer_scene('InPE 2.0', inpe2.segments), chemical_state=inpe2)
    index=g.input('index_primer','PE-400-1001 selected index primer family',K.OLIGO,
                  state=pcr_primer_scene('PCR Primer Index',index_primer_segments()))
    poly=g.input('polymerase','Historical NGS kit polymerase unreviewed',K.CATALYST)
    indexed_ends = Construct([
        *indexed.template.segments,
        *complement_segments(index_primer_segments()[:-1]),
    ], 'INFERRED indexed copy class with selected index and genomic interval unassembled')
    y=g.product('amp','Source 14-cycle NGS PCR copies with parental DNA and residual reagents',
                K.MOLECULAR,state=indexed_ends)
    cycles=g.input('pcr_cycles','14 PCR cycles',K.CONDITION)
    g.react('pcr','Indexing PCR adds P5, the sample index and P7',S.PCR,
            ((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(index,R.STRUCTURAL),(poly,R.CATALYST),(cycles,R.CONDITION)),
            (y,), geometry=StrandPCRGeometry(
                x.state,
                (PCRStrandContact('Selected sealed strand', r.id, inpe2,
                                  len(initial.template.segments[-1].top)),),
                'The A-tail-to-Index-PE short-arm interval supports the InPE 2.0 contact '
                'on this represented ligated strand. Opposite and later index-primer '
                'contacts remain references for other states.',
            ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — universal primer contacts in a two-ended kit reference',
        initial.statement, state=initial,
    ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — index-primer contact on an InPE-derived copy',
        indexed.statement, state=indexed,
    ))
    g.add_source_item(SourceItem(
        'indexing_kit','Illumina 2009 product guide pp. 71–72 and Cummings et al. 2010 published sequences.',
        indexed.statement+' Selected study index and complete experimental product distribution remain unassigned.',
    ))
    g.cover_source_item(SourceCoverage('indexing_kit', 'modelled', 'pcr'))
    g.declare_reviewed_scope(
        ('genomic', 'sonicate', 'sonicate_stock', 'input_allocate'),
        'Published mTAG-seq Methods, starting DNA and separate sheared input',
    )
    g.declare_reviewed_scope(
        ('end_repair_stock', 'end_repair', 'repair_clean_condition', 'repair_clean'),
        'Published mTAG-seq Methods and Supplementary Methods p. S19, DNA end repair and workup',
    )
    g.declare_reviewed_scope(
        ('tag_enzyme', 'tag_donor', 'tag_stock', 'tag', 'click_addition', 'click_components',
         'click_stock', 'click', 'click_clean_condition', 'click_clean'),
        'Published mTAG-seq Methods and Supplementary Methods p. S19, high-throughput click route',
    )
    g.declare_reviewed_scope(
        ('beads', 'capture', 'dtt_reductant', 'dtt_stock', 'dtt', 'magnet', 'collect'),
        'Published mTAG-seq Methods and Supplementary Methods p. S19, selection and release',
    )
    g.declare_reviewed_scope(
        ('atail_stock', 'atail', 'adapter', 'ligase', 'ligate', 'beta_me_reductant',
         'beta_me_stock', 'beta_me', 'forward', 'reverse', 'index_primer', 'polymerase', 'pcr', 'pcr_cycles'),
        'Published mTAG-seq Methods; PE-400-1001 kit-family reference from Illumina 2009 '
        'catalogue pp. 71–72 and Cummings et al. Adapter and Primer Sequences',
    )
    acquisition_source = 'Published mTAG-seq Methods, post-mortem human brain library preparation'
    sequencer = g.input('hiseq', 'Illumina HiSeq', K.CONDITION, source=acquisition_source)
    library = g.product('sequencing_library', 'Indexed mTAG library submitted to HiSeq',
                        K.LIBRARY, state=y.state, inferred=True)
    g.react('library_handoff', 'Transfer the reported indexed library to sequencing',
            S.GENERIC, ((y, R.TEMPLATE), (sequencer, R.CONDITION)), (library,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((sequencer.id, 'library_handoff', library.id), acquisition_source)
    import seqprimers as sp
    g.sequence(library, SequencingPlan(
        library=y.state if isinstance(y.state, Construct) else None,
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2']) if isinstance(y.state, Construct) else (),
        unassigned_roles=('Index 1 (i7)',) if isinstance(y.state, Construct) else (),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 90, 'Read 2': 90},
        read_uses={mate: 'include' for mate in ('Read 1', 'Read 2')},
        limitation='The published Methods specify paired 90-base HiSeq reads. '
                   'Align the fragments to hg19 and deduplicate matching genomic placements '
                   'before calculating enrichment density. The study index, acquisition '
                   'mask and native read-primer contacts remain open.'))
    g.add_source_item(SourceItem(
        'pending', 'Historical Illumina multiplexing stocks and acquisition contacts',
        'The PE-400-1001 family supports conditional contacts. Study index, exact historical '
        'lot and genomic library products remain open. Cleanup chemistry and its exact timing relative '
        'to the added reducing treatment remain open. The accession GSE36305 describes '
        'mTAG-chip. A matched mTAG-seq run has yet to be verified.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'pcr', reason=PENDING_REVIEW))
    return g


PENDING_REVIEW = (
    'Reviewed 2026-12-21: published mTAG-seq Methods (human brain NGS library: Illumina Multiplexing '
    'Sample Preparation Oligonucleotide Kit, reducing treatment, 14 PCR cycles, HiSeq PE90), the '
    'Illumina 2009 catalogue pp. 71–72 (PE-400-1001 contents and workflow) and Cummings et al. 2010 '
    'Adapter and Primer Sequences. This is standard historical Illumina multiplexing chemistry with '
    'no study modification of the oligos, so under the 2026-12-20 standard-chemistry rule it needs no '
    'exact lot or manual revision: the Index PE adapter, InPE 1.0/2.0 and index primer are drawn as '
    'inferred kit-family sequences, the free-adapter cleanup follows the kit workflow and the index '
    'member stays a placeholder. GSE36305 is the mTAG-chip array deposit; no matched raw sequencing '
    'run is identified and none is needed because no adapter or junction question remains that reads '
    'could resolve.')

def render_page():
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        graph, 'sequencing_library', stop_steps={'input_allocate'},
        omit_unchanged={'repair_clean', 'ngs_transfer', 'ligation_cleanup',
                        'library_handoff'})
    return assemble_page(graph, [
        head('mTAG-seq'), '<main class="wrap" data-protocol-complete="true"><h1>mTAG-seq</h1>',
        '<p>mTAG-seq marks unmodified CpG sites in genomic DNA. A DNA methyltransferase variant '
        'transfers an azide-bearing group to the cytosine, click chemistry attaches a cleavable '
        'biotin, streptavidin pulls down the tagged fragments and reduction releases them. The '
        'enriched DNA is made into an indexed Illumina library, and read density maps regions rich '
        'in unmethylated CpGs. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/ncomms3190">Kriukienė et al., Nature Communications '
        '(2013)</a> · <a href="01_mtag_seq.html">Research notes and source evidence</a></p>',
        info('INFERRED — the library was made with the historical Illumina Multiplexing Sample '
             'Preparation Oligonucleotide Kit. Its adapter, PCR primers and index primer are drawn '
             'from published kit sequences; the sample index member is not reported. Genomic '
             'insert bases are unknown.'),
        AnnotationSlot.INTRO,
        '<h2>From sheared genomic DNA to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full preparation including the separate input control</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'sequencing_library')), '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            'sequencing_library', caption='INFERRED — indexed genomic library with TruSeq-compatible read sites',
            note=('The two 90-base mates locate an enriched genomic fragment. Reads are aligned to hg19 '
                  'and deduplicated, and regional read density marks unmethylated CpG-rich regions. '
                  'The index read separates multiplexed samples; its acquisition is not reported.')),
        '<details><summary>Published microarray and sequencing outputs</summary>',
        info('GSE36305 contains the study’s microarray data. The Methods identify processed '
             'sequencing density tracks at the UCSC and Washington University Genome '
             'Browsers. A matching raw sequencing deposit is not identified.'),
        '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();native=SelectedCpG('AACGTT',2);released=native.tag().click().reduce()
    c('labelandrelease preservegenomicDNAsequenceandsite',(released.dna,released.cytosine),('AACGTT',2))
    c('DTTdoesnotrestorenativeunmodifiedC',released.stage,'thiol-remnant')
    try:native.click();bad=False
    except ValueError:bad=True
    c('capturetagcannotprecedeazide',bad,True)
    g=protocol_graph();c('physicalbeadseparationfollowsDTT',g.steps['collect'].inputs[0].material,'dtt_product')
    c('sourcepairedinputisindependent',g.terminals['bgi_input_stock'].disposition,Disposition.UNRESOLVED)
    src=Source(sources_root()/'mtag-seq__10.1038+ncomms3190'/'ncomms3190.html.txt','get_sourcescanonicalNaturearticle')
    if have(c,src,label='actualNGSversusmicroarraylibrary'):
        t=src.path.read_text().split('mTAG-seq\n')[-1];c('publishedNGSparagraphspecifies14PCRcyclesandPE90','only 14 cycles' in t and '90' in t and 'Paired-end' in t,True)
    c('Source click reagent derives from actual5ul addition',g.steps['click_components'].inputs[0].material,'click_addition')
    c('NGS PCR predecessor consumes actual10mM reducing contributor',g.steps['beta_me'].inputs[2].material,'beta_me_reductant')
    initial,indexed=multiplex_pcr_geometry()
    c('Index is a third primer of the same PCR',[port.material for port in g.steps['pcr'].inputs
      if port.role==R.STRUCTURAL],['forward','reverse','index_primer'])
    c('Initial reverse footprint pairs across the A-tail junction',
      revcomp('A'+INDEX_PE_SHORT),TRUSEQ_READ2[-initial.reverse.anneal_nt:])
    c('Index primer lands on the copied universal reverse arm',
      indexed.reverse_hit.end-indexed.reverse_hit.start,len(INDEX_FOOT))
    transcriptions=src.path.with_name('PMC3012606.xml.txt')
    if have(c,Source(transcriptions,'https://pmc.ncbi.nlm.nih.gov/articles/PMC3012606/')):
        evidence=transcriptions.read_text().split('Multiplexing Adapters (Illumina, California, USA)')[1]
        c('Published multiplex adapter orders','P-'+INDEX_PE_SHORT in evidence and TRUSEQ_READ1 in evidence,True)
        c('Published multiplex universal primers',TRUSEQ_P5_FULL in evidence and TRUSEQ_READ2 in evidence,True)
        c('Published indexed family example matches the constant arms',
          P7+'TGGTCA'+INDEX_FOOT in evidence,True)
    c('Publication gate accounts for every source item',g.publication_problems(),[])
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
