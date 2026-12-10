"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, complement_segments, panel, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,DepositedReadLayout,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out



def qc(g,key,x,label):
    keep=g.product(key+'_retained','Sourceproductionremainder; analyticalaliquotamountnotinvented',K.MOLECULAR);test=g.product(key+'_assay','Separateanalyticalaliquotforthe sourceassay',K.QC)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(keep,test));g.mark_terminal(Terminal(test.id,Disposition.QC,'Analyticalmaterialdoesnotbecomethepreparativesequencingtemplate.'));return keep

def tag_library_precursor(tags):
    """Carry the selected MmeI tag intervals with their adapter roles."""
    sc = Scene()
    for tag in tags:
        size = len(tag)
        name = f'{size} bp tag'
        parts = [Segment('adapter A arm', '[adapter A]', placeholder=True), tag,
                 Segment('adapter B arm', '[adapter B]', placeholder=True)]
        sc.strand(name, parts, label=f'Representative {name}')
        sc.anneal(name + ' complement',
                  [Segment('tag complement', 'n' * size, placeholder=True)],
                  to=name, pair=('tag complement', tag.name),
                  label='Genomic duplex portion; cleavage termini unassigned')
    return sc


MMEI_REFERENCE = 'NEB MmeI R0637 recognition and cleavage diagram, TCCRAC(20/18)'

HPAII_ARCHIVE = tuple(
    DepositedReadLayout(run, (('Read 1', 36),), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR014404', 'SRR014405', 'SRR014406')
)


def mmei_boundary(*, add_adapter=False):
    """Show the local 3′ contact at the distal end of a selected MmeI tag."""
    scene = Scene()
    body = Segment('Genomic duplex interior', 'XXXXXXXX', placeholder=True)
    overhang = Segment('Selected MmeI 3′ overhang', 'NN', placeholder=True, inferred=True)
    opposite, = complement_segments((body,))
    scene.strand('MmeI tag', (body, overhang), label='Selected local genomic tag end')
    scene.anneal('Genomic complement', (opposite,), to='MmeI tag',
                 pair=(opposite.name, body.name))
    scene.ligation_end('MmeI tag', overhang.name, kind='cohesive', polarity='3-prime',
                       owner='substrate')
    if add_adapter:
        arm = Segment('Unassigned Adapter B arm', '[adapter B]', placeholder=True)
        member = Segment('Compatible Adapter B 3′ NN member', 'NN', placeholder=True,
                         inferred=True)
        scene.anneal('Adapter B', (arm, member), to='MmeI tag',
                     pair=(member.name, overhang.name), unpaired=(arm.name,),
                     label='INFERRED — matching member at the cohesive contact')
    return scene

PATENT_PCR_A = 'CAAGCAGAAGACGGCATACGA'
PATENT_PCR_B = 'AATGATACGGCGACCACCGAG'
PATENT_ADA = 'CAAGCAGAAGACGGCATACGAAGAGTCTCTATATGCATCGATGCAGATCACGATCCGA'
PATENT_ADB = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTNN'


def patent_adapter_b():
    """Compare the patent's printed ordering and duplex drawing with the article."""
    body = Segment('AdB body', PATENT_ADB[:-2], inferred=True)
    overhang = Segment('terminal NN member', PATENT_ADB[-2:], placeholder=True)
    reverse = Segment('printed AdB_RC',
                      'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT',
                      inferred=True)
    duplex = Scene()
    duplex.strand('AdB', (body, overhang), label='INFERRED — patent order reference')
    duplex.anneal('AdB_RC', (reverse,), to='AdB', pair=(reverse.name, body.name))
    duplex.ligation_end('AdB', overhang.name, kind='cohesive', polarity='3-prime',
                        text='The printed 5′→3′ order and the patent drawing put NN at 3′.')
    return duplex


PAGE_FILE = 'mscc.html'


def render_page():
    import seqprimers as sp
    from page import head, info
    from protocol_views import deposited_read_layouts

    graph = protocol_graph()
    plan = graph.sequencing['library']
    title = 'MSCC — HpaII restriction-tag library'
    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p class="research-notes"><a href="01_chemistry.html">Research notes</a></p>',
        info('Private preview of the HpaII channel from PGP1 lymphocyte DNA.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The Genome Analyzer read contains adapter sequence and an '
        '18–19-base genomic tag. Matching the tag to a candidate genomic CCGG '
        'site counts molecules cut by HpaII, which reports the unmethylated '
        'fraction qualitatively. The matched HpaII archives store one forward '
        '36-base application read per spot. The mapped tag occupies part of that read.</p>',
        sp.read_spec_table((sp.read_spec('Read 1', '36 stored',
                                        'Adapter-derived sequence and an 18–19-base genomic tag',
                                        'include'),), plan.limitation),
        panel(graph.materials['library'].state.rows(), cls='long',
              caption='INFERRED — retained 18- and 19-base library tag classes'),
        '<h2>Make the genomic tag and attach the second adapter</h2>',
        '<p>The local MmeI end has a two-base 3′ overhang. A matching Adapter B member '
        'pairs at that end. Its sequence and the positions of those bases in the mapped tag remain open.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, 'ligate_b_product',
                                                    stop_steps={'ligate_a'})),
        info('The article reports an Adapter B 3′ NN overhang. The patent prose says 5′, '
             'while its ordered strands and drawing place NN at 3′. The schematic '
             'uses the article polarity. The occupied junction and exact stock remain open.'),
        '<details><summary>Genomic tag placement and acquisition scope</summary>',
        '<p>The source compares reads against the candidate tags around hg18 CCGG '
        'sites and restricts counts to unique assignments. The archived runs correspond '
        'to two first-replicate lanes and one second-replicate lane.</p>',
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Full HpaII library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Conditional Adapter B patent reference</summary>',
        panel(patent_adapter_b().rows(), caption='INFERRED — Adapter B patent duplex reference'),
        '</details>', '</main>',
    ))


def patent_pcr_contact(adapter):
    arm, primer = {
        'AdA': (PATENT_ADA, PATENT_PCR_A),
        'AdB': (PATENT_ADB, PATENT_PCR_B),
    }[adapter]
    if not arm.startswith(primer):
        raise ValueError(f'{adapter} order does not start with the printed primer')
    site = Segment(adapter + ' template contact', revcomp(arm[:len(primer)]))
    oligo = Segment(adapter + ' patent PCR primer', primer)
    scene = Scene()
    scene.strand(adapter, [site], label=adapter + ' complementary copy interval')
    scene.anneal(adapter + ' primer', [oligo], to=adapter, pair=(oligo.name, site.name))
    return scene


def unknown_pcr(g,key,x,label,reagent,tags):
    f = g.input(key + '_f', 'Study primer matching adapter A', K.OLIGO)
    r = g.input(key + '_r', 'Study primer matching adapter B', K.OLIGO)
    cat = g.input(key + '_enzyme', reagent, K.CATALYST)
    dntps = g.input(key + '_dntps', 'Separate study dNTP addition', K.MOLECULAR)
    buffer = g.input(key + '_buffer', 'Separate study iProof HF buffer', K.CONDITION)
    amplified = Scene()
    for tag in tags:
        strand = f'{len(tag)} bp genomic tag'
        parts = (Segment('A-derived arm', 'XXXX', placeholder=True),
                 replace(tag, name='Copied genomic tag', inferred=True),
                 Segment('B-derived arm', 'XXXX', placeholder=True))
        opposite = complement_segments(parts)
        amplified.strand(strand, parts, label='INFERRED — successful amplification class')
        amplified.anneal(strand + ' complement', opposite, to=strand,
                         pair=(opposite[1].name, parts[1].name))
        amplified.note(strand, 'The genomic tag remains between the adapter-derived regions. '
                               'Only its reported length class is shown; the primer orders and arm lengths remain open.')
    y = g.product(key + '_product', 'PCR products and reaction companions', K.MOLECULAR,
                  state=amplified, inferred=True)
    g.react(key, label, S.PCR, ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                               (cat, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION)),
            (y,), source=SOURCE, geometry=PCRGeometry.unavailable(
                x.state, reason='The article assigns the primers to adapters A and B. '
                'Native occupied contacts and primer orders remain open.'))
    return y

from chemdraw import revcomp
from adapter_ligation import reported_adapter_end
SOURCE = ('Ball et al., Nature Biotechnology 27:361–368 (2009), doi:10.1038/nbt.1533, '
          'final Methods p. 367, MSCC library creation and sequencing; published SI Tables S5–S8.')
@dataclass(frozen=True)
class NativeDNAEnd:
    sequence:str
    five_prime:str='P'
    methyl_c:tuple=()
    inferred:bool=True
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT') or self.five_prime not in {'P','OH'} or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' for i in self.methyl_c):raise ValueError('ExplicitDNA/endclassandactualnativecytosinemarksrequired')
    def selected_dephosphorylate(self):
        if self.five_prime!='P':raise ValueError('Selectedphosphatasesubstraterequires5P')
        return replace(self,five_prime='OH')
    def selected_unmodified_copy(self):return revcomp(self.sequence)
@dataclass(frozen=True)
class SelectedMmeIProducts:
    top_parts:tuple
    bottom_parts:tuple
    inferred:bool=True
    def rejoin(self):return (''.join(self.top_parts),''.join(self.bottom_parts))
def selected_mmei_cut(top,bottom,top_cut,bottom_cut):
    if not top or set(top)-set('ACGT') or bottom!=revcomp(top) or any(type(i)is not int or not 0<i<len(top) for i in (top_cut,bottom_cut)):raise ValueError('Explicitduplexandbothcaller-selected5to3strandcutcoordinatesrequired;noMmeIoffsetdefaults')
    return SelectedMmeIProducts((top[:top_cut],top[top_cut:]),(bottom[:bottom_cut],bottom[bottom_cut:]))
def source_adapter(which):
    if which not in {'a','b'}:raise ValueError('SourceAorBadapterrequired')
    if which == 'b':
        stock = Scene()
        stock.strand('study adapter B', [
            Segment('Unassigned Adapter B body', '[body]', placeholder=True),
            Segment('Source degenerate end', 'NN', placeholder=True),
        ], label='Selected view of the reported Adapter B end class')
        stock.ligation_end('study adapter B', 'Source degenerate end', kind='cohesive',
                           polarity='3-prime', owner='adapter')
        return AdapterLigationGeometry.known(
            'cohesive', stock,
            statement='The article specifies the Adapter B 3′ NN end class. '
                      'Actual MmeI partner termini and the sealed junction remain open.')
    return reported_adapter_end('SourceMSCCadapter'+which.upper(),kind='cohesive',polarity='5-prime' if which=='a' else '3-prime',terminal_sequence='CG' if which=='a' else 'NN',statement='Sourceendsequence/polarityknown;completecustomadapterbody,modifications,junctiongeometryunreviewed.')
def graph_for_channel(channel='hpaii'):
    if channel not in {'hpaii','mspi','inverse'}:raise ValueError('ThreeexplicitpublishedMSCCchannelsonly')
    g=ProtocolGraph('MSCC — '+channel+'sourcechannel',authority=SOURCE,representation='published_instance')
    recognition = "CCGG"
    site = Segment("Selected HpaII/MspI recognition site", recognition)
    flanks = (
        Segment("Unknown upstream genomic flank", "XXXXXXXX", placeholder=True),
        Segment("Unknown downstream genomic flank", "XXXXXXXX", placeholder=True),
    )
    substrate_view = Scene.duplex([flanks[0], site, flanks[1]],
                                label="Representative genomic CCGG site")
    substrate_view.note("top", "Cleavage at this site depends on the selected enzyme and "
                               "methylation state. Flank widths are schematic.")
    x=g.input('genomic','Source2ugPGP1lymphocytegenomicDNA;unboundednativecytosines/marksunassigned',
              K.MOLECULAR, state=substrate_view, primary=True)
    if channel=='inverse':
        x=op(g,'hpa_initial',x,'SourceHpaII37C2h/65C20min',S.DIGESTION,reagent='Source20UHpaII/NEBuffer1',catalyst=True,product='SelectedHpaIIcutsplusuncut/methylatedDNA,enzymesandotherfragments;nospecificity/yieldprediction')
        x=op(g,'mask',x,'SourceAntarcticphosphatase37C1h/65C15min',S.DEPHOSPHORYLATION,reagent='Source10UAntarcticphosphatase/buffer',catalyst=True,product='SelectedHpaII-generated5OHendsplus5P/unprocessedDNA/phosphateandenzymes;notalltemplatesassertedblocked')
        x = cleanup(g, 'mask_extraction', x, 'Recover aqueous DNA after phenol/chloroform extraction')
        x = cleanup(g, 'mask_cleanup', x, 'Recover DNA by ethanol precipitation before MspI digestion')
    cut = Scene()
    overhang = Segment('Selected 5′ CG restriction end', recognition[1:3], inferred=True)
    paired_base = Segment('Paired site base adjoining the overhang', recognition[-1], inferred=True)
    genomic = [paired_base, flanks[1]]
    partner = complement_segments(genomic)
    cut.strand('cut strand', [overhang, *genomic], label='Selected newly cut fragment')
    cut.anneal('opposite strand', partner, to='cut strand',
               pair=(partner[-1].name, paired_base.name))
    cut.ligation_end('cut strand', overhang.name, kind='cohesive', polarity='5-prime', owner='substrate')
    cut.note('cut strand', 'This selected new cut leaves a 5′ CG end. Other sites and '
                         'previously dephosphorylated ends in the inverse channel are outside this view.')
    x=op(g,'primary_digest',x,'Source'+('HpaII20U/NEBuffer1' if channel=='hpaii' else 'MspI40U/NEBuffer2')+'37C2h/65C20min',S.DIGESTION,reagent='Sourceend-specificrestrictionenzyme;nativeCsequenceisnotbisulfiteconverted',catalyst=True,product='SourcecutgenomicDNAanduncutDNAplusenzymes/remnants;inversechannel5OHmaskedpriorendsremainphysical',state=cut)
    joined_a = Scene()
    prefix = Segment('Adapter A core beyond the known contact', '[adapter A core]', placeholder=True)
    paired_end = Segment('Selected paired CG restriction-end interval', 'CG', inferred=True)
    joined_a.strand('Selected adapter-bearing fragment', [prefix, paired_end, *genomic],
                    label='INFERRED — local Adapter A junction region')
    partner = [*complement_segments(genomic), Segment('Complementary CG interval', 'CG', inferred=True)]
    joined_a.anneal('Paired regional interval', partner, to='Selected adapter-bearing fragment',
                    pair=('Complementary CG interval', paired_end.name))
    joined_a.note('Selected adapter-bearing fragment', 'The restriction-end bases are paired in the '
                  'selected product class. Full adapter sequence and actual backbone seals are unassigned.')
    for which,key,label in [('a','ligate_a','SourceadapterA/T4ligation16C4h/65C15min')]:
        adapter_reference=source_adapter(which);adapter=g.input('adapter_'+which,'SourcecustomadapterAwith5CGendandMmeIrecognitionsite;fullbody/modificationsunreviewed',K.OLIGO,state=adapter_reference.scenes[0]);cat=g.input(key+'_ligase','SourceT4ligase/ATP',K.CATALYST);y=g.product(key+'_product','AdapterA-genomicDNAclassesplusfreeAadapter/otherDNA/remnants;fullligationjunctionunassembled',K.MOLECULAR,state=joined_a,inferred=True)
        geom = AdapterLigationGeometry.known(
            'cohesive', x.state, adapter.state,
            statement='The selected HpaII or MspI and Adapter A ends have complementary 5′ CG overhangs. '
                      'The ordered adapter body and covalent seals remain open.')
        g.react(key,label,S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=geom);x=y
    g.declare_reviewed_scope(
        ("genomic", "primary_digest", "primary_digest_stock", "adapter_a",
         "ligate_a_ligase", "ligate_a"),
        "Published MSCC, PMC3566772, Methods: Methyl sensitive cut counting library "
        "creation and Figure 4a. The selected CCGG site and Adapter A contact are local views.")
    x=cleanup(g,'ethanol_a',x,'SourceethanolprecipitationafteradapterAligation')
    bst_state = deepcopy(x.state)
    anchor = bst_state.strands["Selected adapter-bearing fragment"]
    bst_state.note(anchor.name, "The Adapter A-bearing interval is retained. The source reports "
                   "Bst extension, leaving initiating contacts and full copied boundaries unresolved.")
    bst_state.strand("Bst daughter classes", [
        Segment("Possible copied DNA", "[copy length and start unassigned]", placeholder=True),
    ], label="Bst copies shown separately from retained original molecules")
    x=op(g,'bst',x,'SourceBstfragment/dNTP50C20min/85C20min',S.EXTENSION,
         reagent='Source8UBstfragment/Thermopol/dNTP; exact bound priming geometry unreviewed',
         catalyst=True,product='Bst products with retained Adapter A-bearing templates',
         state=bst_state)
    x=cleanup(g,'ethanol_bst',x,'SourceethanolprecipitationafterBstextension')
    tags = tuple(Segment('genomic tag', 'N' * size, placeholder=True)
                 for size in (18, 19))
    receiving = mmei_boundary()
    receiving.strand('companion products', [
        Segment('Distal and uncut products', '[other MmeI reaction material]', placeholder=True),
    ])
    x=op(g,'mmei',x,'SourceMmeI/SAM37C2h/80C20min',S.DIGESTION,reagent='Source2UMmeI/50uMSAM/NEBuffer4',catalyst=True,product='18–19bpgenomic-tag-bearingselectedDNAplusbothdistalMmeIdaughters,uncutDNAandreagents;noinstantdistaldiscard',state=receiving)
    adapter_source = 'Published MSCC, PMC3566772, Methods: Methyl sensitive cut counting library creation'
    reference = source_adapter('b')
    adapter=g.input('adapter_b','Source Adapter B with a degenerate 3′ NN cohesive end',
                    K.ADAPTER,state=reference.scenes[0],source=adapter_source)
    cat=g.input('b_ligase','SourceT4ligase/ATP',K.CATALYST)
    y=g.product('ligate_b_product','A/tag/B library classes plus ligation companions until PAGE',K.MOLECULAR,state=mmei_boundary(add_adapter=True), inferred=True)
    g.react('ligate_b','SourceadapterB16C4h/65C15min',S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(cat,R.CATALYST)),(y,),source=adapter_source,
            geometry=AdapterLigationGeometry.known('cohesive', x.state, adapter.state,
                                                    statement='The selected MmeI product and compatible Adapter B member '
                                                              'have complementary 3′ dinucleotide ends. '
                                                              'Native bases and covalent seals remain open.'))
    x=cleanup(g,'page',y,'Source6%non-denaturingTBE-PAGE~140bpbandpurification')
    if channel=='hpaii':
        selected=g.product('pcr_input','Sourceapproximately80%gel-purifiedDNAforPCR',K.MOLECULAR,state=x.state);rest=g.product('gel_remainder','Sourceotherapproximately20%gel-purifiedDNA, laterfateunassigned',K.MOLECULAR,state=x.state);g.react('allocate_pcr','Source80%PCRallocationandindependentremainder',S.SPLIT,((x,R.TEMPLATE),),(selected,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Notinferredstoredordiscarded.'))
        x=unknown_pcr(g,'pcr',selected,'SourceiProof8cycles98C10s/67C15s/72C15s;98C30sinitial/72C5minfinal','Source iProof high-fidelity DNA polymerase',tags);x=cleanup(g,'qiaquick',x,'SourceQIAquickPCRcleanup')
    g.declare_reviewed_scope(
        ('ethanol_a_condition', 'ethanol_a', 'bst_stock', 'bst',
         'ethanol_bst_condition', 'ethanol_bst', 'mmei_stock', 'mmei',
         'adapter_b', 'b_ligase', 'ligate_b', 'page_condition', 'page'),
        adapter_source + ', JATS lines 153–161; successive precipitations, Bst copying, '
        'MmeI digestion, B ligation and PAGE. MspI and inverse routes inherit this scoped workup. '
        + MMEI_REFERENCE + ' supplies the selected two-base offset.')
    if channel == 'hpaii':
        g.declare_reviewed_scope(
            ('allocate_pcr', 'pcr_f', 'pcr_r', 'pcr_enzyme', 'pcr_dntps', 'pcr_buffer',
             'pcr', 'qiaquick_condition', 'qiaquick'),
            adapter_source + ', JATS line 157; adapter-matching primer roles, PCR and final cleanup.')
    elif channel == 'inverse':
        g.declare_reviewed_scope(
            ('hpa_initial_stock', 'hpa_initial', 'mask_stock', 'mask',
             'mask_extraction_condition', 'mask_extraction',
             'mask_cleanup_condition', 'mask_cleanup'),
            adapter_source + ', JATS line 161; HpaII preparation and phosphatase workup before MspI.')
    run_source = 'Published MSCC sequencing and read placement, PMC3566772 line 165, and Table S7'
    instrument = g.input('genome_analyzer', 'Illumina Genome Analyzer', K.CONDITION,
                         source=run_source)
    lib = g.product('library', 'Retained channel-specific MSCC library for sequencing',
                    K.LIBRARY, state=x.state if channel == 'hpaii' else tag_library_precursor(tags), source=run_source)
    g.react('library_identity', 'Present the separately prepared channel library',
            S.GENERIC, ((x,R.TEMPLATE),(instrument,R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'library_identity', lib.id), run_source)
    g.sequence(lib, SequencingPlan(acquisition='unspecified',
        deposited_reads=HPAII_ARCHIVE if channel == 'hpaii' else (),
        limitation='The published Illumina Genome Analyzer reads include adapter-derived '
                   'bases and a genomic tag. Acquisition cycles and exact primer geometry remain open.'))
    g.add_source_item(SourceItem(
        'native_idt_orders', 'Full custom Adapter A and B stocks and native PCR occupancy',
        'Published MSCC Methods give both end classes and the adapter-matching primer roles. '
        'Full ordered IDT strands, actual seals and the production primer contacts remain open. '
        'The separate BSPP preparation cannot determine the MSCC recipe.'))
    g.add_source_item(SourceItem(
        'genome_analyzer_run', 'Native Genome Analyzer acquisition configuration',
        'SRA008183 assigns HpaII replicate 1 to SRX003198 (SRR014404/5) and replicate 2 '
        'to SRX003202 (SRR014406), each with one fixed 36-base forward stored read. '
        'The exact cycle mask and occupied run-primer sites remain open.'))
    return g
def protocol_graph():return graph_for_channel()
def selftest():
    from checks import Check
    c=Check();a=NativeDNAEnd('ACCGT','P',(1,));b=a.selected_dephosphorylate();c('PhosphataseremovesendPwithoutDNAorcytosinemarkloss',(b.sequence,b.methyl_c,b.five_prime),('ACCGT',(1,),'OH'))
    c('newunmodifiedDNAcopyiscomplementarynotnativeconversion',a.selected_unmodified_copy(),'ACGGT')
    t='ACGTGCTAACGTT';products=selected_mmei_cut(t,revcomp(t),5,9);c('selectedMmeIcutretainsbothwholestrands',products.rejoin(),(t,revcomp(t)))
    c('selectedcutreferenceinferred',products.inferred,True)
    try:selected_mmei_cut(t,t,5,9);bad=False
    except ValueError:bad=True
    c('invalidduplexreferencecannotcreateproduct',bad,True)
    g=protocol_graph();m=graph_for_channel('mspi');i=graph_for_channel('inverse');c('MspIcontrolhasnoaftergelPCR','pcr' not in m.steps,True)
    c('inversebranchmaskingprecedesMspI',i.steps['primary_digest'].inputs[0].material,'mask_cleanup_kept')
    c('bothMmeIdaughtersretaintoPAGE',g.steps['ligate_b'].inputs[0].material,'mmei_product')
    c('Adapter B stock and MmeI product both carry the source 3′ overhang class',
      tuple(g.materials[key].state.ligation_ends[0].polarity
            for key in ('adapter_b', 'mmei_product')),
      ('3-prime', '3-prime'))
    c('unallocatedPCRmassretained',g.terminals['gel_remainder'].disposition,Disposition.UNRESOLVED)
    c('unassembledbody/readgeometrypreventsfinishedmarker',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
