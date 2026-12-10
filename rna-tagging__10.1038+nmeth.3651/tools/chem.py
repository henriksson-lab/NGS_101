"""Protocol-owned source-qualified incomplete molecular graph."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_model import role
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      revcomp, feature, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition, DetailView)
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry

def clean(g,key,x,label,*, drawing=None, retained_kind=K.MOLECULAR):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered preparation; exact carryover unquantified',retained_kind,state=drawing)
    rest=g.product(key+'_rest','Actual physically separated workup fractions; no perfect molecular partition inferred',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,rest));g.discard(rest,'Actual source workup separation.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; precise geometry unassembled',catalyst=False,molecular=False,additional=(),product=None,drawing=None,reason='Source operation known; internal molecular geometry and remnant fates unassembled.'):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION)
    out=g.product(key+'_product',product or label+'; accompanying physical reaction remnants retained',K.MOLECULAR,state=drawing)
    ports=((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION))+tuple(additional)
    if kind is S.EXTRACTION and molecular:
        condition=g.input(key+'_conditions',label+'; physical handling, not another reagent dose',K.CONDITION)
        ports+=((condition,R.CONDITION),)
    g.react(key,label,kind,ports,(out,),reason=reason);return out

def oligo_scene(name,sequence,*,mod5='',mod3=''):
    sc=Scene();sc.strand(name,[Segment(name,sequence)],mod5=mod5,mod3=mod3);return sc

from illumina import TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SMALL_RNA_RA3, P5, P7
# Associated AM Methods137,163,167: original primer value, no trimming-string repair.
U_SELECT='G'+revcomp(TRUSEQ_SMALL_RNA_RA3)+'C'*9+'AAA'
SECOND=TRUSEQ_SMALL_RNA_RA5+'N'*6
RP1=P5+'GTTCAGAGTTCTACAGTCCGA'
SOURCE='Lapointe et al.2015 DOI10.1038/nmeth.3651; associated author manuscript PMC4707952 Methods119–181; final-VOR procedural applicability unverified.'
ARCHIVES = tuple(
    DepositedReadLayout(accession, (('Read 1', 51), ('Read 2', 51)),
                        f'https://www.ncbi.nlm.nih.gov/sra/{accession}')
    for accession in ('SRR2225549', 'SRR2225550')
)
def first_dna_parts():
    return [
        Segment("incorporated U-select primer", U_SELECT),
        Segment("Two copied uridines in the example", "AA", inferred=True),
        Segment("Copied RNA upstream of the U-tag", "X" * 24, placeholder=True),
        Segment("representative randomer interval", "X" * 6, placeholder=True),
    ]


def selected_second_dna(first):
    native_copy = list(complement_segments(first[:-1]))
    second = [
        Segment("installed 5′ adapter tail", SECOND[:-6]),
        Segment("incorporated random primer bases", "x" * 6, placeholder=True),
        *native_copy,
    ]
    scene = Scene()
    scene.strand("first cDNA", first, label="INFERRED — productive first-strand cDNA class")
    scene.anneal("second cDNA", second, to="first cDNA",
                 pair=("incorporated U-select primer'", "incorporated U-select primer"),
                 label="INFERRED — paired Klenow copy with 5′ adapter tail",
                 unpaired=("installed 5′ adapter tail",))
    return scene


INDEXED_PRIMER_ARM = 'GTGACTGGAGTT' + revcomp(TRUSEQ_SMALL_RNA_RA3)

def indexed_primer_family():
    return Construct((
        Segment('Source P7 arm', P7),
        Segment('Unassigned sample index', 'N' * 6, placeholder=True,
                feature=feature('rna_tagging_sample_index', 'sample_index', 'unknown')),
        Segment('Source common 3′ arm', INDEXED_PRIMER_ARM),
    ), name='Printed indexed primer family')


def later_rp1_contact(precursor):
    """The first PCR copy supplies the complement of the Klenow adapter tail."""
    reversed_arm = revcomp(TRUSEQ_SMALL_RNA_RA3)
    second = Construct(list(precursor.strands["second cDNA"].segs),
                       name="Representative second-strand cDNA")
    first = PrimerExtension(
        second, indexed_primer_family(), len(reversed_arm),
        "Conditional extension from the common reverse primer arm; index member unassigned.")
    forward_arm = TRUSEQ_SMALL_RNA_RA5[:20]
    return PrimerExtension(
        first.product("Representative first PCR copy"),
        Construct([Segment("Source RP1", RP1)]), len(forward_arm),
        "The RP1 terminal 20 bases bind the complement of the installed adapter tail.")


@dataclass(frozen=True)
class TaggedRNA:
    original:str
    u_count:int
    gi_tail:str=''
    def __post_init__(self):
        if not self.original or set(self.original)-set('ACGU') or type(self.u_count)is not int or self.u_count<0 or set(self.gi_tail)-set('GI'):raise ValueError('explicit native RNA, nonnegative U-tag and RNA G/I residues required')
    @property
    def residues(self):return self.original+'U'*self.u_count+self.gi_tail
    def tail(self,gi):
        if not gi or set(gi)-set('GI'):raise ValueError('supplied G/I tail must contain actual G or inosine residues')
        return replace(self,gi_tail=self.gi_tail+gi)
    def u_select_first_dna(self):
        # Explicit selected register only: source primer C9 pairs supplied G/I9,
        # source primer AAA covers U3. Those twelve positions are primer-derived,
        # never reverse-transcribed residues or independent observations of U-tags.
        if self.u_count<3 or len(self.gi_tail)!=9:
            raise ValueError('this selected U-select register requires at least3 terminalU and exactly9 supplied G/I residues; no automatic priming register prediction')
        upstream=self.original+'U'*(self.u_count-3)
        return U_SELECT+''.join({'A':'T','C':'G','G':'C','U':'A'}[b] for b in upstream[::-1])

def reverse_primer(index):
    if len(index)!=6 or set(index)-set('ACGT'):raise ValueError('source sample index is an explicitly supplied six-base DNA value')
    sc=Scene();sc.strand('sample_index_primer',[Segment('p7',P7),Segment('index',index,feature=feature('rna_tagging_sample_index','sample_index','fixed')),Segment('body',INDEXED_PRIMER_ARM)]);return sc

def graph_for_reaction_count(reaction_count=9):
    if type(reaction_count)is not int or not 1<=reaction_count<=10:
        raise ValueError('Illustrative PCR count must be positive and fit 5uL allocations from the source50uL eluate')
    g=ProtocolGraph('RNA Tagging — associated-manuscript transcriptome-wide route',authority=SOURCE,representation='illustrative_example',example_description='Representative PCR allocation count, default9, illustrates the source report of approximately9 reactions. This is not an asserted exact experimental count; sample index remains unassigned.')
    x=g.input('cells','Source yeast expressing selected RBP–PUP2 fusion; target RNA and U-tag lengths unassigned',K.BIOLOGICAL,primary=True)
    intracellular = g.product('tagging_cells', 'Yeast preparation carrying target and other RNA',
                              K.BIOLOGICAL)
    fusion = g.product('pup2_fusion', 'RBP–PUP2 fusion expressed in this preparation', K.CATALYST)
    utp = g.product('intracellular_utp', 'Intracellular UTP contribution', K.MOLECULAR)
    g.react('tagging_inventory', 'Identify the co-present tagging components', S.GENERIC,
            ((x, R.TEMPLATE),), (intracellular, fusion, utp), changes_molecule=False)
    tagged_view = Scene()
    tagged_view.strand(
        'selected RNA',
        [Segment('existing transcript', '[RNA]', placeholder=True),
         Segment('added uridine', 'U', inferred=True),
         Segment('variable tail extent', '[variable]', placeholder=True, inferred=True)],
        label='Illustrative RNA with a variable-length U-tag',
    )
    tagged = g.product('u_tag_product', 'Tagged and untagged RNA in the cell preparation',
                       K.MOLECULAR, state=tagged_view)
    g.react('u_tag', 'INFERRED — illustrate 3′ uridylation by the expressed RBP–PUP2 fusion',
            S.TAILING, ((intracellular, R.TEMPLATE), (fusion, R.CATALYST), (utp, R.STRUCTURAL)),
            (tagged,), source='Associated manuscript, Results and Fig. 1a')
    x = tagged
    x=op(g,'lysis',x,'Source SDS/PCA/glass-bead lysis, ten vortex/ice cycles',S.EXTRACTION,reagent='RNA ISO buffer, acid-washed beads and PCA',molecular=True)
    x=clean(g,'organic',x,'Source bead removal, aqueous PCA then chloroform extraction and ethanol recovery')
    x=op(g,'dnase',x,'Source TURBO DNase1h37°C',S.DIGESTION,catalyst=True,reagent='source TURBO DNase',product='RNA plus DNA digestion products/reagents; DNA is not removed merely by digestion')
    x=clean(g,'genejet_rna',x,'Source GeneJetRNA purification')
    polya_source = 'Associated manuscript PMC4707952 Methods, line 151; Dynabeads mRNA Purification Kit family guide'
    beads = g.input('polya_beads', 'Dynabeads oligo(dT) affinity stock; kit edition unassigned',
                    K.SELECTION, source=polya_source)
    selected_rna = Scene()
    selected_rna.strand('mRNA fraction', (role('Selected poly(A)-bearing RNA lineages; U-tag distribution unassigned'),))
    captured = g.product('polya_captured', 'Bead-retained RNA fraction',
                         K.MOLECULAR, state=selected_rna)
    residual = g.product('polya_unbound', 'Non-retained RNA and wash fractions', K.WASTE)
    g.react('polya_capture', 'Bind and wash the bead-retained poly(A) RNA fraction',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)),
            (captured, residual), source=polya_source)
    g.discard(residual, 'Excluded capture and wash fractions; RNA composition and recovery open.')
    water = g.input('polya_water', 'Water for the reported 28 µL eluate',
                    K.CONDITION, source=polya_source)
    eluted = g.product('polya_product', 'Recovered poly(A)-selected RNA for rRNA depletion',
                       K.MOLECULAR, state=captured.state)
    used_beads = g.product('polya_used_beads', 'Beads after elution', K.WASTE)
    g.react('polya', 'Elute the bead-retained poly(A) RNA into water',
            S.CLEANUP, ((captured, R.TEMPLATE), (water, R.CONDITION)),
            (eluted, used_beads), changes_molecule=False, source=polya_source)
    g.discard(used_beads, 'Physical elution workup; bead-associated RNA may remain.')
    g.declare_reviewed_scope((beads.id, 'polya_capture', water.id, 'polya'), polya_source)
    x = eluted
    x=op(g,'rrna',x,'Source yeast RiboZeroGold depletion after polyA selection',reagent='historical RiboZeroGold yeast kit, internal mechanism/remnant partition unreviewed')
    gt=g.input('gtp','Actual source0.5mM GTP initial tailing contribution',K.MOLECULAR)
    it=g.input('itp','Actual source0.15mM ITP initial tailing contribution; riboinosine retained',K.MOLECULAR)
    gi_view = Scene()
    gi_view.strand(
        'selected RNA',
        [Segment('existing transcript', '[RNA]', placeholder=True),
         Segment('Example U bases upstream of the primer contact', 'UU', inferred=True),
         Segment('Example U bases under the primer contact', 'UUU', inferred=True),
         Segment('G/I tail', '[mixed G/I]', placeholder=True, inferred=True)],
        label='Illustrative five-U class with a G/I extension on its 3′ end',
    )
    x=op(g,'gi_tail',x,'INFERRED — extend the RNA 3′ end with G/I for 90 min at 37°C',
         S.TAILING,catalyst=True,reagent='Actual initial1200U yeastPAP',
         additional=((gt,R.STRUCTURAL),(it,R.STRUCTURAL)),drawing=gi_view)
    x=op(g,'gi_tail_second',x,'INFERRED — continue tailing with the second yeast PAP addition for 30 min at 37°C',
         S.TAILING,catalyst=True,reagent='Actual fresh second1200U yeastPAP dose; no fresh GTP/ITP dose asserted',
         drawing=gi_view)
    x=clean(g,'tail_cleanup',x,'Source PCA/chloroform aqueous extraction and sodium-acetate/GlycoBlue ethanol recovery',
            drawing=gi_view)
    primer=g.input('u_select','Associated-AM U-select RT primer Methods137; source trimming string separately preserved in note',K.OLIGO,state=oligo_scene('u_select',U_SELECT))
    enzyme=g.input('ssiii','Source SuperScriptIII50°C60min then85°C5min',K.CATALYST)
    rt_nts=g.input('rt_dntps','Actual source1uL10mM dNTP input for selective RT',K.MOLECULAR)
    first = Scene()
    first.strand('cDNA', first_dna_parts(), label='INFERRED — representative first-strand cDNA')
    cdna=g.product('first_dna','First-strand cDNA with RNA and reaction companions still present',
                   K.MOLECULAR,state=first,inferred=True)
    g.react('rt','INFERRED — show the U-select primer retained on first-strand cDNA',
            S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(enzyme,R.CATALYST),
                                     (rt_nts,R.STRUCTURAL)),(cdna,))
    cdna=op(g,'rnase_h',cdna,'Source RNaseH20min37°C',S.DIGESTION,catalyst=True,
            reagent='source RNaseH',product='cDNA plus RNA digestion fragments and other companions',
            drawing=first)
    cdna=clean(g,'cdna_cleanup',cdna,'Source GeneJetPCR purification, two32µl elutions',drawing=first)
    random=g.input('second_primer','Source adapter-tailed random hexamer; random priming is not a UMI',K.OLIGO,state=oligo_scene('second_primer',SECOND))
    klenow=g.input('klenow','Source exonuclease-minus Klenow37°C30min',K.CATALYST)
    nts=g.input('second_dntps','Actual source5uL10mM dNTP contribution to second-strand synthesis',K.MOLECULAR)
    paired = selected_second_dna(cdna.state.strands['cDNA'].segs)
    second=g.product('second_dna','Source random-primed secondDNA products, original firstDNA and reaction remnants; priming boundaries unassigned',K.MOLECULAR,state=paired,inferred=True)
    g.react('second_strand','Source Klenow second-strand synthesis',S.EXTENSION,((cdna,R.TEMPLATE),(random,R.STRUCTURAL),(klenow,R.CATALYST),(nts,R.STRUCTURAL)),(second,))
    second=clean(g,'second_cleanup_first',second,'First 1:1 RNA Clean XP purification of second-strand products',drawing=second.state)
    second = clean(g, 'second_cleanup_bind', second,
                   'Bind second-strand DNA in the second 1:1 RNA Clean XP purification',
                   drawing=second.state)
    comparator = 'Lapointe and Wickens, RNA Tagging protocol, §3.6 steps 22–25; later procedural comparator'
    eluent = g.input('second_cleanup_eluent', 'Source 50 µL nuclease-free water', K.CONDITION)
    retained = g.product('second_cleanup_kept', 'Recovered second-strand DNA eluate for PCR',
                         K.MOLECULAR, state=second.state)
    used = g.product('second_cleanup_beads', 'Bead fraction after DNA elution', K.WASTE)
    g.react('second_cleanup', 'Collect the cleared second-strand eluate without transferring the beads',
            S.CLEANUP, ((second, R.TEMPLATE), (eluent, R.CONDITION)), (retained, used),
            changes_molecule=False, source=SOURCE+'; '+comparator)
    g.discard(used, 'Bead fraction remains outside the eluted DNA stock.')
    g.declare_reviewed_scope(('second_cleanup_bind_condition', 'second_cleanup_bind',
                              'second_cleanup_eluent'), SOURCE+'; '+comparator)
    second = retained
    aliquots=[g.product('pcr_'+str(i)+'_template','Illustrative reaction '+str(i)+': actual5uL source-template allocation',K.MOLECULAR,state=second.state)for i in range(1,reaction_count+1)]
    rest=[]
    if reaction_count*5<50:
        leftover=g.product('template_remainder','Unallocated template stock: '+str(50-5*reaction_count)+'uL in this illustrative allocation; later fate unassigned',K.MOLECULAR)
        rest.append(leftover)
    g.react('pcr_allocation','ILLUSTRATIVE — independent5uL template allocations from50uL eluate; source reports approximately9 reactions',S.SPLIT,((second,R.TEMPLATE),),tuple(aliquots+rest))
    for leftover in rest:
        g.mark_terminal(Terminal(leftover.id,Disposition.UNRESOLVED,'No source experiment-specific residual volume or later use asserted.'))
    products=[]
    for i,template in enumerate(aliquots,1):
        key='pcr_'+str(i)
        f=g.input(key+'_forward','Actual0.67uL10uM RP1 aliquot for this reaction',K.OLIGO,state=oligo_scene('rp1',RP1))
        reverse_order = indexed_primer_family()
        r=g.input(key+'_reverse','Actual0.67uL10uM indexed-primer aliquot; same sample index unassigned, not a new sample',
                  K.OLIGO, state=reverse_order)
        mix=g.input(key+'_mix','Actual8.33uL2xGoTaqGreen master-mix aliquot',K.MOLECULAR)
        water=g.input(key+'_water','Actual source2uL water for this PCR reaction',K.MOLECULAR)
        taq=g.product(key+'_taq','Polymerase component of this actual master-mix aliquot, not an extra dose',K.CATALYST)
        nucleotides=g.product(key+'_dntps','Nucleotide component of same master-mix aliquot; exact composition unassembled',K.MOLECULAR)
        other=g.product(key+'_buffer','Other copresent master-mix components; composition unassembled',K.MOLECULAR)
        g.react(key+'_components','Expose copresent components of one source-named master-mix aliquot',S.GENERIC,((mix,R.STRUCTURAL),),(taq,nucleotides,other),changes_molecule=False)
        product=g.product(key+'_product','Independent PCR product, original template and reagent remnants; full geometry unassembled',K.MOLECULAR)
        contact = StrandPCRGeometry(
            template.state, (PCRStrandContact('second cDNA', r.id, reverse_order,
                                             len(TRUSEQ_SMALL_RNA_RA3)),),
            'The printed common indexed-primer terminus pairs to the copied U-select region '
            'of the selected Klenow daughter. Its sample index and later product geometry are open.',
        )
        g.react(key, 'Source GoTaq PCR of independent allocated template', S.PCR,
                ((template,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(taq,R.CATALYST),
                 (nucleotides,R.STRUCTURAL),(other,R.STRUCTURAL),(water,R.STRUCTURAL)),
                (product,), geometry=contact)
        products.append(product)
    rp1 = later_rp1_contact(paired)
    g.annotate(DetailView("pcr_1", "INFERRED — RP1 on the subsequent PCR copy",
                          rp1.statement + " The actual contact population and full amplicon remain open.",
                          state=rp1.rows()))
    reference_copy = rp1.product('Representative RP1 extension product')
    pooled_reference = Scene.duplex(
        list(reference_copy),
        label='INFERRED — a duplex copied from the conditional RP1 product',
    )
    amp=g.product('amp','Physically pooled independently amplified reactions and remnants; exact library geometry unassembled',K.MOLECULAR,state=pooled_reference,inferred=True)
    g.react('pcr_pool','Source pools individual PCR reactions before cleanup',S.POOL,tuple((p,R.TEMPLATE)for p in products),(amp,))
    amp = clean(g, 'size_first', amp, 'First 0.8:1 RNA Clean XP size selection of pooled PCR products', drawing=amp.state)
    amp = clean(g, 'size', amp, 'Second 0.8:1 RNA Clean XP size selection and final elution in about 20 µL water', drawing=amp.state, retained_kind=K.LIBRARY)
    g.sequence(amp, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1':50, 'Read 2':50},
        deposited_reads=ARCHIVES,
        read_uses={
            'Read 1': 'Identify the yeast transcript after removal of U-select and poly(A) tracts.',
            'Read 2': 'Use the processed 3′ end to distinguish non-genomic A–U tails.',
        },
        limitation='Associated author manuscript, HiSeq 2500 paired-end 50 bp. PUF3-PUP2 example SRX1175942 '
                   '(SRR2225549 and SRR2225550) has two fixed 51-base reads in each deposited run. '
                   'The analysis uses Read 1 for gene identification. From Read 2 it removes '
                   'the adapter and terminal second-strand hexamer, reverse-complements the read, '
                   'then removes matching U-select sequence. The study distinguishes terminal '
                   'A–U sequence from genome-encoded sequence by alignment. Instrument cycles, primer landing '
                   'and index assignments remain open.'))
    g.declare_reviewed_scope(('cells','tagging_inventory','pup2_fusion','intracellular_utp','u_tag','gtp','itp','gi_tail_reagent','gi_tail','gi_tail_second_reagent','gi_tail_second','u_select','ssiii','rt_dntps','rt','rnase_h_reagent','rnase_h','second_primer','klenow','second_dntps','second_strand','second_cleanup_first','second_cleanup','pcr_allocation','pcr_pool','size_first_condition','size_first','size_condition','size'),SOURCE)
    for i in range(1,reaction_count+1):
        key='pcr_'+str(i)
        g.declare_reviewed_scope(tuple(key+suffix for suffix in ('_forward','_reverse','_mix','_water','_components','')),SOURCE+'; actual per-reaction recipe with explicitly illustrative array count.')
    g.declare_reviewed_scope((
        'lysis_reagent', 'lysis_conditions', 'lysis', 'organic_condition', 'organic',
        'dnase_reagent', 'dnase', 'genejet_rna_condition', 'genejet_rna',
    ), 'Associated manuscript PMC4707952, Yeast growth and total RNA isolation, line 123')
    g.declare_reviewed_scope(
        ('rrna_reagent', 'rrna'),
        'Associated manuscript PMC4707952, Poly(A) selection and rRNA depletion, line 151',
    )
    g.declare_reviewed_scope(
        ('tail_cleanup_condition', 'tail_cleanup'),
        'Associated manuscript PMC4707952, transcriptome-wide G/I-tailing, line 155, '
        'referring to the same manuscript’s tailing workup at line 133',
    )
    g.declare_reviewed_scope((
        'cdna_cleanup_condition', 'cdna_cleanup', 'second_cleanup_first_condition',
        'size_kept',
    ), 'Associated manuscript PMC4707952, transcriptome-wide library preparations, '
       'Selective reverse transcription and RNase H digestion through Polymerase chain reactions')
    g.add_source_item(SourceItem('pending','Main final-VOR and historical kit/predecessor/source-version reconciliation','Published main and named Methods119–181 vendor procedures; no claimed absence.'))
    return g

def protocol_graph():
    return graph_for_reaction_count()

PAGE_FILE = 'rna-tagging.html'


def render_page():
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    terminal = 'size_kept'
    plan = graph.sequencing[terminal]
    title = 'RNA Tagging — yeast transcriptome-wide library'
    start = graph.materials['tail_cleanup_kept']
    retained = Workflow(MolecularState(
        'Recovered U-tagged RNA bearing a G/I extension', tuple(start.state.rows())),
        track_graph=False)
    for key, action, caption in (
        ('first_dna', 'Extend the U-select primer into the tagged RNA',
         'In this illustrative register the primer spans the G/I tail and three terminal '
         'uridines. The two example uridines upstream of that contact are copied into cDNA.'),
        ('second_dna', 'Make the second cDNA strand and add its adapter arm',
         'The random hexamer supplies a priming window. The same tag-derived interval remains '
         'in the duplex.'),
        (terminal, 'Amplify and recover the indexed library',
         'The two checked primer contacts preserve the tag-facing end of the selected copy. '
         'The actual sample index remains open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="01_rna_tagging.html">Research notes</a></p>',
        '<p>The selected budding-yeast library reports the terminal U-tag on a transcript. '
        'The open route begins with recovered, tailed RNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec(read, plan.read_lengths[read], plan.read_uses[read], 'include')
            for read in plan.acquired_roles
        ), 'Paired-end setting in the associated manuscript, HiSeq 2500.'),
        '<p>Both matched yeast replicates store 51 bases per mate. The manuscript specifies 50. '
        'After adapter and hexamer removal, the analysis reverse-complements Read 2 and removes '
        'U-select sequence before testing the terminal A–U tract against the yeast genome. '
        'In the illustrated contact, the primer itself supplies DNA opposite three terminal uridines. '
        'The adjacent copied interval is RNA-derived.</p>',
        '<h2>From the recovered tagged RNA to the indexed cDNA library</h2>',
        workflow_panel(retained),
        '<details><summary>Full downstream library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal, stop_steps={'tail_cleanup'})),
        '</details>',
        '<details><summary>Conditional PCR contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Matched stored read lengths</summary>',
        deposited_read_layouts(plan), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();rna=TaggedRNA('ACGU',5).tail('GIGGGIGGG')
    c('U-tag and riboinosine remain physical RNA additions',rna.residues,'ACGU'+'U'*5+'GIGGGIGGG')
    c('selected U-select product retains primer-covered tail and copies upstreamRNA',rna.u_select_first_dna(),U_SELECT+'AAACGT')
    c('tailing retains the original transcript',rna.original,'ACGU')
    try:TaggedRNA('ACGU',1).tail('T');bad=False
    except ValueError:bad=True
    c('G/I tail cannot silently accept DNA T residues',bad,True)
    c('sample-index identity structured',bool(reverse_primer('ACGTAC').strands['sample_index_primer'].segs[1].feature),True)
    c('incomplete source/library remains unpublishable',bool(protocol_graph().publication_problems()),True)
    g=protocol_graph()
    c('Pool receives independent PCR products from allocated templates',all(g.producer_of(p.material).kind is S.PCR and g.producer_of(g.producer_of(p.material).inputs[0].material).id=='pcr_allocation' for p in g.steps['pcr_pool'].inputs),True)
    c('Whole-stock allocation creates no zero-volume remainder','template_remainder' in graph_for_reaction_count(10).materials,False)
    c.raises('Cannot allocate more than source50uL into5uL PCR templates',lambda:graph_for_reaction_count(11))
    c('Library retains the example tag copied beyond the U-select primer contact',
      tuple(part.top for part in g.materials['size_kept'].state.strands['top'].segs
            if 'Two copied uridines' in part.name), ('TT',))
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/'rna-tagging__10.1038+nmeth.3651'/'nmeth.3651_PMC4707952.xml.txt',"python3 tools/get_sources.py --slugs rna-tagging__10.1038+nmeth.3651; inspected original selected chemistry sections")
    if have(c,source,label="local original transcription guard"):
        c('source transcribes operational U-select oligo',U_SELECT in source.path.read_text(),True)
        c('source transcribes random second-strand primer',SECOND in source.path.read_text(),True)
    html = render_page()
    c("The primer contact and the later conditional RP1 view both render",
      ("Show checked PCR primer contacts" in html,
       'data-graph-target="pcr_1"' in html and "RP1 on the subsequent PCR copy" in html),
      (True, True))
    c.report()
if __name__=='__main__':selftest()
