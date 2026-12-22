"""Protocol-owned source-qualified partial graph; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,revcomp,feature
from protocol_graph import (
    DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
    ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind as S, Terminal,
)
from pcr import PCRGeometry

def clean(g,key,x,procedure,*,recovered_state=None):
    reagent=g.input(key+'_condition',procedure,K.CONDITION)
    out=g.product(key+'_kept','Recovered source preparation; exact molecular recovery/carryover unquantified',
                  K.MOLECULAR,state=x.state if recovered_state is None else recovered_state)
    waste=g.product(key+'_separated','Actual separated source workup fractions; no ideal molecular partition assumed',K.WASTE)
    g.react(key,procedure,S.CLEANUP,((x,R.TEMPLATE),(reagent,R.CONDITION)),(out,waste));g.discard(waste,'Actual source physical workup only.');return out

def op(g,key,x,label,kind,*,reagent=None,catalyst=False,product=None,reason='',changes_molecule=True):
    ports=[(x,R.TEMPLATE)]
    if reagent:
        stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION);ports.append((stock,R.CATALYST if catalyst else R.CONDITION))
    out=g.product(key+'_product',product or label+'; reaction remnants/carryover remain unassigned',K.MOLECULAR)
    g.react(key,label,kind,ports,(out,),reason=reason,changes_molecule=changes_molecule);return out

SOURCE='McMahon et al.2016 DOI10.1016/j.cell.2016.03.007; associatedAMPMC5027142 intro36–42,limits126–132,Methods140–150; final-VOR/detailedProcedures applicability unresolved.'
@dataclass(frozen=True)
class EditedRNA:
    original:str
    inosine_positions:frozenset[int]=frozenset()
    def __post_init__(self):
        if not self.original or set(self.original)-set('ACGU') or any(type(i)is not int or not 0<=i<len(self.original) or self.original[i]!='A' for i in self.inosine_positions):raise ValueError('selected RNA deamination requires actual A-origin positions; no binding/edit-efficiency prediction')
    @property
    def chemical_residues(self):return tuple('I' if i in self.inosine_positions else b for i,b in enumerate(self.original))
    def copy_selected(self):
        # Selected guanosine-like I readthrough class; actual distributions unassembled.
        return ''.join(reversed([{'A':'T','C':'G','G':'C','U':'A','I':'C'}[b] for b in self.chemical_residues]))

NEURONAL_SOURCE = 'Abruzzi et al. (2015), section 2.2, pp. 374–376, cited in McMahon et al. Methods'
NEURONAL_PRIMER_PREFIX = 'GGCCAGTGAATTGTAATACGACTCACTATAGGGAGGCGG'


def neuronal_library_input(graph, mrna):
    """The selected neuronal low-input preparation passes cRNA into TruSeq."""
    primers = []
    for key, name, tail, variable in (
        ('dt', 'dT-T7', 'T' * 24, False),
        ('random', 'random-T7', 'N' * 20, True),
    ):
        state = Scene()
        state.strand(name, [Segment('Source shared promoter-bearing region', NEURONAL_PRIMER_PREFIX),
                            Segment('Source priming region', tail, placeholder=variable)])
        primers.append(graph.input('neuron_primer_' + key, name + ' primer', K.OLIGO, state=state))
    ssiii = graph.input('neuron_ssiii', 'SuperScript III preparation', K.CATALYST)
    first_view = Scene()
    for primer in primers:
        primer_strand, = primer.state.strands.values()
        first_view.strand(primer.id, [*primer_strand.segs,
                          Segment('RNA-derived DNA interval', '[cDNA extent unknown]', placeholder=True)],
                          label='Selected cDNA primed by ' + primer.label)
    first_view.strand('RNA template class', [Segment('Source RNA', '[RNA]', placeholder=True)],
                      label='Possible original RNA retained before workup')
    first = graph.product('neuron_first_cdna', 'Promoter-tailed first-strand cDNA and RNA companions',
                          K.MOLECULAR, state=first_view)
    graph.react('neuron_rt', 'Prime neuronal mRNA with the two T7-tagged primer families',
                S.REVERSE_TRANSCRIPTION, ((mrna, R.TEMPLATE), (ssiii, R.CATALYST),
                                          *((primer, R.STRUCTURAL) for primer in primers)),
                (first,), source=NEURONAL_SOURCE)
    synthesis = graph.input('neuron_second_strand_supply', 'Delegated second-strand kit enzyme supply',
                            K.CATALYST)
    duplex = Scene.duplex([Segment('Source shared promoter-bearing region', NEURONAL_PRIMER_PREFIX)],
                          label='Paired promoter region of a representative ds cDNA')
    ds = graph.product('neuron_ds_cdna', 'Promoter-bearing double-stranded cDNA',
                       K.MOLECULAR, state=duplex)
    graph.react('neuron_second_strand', 'Produce double-stranded cDNA for T7 transcription',
                S.EXTENSION, ((first, R.TEMPLATE), (synthesis, R.CATALYST)),
                (ds,), source=NEURONAL_SOURCE)
    template = clean(graph, 'neuron_cdna_recovery', ds, 'Ethanol recovery of double-stranded cDNA')
    t7 = graph.input('neuron_t7', 'MEGAscript T7 polymerase supply', K.CATALYST)
    rna_segment = Segment('Complementary RNA', '[cRNA sequence unassigned]', placeholder=True)
    amplified_rna = Scene()
    amplified_rna.strand('cRNA', [rna_segment], label='Selected amplified cRNA class')
    reaction = deepcopy(template.state)
    reaction.strand('cRNA', [rna_segment], label='New cRNA in the template-containing reaction')
    crna = graph.product('neuron_crna', 'Complementary RNA and its DNA template before recovery',
                         K.MOLECULAR, state=reaction)
    graph.react('neuron_ivt', 'Transcribe complementary RNA from the ds cDNA',
                S.TRANSCRIPTION, ((template, R.TEMPLATE), (t7, R.CATALYST)),
                (crna,), source=NEURONAL_SOURCE)
    return clean(graph, 'neuron_crna_recovery', crna,
                 'Recover complementary RNA with RNA MinElute', recovered_state=amplified_rna)


def graph_for_branch(branch='s2_rna'):
    if branch not in {'s2_rna','s2_nascent','sorted_neuron'}:raise ValueError('source-defined RNA preparation branches only')
    g=ProtocolGraph('TRIBE — '+branch,authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Source cells expressing selected RBP–ADAR catalytic-domain fusion; no universal RBP target specificity assigned',K.MOLECULAR,primary=True)
    current=op(g,'editing',cells,'Source in-vivo RNA A-to-I editing; S2 copper induction24h, neuronal expression context distinct',S.CHEMICAL_CONVERSION,reagent='source RBP–ADARcd expression, native RNA substrates',product='Selected inosine-bearing RNA, unedited/background RNA and original cell material; source inferred G calls are not physical RNA-G residues')
    if branch=='sorted_neuron':
        current=op(g,'manual_sort',current,'Source dissection/trituration and manual glass-micropipette sorting of fluorescent neurons',S.MAGIC,reagent='source Abruzzi2015 cell isolation procedure',reason='Source manual selection known; exact extraction/selection and molecular companion fates unreviewed. Fluorescence is not a sequencing barcode.')
    current=op(g,'rna_preparation',current,'Source '+('nascentRNA extraction' if branch=='s2_nascent' else 'RNA extraction for selected source population'),S.MAGIC,reagent='actual source extraction/predecessor recipe unreviewed',reason='Exact physical extraction/removal/recovery not supplied by a generic family recipe.')
    if branch=='s2_nascent':
        current=op(g,'rrna_removal',current,'Deplete ribosomal RNA with biotinylated oligos on streptavidin beads (Pennington 2013)',S.MAGIC,reagent='Pennington 2013 Methods: 950 pmol biotinylated rRNA oligos (PNAS Table S3, not on disk) on 0.6 ml MagneSphere beads; 2x SSC/10 mM EDTA, 68 °C 10 min, 25 °C 15 min, ice 2 h; supernatant and wash kept',reason='Pennington 2013 published Methods read 2026-12-22. The probe sequences are in PNAS SI Table S3, a separate file that is not on disk, so the hybridized molecules are not drawn.')
        for round_number in (1, 2):
            current = op(
                g, f'polya_depletion_{round_number}', current,
                f'Deplete poly(A) RNA with oligo(dT) beads, round {round_number}',
                S.MAGIC, reagent='Invitrogen Dynabeads Oligo(dT); historical instructions under review',
                product=f'Nascent RNA preparation retained after depletion round {round_number}',
                reason='The study specifies two successive rounds. The historical instructions and '
                       'molecular composition of the retained and excluded fractions remain open.',
            )
    if branch=='sorted_neuron':
        current = neuronal_library_input(g, current)
    kit=g.input('library_reagents','Source historical IlluminaTruSeq for S2 RNAseq' if branch!='sorted_neuron' else 'Historical TruSeq used by the cited neuronal RNA-seq preparation; exact manual pending',K.CONDITION)
    lib=g.product('library','Source RNA-derived sequencing library; exact primer/adapter/strand/end/workup geometry unassembled',K.LIBRARY)
    g.react('library_boundary','Opaque source library preparation continuation',S.MAGIC,((current,R.TEMPLATE),(kit,R.CONDITION)),(lib,),reason='Actual source named kit/predecessor only; no present-day workflow, source-selected recipe or new UMI/cell identifier imposed.')
    g.sequence(lib,SequencingPlan(acquisition='unspecified',limitation='AssociatedAM establishes RNAseq; exact source acquisition/run/primer geometry and final-VOR applicability unresolved.'))
    g.add_source_item(SourceItem('gated_procedures','Actual detailed Procedures and original oligo tables','https://pmc.ncbi.nlm.nih.gov/articles/instance/5027142/bin/NIHMS767511-supplement-Procedures.pdf'))
    g.cover_source_item(SourceCoverage('gated_procedures','not applicable',
        reason='Reviewed 2026-12-21: the published Cell Supplemental Experimental Procedures '
               '(https://ars.els-cdn.com/content/image/1-s2.0-S009286741630263X-mmc1.pdf) and Tables '
               'S1–S5 (mmc2–mmc6) replace this gated author-manuscript copy; they print no TRIBE '
               'RNA-seq library oligos (only separate HITS-CLIP linkers).'))
    g.add_source_item(SourceItem('pending_predecessors','Historical library and direct extraction/depletion/sorting predecessors','Published Methods cite Khodor 2011 (nascent RNA extraction; GEO GSE78065 also states the nascent libraries were prepared per Khodor 2011), Pennington 2013 (rRNA depletion; published article and SI read 2026-12-22, probe Table S3 not on disk), Abruzzi 2015 (read) and the standard TruSeq kit. Khodor 2011 remains unread.'))
    return g

PAGE_FILE = 'tribe.html'
CONTROL_SOURCE = "McMahon et al. Experimental Procedures and GEO GSE78065, S2 wild-type mRNA replicate 1"
CONTROL_RUN = "SRR3177674"
GENOME_RUN = "SRR3177714"


def protocol_graph():
    graph = ProtocolGraph("TRIBE — wild-type S2 RNA comparison",
                          authority=CONTROL_SOURCE, representation="published_instance")
    library = graph.input("wt_s2_library", "Wild-type S2 mRNA replicate 1",
                          K.LIBRARY, primary=True, source=CONTROL_SOURCE)
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1",),
        deposited_reads=(DepositedReadLayout(
            CONTROL_RUN, (("Read 1", 51),), "https://www.ncbi.nlm.nih.gov/sra/" + CONTROL_RUN,
        ),),
        limitation="The SRA record identifies a single archived HiSeq 2000 read of 51 bases. "
                   "The exact native adapter ends and index acquisition remain open.",
    ))
    graph.declare_reviewed_scope(("wt_s2_library",), CONTROL_SOURCE)
    graph.add_source_item(SourceItem(
        "wt_s2_library_preparation", "Native preparation for the wild-type RNA control",
        "The associated manuscript names TruSeq for the S2 RNA libraries. The selected "
        "library's complete molecule, historical kit edition and occupied primer sites remain open.",
    ))
    return graph


def render_page():
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["wt_s2_library"]
    read_length = dict(plan.deposited_reads[0].reads)["Read 1"]
    return '\n'.join((
        head("TRIBE"), '<main class="wrap"><h1>TRIBE</h1>',
        '<p><a href="01_tribe.html">Research notes</a></p>',
        '<p>The study interprets RNA-derived sequence calls against separate background controls. '
        'The example below is the archived wild-type <i>Drosophila</i> S2 mRNA replicate.</p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((read_spec("Read 1", read_length,
                                   "S2 transcript sequence used to assess RNA background calls.",
                                   "include"),), plan.limitation),
        info("In the edited RNA samples, inosine can yield a G call when reads are oriented "
             "to the RNA reference. The wild-type RNA comparison provides background, while a "
             "separate S2 genomic DNA library identifies inherited sequence differences."),
        '<details><summary>Independent S2 genomic DNA reference</summary>',
        '<p>GSM2065948 was deposited as a separate single-read HiSeq 2000 library. '
        'The archived read has 51 bases. It supplies a genomic baseline for evaluating '
        'RNA-oriented mismatch calls.</p>',
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/' + GENOME_RUN + '">Genomic DNA archive</a> · '
        '<a href="' + plan.deposited_reads[0].source_url + '">Wild-type RNA archive</a></p>',
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();x=EditedRNA('ACGA',frozenset({0}));first=x.copy_selected()
    c('physical RNA editing makes inosine, not guanosine',x.chemical_residues,('I','C','G','A'))
    c('selected firstDNA is complementary and RNA-oriented report contains G',(first,revcomp(first)),('TCGC','GCGA'))
    c('chemical marking preserves original RNA coordinates',len(x.chemical_residues),len(x.original))
    try:EditedRNA('ACGA',frozenset({1}));bad=False
    except ValueError:bad=True
    c('ADAR-selected A-to-I class cannot silently edit C as A',bad,True)
    c('all three source branches retain source/publication boundaries',all(graph_for_branch(b).publication_problems() for b in ('s2_rna','s2_nascent','sorted_neuron')),True)
    neurons=graph_for_branch('sorted_neuron')
    c('Neuronal kit preparation receives recovered cRNA',
      neurons.steps['library_boundary'].inputs[0].material, 'neuron_crna_recovery_kept')
    c('The T7 step is specific to the sorted-neuron preparation',
      'neuron_ivt' in graph_for_branch('s2_rna').steps, False)
    c('nascent polyA depletion is not a universal whole-S2 operation','polya_depletion' in graph_for_branch('s2_rna').steps,False)
    control = protocol_graph()
    c("Only the selected RNA archive is assigned to the RNA control graph",
      control.sequencing["wt_s2_library"].deposited_reads[0].accession, CONTROL_RUN)
    c("Historical library geometry remains a publication obligation",
      control.publication_problems(),
      ["authoritative source item 'wt_s2_library_preparation' is not accounted for"])
    c.report()
if __name__=='__main__':selftest()
