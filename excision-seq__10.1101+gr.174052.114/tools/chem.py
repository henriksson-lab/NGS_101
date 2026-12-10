"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      oligo, revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import TRUSEQ_READ1
from protocol_model import role, molecule
from protocol_views import render_annotations
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, InputRole as R,
                            MaterialKind as K, StepKind as S, SequencingPlan, SourceItem,
                            SourceClaim, SourceDiscrepancy)
from page import head, info
from pcr import PCRGeometry
from seqprimers import read_spec, read_spec_table

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def render_page():
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             read_spec_table((read_spec('Read 1', '31 deposited bases',
                                        'The 5′ alignment start places the former uracil one base '
                                        'upstream in read orientation. The reference shows this '
                                        'position as T.', 'include'),),
                             'Predigestion library, matched Genome Analyzer II run.'),
             read_spec_table((read_spec('Read 1', '51 deposited bases',
                                        'Aligned coverage measures recovered strands that survived '
                                        'digestion and still supported amplification. Read starts '
                                        'reflect fragmentation before digestion.', 'include'),),
                             'Post-digestion library, matched MiSeq run.'),
             info('The article lists MiSeq and HiSeq 2000 for the broader study. Instrument '
                  'cycles and native adapter and primer assignments remain open.')]
    for label, materials in RETAINED_ROUTES:
        start = g.materials[materials[0]]
        route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
        for material_id, caption in materials[1:]:
            output = g.materials[material_id]
            route.react(caption, output.state.rows(), name=output.label)
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(route)])
    parts.append('<details><summary>Matched archive records and published source scope</summary>')
    for branch, (run, _, instrument, _) in RUNS.items():
        parts.append(f'<p>{html.escape(branch)}: <a href="https://www.ncbi.nlm.nih.gov/sra/{run}">'
                     f'{run}</a>, single-end {instrument}.</p>')
    parts.extend([info(CAVEAT), f'<p>The <a href="{SUPPLEMENT}">publisher supplement</a> remains unread.</p>',
                  '</details>'])
    for label, terminal in PREVIEWS:
        parts.extend(['<details><summary>Full ' + html.escape(label.lower()) + '</summary>',
                      workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>'])
    parts.extend(['<details><summary>Observed article discrepancy and dissertation oligos</summary>',
                  render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
                  f'<p><a href="{DISSERTATION}">Bryan dissertation, Chapter 2, Table 2.2</a>. '
                  'The thesis names JH0801 and JH1140 for predigestion PCR, and JH1140 and JH1147 '
                  'for post-digestion PCR. Applicability to the exact published samples remains open.</p>'])
    parts.extend(oligo(name, (Segment(name, sequence),)) for name, sequence in YEAST_PCR_ORDERS)
    parts.extend(['</details>', '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('The actual Supplemental Methods remains a required source', g.publication_problems(),
      ["authoritative source item 'supplemental_methods' is not accounted for"])
    c('Predigestion and post-digestion keep independently matched deposited intervals',
      tuple(g.sequencing[terminal].deposited_reads[0].reads for _, terminal in PREVIEWS),
      ((('Read 1', 31),), (('Read 1', 51),)))
    state = g.materials['post_interrupted'].state
    c('The excised top strand is represented as separate pieces around the internal bases',
      tuple((key, strand.partner) for key, strand in state.strands.items() if 'broken' in key),
      (('left broken end', None), ('central broken piece', None), ('right broken end', None)))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c.report()

PAGE_FILE = 'excision-seq.html'
TITLE = 'Excision-seq — source-limited uracil pre/post-digestion branches'
NOTES = '01_excision-seq.html'
SOURCE = '<a href="https://doi.org/10.1101/gr.174052.114">Bryan et al. (2014)</a>; published PMC4158761, Results/Figure1 and Methods. Detailed Supplemental Methods remain uninspected.'
CAVEAT = 'Selected uracil branches only. UDG, abasic and gap classes are schematic source events without genomic coordinates, exact termini or conversion efficiency. Detailed Supplemental Methods, source-printed enzyme identity and complete library geometry remain unresolved. Broken DNA is not physically discarded simply because it cannot seed the represented PCR. UVDE/photolyase branches remain separate and unassembled.'
SUPPLEMENT = 'https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1'
DISSERTATION = 'https://digitalcollections.cuanschutz.edu/works/publication-dissertation/qspj9-4z387'
YEAST_PCR_ORDERS = (
    ('JH0801', 'CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT'),
    ('JH1140', 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'),
    ('JH1147', 'CAAGCAGAAGACGGCATACGAGATCGGTCGATGTGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'),
)
PREVIEWS = (('Predigestion uracil branch', 'pre_loaded'), ('Post-digestion uracil branch', 'post_loaded'))
RETAINED_ROUTES = (
    ('Predigestion maps the site next to a cut', (
        'pre_dna',
        ('gaps', 'Excise uracil and release a fragment between cuts'),
        ('pre_tailed', 'Repair the fragment ends and add opposing 3′ dA tails'),
        ('pre_ligated', 'Attach adapters to the ends created by excision'),
        ('pre_output', 'Amplify the representative adapter-bearing fragment'),
    )),
    ('Post-digestion measures strands that survive excision', (
        'post_polished',
        ('post_adapted', 'Attach adapters before removing uracil'),
        ('post_abasic', 'Excise the base and leave the abasic DNA backbone'),
        ('post_interrupted', 'Break the affected strand at the abasic sites'),
        ('post_output', 'Copy a strand that still links both adapter intervals'),
    )),
)
RUNS = {
    'pre': ('SRR1015389', 31, 'Genome Analyzer II', 'Insert beginning immediately downstream of removed uracil'),
    'post': ('SRR1015390', 51, 'MiSeq', 'Insert from a template that survives excision with both adapter intervals'),
}
PREPARATION_SOURCE = "Bryan et al. 2014, Figure 1A–B and Results"


def dissertation_adapter_contact(top_name, top, bottom_name, bottom, contact_nt):
    """Compare the preannealed duplex named in the dissertation."""
    paired_top = top[-1-contact_nt:-1]
    paired_bottom = bottom[:contact_nt]
    if paired_top != revcomp(paired_bottom) or top[-1] != 'T':
        raise ValueError('The dissertation adapter must support the indicated contact and 3′ T')
    scene = Scene()
    scene.strand('upper', (Segment('5′ exterior', top[:-1-contact_nt]),
                           Segment('upper pairing', paired_top), Segment('3′ terminal T', top[-1])),
                 label=top_name + ' with phosphorothioate bond before 3′ T')
    scene.anneal('lower', (Segment('lower pairing', paired_bottom),
                           Segment('3′ exterior', bottom[contact_nt:])),
                 to='upper', pair=('lower pairing', 'upper pairing'), unpaired=('3′ exterior',),
                 label=bottom_name, mod5='P')
    scene.overhang('upper', '3′ terminal T', polarity='3-prime', owner='adapter')
    return scene


def predigestion_gap_figure():
    """Selected paired interval after excision in Figure 1A."""
    scene = Scene()
    scene.strand('upper', [
        Segment('upstream retained A', 'A'),
        Segment('paired central A', 'A'),
        Segment('downstream retained A', 'A'),
    ], label='Upper DNA interval between gaps in Figure 1A')
    scene.anneal('lower', (Segment('retained central T', 'T'),), to='upper',
                 pair=('retained central T', 'paired central A'),
                 label='Retained opposite-strand base')
    scene.strand('other products', (role('Excised bases and molecules outside the selected interval'),),
                 label='Other material in the digest')
    return scene


def post_adapter_figure(*, adapted):
    scene = Scene()
    top = Segment('Figure 1B DNA with dU', 'UAAAU')
    bottom = Segment('Figure 1B intact complementary DNA', 'ATTTA')
    upper = [top]
    lower = [bottom]
    if adapted:
        upper = [Segment('Unassigned adapter interval', 'N', placeholder=True),
                 top, Segment('Opposite adapter interval', 'N', placeholder=True)]
        lower = [Segment('Opposite adapter interval on second strand', 'N', placeholder=True),
                 bottom, Segment('Adapter interval on second strand', 'N', placeholder=True)]
    scene.strand('upper', upper, label='5′ strand with deoxyuridine in the printed example')
    scene.anneal('lower', lower, to='upper', pair=(bottom.name, top.name),
                 unpaired=(lower[0].name, lower[-1].name) if adapted else (),
                 label='Complementary strand in the printed example')
    scene.note('upper', 'Illustrative duplex from Figure 1B. The view assigns no '
                        'exact termini or adapter sequence or length.')
    return scene


def post_digest_figure(abasic):
    """The intact selected strand from Figure 1B and co-present broken material."""
    scene = Scene()
    scene.strand('intact strand', list(abasic.strands['intact strand'].segs),
                 rev=True, label='Intact adapter-bearing strand in Figure 1B')
    left, _, middle, _, right = abasic.strands['abasic strand'].segs
    for key, part, label in (
        ('left broken end', left, 'Interrupted 5′ piece with one adapter interval'),
        ('central broken piece', middle, 'Illustrated internal bases on a separate broken piece'),
        ('right broken end', right, 'Interrupted 3′ piece with one adapter interval'),
    ):
        scene.strand(key, (part,), label=label)
    scene.strand('released products', (role('Excised base and gap products'),),
                 label='Independent reaction products')
    return scene


def copied_figure_interval(retained, label):
    """Draw the copied local interval while leaving the adapter geometry unspecified."""
    copied_interval = replace(retained, inferred=True)
    scene = Scene()
    scene.strand('bounded copy', [
        role('Copy end and extent unassigned'),
        copied_interval,
        role('Opposite copy end and extent unassigned'),
    ], label=label)
    opposite_interval, = complement_segments((copied_interval,))
    scene.anneal('bounded opposing copy', (opposite_interval,), to='bounded copy',
                 pair=(opposite_interval.name, copied_interval.name),
                 label='Complementary copy across the illustrated interval')
    return scene


@dataclass(frozen=True)
class ExcisionState:
    stage: str
    def __post_init__(self):
        if self.stage not in {'input','abasic'}:
            raise ValueError('unsupported Excision-seq state')
    def rows(self):
        if self.stage == 'input':
            return molecule('source uracil-containing DNA class', (role('genomic flank'),Segment('embedded deoxyuridine base symbol','U'),role('genomic flank'))).rows()
        return mixture(('abasic DNA', (role('genomic flank'),role('abasic DNA site; scaffold/end chemistry unassigned'),role('genomic flank'))),('excised nucleobase', (role('free uracil nucleobase; not a DNA polymer'),))).rows()


def protocol_graph():
    g = ProtocolGraph(TITLE,authority='Published PMC4158761 Results/Figure1 and Methods; detailed recipes deferred')
    pre = g.input('pre_dna', 'Genomic DNA for predigestion, uracil-containing budding yeast',
                  K.MOLECULAR, state=ExcisionState('input'), primary=True)
    post = g.input('post_dna', 'Genomic DNA for post-digestion, uracil-containing budding yeast',
                   K.MOLECULAR, state=ExcisionState('input'), primary=True)
    udg = g.input('udg','source UDG; full original conditions deferred',K.CATALYST)
    ap = g.product('abasic','UDG-treated DNA and released nucleobases',K.MOLECULAR,state=ExcisionState('abasic'))
    g.react('base_excision','Remove uracil nucleobase with UDG',S.DIGESTION,((pre,R.TEMPLATE),(udg,R.CATALYST)),(ap,))
    endo = g.input('gap_enzyme','main-text “T4 endonuclease IV”; exact source identity requires Supplemental Methods',K.CATALYST)
    gaps = g.product('gaps','Selected DNA fragment interval and co-present excision products',
                     K.MOLECULAR,state=predigestion_gap_figure())
    g.react('gap_creation','Source gap-producing enzyme treatment; preserve all physical products',S.DIGESTION,((ap,R.TEMPLATE),(endo,R.CATALYST)),(gaps,))
    repaired_region = gaps.state.strands['upper'].segs[1]
    repair = g.input("pre_repair_mix", "Predigestion end-repair reagents, stock unresolved", K.CATALYST)
    repaired = g.product("pre_repaired", "End-repaired fragment class", K.MOLECULAR,
                         state=Scene.duplex([repaired_region], label="Local repaired Figure 1A duplex"))
    g.react("pre_end_repair", "Repair the released duplex-fragment ends", S.END_REPAIR,
            ((gaps, R.TEMPLATE), (repair, R.CATALYST)), (repaired,), source=PREPARATION_SOURCE)
    tailing = g.input("pre_tail_mix", "Predigestion dA-tailing reagents, stock unresolved", K.CATALYST)
    tailed = g.product("pre_tailed", "dA-tailed duplex fragment class", K.MOLECULAR,
                       state=dA_tailed_scene(EndPreparedDuplex(
                           Construct([repaired_region]), five_prime_phosphates=(None, None),
                           three_prime_overhang="A")))
    g.react("pre_a_tail", "Add opposing 3′ dA overhangs", S.TAILING,
            ((repaired, R.TEMPLATE), (tailing, R.CATALYST)), (tailed,), source=PREPARATION_SOURCE)
    pre_adapter = g.input("pre_adapter", "Predigestion library adapters, complete stock unresolved",
                          K.ADAPTER, state=molecule("Predigestion adapter stock", (
                              role("Adapter strands and ligation-facing end unassigned"),)))
    pre_ligase = g.input("pre_ligase", "Predigestion ligase, identity unresolved", K.CATALYST)
    adapted_figure = Scene()
    adapted_figure.strand("selected strand", [
        role("Left attached adapter interval; pairing unassigned"), repaired_region,
        role("Right attached adapter interval; pairing unassigned"),
    ], label="Representative adapter-bearing Figure 1A fragment")
    adapted_figure.anneal("opposite strand", [
        role("Opposite right adapter interval; pairing unassigned"),
        Segment("Complementary Figure 1A base", "T"),
        role("Opposite left adapter interval; pairing unassigned"),
    ], to="selected strand",
        pair=("Complementary Figure 1A base", repaired_region.name),
        unpaired=("Opposite right adapter interval; pairing unassigned",
                  "Opposite left adapter interval; pairing unassigned"))
    pre_ligated = g.product("pre_ligated", "Predigestion adapter-bearing fragments",
                            K.MOLECULAR, state=adapted_figure, inferred=True)
    g.react("pre_ligate", "Ligate adapters to the end-prepared fragments", S.LIGATION,
            ((tailed, R.TEMPLATE), (pre_adapter, R.STRUCTURAL), (pre_ligase, R.CATALYST)),
            (pre_ligated,), source=PREPARATION_SOURCE,
            geometry=AdapterLigationGeometry.unavailable(
                "Figure 1A shows the receiving dA-tailed fragment class. Its 5′ end states, "
                "the study adapter-facing ends and the occupied junctions remain open.",
                tailed.state, pre_adapter.state))
    g.annotate(DetailView(
        'pre_ligate', 'INFERRED — dissertation predigestion yeast adapter contact',
        'Chapter 2 names a preannealed pair from Table 2.2. The shown terminal T follows '
        'from the printed oligo orders. This is a comparison for the yeast preparation.',
        dissertation_adapter_contact('JH0807', TRUSEQ_READ1 + 'ACTGT', 'JH0808',
                                      'CAGTAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG', 18)))
    pre_recipe = g.input('pre_recipe','Predigestion PCR and library workup, stocks unresolved',K.CONDITION)
    retained_example = next(part for part in pre_ligated.state.strands['selected strand'].segs
                            if part.name == repaired_region.name)
    copied_interval = copied_figure_interval(retained_example,
                                             'INFERRED — copied predigestion Figure 1A interval')
    copied_interval.strand('carryover', (role('Possible nonamplified DNA and reaction components'),),
                           label='Physical workup after amplification unassigned')
    pre_library = g.product('pre_output', 'Source predigestion library and possible carryover',
                            K.LIBRARY, state=copied_interval, inferred=True)
    pre_forward = g.input('pre_pcr_forward', 'Forward amplification primer role, sequence unresolved', K.OLIGO)
    pre_reverse = g.input('pre_pcr_reverse', 'Reverse amplification primer role, sequence unresolved', K.OLIGO)
    pre_polymerase = g.input('pre_pcr_polymerase', 'Source PCR polymerase, identity unresolved', K.CATALYST)
    g.react('pre_library_boundary', 'Amplify the predigestion library', S.PCR,
            ((pre_ligated, R.TEMPLATE), (pre_forward, R.STRUCTURAL), (pre_reverse, R.STRUCTURAL),
             (pre_polymerase, R.CATALYST), (pre_recipe, R.CONDITION)),
            (pre_library,), geometry=PCRGeometry.unavailable(
                pre_ligated.state, reason='Figure 1A reports amplification after adapter ligation. Actual PCR contacts and the physical workup await Supplemental Methods.'))
    shear = g.input('shear_condition','source mechanical shearing; detailed settings deferred',K.CONDITION)
    sheared = g.product('sheared','mechanically sheared post-digestion input',K.MOLECULAR,state=post.state)
    g.react('shear','Shear before adapter preparation in post-digestion route',S.FRAGMENTATION,((post,R.TEMPLATE),(shear,R.CONDITION)),(sheared,))
    polish_source = PREPARATION_SOURCE + '; Fig. 1B and Results, development of Excision-seq'
    post_repair = g.input("post_polish_mix", "Post-digestion end-polishing reagents, stock unresolved",
                          K.CATALYST, source=polish_source)
    polished = g.product("post_polished", "End-polished fragments before ligation", K.MOLECULAR,
                         state=post_adapter_figure(adapted=False))
    g.react("post_end_repair", "Polish the sheared fragment ends", S.END_REPAIR,
            ((sheared, R.TEMPLATE), (post_repair, R.CATALYST)), (polished,), source=polish_source)
    post_adapter = g.input("post_adapter", "Post-digestion branch library adapters, stock unresolved",
                           K.ADAPTER, state=molecule("Post-digestion adapter stock", (
                               role("Adapter strands and ligation-facing end unassigned"),)))
    post_ligase = g.input("post_ligase", "Post-digestion branch ligase, identity unresolved", K.CATALYST)
    adapted = g.product('post_adapted','source adapter-bearing fragments before enzyme selection',K.MOLECULAR,state=post_adapter_figure(adapted=True))
    g.react('post_adapter_boundary','Ligate adapters before post-digestion selection',S.LIGATION,
            ((polished,R.TEMPLATE),(post_adapter,R.STRUCTURAL),(post_ligase,R.CATALYST)),
            (adapted,),source=PREPARATION_SOURCE,
            geometry=AdapterLigationGeometry.unavailable(
                "Figure 1B shows ligation after polishing. Complete substrate "
                "termini and adapter ends remain unresolved.", polished.state, post_adapter.state))
    g.annotate(DetailView(
        'post_adapter_boundary', 'INFERRED — dissertation post-digestion yeast adapter contact',
        'Chapter 2 names this pair before size selection and enzyme digestion. The shown '
        'terminal T follows from the printed oligo orders. Study-native assignment remains open.',
        dissertation_adapter_contact('JH0804', TRUSEQ_READ1, 'JH1139',
                                      'GATCGGAAGAGCACACGTCT', 12)))
    abasic_view = Scene()
    abasic_view.strand('intact strand', list(adapted.state.strands['lower'].segs), rev=True,
                       label='Undamaged adapter-bearing opposite strand')
    left_adapter, figure_insert, right_adapter = adapted.state.strands['upper'].segs
    left, intact_bases, right = figure_insert.top.split("U")
    if left or right:
        raise ValueError("Figure 1B local uracils must flank the displayed intact interval")
    abasic_view.strand('abasic strand',
                       (left_adapter, role('Abasic site after UDG'),
                        Segment('Retained Figure 1B bases between the lesions', intact_bases),
                        role('Opposite abasic site after UDG'), right_adapter),
                       label='Abasic strand; continuous until excision')
    abasic_view.strand('released nucleobases', (role('Free uracil'),))
    post_abasic = g.product('post_abasic', 'Adapter-bearing DNA after uracil base excision',
                            K.MOLECULAR, state=abasic_view)
    g.react('post_base_excision', 'Reference UDG excision on the adapter-bearing DNA',
            S.DIGESTION, ((adapted,R.TEMPLATE),(udg,R.CATALYST)), (post_abasic,),
            source=PREPARATION_SOURCE)
    interrupted = g.product('post_interrupted','Intact and excision-interrupted DNA coexist',
                            K.MOLECULAR,state=post_digest_figure(post_abasic.state))
    g.react('post_digest', 'Reference interruption of strands at abasic sites', S.DIGESTION,
            ((post_abasic,R.TEMPLATE),(endo,R.CATALYST)), (interrupted,), source=PREPARATION_SOURCE)
    g.annotate(DetailView(
        'post_digest', 'Digestion occurs on DNA that already carries adapters',
        'Figure 1B uses adapter-bearing DNA for excision. This makes an intact strand '
        'with both adapter intervals a possible PCR template after excision, while a '
        'cut strand loses continuity between its two adapter intervals.',
        interrupted.state))
    amplification = g.input('post_pcr_recipe','source PCR and library workup, exact primers/conditions unassembled',K.CONDITION)
    retained = interrupted.state.strands['intact strand'].segs[1]
    post_product = copied_figure_interval(
        retained, 'INFERRED — product if the intact strand can seed amplification',
    )
    for key, strand in interrupted.state.strands.items():
        post_product.strand(key, strand.segs, rev=strand.rev,
                            label='Possible carryover: ' + strand.label)
    post_library = g.product('post_output','Amplicons from intact strands plus unassigned physical carryover',
                             K.LIBRARY,state=post_product)
    post_forward = g.input('post_pcr_forward', 'Forward amplification primer role, sequence unresolved', K.OLIGO)
    post_reverse = g.input('post_pcr_reverse', 'Reverse amplification primer role, sequence unresolved', K.OLIGO)
    post_polymerase = g.input('post_pcr_polymerase', 'Source PCR polymerase, identity unresolved', K.CATALYST)
    g.react('post_pcr_boundary', 'INFERRED — copy of an intact strand that can seed amplification', S.PCR,
            ((interrupted, R.TEMPLATE), (post_forward, R.STRUCTURAL), (post_reverse, R.STRUCTURAL),
             (post_polymerase, R.CATALYST), (amplification, R.CONDITION)),
            (post_library,), geometry=PCRGeometry.unavailable(
                interrupted.state, reason='Figure 1B depicts amplification from intact templates. Exact primer contacts and physical workup await Supplemental Methods. Broken DNA remains co-present.'))
    for branch, product in (('pre', pre_library), ('post', post_library)):
        run, length, instrument, _ = RUNS[branch]
        acquisition_source = f'Published Excision-seq analysis and linked NCBI run {run}'
        platform = g.input(branch + '_instrument', 'Illumina ' + instrument, K.CONDITION,
                           source=acquisition_source)
        loaded = g.product(branch + '_loaded', 'Reported library at instrument acquisition',
                           K.LIBRARY, state=product.state, inferred=True)
        g.react(branch + '_submit_library', 'INFERRED handoff — submit the branch library for sequencing',
                S.GENERIC, ((product, R.TEMPLATE), (platform, R.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((platform.id, branch + '_submit_library', loaded.id), acquisition_source)
        if branch == 'pre':
            g.annotate(SourceDiscrepancy(
                platform.id, 'The article and selected predigestion archive name different instruments',
                (SourceClaim('Published Methods, Excision-seq library methods', 'Illumina MiSeq or HiSeq 2000'),
                 SourceClaim('Archive SRR1015389, selected yeast predigestion',
                             'Illumina Genome Analyzer II')),
                'Show the archive instrument on the selected predigestion handoff.',
                'The archive record identifies this specific yeast library.',
                'The relationship to the broader Methods instrument statement remains open.',
                slot=AnnotationSlot.AFTER_WORKFLOW,
            ))
        g.sequence(loaded, SequencingPlan(
            acquired_roles=('Read 1',),
            read_uses={'Read 1': 'include'},
            deposited_reads=(DepositedReadLayout(run, (('Read 1', length),),
                                                  f'https://www.ncbi.nlm.nih.gov/sra/{run}'),),
            limitation=f'Single-end Illumina {instrument} in archive run {run}. '
                       'Workup between amplification and acquisition, instrument cycles, and '
                       'primer/index geometry remain open.',
        ))
    g.declare_reviewed_scope(('pre_dna','post_dna','pre_output','post_output','udg','base_excision','gap_enzyme','gap_creation','pre_recipe','pre_library_boundary','shear_condition','shear','post_adapter_boundary','post_base_excision','post_digest','post_pcr_recipe','post_pcr_boundary'),g.authority)
    g.declare_reviewed_scope(('pre_pcr_forward', 'pre_pcr_reverse', 'pre_pcr_polymerase',
                              'post_pcr_forward', 'post_pcr_reverse', 'post_pcr_polymerase'), g.authority)
    g.declare_reviewed_scope(('pre_repair_mix', 'pre_repaired', 'pre_end_repair',
                              'pre_tail_mix', 'pre_tailed', 'pre_a_tail', 'pre_adapter',
                              'pre_ligase', 'pre_ligated', 'pre_ligate', 'post_polish_mix',
                              'post_polished', 'post_end_repair', 'post_adapter', 'post_ligase'),
                             PREPARATION_SOURCE)
    g.add_source_item(SourceItem('supplemental_methods','Detailed published Supplemental Methods and oligonucleotides','Main Methods explicitly assigns recipes and oligos to the published source at '
                                  + SUPPLEMENT + '. The current publisher and legacy Genome Research routes '
                                  'did not return the supplement. The archived PMC zip contains only main figures. '
                                  'The supplement’s yeast library recipes must be checked '
                                  'before assigning enzyme identity or the primer contacts.'))
    return g
