"""Source-owned CPD-seq A1 library preparation."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      duplex_rows, feature, oligo, panel, revcomp, workflow_panel)
from protocol_model import role, molecule
from protocol_handoff import declare_input_origin
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SourceCoverage, SequencingPlan
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from page import head, info
from protocol_views import PlanLimitationSection, WorkflowSection, assemble_page
import seqprimers as sp

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', template.kind, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out


def retained_route(graph, library_rows):
    states = graph.materials
    route = Workflow(MolecularState("Fragmented yeast genomic DNA",
                                    tuple(states["fragment_clean"].state.rows())),
                     track_graph=False)
    route.react("Install trP1 and block pre-existing free 3′ ends",
                states["blocked"].state.rows(), name="Background ends blocked with ddA",
                note="Pre-existing free 3′ hydroxyls are capped before lesion cleavage. "
                     "Incomplete blocking can contribute background.")
    route.react("Make a new ligatable end at a lesion",
                states["hydroxyl"].state.rows(), name="Lesion-associated 3′ hydroxyl",
                note="T4 endonuclease V incision and APE1 treatment expose a 3′ hydroxyl "
                     "at the lesion boundary.")
    route.react("Attach A1 and recover the tagged genomic strand",
                states["released"].state.rows(), name="Recovered nonbiotin strand with A1 barcode",
                note="A1-top joins the lesion-associated end. Streptavidin captures the biotinylated "
                     "splint, and alkali releases the tagged genomic strand.")
    route.react("Copy and amplify the A1 library",
                library_rows, name="A1 library contribution to the Ion Proton pool",
                note="Primer A initiates copying. The recovered amplicons retain the inline "
                     "sample code when pooled with independently barcoded libraries.")
    return workflow_panel(route, cls="long")


def render_page():
    import html
    g = protocol_graph().require_publishable()
    ion_reference = sp.SeqPrimer(
        'Read 1', 'Ion Proton standard-primer reference', PRIMER_A,
        'Life Technologies US20190048335A1, Example 1, SEQ ID 7',
    )
    plan = g.sequencing["loaded_library"]
    contact = sp.locate(plan.library, ion_reference, min_anneal=len(PRIMER_A))
    if contact is None:
        raise ValueError('The Ion Proton reference primer must fully pair with the selected library')
    library_rows = duplex_rows(
        plan.library, label="A1 library",
        unpaired=tuple(segment.name + "'" for segment in plan.library if segment.is_role_token()),
    )
    return assemble_page(g, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + html.escape(TITLE) + '</h1>',
        '<p>Map cyclobutane pyrimidine dimers in yeast DNA by sequencing fragments '
        'that acquire an adapter at a lesion-associated cut.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec(role, plan.read_lengths.get(role), 'Inline sample identifier and genomic DNA',
                         plan.read_uses[role]) for role in plan.acquired_roles
        ]),
        panel(library_rows,
              caption="Derived A1 amplicon; independently prepared A2 and A3 libraries supply alternate sample codes"),
        '<p>The inline barcode identifies the sample. After trimming it, the analysis maps '
        'the genomic read and calls a candidate CPD at the dinucleotide immediately adjacent to '
        'the read’s 5′ end on the opposite strand. Background ends and cleavage offsets can '
        'also generate reads. The exact Ion Proton read length and loaded primer remain open.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(g, library_rows),
        '<details><summary>Full lesion-end preparation, strand recovery and pooling</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>Conditional Ion Proton primer contact</summary>',
        sp.diagram(plan.library, (ion_reference,), caption='INFERRED — Ion Proton primer compatibility'),
        info(f'The conditional primer contact reads {len(A1_FIXED.top)} fixed bases before the '
             f'{len(A1_CODE)}-base A1 sample code and genomic insert. Native primer loading and '
             'trimming remain unassigned.'),
        '</details>',
        '<details><summary>A1 source scope, end geometry and background</summary>',
        info(SOURCE), PlanLimitationSection('loaded_library'), info(CAVEAT), '</details>',
        '<details><summary>Source oligo orders</summary>', *oligos(), '</details>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        '</main>'), collapse_detail_views=True)

PAGE_FILE = 'cpd-seq.html'
TITLE = 'CPD-seq — lesion-derived 3-prime ends with nonbiotin strand release'
NOTES = '01_cpd-seq.html'
SOURCE = '<a href="https://doi.org/10.1073/pnas.1606667113">Mao et al. (2016)</a>; published PMC4987812 main and inline SI Methods/Figures1,S1.'
CAVEAT = 'A1 reagent branch represented; the source also uses A2/A3 sample codes. Source oligos are independent local declarations. The source sequencing primer and exact Ion run configuration are unassigned. The A1 sample-code interval and amplicon are derived from the printed oligos; the genomic insert and intermediate endoV chemistry remain symbolic. Background unblocked ends and APE1-related off-target/offset signals are not assumed absent. Lesion-bearing/template strands and debris remain until source-described separation; alkali releases the nonbiotin strand.'
READOUT = 'The source reports Ion Proton reads with inline sample barcodes. Exact read length, run primer, barcode cycles and separate index acquisition remain unassigned. Infer CPD dinucleotide adjacent to mapped read5-prime end on the opposite strand. Demultiplexing and nondipyrimidine/pUC19 filtering are computational, not physical DNA loss.'
TRP1_TOP = 'CCTCTCTATGGGCAGTCGGTGATT'
TRP1_BOTTOM = 'ATCACCGACTGCCCATAGAGAGGC'
A1_TOP = 'ATCCTCTTCTGAGTCGGAGACACGCAGGGATGAGATGGC'
A1_BOTTOM = 'CCATCTCATCCCTGCGTGTCTCCGACTCAGAAGAGGATNNNNNN'
PEER_ADAPTERS = (
    ('A2', 'ATCACGAACTGAGTCGGAGACACGCAGGGATGAGATGGC'),
    ('A3', 'ATCTCAGGCTGAGTCGGAGACACGCAGGGATGAGATGGC'),
)
PRIMER_A = 'CCATCTCATCCCTGCGTGTCTCCGAC'
PRIMER_TRP1 = 'CCTCTCTATGGGCAGTCGGTGATT'
SAMPLE = feature('cpd_a1_sample', 'sample_index', 'fixed')
A1_CODE = revcomp(A1_BOTTOM[-14:-6])
A1_COPY_SITE = revcomp(PRIMER_A)
A1_COPY_END = A1_TOP.index(A1_COPY_SITE) + len(A1_COPY_SITE)
A1_FIXED = Segment('A1 sequence between code and primer-A site',
                   A1_TOP[len(A1_CODE):A1_COPY_END - len(A1_COPY_SITE)])
LIBRARY = Construct([
    Segment('trP1 forward end', TRP1_TOP),
    role('yeast genomic insert'),
    Segment('A1 sample code', A1_CODE, feature=SAMPLE),
    A1_FIXED,
    Segment('A1 primer-A site', A1_COPY_SITE),
], name='A1 library amplicon')
RELEASED_TEMPLATE = (*LIBRARY.segments, Segment('terminal dideoxy C outside primer-A footprint',
                                                A1_TOP[A1_COPY_END:]))
SOURCE_OLIGO_EXCEPTIONS = {'trp1_top': 'Source inline SI1289 prints the final T after the English word phosphorothioate, which the general parser does not rejoin. Local source test checks the complete original wording and terminal T; source oligo is not changed.'}
def oligos():
    return [oligo('trP1 top', [Segment('trP1 top',TRP1_TOP)],three='; final linkage phosphorothioate-3′'),
            oligo('trP1 bottom',[Segment('trP1 bottom',TRP1_BOTTOM)],five='5′-phosphate-',three='-dideoxy-3′'),
            oligo('A1 top',[Segment('A1 top',A1_TOP)],five='5′-phosphate-',three='-dideoxy-3′'),
            oligo('A1 bottom',[Segment('A1 bottom',A1_BOTTOM)],five='5′-biotin-',three='-C3 phosphoramidite-3′'),
            oligo('Primer A',[Segment('Primer A',PRIMER_A)]),oligo('Primer trP1',[Segment('Primer trP1',PRIMER_TRP1)])]
def trp1_duplex(top: Scene, bottom: Scene) -> Scene:
    top_oligo = top.strands["oligo"]
    bottom_oligo = bottom.strands["oligo"]
    sequence = top_oligo.segs[0].top
    opposite = bottom_oligo.segs[0].top
    core, tail = Segment("trP1 core", sequence[:-1]), Segment("trP1 T", sequence[-1])
    complement = Segment("trP1 bottom core", opposite[:-1])
    blocked = Segment("trP1 terminal C", opposite[-1])
    scene = Scene()
    scene.strand("top", [core, tail], label="trP1 top; terminal phosphorothioate")
    scene.anneal("bottom", [complement, blocked], to="top",
                 pair=(complement.name, core.name), unpaired=(blocked.name,),
                 label="trP1 bottom", mod5=bottom_oligo.mod5, mod3=bottom_oligo.mod3)
    scene.overhang("top", tail.name, polarity="3-prime", owner="adapter")
    return scene


def trp1_joined_end(recipient: Scene, adapter: Scene) -> Scene:
    """Track one selected fragment end and both supplied adaptor strands."""
    top = recipient.strands["top"]
    bottom = recipient.strands["bottom"]
    donor_top = adapter.strands["top"]
    donor_bottom = adapter.strands["bottom"]
    scene = Scene()
    scene.strand("parent", [*donor_top.segs, *top.segs], mod5=donor_top.mod5,
                 label="INFERRED — adapter-to-genome strand")
    scene.anneal("opposite", [*bottom.segs, *donor_bottom.segs], to="parent",
                 pair=(donor_bottom.segs[0].name, donor_top.segs[0].name),
                 mod5=bottom.mod5, mod3=donor_bottom.mod3,
                 unpaired=(donor_bottom.segs[-1].name,),
                 label="INFERRED — genome-to-adapter strand")
    scene.junction("parent", donor_top.segs[-1].name, top.segs[0].name)
    scene.junction("opposite", bottom.segs[-1].name, donor_bottom.segs[0].name)
    scene.overhang("parent", top.segs[-1].name, polarity="3-prime",
                   owner="substrate", text="Untouched distal dA in this one-end view")
    scene.note("parent", "The source phosphorothioate bond remains immediately before the adapter T.")
    return scene


def a1_ligation_geometry(substrate=None):
    scene = Scene()
    core = Segment('A1 pairing core', A1_TOP[:A1_COPY_END])
    terminal = RELEASED_TEMPLATE[-1]
    splint = Segment('random hexamer splint', A1_BOTTOM[-6:])
    bottom_core = Segment('A1 bottom pairing core', A1_BOTTOM[:-6])
    scene.strand('top', [core, terminal], label='A1-top', mod5='phosphate', mod3='dideoxy')
    scene.anneal('bottom', [bottom_core, splint], to='top',
                 pair=(bottom_core.name, core.name), label='A1-bottom',
                 mod5='biotin', mod3='C3 spacer')
    scene.ligation_end('bottom', splint.name, kind='splinted', polarity='3-prime',
                       text='N6 splint for a genomic 3′ end')
    return AdapterLigationGeometry.known(
        'splinted', *((scene, substrate) if substrate is not None else (scene,)),
        statement='A1-bottom supplies the 3′ N6 splint. A1-top supplies the 5′ '
                  'phosphate ligated to the lesion-derived genomic 3′ hydroxyl.')


def reagent(label,seq,*,mod5='',mod3=''):
    sc=Scene();sc.strand('oligo',[Segment(label,seq)],label=label,mod5=mod5,mod3=mod3);return sc
@dataclass(frozen=True)
class LesionState:
    stage: str
    def __post_init__(self):
        if self.stage not in {'input','a_tail','blocked','endoV','ape1','sap','denatured','ligated','captured','released','copied','library'}:
            raise ValueError('unknown CPD preparation stage')
    def rows(self):
        sc=Scene()
        if self.stage in {'released','copied','library'}:
            if self.stage=='released':
                sc.strand('template', RELEASED_TEMPLATE, mod3='dideoxy',
                          label='NaOH-released nonbiotin DNA template')
                sc.junction('template', LIBRARY.segments[1].name, LIBRARY.segments[2].name,
                            'Retained lesion-derived genomic/A1-top bond')
                sc.strand('other_released',[role('possible other nonbiotin DNA released with the selected class; chemistry and recovery unassigned')],label='other physical released DNA, not assumed absent')
            else:
                sc.strand('library', LIBRARY.segments,
                          label='Primer-derived A1 amplicon reference' if self.stage == 'library'
                          else 'A1 duplex interval copied from the released template')
                bottom = complement_segments(LIBRARY.segments)
                sc.anneal('daughter', bottom, to='library',
                          pair=(bottom[-1].name, LIBRARY.segments[0].name),
                          unpaired=tuple(segment.name for segment in bottom if segment.placeholder))
                sc.strand('templates', RELEASED_TEMPLATE, label='Original template population; recovery unquantified')
            return sc.rows()
        descriptions={'input':'source UV-damaged genomic DNA; actual CPD coordinates/sequence unknown','a_tail':'source end-repaired 3-prime-A-tailed genomic DNA','blocked':'trP1-bearing DNA; pre-existing free3-prime ends TdT/ddA-blocked, incomplete blocking possible','ape1':'source APE1-generated free3-prime-OH immediately upstream of lesion','sap':'new source3-prime-OH with genomic5-prime phosphate removed by SAP','denatured':'separated DNA strands; source new3-prime-OH retained','ligated':'nonbiotin genomic strand covalently joined at new3-prime-OH to A1-top5-prime phosphate','captured':'A1-top/genomic strand associated with biotin-A1-bottom on streptavidin'}
        if self.stage == 'endoV':
            sc.strand('genomic', [role('genomic DNA upstream of the lesion')],
                      mod3='α,β-unsaturated aldehyde',
                      label='INFERRED — expected upstream β-elimination product')
            sc.strand('downstream', [role('genomic DNA downstream of incision')],
                      mod5='phosphate', label='INFERRED — expected downstream end')
            sc.note('genomic', 'The aldehyde end is distinct from the ligatable 3′ hydroxyl after APE1.')
        elif self.stage in {'ligated', 'captured'}:
            sc.strand('genomic', RELEASED_TEMPLATE, mod3='dideoxy',
                      label='Selected ligated genomic strand')
            sc.junction('genomic', LIBRARY.segments[1].name, LIBRARY.segments[2].name,
                        'lesion-derived 3′ end joined to A1-top')
        else:
            sc.strand('genomic', [role(descriptions[self.stage])], label='source genomic DNA class')
        if self.stage in {'endoV','ape1','sap','denatured','ligated','captured'}:
            sc.strand('other_dna',[role('other original DNA strands/lesion-derived products; chemical details and recovery unassigned')],label='other physical DNA classes remain')
        if self.stage in {'ligated','captured'}:
            # The blocked terminal C extends beyond the source A1-bottom pairing.
            bottom = complement_segments(RELEASED_TEMPLATE[2:-1])
            splint = Segment('A1-bottom random hexamer', A1_BOTTOM[-6:], placeholder=True)
            if ''.join(part.top for part in bottom) + splint.top != A1_BOTTOM:
                raise ValueError('A1-bottom paired region must reproduce the published order')
            sc.anneal('biotin', [*bottom, splint], to='genomic',
                      pair=(bottom[0].name, RELEASED_TEMPLATE[-2].name),
                      label='Separate biotinylated A1-bottom splint',
                      mod5='biotin', mod3='C3 spacer', unpaired=(splint.name,))
        sc.note('genomic','Stage history only; no complete conversion, global cut prediction, product yield or precise genomic coordinates asserted.')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Published PMC4987812 SI Methods1289–1297 and main FigureS1; selected A1 branch')
    extraction_source = 'Mao et al. 2016, published SI Materials and Methods, UV Irradiation and Yeast Genomic DNA Isolation'
    dna = g.input('dna', 'Purified yeast genomic DNA after source cell exposure and extraction',
                  K.MOLECULAR, state=LesionState('input'), primary=True, source=extraction_source)
    declare_input_origin(
        g, dna, title='Mao et al. 2016, published Supporting Information',
        url='https://doi.org/10.1073/pnas.1606667113',
        stage='Recovered Saccharomyces genomic DNA before library sonication',
        source=extraction_source,
        limitation='The published library path uses DNA recovered after final extraction and '
                   'ethanol precipitation. Native sequence and lesion occupancy remain unassigned. '
                   'Purified DNA irradiated in vitro is a separate source control.')
    sonic=g.input('sonication','Bioruptor300,15cycles30sON/OFF; near400bp',K.CONDITION)
    cut=g.product('sonicated','fragmented genomic DNA',K.MOLECULAR,state=dna.state)
    g.react('shear','Sonicate genomic DNA',S.FRAGMENTATION,((dna,R.TEMPLATE),(sonic,R.CONDITION)),(cut,))
    clean=cleanup(g,'fragment_clean','Ethanol precipitation and1.2xAMPure selection',cut,cut.state)
    repair=g.input('end_modules','NEBNext End Repair and dA-Tailing Modules; exact internal recipe deferred',K.CATALYST)
    tailed=g.product('tailed','source end-repaired and A-tailed DNA',K.MOLECULAR,state=dA_tailed_scene(EndPreparedDuplex(
     Construct([Segment("Genomic duplex interval", "N" * 12, placeholder=True,
                        note="Display width only; genomic sequence and length vary")]),
     five_prime_phosphate=True)))
    g.react('end_processing','Source sequential end repair and dA tailing',S.END_REPAIR,((clean,R.TEMPLATE),(repair,R.CATALYST)),(tailed,))
    top=g.input('trp1_top','source trP1-top; terminal phosphorothioate-T',K.OLIGO,state=reagent('trP1 top',TRP1_TOP,mod3='terminal phosphorothioate linkage'))
    bottom=g.input('trp1_bottom','source5-phosphate/trP1-bottom3-dideoxy oligo',K.OLIGO,state=reagent('trP1 bottom',TRP1_BOTTOM,mod5='phosphate',mod3='dideoxy'))
    duplex = g.product('trp1_duplex', 'Source trP1 duplex adapter', K.ADAPTER,
                       state=trp1_duplex(top.state, bottom.state), inferred=True)
    g.react('assemble_trp1', 'Represent pairing of the two supplied trP1 oligos', S.HYBRIDIZATION,
            ((top,R.TEMPLATE),(bottom,R.STRUCTURAL)), (duplex,))
    lig1=g.input('lig1','NEBNext Quick Ligation,16C16h',K.CATALYST)
    adapted=g.product('trp1_ligated','INFERRED — trP1-bearing source DNA',K.MOLECULAR,
                      state=trp1_joined_end(tailed.state, duplex.state), inferred=True)
    geometry=AdapterLigationGeometry.known(
        'cohesive', duplex.state, tailed.state,
        contact_pairs=((duplex.state.overhangs[0], tailed.state.overhangs[1]),),
        statement='Source trP1 duplex has a single 3′T overhang and a facing 5′ phosphate. '
                  'The retained genomic 3′dA pairs here; the blocked distal adapter C remains unpaired.')
    g.react('ligate_trp1','Ligate source trP1 adapter',S.LIGATION,
            ((tailed,R.TEMPLATE),(duplex,R.STRUCTURAL),(lig1,R.CATALYST)),(adapted,),geometry=geometry)
    ready=cleanup(g,'trp1_clean','AMPure cleanup after trP1 ligation',adapted,adapted.state)
    tdt=g.input('tdt','Source TdT enzyme,37C2h; supply packaging unassigned',K.CATALYST)
    ddatp=g.input('ddatp','Source dideoxyATP molecular substrate for end blocking; dose/stock packaging unassigned',K.MOLECULAR)
    blocked=g.product('blocked','pre-existing free3-prime ends blocked with ddA; physical DNA retained',K.MOLECULAR,state=LesionState('blocked'))
    g.react('block_old_ends','TdT/ddATP block pre-existing free3-prime ends',S.TAILING,((ready,R.TEMPLATE),(tdt,R.CATALYST),(ddatp,R.STRUCTURAL)),(blocked,))
    clean=cleanup(g,'block_clean','AMPure cleanup after TdT/ddATP',blocked,blocked.state)
    endov=g.input('endov','30U T4endoV,37C2h',K.CATALYST)
    cleaved=g.product('endov_cut','lesion-associated breaks and other DNA retained',K.MOLECULAR,state=LesionState('endoV'))
    g.react('endov_digest','INFERRED ends — T4 endonuclease V incises the lesion-bearing strand',
            S.DIGESTION,((clean,R.TEMPLATE),(endov,R.CATALYST)),(cleaved,),
            source='Mao et al. CPD-seq Methods and T4 endonuclease V β-elimination literature')
    clean=cleanup(g,'endov_clean','Source purification after T4endoV',cleaved,cleaved.state)
    ape=g.input('ape1','15U APE1,37C1.5h',K.CATALYST)
    hydroxyl=g.product('hydroxyl','new source ligatable3-prime-OH upstream of lesion',K.MOLECULAR,state=LesionState('ape1'))
    g.react('make_3oh','APE1 generates ligatable lesion-associated3-prime-OH',S.DIGESTION,((clean,R.TEMPLATE),(ape,R.CATALYST)),(hydroxyl,))
    clean=cleanup(g,'ape_clean','Source purification after APE1',hydroxyl,hydroxyl.state)
    sap=g.input('sap','5U shrimp alkaline phosphatase,37C1h',K.CATALYST)
    dephos=g.product('dephosphorylated','source genomic5-prime phosphate removed; new3-prime-OH retained',K.MOLECULAR,state=LesionState('sap'))
    g.react('dephosphorylate','Remove genomic5-prime phosphates',S.DEPHOSPHORYLATION,((clean,R.TEMPLATE),(sap,R.CATALYST)),(dephos,))
    stop=g.input('sap_heat','65C15min phosphatase inactivation',K.CONDITION)
    stopped=g.product('sap_stopped','DNA plus inactivated SAP until purification',K.MOLECULAR,state=dephos.state)
    g.react('stop_sap','Heat-inactivate SAP',S.THERMAL_TREATMENT,((dephos,R.TEMPLATE),(stop,R.CONDITION)),(stopped,))
    clean=cleanup(g,'sap_clean','Source purification after SAP heat treatment',stopped,stopped.state)
    heat=g.input('denaturation','95C5min; immediately ice',K.CONDITION)
    exposed = Scene()
    exposed.strand('upstream DNA', [role('lesion-derived DNA upstream of incision')],
                   mod3='OH', label='Representative retained strand with a new 3′ hydroxyl')
    exposed.ligation_end('upstream DNA', 'lesion-derived DNA upstream of incision',
                         kind='splinted', polarity='3-prime', owner='substrate')
    exposed.strand('other DNA', [role('Other separated genomic DNA')],
                   label='Remaining strand classes in the same preparation')
    separated=g.product('separated','denatured DNA strands retained',K.MOLECULAR,state=exposed)
    g.react('denature','Denature before source A-adapter ligation',S.THERMAL_TREATMENT,((clean,R.TEMPLATE),(heat,R.CONDITION)),(separated,))
    atop=g.input('a1_top','source A1-top5-phosphate/3-dideoxy',K.OLIGO,state=reagent('A1 top',A1_TOP,mod5='phosphate',mod3='dideoxy'))
    abottom=g.input('a1_bottom','source A1-bottom5-biotin/3-C3; N6 is not an asserted UMI',K.OLIGO,state=reagent('A1 bottom',A1_BOTTOM,mod5='biotin',mod3='C3 spacer'))
    lig2=g.input('lig2','240pmol source A duplex; NEBNext Quick Ligation,16C16h',K.CATALYST)
    aligated=g.product('a_ligated','nonbiotin covalent genomic/A1-top plus independent biotin strand',K.MOLECULAR,state=LesionState('ligated'))
    g.react('ligate_a1','Ligate source A1 adapter at new genomic3-prime-OH',S.LIGATION,((separated,R.TEMPLATE),(atop,R.STRUCTURAL),(abottom,R.STRUCTURAL),(lig2,R.CATALYST)),(aligated,),geometry=a1_ligation_geometry(separated.state))
    beads=g.input('beads','source streptavidin beads; detailed workup not assigned',K.SELECTION)
    retained=g.product('retained','biotin-associated DNA population on beads',K.MOLECULAR,state=LesionState('captured'))
    flow=g.product('capture_other','nonretained capture material; exact physical fate unassembled',K.MOLECULAR,state=molecule('other capture fraction',(role('other DNA/adapters and reaction products; partition unquantified'),)))
    g.react('capture','Capture through independent biotin-A1-bottom strand',S.AFFINITY_CAPTURE,((aligated,R.TEMPLATE),(beads,R.SELECTION)),(retained,flow))
    g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Not carried into represented release; exact wash/disposal conditions are not reconstructed.'))
    naoh=g.input('naoh','0.15M NaOH release',K.CONDITION)
    released=g.product('released','NONbiotin DNA released for copying',K.MOLECULAR,state=LesionState('released'))
    bead_strand=g.product('bead_strand','biotin adapter strand remains bead-associated',K.MOLECULAR,state=reagent('biotin A1-bottom remaining on beads',A1_BOTTOM,mod5='biotin',mod3='C3 spacer'))
    source = 'Mao et al. 2016, published CPD-Seq Library Preparation and Sequencing, PMC4987812'
    g.react('release','Alkali separates nonbiotin DNA from biotin capture strand',S.STRAND_SEPARATION,
            ((retained,R.TEMPLATE),(naoh,R.CONDITION)),(released,bead_strand),source=source)
    g.mark_terminal(Terminal(bead_strand.id,Disposition.UNRESOLVED,'Bead-associated biotin strand is not the released genomic template; final disposal not reconstructed.'))
    primer_a=g.input('primer_a','source primerA for copying and PCR',K.OLIGO,state=reagent('Primer A',PRIMER_A))
    polymerase=g.input('copy_polymerase','source dsDNA synthesis polymerase; exact formulation deferred',K.CATALYST)
    copied=g.product('copied','source dsDNA synthesis product and residual template molecules',K.MOLECULAR,state=LesionState('copied'))
    g.react('copy','Copy released nonbiotin template using primerA',S.EXTENSION,((released,R.TEMPLATE),(primer_a,R.STRUCTURAL),(polymerase,R.CATALYST)),(copied,))
    clean=cleanup(g,'copy_clean','AMPure purification of dsDNA; source diagnosticPCR is QC',copied,copied.state)
    primer_trp1=g.input('primer_trp1','source primertrP1',K.OLIGO,state=reagent('Primer trP1',PRIMER_TRP1))
    analytical=g.product('verification_aliquot','Copied DNA reserved for diagnostic PCR',
                         K.QC,state=clean.state)
    retained=g.product('production_template','Copied DNA retained for production PCR',
                       K.MOLECULAR,state=clean.state)
    g.react('allocate_verification','Separate analytical DNA from the production template',
            S.SPLIT,((clean,R.TEMPLATE),),(analytical,retained),
            changes_molecule=False,source=source)
    verify_reagents=g.input('diagnostic_primer_mix','Verification assay with radiolabeled primer A and unlabeled primer trP1',
                            K.CONDITION,source=source)
    measured=g.product('verified_copy','Analytical diagnostic PCR material',K.QC)
    g.react('verify_copy','Verify the copied duplex in a diagnostic PCR assay',S.GENERIC,
            ((analytical,R.TEMPLATE),(verify_reagents,R.CONDITION)),(measured,),
            changes_molecule=False,source=source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
    pcr=g.input('pcr_condition','six-cycle standard source PCR; complete formulation deferred',K.CONDITION)
    amplified=g.product('amplified','source six-cycle A1 amplicon and possible retained originals',K.LIBRARY,state=LesionState('library'))
    g.react('pcr','Six-cycle libraryPCR',S.PCR,((retained,R.TEMPLATE),(primer_a,R.STRUCTURAL),(primer_trp1,R.STRUCTURAL),(pcr,R.CONDITION)),(amplified,),geometry=PCRGeometry.exact(
        LIBRARY, PCRPrimer('Primer trP1', PRIMER_TRP1), PCRPrimer('Primer A', PRIMER_A),
        statement='Both printed PCR primers land on the copied duplex interval. The original terminal ddC is beyond the primer-A site; the amplicon ends at the primer-defined boundary.'))
    library=cleanup(g,'library','Final AMPure cleanup of the amplified A1 library',amplified,amplified.state)
    companions = []
    code_width = len(A1_CODE)
    for name, top in PEER_ADAPTERS:
        if top[code_width:] != A1_TOP[code_width:]:
            raise ValueError(f"{name} must share the source A1 constant region")
        code = Segment(name + ' sample code', top[:code_width],
                       feature=feature(f'cpd_{name.lower()}_sample', 'sample_index', 'fixed'))
        parts = (*LIBRARY.segments[:2], code, *LIBRARY.segments[3:])
        state = Scene.duplex(parts, label=f"INFERRED — separately prepared {name} library interval",
                             unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()))
        companions.append(g.input(name.lower()+'_library', name+' separately produced and purified library',
                                  K.LIBRARY, source=source, state=state))
    pool_view = MolecularState(
        'Independent A1, A2 and A3 libraries',
        tuple(row for stock in (library, *companions) for row in stock.state.rows()),
    )
    pool=g.product('sequencing_pool','Three independently barcoded CPD-seq library contributions',
                   K.LIBRARY,state=pool_view)
    g.react('pool_libraries','Combine the A1, A2 and A3 libraries for sequencing',S.POOL,
            tuple((sample,R.TEMPLATE) for sample in (library,*companions)),(pool,),
            changes_molecule=False,source=source)
    platform=g.input('ion_proton','Ion Proton',K.CONDITION,source=source)
    loaded=g.product('loaded_library','Barcoded CPD-seq pool presented for Ion Proton acquisition',
                     K.LIBRARY,state=pool.state)
    g.react('load_library','Present the barcoded pool for acquisition',S.GENERIC,
            ((pool,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
            changes_molecule=False,source=source)
    g.declare_reviewed_scope(('allocate_verification',verify_reagents.id,'verify_copy',
                              'a2_library','a3_library','pool_libraries',platform.id,'load_library',loaded.id),source)
    g.sequence(loaded, SequencingPlan(
        library=LIBRARY, acquired_roles=('Read 1',),
        read_uses={'Read 1': 'extract_then_include'}, limitation=READOUT))
    g.declare_reviewed_scope(('dna','sonication','shear','fragment_clean_condition','fragment_clean_step','end_modules','end_processing','trp1_top','trp1_bottom','assemble_trp1','lig1','ligate_trp1','trp1_clean_condition','trp1_clean_step','tdt','ddatp','block_old_ends','block_clean_condition','block_clean_step','endov','endov_digest','endov_clean_condition','endov_clean_step','ape1','make_3oh','ape_clean_condition','ape_clean_step','sap','dephosphorylate','sap_heat','stop_sap','sap_clean_condition','sap_clean_step','denaturation','denature','a1_top','a1_bottom','lig2','ligate_a1','beads','capture','naoh','release','primer_a','copy_polymerase','copy','copy_clean_condition','copy_clean_step','primer_trp1','pcr_condition','pcr','library_condition','library_step','library'),g.authority)
    g.add_source_item(SourceItem(
        'companion_protocol', 'EndoSeq adapter architecture and strand capture',
        'Ding et al. doi:10.1038/nprot.2015.099, Table 1 and steps 32–72; '
        'CPD-seq specifies its own lesion cleavage, A1 oligos and six-cycle PCR.'))
    g.cover_source_item(SourceCoverage('companion_protocol', 'modelled', 'release'))
    return g.require_publishable()

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();source=Source(sources_root()/HERE.parent.name/'pnas.1606667113_PMC4987812.html.txt','Published PMC4987812 inlineSI1289')
    if have(c,source):
        text=source.path.read_text()
        c('trP1-top complete source spelling includes final phosphorothioate-T','CCTCTCTATGGGCAGTCGGTGAT-phosphorothioate-T' in text)
        for label,seq in [('trP1 bottom',TRP1_BOTTOM),('A1 top',A1_TOP),('A1 bottom',A1_BOTTOM),('primer A',PRIMER_A),('primer trP1',PRIMER_TRP1)]:
            # The final trP1 primer occurs continuously in the same source paragraph.
            c(label+' direct source transcription',seq in text)
    g=protocol_graph();c('Selected graph has a source-bounded sequencing endpoint',g.publication_problems(),[])
    c('A1 release-to-PCR workflow renders','data-protocol-complete=' in render_page())
    c('Alkali release outputs distinct nonbiotin and bead-retained strands',g.steps['release'].outputs,('released','bead_strand'))
    c.report()
