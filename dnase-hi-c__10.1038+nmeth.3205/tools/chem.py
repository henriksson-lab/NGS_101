"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, MolecularState, Row, Workflow, complement_segments, feature, revcomp, oligo, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Highlight, ProtocolGraph, InputRole as R,
                            MaterialKind as K, StepKind as S, SequencingPlan,
                            SourceItem, SourceCoverage, SourceDiscrepancy, SourceClaim, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
from illumina import PE_READ2_PRIMER, TRUSEQ_READ1
from page import head, info
from protocol_views import deposited_read_layouts, render_annotations

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, label=None):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', label or source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    g = protocol_graph()
    plan = g.sequencing['library_at_acquisition']
    library = Construct(g.materials['library_at_acquisition'].state.strands['top'].segs)
    start = g.materials['phosphorylated']
    retained = Workflow(MolecularState('Prepared bridge-bearing chromatin end',
                                       tuple(start.state.rows())), track_graph=False)
    for endpoint, label, caption in (
        ('joined', 'Join the prepared bridge ends',
         'The central biotin-bearing bridge connects the selected genomic arms.'),
        ('library_adapted', 'Add sequencing adapters to the recovered contact DNA',
         'The representative dA/dT contacts place adapters on both ends of a retained fragment.'),
        ('captured', 'Retain the tagged DNA on streptavidin',
         'Biotin on the internal bridge lets the contact fragment enter the retained population.'),
        ('library_at_acquisition', 'Recover the indexed contact library',
         'Amplification, pooling and size selection retain the two genomic ends and the index region.'),
    ):
        retained.react(label, g.materials[endpoint].state.rows(), name=label, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + html.escape(TITLE) + '</h1>',
        '<p>DNase Hi-C fragments fixed chromatin with DNase I instead of a restriction enzyme. '
        'Biotin-labelled bridge adaptors are ligated to the fragment ends, and proximity ligation '
        'inside an agarose gel joins bridges on nearby fragments. Streptavidin then selects '
        'bridge-bearing DNA, and each read pair reports the two genomic ends of a contact. The page '
        'follows the K562 whole-genome library.</p>',
        info(SOURCE + ' INFERRED — the adapter-ligated contact and its PCR copies are representative; '
             'genomic loci, the occupied strands of the recovered population and the study index member '
             'remain open. <a href="#sequencing-readout">Sequencing readout</a>'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>From the in-gel contact to the sequencing library</h2>',
        '<p>The biotin bridge records the contact during in-gel ligation. '
        'Recovered DNA receives sequencing adapters. Streptavidin selects '
        'bridge-bearing DNA. The retained copies are pooled and recovered as '
        'the size-fractionated library.</p>',
        workflow_panel(retained),
        '<details><summary>Full retained contact-library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'library_at_acquisition')),
        '</details>',
        '<details><summary>Streptavidin capture reagent preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'washed_beads')), '</details>',
        '<details><summary>Final library quantification</summary>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'nanodrop_measurement', stop_steps={'allocate_library_qc'}), reference=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Both mates report ends of the K562 whole-genome contact fragment. '
        'The analysis removes adapter or primer sequence and maps the genomic '
        'intervals to assign a contact. All three K562 deposits store two fixed '
        '101-base reads, as reported in the library Methods. The eight-base index in the '
        'reference identifies the library; the selected index member and acquired index '
        'recipe remain open.</p>',
        sp.diagram(library, MATE_REFERENCE_PRIMERS,
                   caption='INFERRED — paired genomic read directions on the '
                           'conditional library duplex. Native occupied sites remain open.'),
        sp.read_spec_table(
            (sp.read_spec(role, plan.read_lengths[role],
                          'One end of the contact fragment after adapter and primer removal',
                          'include') for role in plan.acquired_roles),
            plan.limitation),
        '<details><summary>Archived run lengths</summary>',
        deposited_read_layouts(plan), '</details>',
        '</section>',
        '<details><summary>Ordering oligos, dA-tailing concentration discrepancy and reference contacts</summary>',
        info(CAVEAT), *oligos(),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<p><a href="' + NOTES + '">Research notes and source scope</a></p></main>',
    ))

PAGE_FILE='dnase-hi-c.html'
TITLE='DNase Hi-C — biotin bridges and whole-genome in-gel ligation'
NOTES='01_dnase-hi-c.html'
SOURCE='<a href="https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf">Ma et al., version of record</a>, Online Methods and Table 23.'
CAVEAT='Selected K562 whole-genome route. Genomic loci, ligation yields and full bridge/genomic duplex chemistry are unassigned. The adapter-ligated contact and PCR copying path are representative and inferred. The study index member remains unresolved.'
K562_EXPERIMENT_XML = (
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
    '?db=sra&id=SRX520273&rettype=full&retmode=xml'
)
MATE_REFERENCE_PRIMERS = (
    sp.custom('Read 1', 'Legacy PE Read 1', TRUSEQ_READ1, 'Illumina Adapter Sequences, p. 30',
              min_anneal=len(TRUSEQ_READ1)),
    sp.custom('Read 2', 'Legacy PE Read 2', PE_READ2_PRIMER, 'Illumina Adapter Sequences, p. 30',
              min_anneal=len(PE_READ2_PRIMER)),
)
BIO_TOP='GCTGAGGGATC'
BIO_BOTTOM='CCTCAGCT'
BLOCK_TOP='GCTGAGGGAC'
BLOCK_BOTTOM='CCTCAGC'
INDEX=feature('dnase_hic_sample_index','sample_index','unknown')
ADAPTOR_HI = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
ADAPTOR_LO = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
LIBRARY_FORWARD = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
LIBRARY_REVERSE_A1 = "CAAGCAGAAGACGGCATACGAGATCAAGGTCACGGTCTCGGCATTCCTGCTGAACCG"


CONTACT_INSERT = Segment("Sheared contact DNA", "XXX...XXX", placeholder=True)


def library_tailed_scene(insert=None):
    if insert is None:
        insert = Construct([CONTACT_INSERT])
    return dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None), label="Library dA-tailed contact")


def library_adapter_scene():
    """Compute the overlap of the two published Table 23 strands."""
    overlap = max(n for n in range(1, min(len(ADAPTOR_HI) - 1, len(ADAPTOR_LO)) + 1)
                  if revcomp(ADAPTOR_HI[-(n + 1):-1]) == ADAPTOR_LO[:n])
    hi = [Segment("Hi fork arm", ADAPTOR_HI[:-(overlap + 1)]),
          Segment("Hi paired stem", ADAPTOR_HI[-(overlap + 1):-1]),
          Segment("Hi terminal T", ADAPTOR_HI[-1], note="5′-adjacent phosphorothioate bond")]
    lo = [Segment("Lo paired stem", ADAPTOR_LO[:overlap]),
          Segment("Lo fork arm", ADAPTOR_LO[overlap:])]
    scene = Scene()
    scene.strand("hi", hi, label="Adaptor-Hi")
    scene.anneal("lo", lo, to="hi", pair=("Lo paired stem", "Hi paired stem"),
                 label="Adaptor-Lo", mod5="phosphate", unpaired=("Lo fork arm",))
    scene.ligation_end("hi", "Hi terminal T", kind="cohesive", polarity="3-prime", owner="adapter")
    return scene


def mark_retained_bridge_biotin(scene):
    """Keep the internal Table 23 label on retained physical bridge strands."""
    overlap_length = len(BIO_TOP) - len(BLOCK_BOTTOM)
    site = overlap_length - 1
    scene.mark('top', f'Bridge overlap base {site}', 'First bridge biotin-dT')
    scene.mark('bottom', f"Bridge overlap base {overlap_length - site + 1}'",
               'Opposed bridge biotin-dT')
    return scene


def adapted_contact_scene(adapter, tailed):
    """Use both physical contact strands and both supplied Y-adapter arms."""
    hi = adapter.strands['hi'].segs
    lo = adapter.strands['lo'].segs
    top = tailed.strands['top'].segs
    bottom = tailed.strands['bottom'].segs
    scene = Scene()
    scene.strand('top', [*hi, *top, *lo], label='Representative adapter-ligated contact')
    scene.anneal('bottom', [*hi, *bottom, *lo], to='top',
                 pair=(bottom[-2].name, top[0].name),
                 label='', unpaired=('Hi fork arm', 'Lo fork arm'))
    for name, interior in (('top', top), ('bottom', bottom)):
        scene.junction(name, hi[-1].name, interior[0].name, 'ligation')
        scene.junction(name, interior[-1].name, lo[0].name, 'ligation')
    return mark_retained_bridge_biotin(scene)


def bridge(blocker=False):
    core=revcomp(BLOCK_BOTTOM)
    top=BLOCK_TOP if blocker else BIO_TOP
    bottom=BLOCK_BOTTOM if blocker else BIO_BOTTOM
    if not top.startswith(core) or not bottom.startswith(BLOCK_BOTTOM):
        raise ValueError('source bridge/blocker lacks supplied antiparallel core')
    sc=Scene();parts=[Segment('paired core',core)]
    if blocker:
        parts.append(Segment('source blocker exposed end',top[len(core):]))
    else:
        tail=top[len(core):]
        if len(tail)<2 or tail[-2]!='T':
            raise ValueError('source internal biotin dT position must remain a thymidine')
        parts.extend([Segment('bridge exposed prefix',tail[:-2]),Segment('internal biotin dT',tail[-2]),Segment('bridge final base',tail[-1])])
    sc.strand('top',parts,label='nonbiotin blunt blocker' if blocker else 'biotin T-bridge top',mod5='' if blocker else 'phosphate')
    paired=[Segment('paired core complement',BLOCK_BOTTOM)]
    if not blocker:paired.append(Segment('source3-prime T overhang',bottom[len(BLOCK_BOTTOM):]))
    sc.anneal('bottom',paired,to='top',pair=('paired core complement','paired core'),label='source bottom oligo')
    if blocker:
        sc.ligation_end('top', 'paired core', kind='blunt', polarity='5-prime',
                        text='Blunt blocker end')
    else:
        sc.overhang('bottom', 'source3-prime T overhang', polarity='3-prime',
                    owner='adapter', text='3′ dT')
    sc.note('top','Computed input overlap only; genomic/proximity junction remains unassembled.' + ('' if blocker else ' Biotin is on the internal dT, not the5-prime terminus.'))
    return sc

def closed_bridge_contact():
    core = revcomp(BLOCK_BOTTOM)
    overhang = BIO_TOP[len(core):]
    if BIO_BOTTOM != BLOCK_BOTTOM + 'T' or overhang != revcomp(overhang):
        raise ValueError('The selected bridge-to-bridge contact requires complementary ends')
    left = Segment('First chromatin arm', 'X' * 24, placeholder=True)
    right = Segment('Second chromatin arm', 'X' * 24, placeholder=True)
    left_core = Segment('First bridge core', core, inferred=True)
    right_core = Segment('Opposed bridge core', revcomp(core), inferred=True)
    center = [Segment(f'Bridge overlap base {position + 1}', base, inferred=True)
              for position, base in enumerate(overhang)]
    view = Scene.duplex((left, Segment('First genomic dA', 'A', inferred=True), left_core,
                         *center, right_core, Segment('Opposed bridge dT', 'T', inferred=True), right),
                        label='INFERRED — representative sealed two-bridge contact')
    view.junction('top', center[-1].name, right_core.name, 'Proximity ligation')
    view.junction('bottom', center[0].name + "'", left_core.name + "'", 'Proximity ligation')
    return mark_retained_bridge_biotin(view)


def oligos():
    return [oligo('Bridge top',[Segment('core plus GA',BIO_TOP[:9]),Segment('biotinylated T','/iBiodT/',placeholder=True),Segment('last C','C')],five='5′-/5Phos/'),
            oligo('Bridge bottom',[Segment('Bridge bottom',BIO_BOTTOM)]),
            oligo('Blunt blocker top',[Segment('Blocker top',BLOCK_TOP)]),oligo('Blunt blocker bottom',[Segment('Blocker bottom',BLOCK_BOTTOM)])]
@dataclass(frozen=True)
class ChromatinState:
    stage:str
    def __post_init__(self):
        if self.stage not in {'input','fixed','digested','repaired','a_tail','bridged','joined','deproteinized','recovered','dangling','sheared','library'}:
            raise ValueError('unsupported DNase Hi-C stage')
    def rows(self):
        return self.scene().rows()

    def scene(self):
        sc=Scene()
        if self.stage in {'repaired', 'a_tail'}:
            if self.stage == 'a_tail':
                insert = Construct([Segment('Unknown chromatin insert', 'XXX...XXX', placeholder=True)])
                sc = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None),
                                     label='dA-tailed chromatin fragment (insert schematic)')
            blunt = Segment('Unknown blunt insert', 'XXX...XXX', placeholder=True)
            sc.strand('blunt_top', [blunt], label='blunt chromatin fragment (insert schematic)')
            sc.anneal('blunt_bottom', [Segment('Complementary blunt strand', 'XXX...XXX', placeholder=True)],
                      to='blunt_top', pair=('Complementary blunt strand', blunt.name))
            sc.note('blunt_top', 'Residual blunt fragments remain after dA-tailing.'
                    if self.stage == 'a_tail' else 'End-repaired duplex with blunt ends.')
        elif self.stage in {'input', 'fixed', 'digested'}:
            sc.strand('dna',[role({'input':'chromatin genomic DNA','fixed':'formaldehyde-crosslinked genomic DNA','digested':'DNase genomic fragment; cut coordinates unassigned'}[self.stage])],label='source genomic population',mod5='phosphate' if self.stage=='digested' else '',mod3='hydroxyl' if self.stage=='digested' else '')
        elif self.stage=='bridged':
            sc.strand('end_tagged',[role('one genomic fragment with source T-bridge at its end; no proximity join yet')],label='biotin bridge-bearing genomic end class')
            sc.strand('blocked',[role('blunt blocker-associated DNA and unligated DNA; exact end classes unassigned')],label='other physical DNA end classes')
        else:
            sc.strand('contact',[role('genomic arm A'),role('source bridge-associated junction; exact strand assembly unreviewed'),role('genomic arm B')],label='source contact-product class; no assigned pair/yield')
            sc.strand('other_dna',[role('dangling/unligated/nonbiotin-blocker-associated DNA remains; exact enrichment and terminal labels unassigned')],label='other physical DNA classes, not automatically discarded')
        if self.stage in {'fixed','digested','repaired','a_tail','bridged','joined'}:
            sc.strand('associated',[role('source protein/chromatin association and preparation components; not joined as DNA')],label='independent associated components')
        if self.stage=='deproteinized':
            sc.strand('debris',[role('protein/agarose digestion products remain until actual workup')],label='separate reaction debris')
        if self.stage=='library':
            sc.strand('index',[role('source8-base sample index; PCR member and strand position unassembled',length_bp=8,molecular_feature=INDEX)],label='identifier role, not an assigned covalent library position')
        if self.stage in {'repaired', 'a_tail'}:
            return sc
        sc.note('dna' if self.stage in {'input','fixed','digested'} else 'end_tagged' if self.stage=='bridged' else 'contact','Source population roles only. No complete fragmentation, ligation, background depletion or quantitative recovery asserted.')
        return sc

def treatment(g,ident,label,kind,template,reagent_label,reagent_kind,reagent_role,state, **options):
    reagent=g.input(ident+'_reagent',reagent_label,reagent_kind)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=state)
    g.react(ident,label,kind,((template,R.TEMPLATE),(reagent,reagent_role)),(out,), **options)
    return out

def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Ma et al., version of record Online Methods and publisher Supplementary Note 2/Table 23; whole-genome K562 route')
    cells=g.input('cells','K562 chromatin',K.MOLECULAR,state=ChromatinState('input'),primary=True)
    fixed=treatment(g,'fix','Cross-link K562 chromatin with formaldehyde',S.CROSS_LINKING,cells,'1% formaldehyde for 10 min at room temperature',K.CONDITION,R.CONDITION,ChromatinState('fixed'))
    quenched=treatment(g,'quench','Quench the cross-linking with glycine',S.QUENCHING,fixed,'0.125 M glycine for 10 min',K.CONDITION,R.CONDITION,fixed.state)
    washed=cleanup(g,'cell_wash','Wash fixed cells with PBS',quenched,quenched.state)
    resuspended = treatment(g, 'resuspend_fixed_cells', 'Resuspend the fixed cells in lysis buffer',
                            S.GENERIC, washed, 'Cold lysis buffer I for 10 min', K.CONDITION,
                            R.CONDITION, washed.state, changes_molecule=False)
    frozen = treatment(g, 'freeze_cells', 'Snap-freeze the resuspended fixed cells',
                       S.THERMAL_TREATMENT, resuspended, 'Source snap-freezing condition',
                       K.CONDITION, R.CONDITION, resuspended.state)
    washed = treatment(g, 'thaw_cells', 'Thaw fixed cells on ice before SDS lysis',
                       S.THERMAL_TREATMENT, frozen, 'Ice', K.CONDITION, R.CONDITION, frozen.state)
    g.declare_reviewed_scope(('resuspend_fixed_cells_reagent', 'resuspend_fixed_cells',
                              'freeze_cells_reagent', 'freeze_cells', 'thaw_cells_reagent',
                              'thaw_cells'), 'PMC4281301 Online Methods: Formaldehyde cross-linking and DNase I digestion')
    sds=treatment(g,'sds','Open the nuclei with SDS',S.THERMAL_TREATMENT,washed,'TE lysis buffer with 1% SDS, 37 °C for 10 min',K.CONDITION,R.CONDITION,washed.state)
    nuclei=cleanup(g,'nuclei_wash','Collect nuclei, wash with 0.15% Igepal and resuspend in DNase/RNase buffer',sds,sds.state,label='Collect and wash the nuclei')
    rnase=treatment(g,'rnase_buffer','Digest RNA in the DNase buffer; RNA products remain until the bead workup',S.DIGESTION,nuclei,'0.5× DNase buffer with MnCl2, CaCl2 and RNase A, 37 °C for 10 min',K.CATALYST,R.CATALYST,nuclei.state)
    digested=treatment(g,'dnase','Fragment chromatin with DNase I; genomic cut coordinates unassigned',S.DIGESTION,rnase,'0.015 U/µL DNase I, 25 °C for 5 min',K.CATALYST,R.CATALYST,ChromatinState('digested'))
    stopped=treatment(g,'stop_dnase','Stop with source SDS/EDTA solution',S.QUENCHING,digested,'10xstop:10%SDS/250mMEDTA,one-tenth volume',K.CONDITION,R.CONDITION,digested.state)
    bead_mix = g.input('digest_ampure', 'Two reaction volumes of AMPure XP SPRI beads', K.SELECTION)
    mixed = g.product('digest_bead_mix', 'Stopped digest mixed with AMPure XP', K.MOLECULAR,
                      state=stopped.state)
    g.react('mix_digest_beads', 'Mix the stopped digest with AMPure XP before dividing it',
            S.GENERIC, ((stopped, R.TEMPLATE), (bead_mix, R.SELECTION)), (mixed,),
            changes_molecule=False)
    aliquots = tuple(g.product(f'digest_tube_{i}', f'Bead mixture in tube {i}', K.MOLECULAR,
                               state=mixed.state) for i in range(1, 4))
    g.react('allocate_digest_tubes', 'Divide the bead mixture among three tubes', S.SPLIT,
            ((mixed, R.TEMPLATE),), aliquots, changes_molecule=False)
    ready = cleanup(g, 'digest_clean', 'Collect beads magnetically, wash twice with 80% ethanol and air dry',
                    aliquots[0], stopped.state)
    for aliquot in aliquots[1:]:
        g.mark_terminal(Terminal(aliquot.id, Disposition.UNRESOLVED,
                                 'Parallel aliquot follows the same workup outside this selected-tube route.'))
    repaired=treatment(g,'repair','End-repair the digested chromatin ends',S.END_REPAIR,ready,'T4 DNA polymerase, Klenow and dNTPs in ligation buffer, 1 h at room temperature',K.CATALYST,R.CATALYST,ChromatinState('repaired'))
    ready=cleanup(g,'repair_clean','SDS stop; equal volume of 20% PEG/2.5 M NaCl; bead recovery and 80% ethanol washes',repaired,repaired.state,label='Stop the repair and recover chromatin on beads')
    tailed=treatment(g,'a_tail','Add a 3′ dA to the repaired chromatin ends',S.TAILING,ready,'Klenow (exo−) with dATP in NEBuffer 2, 37 °C for 1 h',K.CATALYST,R.CATALYST,ChromatinState('a_tail'))
    ready=cleanup(g,'tail_clean','SDS stop and source bead workup',tailed,tailed.state)
    bio=g.input('biotin_bridge','10µM source internally biotinylated T-bridge',K.ADAPTER,state=bridge())
    block=g.input('blunt_blocker','20µM source nonbiotin blunt blocker; not an index',K.ADAPTER,state=bridge(True))
    lig=g.input('bridge_ligase','25U T4DNA ligase in Rapid ligation buffer;1h room temperature',K.CATALYST)
    selected_seal = ChromatinState('bridged').scene()
    bridge_core = Segment('Bridge bottom-strand core', BLOCK_BOTTOM, inferred=True)
    bridge_end = Segment('Bridge dT at the genomic contact', BIO_BOTTOM[len(BLOCK_BOTTOM):],
                         inferred=True)
    genomic_arm = Segment('Genomic DNA strand', 'X' * 24, placeholder=True)
    selected_seal.strand('bridge and genomic strand', [bridge_core, bridge_end, genomic_arm],
                         label='INFERRED — one sealed bridge-to-genomic DNA strand')
    opposite_genomic, = complement_segments((genomic_arm,))
    selected_seal.anneal('opposed genomic strand',
                        [opposite_genomic, Segment('Genomic 3′ dA', 'A', inferred=True)],
                        to='bridge and genomic strand',
                        pair=(opposite_genomic.name, genomic_arm.name),
                        label='INFERRED — opposed genomic dA at the bridge dT contact')
    top_arm = bio.state.strands['top']
    selected_seal.anneal('opposed bridge strand', top_arm.segs, to='bridge and genomic strand',
                        pair=('paired core', bridge_core.name), mod5=top_arm.mod5,
                        label='Table 23 bridge top; opposed seal open')
    selected_seal.mark('opposed bridge strand', 'internal biotin dT', 'Bridge biotin-dT')
    selected_seal.junction('bridge and genomic strand', bridge_end.name, genomic_arm.name,
                           'Bridge 3′ end to genomic 5′ end')
    bridged=g.product('bridged','bridge-bearing and blocker/other genomic populations',
                      K.MOLECULAR,state=selected_seal,inferred=True)
    g.react('bridge_ligation','Ligate T-bridge; source blunt blocker handles residual non-A-tailed fragments',S.LIGATION,((ready,R.TEMPLATE),(bio,R.STRUCTURAL),(block,R.STRUCTURAL),(lig,R.CATALYST)),(bridged,),geometry=AdapterLigationGeometry.known(
        'cohesive', ready.state.scene(), bio.state, block.state,
        statement='The bridge has a complementary 3′ dT at the ligating end. The nonbiotin blocker has a blunt ligating end for residual blunt fragments. Exact sealing states remain unresolved.'))
    g.annotate(DetailView('bridge_ligation', 'INFERRED — selected bridge strand after sealing',
                          'The Table 23 bottom-strand 3′ dT can seal to the opposing genomic '
                          '5′ end at the prepared A/T contact. The opposed strands follow the '
                          'same pairing register. Their seal and the later proximity junction '
                          'remain open.', state=selected_seal))
    ready=cleanup(g,'bridge_clean','SDS stop and source PEG/NaCl bead recovery',bridged,bridged.state)
    phosphorylation_source = ('Ma et al., Fragment end phosphorylation and in-gel ligation, '
                              'PMC4281301 Methods lines 130–132, and Supplementary Table 23')
    pnk = g.input('phosphorylate_reagent', 'Source T4 PNK in ligation buffer',
                   K.CATALYST, source=phosphorylation_source)
    phosphorylated_view = deepcopy(ready.state)
    phosphorylated_view.strands['bridge and genomic strand'].mod5 = 'p'
    phosphorylated_view.note('bridge and genomic strand',
                             'One accessible 5′ end is shown. End occupancy and complete population conversion remain unresolved.')
    phosphorylated = g.product('phosphorylated', 'End-phosphorylated bridge-bearing population',
                               K.MOLECULAR,state=phosphorylated_view, inferred=True)
    g.react('phosphorylate', 'Phosphorylate accessible fragment ends before in-gel ligation',
            S.PHOSPHORYLATION, ((ready,R.TEMPLATE),(pnk,R.CATALYST)),(phosphorylated,),
            source=phosphorylation_source)
    gel=g.input('gel','0.4%low-melting agarose in source T4ligation buffer; solidify on ice',K.CONDITION)
    ligase=g.input('proximity_ligase','200U T4DNA ligase;16C4h then25C1h',K.CATALYST)
    joined = g.product('joined', 'In-gel contact-product population and other DNA',
                       K.MOLECULAR, state=closed_bridge_contact(), inferred=True,
                       source='Table 23 bridge oligos; Gridina et al. 2021 Fig. 3a reference')
    g.react('proximity','In-gel proximity ligation; no exact genomic pairing/yield assigned',S.PROXIMITY_LIGATION,((phosphorylated,R.TEMPLATE),(gel,R.CONDITION),(ligase,R.CATALYST)),(joined,))
    g.annotate(Highlight('proximity', 'Bridge sequence observed in archived reads',
        'Both mates of SRR1248177 and SRR1248178 contain the modeled bridge sequence. '
        'The reads support the sequenced interval. Strand-end chemistry and ligation occupancy remain inferred.'))
    melted=treatment(g,'melt','Melt the agarose gel',S.THERMAL_TREATMENT,joined,'70 °C for 10 min',K.CONDITION,R.CONDITION,joined.state)
    agarase=treatment(g,'agarase','Digest the agarose',S.DIGESTION,melted,'Agarase overnight after a 42 °C preincubation for 10 min; polymer digestion does not physically remove DNA',K.CATALYST,R.CATALYST,melted.state)
    concentrated=cleanup(g,'concentrate','Amicon Ultra-15, 30 kDa, concentration to about 1 mL',agarase,agarase.state,label='Concentrate the digested gel solution')
    deproteinized=treatment(g,'proteinase','Reverse cross-links and digest protein',S.DEPROTEINIZATION,concentrated,'Proteinase K with SDS at 65 °C overnight, then more Proteinase K at 55 °C for 2 h',K.CATALYST,R.CATALYST,concentrated.state)
    carrier = g.input('glycoblue', '3 µL GlycoBlue carrier for DNA precipitation', K.MOLECULAR)
    precipitant = g.input('precipitation_supplies', 'Sodium acetate and an equal volume of isopropanol',
                          K.SELECTION)
    precipitate = g.product('dna_precipitate', 'Recovered DNA precipitate with possible carrier',
                            K.MOLECULAR, state=deproteinized.state)
    precipitation_waste = g.product('precipitation_waste', 'Excluded precipitation liquid', K.WASTE)
    g.react('precipitate_dna', 'Precipitate the deproteinized DNA with GlycoBlue carrier',
            S.CLEANUP, ((deproteinized,R.TEMPLATE),(carrier,R.STRUCTURAL),(precipitant,R.SELECTION)),
            (precipitate,precipitation_waste))
    g.discard(precipitation_waste, 'Liquid outside the recovered precipitate; exact recovery remains open.')
    recovered=cleanup(g,'dna_recovery','Purify the DNA precipitate with QIAquick Gel Extraction Kit',
                      precipitate,precipitate.state)
    recovery_source = 'Published whole-genome DNase Hi-C Methods, biotinylated bridge ligation and reverse crosslinking'
    recovery_qc = g.product('recovered_dna_qc_aliquot','Concentration aliquot from recovered proximity-ligated DNA',K.QC)
    recovered_stock = g.product('recovered_contact_dna_stock','Contact DNA retained for dangling-end treatment',
                                K.MOLECULAR,state=recovered.state)
    g.react('allocate_recovered_dna_qc','Reserve DNA for pre-library concentration measurement',S.SPLIT,
            ((recovered,R.TEMPLATE),),(recovery_qc,recovered_stock),changes_molecule=False,source=recovery_source)
    recovery_instrument = g.input('recovery_nanodrop','NanoDrop-1000 spectrophotometer',K.CONDITION,
                                  source=recovery_source)
    concentration = g.product('recovery_concentration','Concentration of recovered proximity-ligated DNA',K.QC)
    g.react('measure_recovered_dna','Measure recovered DNA concentration before dangling-end treatment',S.GENERIC,
            ((recovery_qc,R.TEMPLATE),(recovery_instrument,R.CONDITION)),(concentration,),
            changes_molecule=False,source=recovery_source)
    g.mark_terminal(Terminal(concentration.id,Disposition.QC,'Analytical result from pre-library DNA.'))
    g.declare_reviewed_scope(('allocate_recovered_dna_qc',recovery_instrument.id,'measure_recovered_dna'),
                             recovery_source)
    recovered = recovered_stock
    dangling_source = ('PMC4281301 Online Methods, DNA dangling end removal, DNA '
                       'fragmentation, library end-repair, dA-tailing, and sequencing adaptor ligation')
    polymerase = g.input('dangling_treatment_reagent', 'T4 DNA polymerase', K.CATALYST)
    nucleotides = g.input('dangling_dntps', 'dATP and dGTP', K.MOLECULAR)
    dangling = g.product('dangling_treatment_product',
                         'DNA after dangling-end treatment and retained reaction companions',
                         K.MOLECULAR, state=recovered.state)
    g.react('dangling_treatment', 'Treat dangling ends with T4 DNA polymerase, dATP and dGTP',
            S.END_REPAIR, ((recovered, R.TEMPLATE), (polymerase, R.CATALYST),
                           (nucleotides, R.NUCLEOTIDES)), (dangling,), source=dangling_source)
    stopped=treatment(g,'stop_dangling','EDTA stop',S.QUENCHING,dangling,'25µL0.5MEDTA',K.CONDITION,R.CONDITION,dangling.state)
    concentrated = cleanup(g, 'dangling_concentrate', 'Concentrate DNA with a 30 kDa Amicon Ultra-0.5 filter',
                           stopped, stopped.state)
    lysis_buffer = g.input('shear_buffer', 'TE lysis buffer containing SDS', K.CONDITION)
    diluted = g.product('shear_ready', 'Concentrated DNA diluted in TE lysis buffer for shearing',
                        K.MOLECULAR, state=concentrated.state)
    g.react('prepare_shear', 'Add TE lysis buffer to the concentrated DNA', S.GENERIC,
            ((concentrated, R.TEMPLATE), (lysis_buffer, R.CONDITION)), (diluted,),
            changes_molecule=False, source=dangling_source)
    sheared_view = deepcopy(diluted.state)
    sheared_view.note('top', 'The represented shearing product retains the internal bridge interval. '
                             'Genomic flank lengths and the distribution of other products are open.')
    sheared_view.strand('other DNA', [role('Other sheared DNA classes, including fragments without a retained bridge')])
    sheared=treatment(g,'covaris','Shear the contact DNA',S.FRAGMENTATION,diluted,'Covaris S2 shearing to 100–300 bp; a length distribution, not an exact insert',K.CONDITION,R.CONDITION,sheared_view)
    recovered=cleanup(g,'shear_clean','AMPure recovery and two 80% ethanol washes',sheared,sheared.state,label='Recover the sheared DNA on AMPure beads')
    repaired = treatment(
        g, 'library_repair', 'Repair sheared contacts to blunt ends', S.END_REPAIR,
        recovered, 'Fermentas End Repair mix', K.CATALYST, R.CATALYST,
        mark_retained_bridge_biotin(blunt_duplex_scene(
            Construct(recovered.state.strands['top'].segs), label='Blunt library contact DNA')))
    recovered=cleanup(g,'library_repair_clean','0.5% SDS stop and bead recovery',repaired,repaired.state,label='Stop the repair and recover the DNA on beads')
    klenow = g.input('library_a_tail_reagent', 'Klenow fragment (exo−)', K.CATALYST)
    datp = g.input('library_a_tail_datp', 'dATP for the sequencing-library dA ends', K.MOLECULAR)
    tail_buffer = g.input('library_a_tail_buffer', 'NEBuffer 2', K.CONDITION)
    retained_contact = Construct(recovered.state.strands["top"].segs)
    tailed = g.product('library_a_tail_product', 'dA-tailed sequencing-library precursor',
                       K.MOLECULAR, state=mark_retained_bridge_biotin(library_tailed_scene(retained_contact)))
    g.react('library_a_tail', 'Install the sequencing-library dA ends',
            S.TAILING, ((recovered, R.TEMPLATE), (klenow, R.CATALYST),
                        (datp, R.STRUCTURAL), (tail_buffer, R.CONDITION)),
            (tailed,), source='PMC4281301 Online Methods: library end-repair, dA-tailing and sequencing adaptor ligation')
    recovered=cleanup(g,'library_tail_clean','0.5% SDS stop and bead recovery',tailed,tailed.state,label='Stop the dA-tailing and recover the DNA on beads')
    adapter=g.input('library_adapter','3µM Table 23 T-tailed sequencing adapter',K.ADAPTER,state=library_adapter_scene())
    condition=g.input('library_ligation_condition','50 µL 1× Fermentas Rapid ligation buffer; historical formulation unreviewed',K.CONDITION)
    adapter_incubation = g.input('library_ligation_incubation', 'Room temperature for 30 minutes',
                                 K.CONDITION, source='Published version of record, Online Methods pp. 9–10')
    adapted=g.product('library_adapted','sequencing-adapter-bearing source DNA classes',K.MOLECULAR,
        state=adapted_contact_scene(adapter.state, recovered.state),inferred=True)
    g.react('library_ligation','Ligate source sequencing adapters',S.LIGATION,((recovered,R.TEMPLATE),(adapter,R.STRUCTURAL),(condition,R.CONDITION),
         (adapter_incubation,R.CONDITION)),(adapted,),geometry=AdapterLigationGeometry.known(
        'cohesive', adapter.state, recovered.state,
        contact_pairs=tuple((adapter.state.overhangs[0], end) for end in recovered.state.overhangs),
        statement='The Table 23 adapter exposes a 3′ dT compatible with each selected contact-fragment dA. '
                  'The product is the representative duplex receiving this adapter at both ends.'))
    library_scope = 'Published version of record, Online Methods pp. 9–10'
    stopped_adapter = treatment(g, 'stop_library_ligation', 'Stop the completed adapter ligation with SDS',
                                S.QUENCHING, adapted, 'Source 0.5% SDS', K.CONDITION,
                                R.CONDITION, adapted.state, source=library_scope)
    collected = cleanup(g, 'library_adapter_clean', 'Collect the beads after stopping ligation',
                        stopped_adapter, stopped_adapter.state)
    recovered = cleanup(g, 'elute_adapted_library', 'Elute the collected DNA in 200 µL water',
                        collected, collected.state)
    g.declare_reviewed_scope((adapter_incubation.id, 'stop_library_ligation_reagent', 'stop_library_ligation',
                              'elute_adapted_library_condition', 'elute_adapted_library_step'),
                             library_scope)
    capture_source = ('Published Nature Methods version of record, Online Methods: Biotin pulldown, '
                      'whole-genome chromatin interaction library amplification and purification')
    beads = g.input('raw_beads', 'MyOne C1 streptavidin beads', K.MOLECULAR, source=capture_source)
    first_bw = cleanup(g, 'prepare_beads_bw', 'Wash the streptavidin beads in B&W buffer', beads, None)
    bsa = cleanup(g, 'prepare_beads_bsa', 'Wash the retained beads with BSA', first_bw, None)
    final_bw = cleanup(g, 'prepare_beads_final_bw', 'Wash the BSA-treated beads in B&W buffer', bsa, None)
    bw = g.input('bead_resuspend_buffer', '2× B&W buffer for capture', K.CONDITION, source=capture_source)
    washed_beads = g.product('washed_beads', 'Washed streptavidin beads resuspended for DNA capture', K.SELECTION)
    g.react('resuspend_capture_beads', 'Resuspend the washed beads in binding buffer', S.GENERIC,
            ((final_bw, R.TEMPLATE), (bw, R.CONDITION)), (washed_beads,),
            changes_molecule=False, source=capture_source)
    g.declare_reviewed_scope(
        (beads.id, 'prepare_beads_bw_condition', 'prepare_beads_bw_step',
         'prepare_beads_bsa_condition', 'prepare_beads_bsa_step', 'prepare_beads_final_bw_condition',
         'prepare_beads_final_bw_step', bw.id, 'resuspend_capture_beads'), capture_source)
    captured = g.product('captured', 'Streptavidin beads with biotin-enriched DNA',
                         K.MOLECULAR, state=recovered.state)
    flow = g.product('capture_flow', 'Physically removed binding supernatant', K.WASTE)
    capture_condition = g.input('capture_binding_condition',
                                '25 °C for 20 min with constant rotation in 1× B&W buffer',
                                K.CONDITION, source=capture_source)
    g.declare_reviewed_scope((capture_condition.id,), capture_source)
    g.react('capture', 'Bind the biotin-bearing DNA and remove the supernatant',
            S.AFFINITY_CAPTURE, ((recovered, R.TEMPLATE), (washed_beads, R.SELECTION),
                                 (capture_condition, R.CONDITION)),
            (captured, flow), source=capture_source)
    g.discard(flow, 'Capture supernatant; solute composition and recovery remain unresolved.')
    transfer_buffer = g.input('capture_transfer_buffer', 'Binding and Washing Buffer plus TE lysis buffer',
                              K.CONDITION)
    transferred = g.product('transferred_capture', 'DNA-bound beads transferred to a new tube',
                            K.MOLECULAR, state=captured.state)
    g.react('transfer_capture', 'Resuspend the DNA-bound beads and transfer them to a new tube',
            S.GENERIC, ((captured, R.TEMPLATE), (transfer_buffer, R.CONDITION)),
            (transferred,), changes_molecule=False, source=capture_source)
    bw_washed = cleanup(g, 'capture_bw', 'Wash the DNA-bound beads twice with 600 µL of 1× B&W buffer',
                        transferred, transferred.state)
    neb_washed = cleanup(g, 'capture_neb', 'Wash once with 600 µL of 1× NEBuffer 2',
                         bw_washed, bw_washed.state)
    eb_washed = cleanup(g, 'capture_eb', 'Wash once with 600 µL of 1× EB',
                        neb_washed, neb_washed.state)
    eb = g.input('capture_resuspend_buffer', 'Separate 80 µL aliquot of 1× EB for PCR resuspension',
                 K.CONDITION, source=capture_source)
    selected = g.product('capture_wash', 'Washed bead-bound DNA resuspended in EB for PCR',
                         K.MOLECULAR, state=eb_washed.state)
    g.react('capture_resuspend', 'Resuspend washed beads in EB for PCR',
            S.GENERIC, ((eb_washed, R.TEMPLATE), (eb, R.CONDITION)), (selected,),
            changes_molecule=False, source=capture_source)
    forward=g.input('forward','Table23 universal PCR primer; full library landing geometry unassembled',K.OLIGO,state=Construct([Segment('Table 23 forward primer', LIBRARY_FORWARD)]))
    reverse_order = Construct([
        Segment('Common indexed-primer 5′ block', LIBRARY_REVERSE_A1[:24]),
        Segment('Unassigned eight-base index', 'N' * 8, placeholder=True, feature=INDEX),
        Segment('Common indexed-primer 3′ arm', LIBRARY_REVERSE_A1[32:]),
    ], name='Table 23 indexed reverse primer family')
    reverse = g.input('reverse', reverse_order.name, K.OLIGO, state=reverse_order,
                      source='Nature Methods Supplementary Table 23, indexed reverse-primer rows 13–20')
    kapa = g.input('kapa', 'KAPA HiFi HotStart DNA polymerase',
                   K.CATALYST, source=SOURCE + " Whole-genome library amplification.")
    retained = Construct(selected.state.strands['top'].segs,
                         name='Selected retained on-bead fork strand')
    first = PrimerExtension(
        retained, reverse.state, 21,
        "The Table 23 reverse primers share a contact with Adaptor-Lo on the retained fork projection. "
        "Its selected index member is unassigned. A copy through Adaptor-Hi creates "
        "the universal-primer site on the opposite strand.",
    )
    second = PrimerExtension(
        first.product("Representative indexed copy from the retained fork"), forward.state, len(ADAPTOR_HI),
        "The universal primer pairs with the copied Adaptor-Hi sequence.",
    )
    g.annotate(DetailView(selected.id, "INFERRED — universal primer on the copied fork",
                          second.statement, state=second.rows()))
    example = second.product("Selected copied contact with an unassigned index")
    daughter = Scene.duplex(list(example), label='INFERRED — representative library duplex')
    daughter.note('top', 'Both arms come from the checked successive primer copies. '
                  'The study index and insert sequence remain unassigned.')
    amplification_source = ('Published Nature Methods version of record, Online Methods: '
                            'Biotin pulldown, whole-genome chromatin interaction library '
                            'amplification and purification')
    aliquot = g.product('pcr_aliquot', 'One whole-genome PCR aliquot', K.MOLECULAR,
                        state=selected.state)
    rest = g.product('parallel_aliquots', 'Other PCR aliquots of the same preparation',
                     K.MOLECULAR, state=selected.state)
    g.react('allocate_pcr', 'Distribute the bead-bound preparation across about ten PCR reactions',
            S.SPLIT, ((selected, R.TEMPLATE),), (aliquot, rest), source=amplification_source)
    whole_genome_program = g.input('whole_genome_pcr_program', 'Whole-genome DNase Hi-C 9–11-cycle range',
                                   K.CONDITION, source=amplification_source)
    g.declare_reviewed_scope((whole_genome_program.id,), amplification_source)
    original_label = Row(chunks=[('Possible residual starting material on the capture beads', None, False)])
    pcr_mix = MolecularState(
        'Selected PCR daughter and separately retained template class',
        tuple(daughter.rows()) + (original_label,) + tuple(selected.state.rows()),
    )
    products = []
    for key, precursor, label, output_label in (
        ('pcr', aliquot, 'Amplify the representative aliquot', 'Representative aliquot products'),
        ('parallel_pcr', rest, 'Amplify the other aliquots in parallel', 'Other aliquot products'),
    ):
        amplified = g.product(key + '_products', output_label,
                              K.MOLECULAR, state=pcr_mix, inferred=True)
        g.react(key, label, S.PCR,
                ((precursor, R.TEMPLATE), (forward, R.STRUCTURAL),
                 (reverse, R.STRUCTURAL), (kapa, R.CATALYST),
                 (whole_genome_program, R.CONDITION)), (amplified,), source=amplification_source,
                geometry=StrandPCRGeometry(
                    precursor.state,
                    (PCRStrandContact('top', reverse.id, reverse.state, first.anneal_nt),),
                    'The indexed primer family shares the same Adaptor-Lo contact on each retained '
                    'PCR aliquot. The universal primer binds on a conditional daughter. '
                    'The actual index member and occupancy remain open.'))
        products.append(amplified)
    pooled = g.product('pooled_pcr', 'Pooled PCR products from this whole-genome library',
                       K.MOLECULAR, state=products[0].state)
    g.react('pool_pcr', 'Pool products from the parallel PCR tubes', S.POOL,
            tuple((product, R.TEMPLATE) for product in products), (pooled,))
    size_source = 'Published whole-genome library amplification; Agencourt AMPure XP 000387v001, PCR purification'
    size_bound = cleanup(g, 'library_bind',
                         'INFERRED reference — retain the selected PCR fraction on AMPure XP beads',
                         pooled, daughter)
    size_washed = cleanup(g, 'library_bead_wash',
                          'INFERRED reference — wash the library while it remains bead-bound',
                          size_bound, size_bound.state)
    library = cleanup(g, 'library', 'INFERRED reference — elute the size-fractionated library',
                      size_washed, size_washed.state)
    g.declare_reviewed_scope(
        ('library_bind_condition', 'library_bind_step', 'library_bead_wash_condition',
         'library_bead_wash_step'), size_source,
    )
    aliquot = g.product('nanodrop_sample', 'Separate NanoDrop concentration aliquot', K.QC)
    sequenced = g.product('sequencing_library', 'Whole-genome chromatin-contact library', K.LIBRARY,
                          state=library.state)
    g.react('allocate_library_qc', 'Separate a concentration measurement aliquot from the purified library',
            S.SPLIT, ((library, R.TEMPLATE),), (sequenced, aliquot),
            source=amplification_source)
    instrument = g.input('nanodrop_instrument', 'NanoDrop-1000 spectrophotometer',
                         K.CONDITION, source=amplification_source)
    measured = g.product('nanodrop_measurement', 'Measured purified library concentration', K.QC)
    analyzed = g.product('nanodrop_analyzed_sample', 'Analytical material measured outside the library', K.QC)
    g.react('measure_library_concentration', 'Quantify the purified library by NanoDrop',
            S.GENERIC, ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (measured, analyzed),
            changes_molecule=False, source=amplification_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Recorded concentration.'))
    g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'Separate analytical material.'))
    g.declare_reviewed_scope(('allocate_library_qc', 'nanodrop_instrument',
                              'measure_library_concentration'), amplification_source)
    hiseq = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION,
                    source=amplification_source)
    submitted = g.product('library_at_acquisition', 'Retained whole-genome contact library for HiSeq',
                          K.LIBRARY, state=sequenced.state, source=amplification_source)
    g.react('submit_library', 'Submit the retained contact library to HiSeq',
            S.GENERIC, ((sequenced, R.TEMPLATE), (hiseq, R.CONDITION)), (submitted,),
            changes_molecule=False, source=amplification_source)
    g.declare_reviewed_scope((hiseq.id, 'submit_library', submitted.id), amplification_source)
    for primer, strand in zip(MATE_REFERENCE_PRIMERS, ('bottom', 'top')):
        contact = PrimerExtension(
            Construct(submitted.state.strands[strand].segs, name=f"Retained {strand} library strand"),
            Construct([Segment(primer.name, primer.seq, inferred=True)]),
            len(primer.seq),
            f"The legacy PE {primer.role} primer from Illumina document 1000000002694 v00 p. 30 "
            f"has one complementary interval on the {strand} strand of the submitted "
            "Table 23 library reference.",
        )
        g.annotate(DetailView("submit_library", f"INFERRED — legacy PE {primer.role} contact on the retained library",
                              contact.statement + " The primer loaded in the study and the acquired "
                              "index role remain unassigned.", state=contact.rows()))
    mate_use = 'Remove adapter and primer tracts, then align the remaining fragment.'
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 101, 'Read 2': 101},
        deposited_reads=tuple(
            DepositedReadLayout(run, (('Read 1', 101), ('Read 2', 101)),
                                K562_EXPERIMENT_XML)
            for run in ('SRR1248177', 'SRR1248178', 'SRR1248179')
        ),
        read_uses={'Read 1': mate_use, 'Read 2': mate_use},
        limitation='The published library preparation states 101 bases per mate. For the selected '
                   'K562 replicate SRX520273, complete per-mate archive statistics '
                   'report a fixed 101-base span for every mate in all three runs. '
                   'The published mapping method assigns demultiplexing and '
                   'adapter-fragment extraction to analysis of the acquired pairs. The retained '
                   '25–80-base intervals are mapping inputs. Physical primer and index geometry remain unresolved.'))
    g.declare_reviewed_scope(('cells','fix_reagent','fix','quench_reagent','quench','cell_wash_condition','cell_wash_step','sds_reagent','sds','nuclei_wash_condition','nuclei_wash_step','rnase_buffer_reagent','rnase_buffer','dnase_reagent','dnase','stop_dnase_reagent','stop_dnase','digest_ampure','mix_digest_beads','allocate_digest_tubes','digest_clean_condition','digest_clean_step','repair_reagent','repair','repair_clean_condition','repair_clean_step','a_tail_reagent','a_tail','tail_clean_condition','tail_clean_step','biotin_bridge','blunt_blocker','bridge_ligase','bridge_ligation','bridge_clean_condition','bridge_clean_step','phosphorylate_reagent','phosphorylate','gel','proximity_ligase','proximity','melt_reagent','melt','agarase_reagent','agarase','concentrate_condition','concentrate_step','proteinase_reagent','proteinase','glycoblue','precipitation_supplies','precipitate_dna','dna_recovery_condition','dna_recovery_step','dangling_treatment_reagent','dangling_treatment','stop_dangling_reagent','stop_dangling','dangling_concentrate_condition','dangling_concentrate_step','covaris_reagent','covaris','shear_clean_condition','shear_clean_step','library_repair_reagent','library_repair','library_repair_clean_condition','library_repair_clean_step','library_a_tail_reagent','library_a_tail_datp','library_a_tail_buffer','library_a_tail','library_tail_clean_condition','library_tail_clean_step','library_adapter','library_ligation_condition','library_ligation','library_adapter_clean_condition','library_adapter_clean_step','capture','capture_transfer_buffer','transfer_capture','capture_bw_condition','capture_bw_step','capture_neb_condition','capture_neb_step','capture_eb_condition','capture_eb_step','capture_resuspend_buffer','capture_resuspend','forward','reverse','kapa','allocate_pcr','pcr','parallel_pcr','pool_pcr','library_condition','library_step'),g.authority)
    g.declare_reviewed_scope(('dangling_dntps', 'shear_buffer', 'prepare_shear'), dangling_source)
    g.declare_reviewed_scope(('sequencing_library',), g.authority)
    g.add_source_item(SourceItem('native_bridge_and_index_geometry','Remaining native strand and index assembly',
                                 'The published whole-genome Methods and Supplementary Table 23 establish '
                                 'separate bridge/blocker and sequencing-adapter stocks and the universal and '
                                 'indexed library PCR orders. The K562 replicate SRX520273 establishes its '
                                 'paired insert acquisition. The occupied bridge and insert strands in the '
                                 'recovered library, selected index member and index acquisition remain open.'))
    g.cover_source_item(SourceCoverage('native_bridge_and_index_geometry', 'modelled', 'sequencing_library',
        'Reviewed 2026-12-20: version-of-record Online Methods (whole-genome route, bridge and '
        'adaptor ligation, biotin pulldown, library amplification) and Supplementary Table 23. '
        'The Methods amplify with "the standard Illumina paired-end indexed primer pairs" printed in '
        'Table 23, so the outer library and read-primer contacts are standard Illumina chemistry, drawn '
        'as inferred under the 2026-12-20 vendor rule. No further procedural original is delegated '
        'for the library: the "previously described" citation concerns H1 cell culture, outside the '
        'selected K562 route, and the 2021 Gridina cookbook is a later comparison, not a procedural '
        'source. The occupied strands in the recovered population, the study index member and the '
        'index cycles remain open questions shown on the page.'))
    g.annotate(SourceDiscrepancy('a_tail','Published first dA-tail dATP values differ',
        (SourceClaim('Version of record, end repair and dA-tailing', '0.15 mM dATP'),
         SourceClaim('Same paragraph, stock volume and reaction volume', '3 µL of 20 mM in 300 µL gives 0.20 mM')),
        'The first-stage concentration is left unassigned.',
        'The two source descriptions are numerically inconsistent.',
        'The actual chromatin dA-tailing concentration remains unresolved.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy('sequencing_library','Published read lengths differ',
        (SourceClaim('Version of record, whole-genome library amplification', '101 bases per paired-end read'),
         SourceClaim('Version of record, mapping and processing', '150 bases per paired-end read')),
        'The model uses 101 bases per mate for the selected K562 replicate.',
        'SRR1248177, SRR1248178 and SRR1248179 each store two 101-base mates across '
        'the full run, corroborating the preparation Methods for this replicate.',
        'Physical index cycles and the scope of the reported 150-base layout remain unresolved.'))
    return g

def selftest():
    import re
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();source=Source(sources_root()/HERE.parent.name/'nmeth.3205_supp_NIHMS641840-supplement-S23.xlsx.txt','Associated Table23 bridge/adaptor originals')
    if have(c,source):
        text=re.sub(r'\s+','',source.path.read_text())
        for label,written in [('biotin bridge','/5Phos/GCTGAGGGA/iBiodT/C'),('bridge bottom',BIO_BOTTOM),('blunt blocker top',BLOCK_TOP),('blunt blocker bottom',BLOCK_BOTTOM)]:
            c(label+' complete source transcription',written in text)
    g=protocol_graph();c('Selected source scope satisfies publication requirements',g.publication_problems(),[])
    c('Finished marker follows the publishable graph','data-protocol-complete="true"' in render_page())
    c('Capture uses physically washed beads',[port.material for port in g.steps['capture'].inputs if port.role is R.SELECTION],['washed_beads'])
    c('BSA is followed by a separate B&W wash before capture resuspension',
      (g.steps['prepare_beads_final_bw_step'].inputs[0].material,
       g.steps['resuspend_capture_beads'].inputs[0].material),
      ('prepare_beads_bsa', 'prepare_beads_final_bw'))
    c('Washes process transferred DNA-bound beads',
      g.steps['capture_bw_step'].inputs[0].material, 'transferred_capture')
    c('Parallel PCR allocation receives the washed bead preparation',
      g.steps['allocate_pcr'].inputs[0].material, 'capture_wash')
    c('Each PCR consumes its allocated aliquot',
      [g.steps[key].inputs[0].material for key in ('pcr', 'parallel_pcr')],
      ['pcr_aliquot', 'parallel_aliquots'])
    c('Size fractionation receives pooled PCR products',
      g.steps['library_bind_step'].inputs[0].material, 'pooled_pcr')
    c.report()
