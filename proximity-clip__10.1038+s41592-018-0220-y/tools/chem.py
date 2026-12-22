"""Protocol-owned source-qualified Proximity-CLIP graph and page."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,MolecularState,Scene,Segment,Workflow,revcomp,feature,oligo,panel,workflow_from_protocol_graph,workflow_panel
from illumina import NEBNEXT_UNIVERSAL_PRIMER, P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from page import head,info
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,SourceClaim,SourceDiscrepancy,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_views import render_annotations
from seqprimers import SeqPrimer, read_spec, read_spec_table
from protocol_graph import SourceCoverage

PAGE_FILE = 'proximity_clip.html'
HERE_DIR = Path(__file__).resolve().parents[1].name
TITLE = 'Proximity-CLIP human RNA footprint library'
FOOTPRINT_ADAPTER_VARIANTS = (
    ('29.49', 'ATAGTA'),
    ('29.50', 'TCATAG'),
)


def three_prime_adapter_segments():
    return (
        Segment('Unassigned 3′ adapter variant prefix', 'XXXXXXXX', placeholder=True),
        Segment('Shared Table 1 3′ adapter body', TRUSEQ_SMALL_RNA_RA3),
    )


def five_prime_adapter_scene():
    scene = Scene()
    scene.strand('5′ RNA adapter', [Segment(
        'Table 1 RNA adapter', TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'))])
    scene.ligation_end('5′ RNA adapter', 'Table 1 RNA adapter',
                       kind='single-strand', polarity='3-prime', owner='adapter',
                       text='3′ end participates in Rnl1 ligation to the footprint 5′ end.')
    return scene



def ligated_footprint_scene():
    scene = Scene()
    scene.strand('Doubly ligated footprint', [
        Segment('Table 1 RNA adapter', TRUSEQ_SMALL_RNA_RA5.replace('T', 'U')),
        Segment('RNA footprint', '[footprint RNA]', placeholder=True),
        *three_prime_adapter_segments(),
    ])
    return scene


FORWARD_PRIMER_ARM = 'GTTCAGAGTTCTACAGTCCGA'


RPI_SHARED_3P = 'GTGACTGGAGTT' + revcomp(TRUSEQ_SMALL_RNA_RA3)


def rpi_segments():
    return (
        Segment('Shared Table 1 RPI P7 segment', P7, inferred=True),
        Segment('Unassigned Table 1 RPI index', 'N' * 6, placeholder=True, inferred=True,
                feature=feature('footprint_rpi_index', 'sample_index', 'unknown')),
        Segment('Shared Table 1 RPI 3′ segment', RPI_SHARED_3P, inferred=True),
    )


NEBNEXT_INDEX_SHARED_3P = 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'


def nebnext_index_segments():
    """Fixed arms shared by the NEBNext Index primers printed in Table 1 items 40–53."""
    return (
        Segment('Shared NEBNext Index P7 segment', P7),
        Segment('Unassigned NEBNext index (printed members have 6 or 8 bases)', 'N' * 6,
                placeholder=True,
                feature=feature('intact_nebnext_index', 'sample_index', 'unknown')),
        Segment('Shared NEBNext Index 3′ segment', NEBNEXT_INDEX_SHARED_3P),
    )


def conditional_first_strand():
    return Construct([
        *rpi_segments(),
        Segment('Copy of unassigned eight-base 3′ adapter prefix', 'XXXXXXXX',
                placeholder=True, inferred=True),
        Segment('Footprint-derived DNA', 'X' * 24, placeholder=True, inferred=True),
        Segment('Complete copied 5′ adapter', revcomp(TRUSEQ_SMALL_RNA_RA5), inferred=True),
    ], name='Conditional full copy of the doubly adapted footprint')


def forward_pcr_primer():
    return Construct([Segment('P5 tail', P5), Segment('Forward primer arm', FORWARD_PRIMER_ARM)],
                     name='Table 1 forward primer')


def first_strand_view(footprint):
    scene = Scene()
    scene.strand('cDNA strand', list(conditional_first_strand()),
                 label='INFERRED — full-extension cDNA class initiated by a Table 1 RPI')
    scene.note('cDNA strand', 'The represented class includes complete copying of the 5′ adapter. '
               'The native distribution of cDNA lengths and the chosen RPI remain open.')
    scene.strand('Original adapter-bearing RNA', footprint.segs,
                 label='Co-carried RNA template, pairing and former peptide attachment open')
    return scene


def reverse_primer_copy_contact():
    view = Scene()
    shared = rpi_segments()[-1]
    copied = Segment('Complement copied from the RPI 3′ segment',
                     revcomp(shared.top), inferred=True)
    view.strand('opposite cDNA strand', (copied,),
                label='Conditional opposite-strand copy of the shared RPI interval')
    view.anneal('reverse PCR primer', rpi_segments(), to='opposite cDNA strand',
                pair=(shared.name, copied.name), label='RPI binding at its shared 3′ interval')
    return view


def rt_primer_contact():
    """Local reference shared by both written adapter candidates and all listed RPIs."""
    scene = Scene()
    adapter = Segment('Shared 3′ adapter body', TRUSEQ_SMALL_RNA_RA3, inferred=True)
    primer = Segment('Shared RPI 3′ priming arm', revcomp(adapter.top), inferred=True)
    scene.strand('Adapter-bearing RNA footprint', [
        Segment('Footprint and variable adapter prefix', '[footprint and adapter prefix]',
                placeholder=True), adapter,
    ])
    scene.anneal('Reverse primer contact', [primer], to='Adapter-bearing RNA footprint',
                 pair=(primer.name, adapter.name), label='RPI priming arm')
    return scene


def forward_primer_contact():
    remainder = TRUSEQ_SMALL_RNA_RA5[len(FORWARD_PRIMER_ARM):]
    scene = Scene()
    scene.strand('Reference cDNA strand', [
        Segment('Other first-strand sequence', '[footprint and 3′ adapter side]', placeholder=True),
        Segment('Remaining 5′ adapter copy', revcomp(remainder), inferred=True),
        Segment('5′ adapter contact', revcomp(TRUSEQ_SMALL_RNA_RA5[:-len(remainder)]), inferred=True),
    ], rev=True)
    scene.anneal('Table 1 forward primer',
                 [Segment('P5 tail', P5), Segment('Forward primer arm', FORWARD_PRIMER_ARM)],
                 to='Reference cDNA strand', pair=('Forward primer arm', '5′ adapter contact'),
                 above=True)
    return scene



def conditional_footprint_amplicon():
    f_copy = PrimerExtension(conditional_first_strand(), forward_pcr_primer(), len(FORWARD_PRIMER_ARM),
                             'Select the first strand that copies through the 5′ adapter.')
    reverse = Construct(rpi_segments())
    r_copy = PrimerExtension(f_copy.product(), reverse, len(RPI_SHARED_3P),
                             'Select a reciprocal copy that exposes the shared reverse contact.')
    return Scene.duplex(list(r_copy.product()), label='INFERRED — conditional footprint amplicon')


def render_page():
    from protocol_views import PlanLimitationSection

    graph = protocol_graph()
    start = graph.materials['foot_recovered_rna']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('ligation3_selected_band', 'Attach the 3′ adapter to the footprint',
         'The two Table 1 candidates share the RPI contact interval. The study-selected variant remains open.'),
        ('ligation5_selected_band', 'Attach the 5′ RNA adapter',
         'The additional adapter supplies the reverse-transcribed forward-primer contact.'),
        ('cdna', 'INFERRED — copy the doubly ligated footprint',
         'In the displayed full-copy class, cDNA retains the initiating RPI and the 5′ adapter copy.'),
        ('pippin_kept', 'Amplify the cDNA and recover the footprint-sized library',
         'The conditional duplex uses the checked founding forward contact. The chosen RPI and actual read initiation remain open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    from protocol_views import SequencingReadout, SourceRead
    footprint_readout = SequencingReadout(
        'pippin_kept',
        caption='INFERRED — size-selected footprint library with the checked local primer contacts '
                'and the candidate TruSeq Small RNA Read 1 entry',
        reads=(SourceRead('Read 1', '26.91 / 40.05 mean stored bases',
                          'Protected RNA insert used for mapping and diagnostic T-to-C cluster calls',
                          'include'),),
    )
    return '\n'.join((
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p><a href="01_proximity_clip.html">Research notes</a></p>',
        info('Footprint library from the human APEX2-NES preparation in '
             '<a href="https://doi.org/10.1038/s41592-018-0220-y">Benhalevy et al.</a> '
             'The ligated footprint shows the 5′ RNA adapter and the body shared by both 3′ adapter variants in Supplementary Table 1. '
             'The forward-primer contact is INFERRED on a complete 5′ adapter copy. '
             'The study-selected 3′ adapter variant and RPI index, the 3′ adapter block and the acquisition cycles are not assigned in the reviewed sources. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the recovered footprint to its selected library</h2>',
        workflow_panel(retained),
        '<details><summary>Full footprint library preparation and PCR selection</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'pippin_kept', stop_steps=frozenset({'foot_gel_precipitate'}))),
        '</details>',
        '<details><summary>Footprint size selection and RNA recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'foot_gel_precipitate_retained', stop_steps={'foot_ethanol'})),
        '</details>',
        '<details><summary>Both printed 3′ adapter variants</summary>',
        info('Supplementary Table 1 gives orders 29.49 and 29.50. The protocol '
             'specifies preadenylation and a sample-specific choice. The selected '
             'variant, role of the two N bases and 3′ terminal block are not assigned. '
             'The cited PAR-CLIP predecessor (Benhalevy et al. 2017) prints its own adapter '
             'family with a 3′ aminohexyl block; that family has a different body.'),
        *(oligo('Footprint adapter ' + name, (Segment('Variable positions', 'NN', placeholder=True),
                 Segment('Variant interval', prefix), Segment('Shared adapter body', TRUSEQ_SMALL_RNA_RA3)),
                 mods='App') for name, prefix in FOOTPRINT_ADAPTER_VARIANTS),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Separate captured intact RNA library</summary>',
        info('Published step 79 specifies 10-minute fragmentation and reserves rRNA '
             'depletion for total-RNA controls. INFERRED stages follow the later E7530 '
             'manual (standard NEBNext chemistry); the study kit revision and adapter lot are not assigned.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'intact_library_kept')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>The footprint Read 1 supplies protected RNA sequence for mapping and diagnostic '
        'T-to-C cluster calls. A separate intact RNA Read 1 supplies transcript sequence.</p>',
        '<h3>Footprint library</h3>',
        footprint_readout.render_library(graph),
        PlanLimitationSection('pippin_kept', 'footprints').render(graph),
        '<h3>Intact RNA library</h3>',
        read_spec_table((
            read_spec('Read 1', '50 fixed stored bases',
                      'Transcript sequence in the separate intact RNA preparation', 'include'),
        ), 'Intact bound RNA GSM2989387 runs SRR6701083 and SRR6701084 each have one populated, '
           'fixed 50-base field. Physical cycle settings, index assignments and sequencing-primer '
           'geometry are not assigned.'),
        PlanLimitationSection('intact_library_kept', 'intact RNA').render(graph),
        '</section>',
        '</main>',
    ))


def clean(g,key,x,procedure,*,state=None,kind=K.MOLECULAR):
    reagent=g.input(key+'_condition',procedure,K.CONDITION)
    out=g.product(key+'_kept','Recovered source preparation; exact molecular recovery/carryover unquantified',kind,state=state)
    waste=g.product(key+'_separated','Actual separated source workup fractions; no ideal molecular partition assumed',K.WASTE)
    ports=[(x,R.TEMPLATE),(reagent,R.CONDITION)]
    if 'GlycoBlue' in procedure:
        carrier=g.input(key+'_carrier','Actual source GlycoBlue molecular carrier; carryover unassigned',K.MOLECULAR);ports.append((carrier,R.STRUCTURAL))
    g.react(key,procedure,S.CLEANUP,ports,(out,waste));g.discard(waste,'Actual source physical workup only.');return out

def op(g,key,x,label,kind,*,reagent=None,catalyst=False,product=None,reason='',changes_molecule=True,molecular=False):
    ports=[(x,R.TEMPLATE)]
    if reagent:
        stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION);ports.append((stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION))
    if molecular and kind in {S.CHEMICAL_CONVERSION,S.CROSS_LINKING}:
        cond=g.input(key+'_conditions',label+'; sourceconditions, notanotherphysicaldose',K.CONDITION);ports.append((cond,R.CONDITION))
    out=g.product(key+'_product',product or label+'; reaction remnants/carryover remain unassigned',K.MOLECULAR)
    g.react(key,label,kind,ports,(out,),reason=reason,changes_molecule=changes_molecule);return out

def adenylated_adapter_view():
    view = Scene()
    parts = three_prime_adapter_segments()
    view.strand('adapter', parts, mod5='App')
    name = parts[0].name
    view.ligation_end('adapter', name, kind='single-strand', polarity='5-prime',
                      owner='adapter', text='Activated adapter end named in MOESM3 steps 84–87.')
    return view


def three_prime_ligation_product():
    view = Scene()
    view.strand('RNA', [
        Segment('Footprint RNA', '[footprint RNA]', placeholder=True),
        *three_prime_adapter_segments(),
    ])
    view.junction('RNA', 'Footprint RNA', 'Unassigned 3′ adapter variant prefix',
                  'Reported RNA-to-adapter join; selected prefix remains open')
    return view
SOURCE='Benhalevy et al. 2018 DOI 10.1038/s41592-018-0220-y; published Supplementary Protocol MOESM3 steps 33–109 and published Nature Methods Methods (sRNA and RNA-seq library preparation, HiSeq 2500/3000 sequencing).'
@dataclass(frozen=True)
class SelectedCrosslinkedRNA:
    sequence:str
    four_su:frozenset[int]
    protein_adducts:frozenset[int]
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='U' for i in self.four_su) or not self.protein_adducts<=self.four_su:raise ValueError('selected photoreactive class needs actual U-origin4SU and explicitly selected crosslink sites')
    def first_dna(self,diagnostic_sites=frozenset()):
        if not diagnostic_sites<=self.protein_adducts:raise ValueError('selected diagnostic copying sites must be supplied crosslink positions; no universal mismatch prediction')
        bases=[{'A':'T','C':'G','G':'C','U':'A'}[b] if i not in diagnostic_sites else 'G' for i,b in enumerate(self.sequence)]
        return ''.join(reversed(bases))

def protocol_graph():
    g=ProtocolGraph('Proximity-CLIP — published intact-RNA and footprint routes',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source targeted APEX2-expressing cells with4SU metabolic labeling; exact recording sites unassigned',K.MOLECULAR,primary=True)
    x=op(g,'bp',x,'Source BP500µM30min followed by H2O2final1mM1min',S.CHEMICAL_CONVERSION,reagent='Actual BP/H2O2 molecularcontributors; APEX2 alreadyexpressedincells',molecular=True,product='Local protein-biotin labeling plus RNA/cell material; no automatic covalent RNA-biotin assignment')
    x=op(g,'uv_crosslink',x,'Source three quencher washes then UV0.4J/cm2 at312–365nm during quenching',S.CROSS_LINKING,reagent='Actual Trolox/ascorbate/azide molecularquenchers; UV iscondition',molecular=True,product='Selected4SU–protein crosslinked RNPs with protein-biotin and other/background material')
    x=clean(g,'harvest',x,'Source cell harvest/pellet; microscopy fixation excluded')
    x=op(g,'lysis',x,'Source preparative RIPA lysis',S.EXTRACTION,reagent='source RIPA/protease inhibitors/quenchers')
    x=clean(g,'clarify',x,'Source15,000g10min4°C clarification')
    bead=g.input('beads','Source60µl streptavidin beads,1hRT capture, specified RIPA/KCl/carbonate/urea/NP40 washes',K.SELECTION)
    bound=g.product('bound','Captured protein-biotin RNP preparation plus possible background',K.MOLECULAR);ft=g.product('saved_ft','Source saved capture flowthrough for analysis; exact downstream disposition unassembled',K.MOLECULAR)
    g.react('capture','Source preparative streptavidin capture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(bead,R.SELECTION)),(bound,ft));g.mark_terminal(Terminal(ft.id,Disposition.UNRESOLVED,'Source saves flowthrough; not silently discarded.'))
    bound=clean(g,'bound_washes',bound,'Source preparative bead wash sequence')
    intact=g.product('intact','Source intact-RNA aliquot; no RNaseT1 treatment',K.MOLECULAR);foot=g.product('foot','Source footprint aliquot',K.MOLECULAR);ms=g.product('ms','Separate source mass-spectrometry aliquot, not a proteinNGS library',K.MOLECULAR)
    g.react('aliquot','Source final-wash bead split: intactRNAseq/footprints/MS',S.SPLIT,((bound,R.TEMPLATE),),(intact,foot,ms));g.mark_terminal(Terminal(ms.id,Disposition.UNRESOLVED,'Proteomics route outside RNA NGS model scope.'))
    foot=op(g,'rnase_t1',foot,'RNaseT1 1U/µl15min22°C; retain reaction products before washing',S.DIGESTION,reagent='source RNaseT1',catalyst=True)
    foot=clean(g,'t1_wash',foot,'Source RNaseT1 and dephosphorylation-buffer washes')
    foot=op(g,'cip',foot,'Source CIP10min37°C',S.DEPHOSPHORYLATION,reagent='source CIP/end-processing reagent; full RNA terminal products unassembled',catalyst=True)
    foot=clean(g,'cip_wash',foot,'Source CIP washes and PNK-buffer exchange')
    pnk=g.input('pnk_enzyme','Actual source T4PNK forhotlabeling; nosecondfreshaddition',K.CATALYST)
    hot=g.input('hot_atp','Actual source gamma32P-ATP molecularphosphatedonor; tracer notsequenceidentifier',K.MOLECULAR)
    hot_rna=g.product('hot_rna','HotlabelingRNA mixture; copresentenzymecomponent representedseparately',K.MOLECULAR);retained_pnk=g.product('retained_pnk','Same-tube retainedPNK catalyst, notisolatedphysicalfraction',K.CATALYST)
    g.react('pnk_hot','Source hotPNKlabeling30min37C',S.PHOSPHORYLATION,((foot,R.TEMPLATE),(pnk,R.CATALYST),(hot,R.STRUCTURAL)),(hot_rna,retained_pnk))
    cold=g.input('cold_atp','Actual freshcoldATP to100uMfinal; source5min37C',K.MOLECULAR)
    out=g.product('pnk_product','SourcephosphorylatedRNA plusretainedreagents; isotope/terminalconversionfractionsunassigned',K.MOLECULAR)
    g.react('pnk','SourcecoldATPaddition withretainedPNK5min37C',S.PHOSPHORYLATION,((hot_rna,R.TEMPLATE),(retained_pnk,R.CATALYST),(cold,R.STRUCTURAL)),(out,));foot=out
    wash_condition=g.input('pnk_wash_condition','Published steps46–47: magnetize beads and wash five times with1ml PNK buffer without DTT',K.CONDITION)
    washed=g.product('pnk_wash_kept','Recovered source bead preparation after PNK washes; molecular carryover unquantified',K.MOLECULAR)
    marker=g.product('pnk_wash_qc','Source saved50µl radioactive first-wash aliquot for marking subsequent Urea-PAGEs; composition unassigned',K.QC)
    wash_rest=g.product('pnk_wash_separated','Remaining radioactive wash fractions after saved QC aliquot; exact material partition unquantified',K.WASTE)
    g.react('pnk_wash','Published steps46–47: preserve50µl first-wash marker separately from remaining washes',S.CLEANUP,((foot,R.TEMPLATE),(wash_condition,R.CONDITION)),(washed,marker,wash_rest))
    g.mark_terminal(Terminal(marker.id,Disposition.QC,'Published MOESM3 step46/source533–534: saved radioactive wash marks later Urea-PAGEs; marker composition and later fate unassembled.'))
    g.discard(wash_rest,'Remaining source wash material only; saved50µl QC marker excluded.')
    foot=washed
    released={}
    for key,current in (('intact',intact),('foot',foot)):
        current=op(g,key+'_pk',current,'Source three sequential ProteinaseK50°C30min incubations',S.DEPROTEINIZATION,reagent='source sequential ProteinaseK additions',catalyst=True,product='RNA-containing preparation plus peptide/protein/bead remnants; no automatic crosslink reversal or label transfer')
        current=clean(g,key+'_magnet',current,'Source magnetize beads, transfer RNA-containing supernatant and discard beads')
        current=clean(g,key+'_organic',current,'Source acidic phenol/chloroform then chloroform aqueous recovery')
        current=clean(g,key+'_ethanol',current,'Source GlycoBlue/ethanol RNA recovery')
        released[key]=current
    intact_protocol = 'Published Supplementary Protocol, materials and step 79'
    e7530_reference = 'NEB E7530 manual v10.1 (May 2020), §§3.1A–3.5; later kit-family reference'
    fragmentation = g.input('intact_fragment_condition', '10-minute RNA fragmentation',
                            K.CONDITION, source=intact_protocol)
    fragmented = g.product('intact_fragmented', 'Fragmented captured RNA', K.MOLECULAR)
    g.react('intact_fragment', 'Fragment the recovered captured RNA for 10 minutes',
            S.FRAGMENTATION, ((released['intact'], R.TEMPLATE), (fragmentation, R.CONDITION)),
            (fragmented,), source=intact_protocol)

    primer = g.input('intact_rt_primer', 'Random primer stock in the E7530 reference',
                     K.OLIGO, inferred=True, source=e7530_reference)
    rt = g.input('intact_rt_enzyme', 'First-strand reverse transcriptase',
                 K.CATALYST, inferred=True, source=e7530_reference)
    first = g.product('intact_first_strand', 'First-strand cDNA and RNA reaction material',
                      K.MOLECULAR, inferred=True)
    g.react('intact_rt', 'INFERRED — make first-strand cDNA with random primers',
            S.REVERSE_TRANSCRIPTION, ((fragmented, R.TEMPLATE),
                                      (primer, R.STRUCTURAL), (rt, R.CATALYST)),
            (first,), source=e7530_reference)

    second_mix = g.input('intact_second_mix', 'E7530 second-strand enzyme mixture',
                         K.CATALYST, inferred=True, source=e7530_reference)
    insert = Segment('Unknown cDNA insert', 'NNNNNNNN', placeholder=True, inferred=True)
    duplex = Scene.duplex([insert], label='Selected double-stranded cDNA')
    second = g.product('intact_duplex', 'Double-stranded cDNA and reaction companions',
                       K.MOLECULAR, state=duplex, inferred=True)
    g.react('intact_second_strand', 'INFERRED — synthesize the complementary DNA strand',
            S.EXTENSION, ((first, R.TEMPLATE), (second_mix, R.CATALYST)),
            (second,), source=e7530_reference)
    recovered = clean(g, 'intact_cdna_cleanup', second,
                      'INFERRED — purify double-stranded cDNA', state=duplex)

    end_mix = g.input('intact_end_mix', 'E7530 end-repair and dA-tailing enzyme mix',
                      K.CATALYST, inferred=True, source=e7530_reference)
    da = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphates=(None, None),
                                           overhang_inferred=True),
                         label='Selected dA-tailed double-stranded cDNA')
    ready = g.product('intact_end_ready', 'End-prepared cDNA and reaction companions',
                      K.MOLECULAR, state=da, inferred=True)
    g.react('intact_end_prep', 'INFERRED — repair and dA-tail the purified cDNA',
            S.END_REPAIR, ((recovered, R.TEMPLATE), (end_mix, R.CATALYST)),
            (ready,), source=e7530_reference)

    oligo_stock = g.input('intact_oligo_stock',
                          'Separately supplied Illumina oligo kit in the E7530 reference',
                          K.MOLECULAR, inferred=True, source=e7530_reference)
    adapter_view = Scene()
    adapter_view.strand('adapter stock', [Segment('Unassigned historical adapter',
                                                '[ordered strands and termini unassigned]', placeholder=True)])
    adaptor = g.product('intact_adaptor', 'Sequencing adapter contribution, study order unassigned',
                        K.ADAPTER, state=adapter_view, inferred=True)
    user = g.product('intact_user', 'USER supplied with the comparator adapter kit',
                     K.CATALYST, inferred=True)
    forward = g.product('intact_index_forward',
                        'INFERRED — NEBNext Universal PCR primer (standard vendor order)',
                        K.OLIGO, inferred=True,
                        state=Construct([Segment('NEBNext Universal PCR primer',
                                                 NEBNEXT_UNIVERSAL_PRIMER, inferred=True)]))
    reverse = g.product('intact_index_reverse',
                        'NEBNext Index primer family printed in Supplementary Table 1 items 40–53',
                        K.OLIGO, inferred=True, state=Construct(nebnext_index_segments()))
    g.react('intact_oligo_inventory', 'Identify the co-present adapter, USER and PCR primer contributions',
            S.GENERIC, ((oligo_stock, R.TEMPLATE),), (adaptor, user, forward, reverse),
            changes_molecule=False, source=e7530_reference)
    g.declare_reviewed_scope(('intact_oligo_stock', 'intact_oligo_inventory'), e7530_reference)
    ligase = g.input('intact_ligase', 'Ligase mix for adapter attachment',
                     K.CATALYST, inferred=True, source=e7530_reference)
    adapted_view = Scene.duplex([insert], label='Selected cDNA interior after comparator ligation')
    adapted_view.note('top', 'The adapter bodies and sealed junctions remain unassigned.')
    adapted = g.product('intact_adapted', 'Adapter ligation mixture, exact complexes unassigned',
                        K.MOLECULAR, state=adapted_view, inferred=True)
    g.react('intact_ligate', 'INFERRED — ligate adapters to the prepared cDNA', S.LIGATION,
            ((ready, R.TEMPLATE), (adaptor, R.STRUCTURAL), (ligase, R.CATALYST)),
            (adapted,), geometry=AdapterLigationGeometry.unavailable(
                'The reference kit supports a dA-tailed cDNA substrate. The study adapter '
                'structure and occupied junction remain unresolved.', ready.state, adaptor.state),
            source=e7530_reference)

    finishing_reference = 'NEB E7530 manual v10.1 (May 2020), §§3.5–3.8; later kit-family reference'
    opened_interval = Scene.duplex([
        Segment('Unassigned left terminal region', 'X' * 8, placeholder=True, inferred=True),
        insert,
        Segment('Unassigned right terminal region', 'X' * 8, placeholder=True, inferred=True),
    ], label='INFERRED — shared cDNA interval after comparator adapter opening')
    opened = g.product('intact_opened_adapter', 'Representative opened comparator adapters on ligated cDNA',
                       K.MOLECULAR, state=opened_interval, inferred=True)
    g.react('intact_open_adapter', 'INFERRED — open the ligated reference adapters with USER',
            S.DIGESTION, ((adapted, R.TEMPLATE), (user, R.CATALYST)), (opened,),
            source=finishing_reference)
    ligation_cleanup = clean(g, 'intact_ligation_cleanup', opened,
                             'INFERRED — purify the opened adapter-bearing cDNA with AMPure XP',
                             state=opened.state)
    pcr_mix = g.input('intact_index_mix', 'Kit-family high-fidelity PCR mixture',
                      K.CATALYST, inferred=True, source=finishing_reference)
    amplified = g.product('intact_amplified', 'Amplified adapter-bearing cDNA and PCR companions',
                          K.MOLECULAR, inferred=True)
    g.react('intact_index_pcr', 'INFERRED — enrich the adapter-bearing cDNA by PCR',
            S.PCR, ((ligation_cleanup, R.TEMPLATE), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL), (pcr_mix, R.CATALYST)),
            (amplified,), geometry=PCRGeometry.unavailable(ligation_cleanup.state,
                reason='Historical primer orders and binding sites on the recovered library remain open.'),
            source=finishing_reference)
    lib = clean(g, 'intact_library', amplified,
                'INFERRED — recover the amplified library by AMPure XP cleanup', kind=K.LIBRARY)
    g.declare_reviewed_scope(
        ('intact_user', 'intact_open_adapter', 'intact_ligation_cleanup_condition', 'intact_ligation_cleanup',
         'intact_index_forward', 'intact_index_reverse', 'intact_index_mix', 'intact_index_pcr',
         'intact_library_condition', 'intact_library'), finishing_reference)
    g.declare_reviewed_scope(
        ('intact_pk', 'intact_pk_reagent', 'intact_magnet', 'intact_magnet_condition',
         'intact_organic', 'intact_organic_condition', 'intact_ethanol',
         'intact_ethanol_condition', 'intact_ethanol_carrier',
         'intact_fragment_condition', 'intact_fragment'),
        'Published Supplementary Protocol, intact RNA recovery and library preparation through step 79.',
    )
    g.declare_reviewed_scope(
        ('intact_rt_primer', 'intact_rt_enzyme', 'intact_rt', 'intact_second_mix',
         'intact_second_strand', 'intact_cdna_cleanup_condition', 'intact_cdna_cleanup',
         'intact_end_mix', 'intact_end_prep', 'intact_ligase', 'intact_ligate'), e7530_reference,
    )
    g.declare_reviewed_scope((lib.id,), finishing_reference)
    g.sequence(lib, SequencingPlan(acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        limitation='Reads were demultiplexed with bcl2fastq and cutadapt, then aligned to hg19 with TopHat. Supplementary Data 2 uses separate fractionation and capture datasets. The matched bound APEX2-NES RNA sample GSM2989387 has two single-end '
                   'HiSeq 3000 runs SRR6701083 and SRR6701084. Each has one populated, fixed 50-base field. The archive '
                   'is demultiplexed. The Reporting Summary describes alternating barcodes '
                   'and indexes between replicates. The assignment for this library, physical '
                   'cycles, index read and occupied primer sites remain open.'))
    footprint_source = 'Published Supplementary Protocol MOESM3, steps 80–83'
    gel = g.input('foot_size_gel', 'Denaturing polyacrylamide gel and radiographic size selection', K.SELECTION)
    excised = g.product('foot_excised_gel', 'Excised footprint gel fraction; two size windows are prepared separately',
                       K.MOLECULAR)
    excluded = g.product('foot_excluded_gel', 'Gel material outside the collected footprint interval', K.WASTE)
    g.react('foot_size_select', 'Excise the radiographically identified footprint size fraction', S.SELECTION,
            ((released['foot'], R.TEMPLATE), (gel, R.SELECTION)), (excised, excluded),
            source=footprint_source)
    g.annotate(SourceDiscrepancy(
        'foot_size_select', 'Upper footprint size window',
        (SourceClaim('Published Supplementary Protocol, step 82', '41 to approximately 80 nt'),
         SourceClaim('Published main-text Methods, sRNA library preparation', '41–70 nt')),
        'The graph leaves the upper cutoff unassigned.',
        'Both sources report gel excision and recovery of a longer RNA footprint fraction.',
        'The difference does not establish a unique upper cutoff for the selected preparation.',
    ))
    g.discard(excluded, 'Gel material outside the footprint window goes no further in this branch.')
    gel_recovery_source = 'Published Supplementary Protocol MOESM3, step 83 a–f'
    recovery_conditions = (
        ('foot_gel_extract', 'Extract excised footprint RNA and pass it through a filter',
         'Gel-breaker tube, 0.3 M NaCl extraction and filter tube',
         'Filtered footprint RNA extract', 'Gel debris and retained filter material'),
        ('foot_gel_precipitate', 'Precipitate the filtered RNA with Glyco-Blue and ethanol',
         'Glyco-Blue and ethanol with cold precipitation and centrifugation',
         'Footprint RNA pellet', 'Separated precipitation supernatant'),
    )
    x = excised
    scope = [gel.id, 'foot_size_select']
    for key, label, condition, retained, excluded in recovery_conditions:
        reagent = g.input(key + '_reagent', condition, K.SELECTION, source=gel_recovery_source)
        recovered = g.product(key + '_retained', retained, K.MOLECULAR)
        waste = g.product(key + '_excluded', excluded, K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (reagent, R.SELECTION)),
                (recovered, waste), source=gel_recovery_source)
        g.discard(waste, 'Excluded by this physical footprint recovery.')
        x = recovered
        scope.extend((reagent.id, key))
    water = g.input('foot_gel_resuspension_water', 'Water for the dried footprint RNA pellet',
                    K.CONDITION, source=gel_recovery_source)
    recovered_view = Scene()
    recovered_view.strand('Footprint RNA', [
        Segment('Footprint RNA', '[footprint RNA]', placeholder=True),
    ], label='Selected RNA footprint, native ends unresolved')
    recovered = g.product('foot_recovered_rna', 'Footprint RNA submitted to the first adapter ligation',
                          K.MOLECULAR, state=recovered_view)
    g.react('foot_size', 'Dry and resuspend the footprint RNA pellet', S.GENERIC,
            ((x, R.TEMPLATE), (water, R.CONDITION)), (recovered,),
            changes_molecule=False, source=gel_recovery_source)
    g.declare_reviewed_scope((*scope, water.id, 'foot_size'), gel_recovery_source)
    x = recovered
    for key,label,enzyme in (('ligate3','Source adenylated3adapter,90°C1min denature then Rnl2(1–249)K227Q overnight on ice','source truncated Rnl2'),('ligate5','Source5adapter/ATP,90°C1min then Rnl1 1h37°C','source Rnl1')):
        five_prime = key == 'ligate5'
        adapter_state = five_prime_adapter_scene() if five_prime else adenylated_adapter_view()
        adapter_label = ('Supplementary Table 1 5′ RNA adapter' if five_prime else
                         'Sample-specific 5′-adenylated 3′ adapter; variant and distal end unassigned')
        adapter = g.input(key + '_adapter', adapter_label, K.ADAPTER, state=adapter_state)
        statement = ('Supplementary Table 1 5′ RNA adapter supplies its 3′ ligating end in step 94.'
                     if five_prime else 'Steps 84–87 identify the preadenylated 5′ donor. '
                     'The exact variant sequence and distal end remain unassigned.')
        mix=g.input(key+'_mix','Source3ligation DMSO/bufferwithoutATP and32P19/35marker aliquot' if key=='ligate3' else 'Source5ligation DMSO/bufferwithATP; ATPpartofactualbuffersupply',K.MOLECULAR)
        heat=g.input(key+'_heat_condition','SourceRNA+adapter+mix90C1minthentoice BEFOREaddingligase',K.CONDITION)
        warmed = g.product(key + '_heated_rna', 'Footprint RNA in the heated ligation preparation',
                           K.MOLECULAR, state=x.state)
        warm_adapter = g.product(key + '_heated_adapter', 'Same adapter in the heated preparation',
                                 K.ADAPTER, state=adapter.state)
        geometry = AdapterLigationGeometry.known('single-strand', warm_adapter.state,
                                                 statement=statement)
        g.react(key+'_heat','SourcecopresentRNA/adapterdenaturation',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(mix,R.STRUCTURAL),(heat,R.CONDITION)),(warmed,warm_adapter))
        cat=g.input(key+'_enzyme',enzyme,K.CATALYST);out=g.product(key+'_product','Source adapter-ligated footprint population plus unligated/carryover molecules',K.MOLECULAR)
        ligated_scene = ligated_footprint_scene() if five_prime else three_prime_ligation_product()
        out = replace(out, state=ligated_scene)
        g.react(key,label,S.LIGATION,((warmed,R.TEMPLATE),(warm_adapter,R.STRUCTURAL),(cat,R.CATALYST)),(out,),geometry=geometry)
        if five_prime:
            guide = 'Published MOESM3 steps 95–98, 5′ ligation gel'
            gel_selection = g.input('ligation5_gel_selection',
                                    'Denaturing gel for the 5′ ligation product', K.SELECTION, source=guide)
            band = g.product('ligation5_selected_band', 'Excised dual-adapter RNA band',
                             K.MOLECULAR, state=out.state)
            excluded = g.product('ligation5_gel_reject', 'Material outside the collected 5′ ligation band', K.WASTE)
            g.react('select_ligation5_band', 'Excise the 5′ ligation band before extraction',
                    S.SELECTION, ((out,R.TEMPLATE),(gel_selection,R.SELECTION)), (band,excluded),
                    source=guide)
            g.discard(excluded, 'Gel material outside the collected dual-adapter band.')
            g.declare_reviewed_scope((gel_selection.id,'select_ligation5_band'),guide)
            out = band
        else:
            guide = 'Published MOESM3 steps 88–91, 3′ ligation gel'
            gel_selection = g.input('ligation3_gel_selection',
                                    'Denaturing gel and ligated 19/35-nt size-marker reference',
                                    K.SELECTION, source=guide)
            band = g.product('ligation3_selected_band', 'Excised 3′ adapter-ligated RNA band',
                             K.MOLECULAR, state=out.state)
            excluded = g.product('ligation3_gel_reject', 'Material outside the collected gel band', K.WASTE)
            g.react('select_ligation3_band', 'Excise the 3′ ligation band relative to the ligated size marker',
                    S.SELECTION, ((out, R.TEMPLATE), (gel_selection, R.SELECTION)), (band, excluded),
                    source=guide)
            g.discard(excluded, 'Gel material outside the collected 3′ ligation band.')
            g.declare_reviewed_scope((gel_selection.id, 'select_ligation3_band'), guide)
            out = band
        x = clean(g, key + '_gel', out, ('Source salt/filter/ethanol RNA extraction from the excised band' if key == 'ligate3'
                   else 'Source ligation gel excision and salt/filter/ethanol RNA extraction'),
                  state=ligated_scene)
    rt_heat = g.input('rt_heat_condition', '90 °C for 1 minute, then chill to 50 °C', K.CONDITION)
    heated_rna = g.product('rt_heated_rna', 'Denatured adapter-ligated RNA input', K.MOLECULAR,
                           state=ligated_footprint_scene())
    g.react('rt_heat', 'Denature ligated RNA before adding RT mix', S.THERMAL_TREATMENT,
            ((x, R.TEMPLATE), (rt_heat, R.CONDITION)), (heated_rna,))
    primer=g.input('rt_primer','Source reverse PCR primer; Table 1 lists indexed candidates with a shared local contact',K.OLIGO);rt=g.input('ssiii','Source SuperScriptIII1h50°C',K.CATALYST)
    g.annotate(DetailView(heated_rna.id, 'INFERRED — Shared RT-primer contact on a candidate 3′ adapter',
                          'The Table 1 variants share this adapter body. Their eight RPI '
                          'candidates have the same complementary 3′ priming arm. '
                          'The selected variant, index, terminal block and occupied molecule remain open.',
                          state=rt_primer_contact()))
    cdna=g.product('cdna','Source first-strand products with original RNA/peptide remnants retained; selected T-to-C copying signature is not RNA mutation',K.MOLECULAR,
                   state=first_strand_view(heated_rna.state.strands['Doubly ligated footprint']), inferred=True)
    nts=g.input('rt_nt','Actual source RT dNTP substrates; supply packaging unassigned',K.MOLECULAR)
    g.react('rt','INFERRED — SSIII reverse transcription with a Table 1 RPI',S.REVERSE_TRANSCRIPTION,((heated_rna,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST),(nts,R.STRUCTURAL)),(cdna,))
    g.annotate(DetailView(cdna.id, 'INFERRED — Forward primer on a complete 5′ adapter copy',
                          'The Table 1 item 29 primer pairs with the copied adapter prefix. '
                          'The first strand must extend far enough to include this contact. '
                          'Sample-specific reverse-primer occupancy and complete PCR geometry remain unresolved.',
                          state=forward_primer_contact()))
    g.annotate(DetailView(cdna.id, 'INFERRED — Reverse primer on an opposite-strand RPI copy',
                          'If a forward copy traverses the initiating RPI, the resulting complement '
                          'supports this contact for any of the eight listed variants. The study '
                          'index member and actual occupied molecule remain unresolved.',
                          state=reverse_primer_copy_contact()))
    water = g.input('pcr_dilution_water', '85 µl DEPC-treated water', K.CONDITION)
    diluted = g.product('diluted_cdna', '100 µl diluted first-strand preparation', K.MOLECULAR, state=cdna.state)
    g.react('pcr_dilution', 'Dilute first-strand preparation before PCR allocation',
            S.GENERIC, ((cdna, R.TEMPLATE), (water, R.CONDITION)), (diluted,),
            changes_molecule=False)
    diagnostic=g.product('diagnostic_cdna','Separate source diagnostic cDNA aliquot',K.MOLECULAR,state=diluted.state)
    prep=g.product('preparative_cdna','Separate source preparative cDNA aliquot; not amplified diagnostic material',K.MOLECULAR,state=diluted.state)
    g.react('pcr_allocation','Source diagnostic versus preparativePCR aliquots',S.SPLIT,((diluted,R.TEMPLATE),),(diagnostic,prep))
    footprint_amplicon = conditional_footprint_amplicon()
    def pcr_array(key,template,count,total,cycles,*,decision=None):
        pcr_source = 'Published main-text Methods, sRNA library preparation (diagnostic and preparative PCR)'
        supplies = g.input(key+'_supplies', 'PCR primer, Platinum Taq and dNTP supplies',
                           K.MOLECULAR, source=pcr_source)
        buffer = g.input(key+'_buffer', 'Magnesium-free Platinum Taq buffer',
                         K.CONDITION, source=pcr_source)
        magnesium = g.input(key+'_magnesium', 'Separately dispensed magnesium chloride',
                            K.CONDITION, source=pcr_source)
        pcr_water = g.input(key+'_water', 'Water added when preparing the PCR array',
                            K.CONDITION, source=pcr_source)
        g.declare_reviewed_scope((buffer.id,magnesium.id,pcr_water.id), pcr_source)
        prepared=g.product(key+'_prepared',str(total)+'ulactualsourcecompletePCRpreparation includingtemplate andaddedprimers',K.MOLECULAR,state=template.state)
        inputs = [(template,R.TEMPLATE),(supplies,R.STRUCTURAL),(buffer,R.CONDITION),
                  (magnesium,R.CONDITION),(pcr_water,R.CONDITION)]
        if decision is not None:
            inputs.append((decision, R.CONDITION))
        g.react(key+'_prepare','Prepare sourcePCRarraybeforephysicalsplit',S.GENERIC,
                inputs,(prepared,),changes_molecule=False)
        tubes=[g.product(key+'_tube_'+str(i),str(total//count)+'ulsourcePCRreaction '+str(i+1),K.MOLECULAR,state=prepared.state) for i in range(count)]
        g.react(key+'_split','Sourceactual'+str(count)+'parallelPCRtubes',S.SPLIT,((prepared,R.TEMPLATE),),tubes)
        outputs=[]
        for i,tube in enumerate(tubes):
            f=g.product(key+'_f_'+str(i),'Copresent forward PCR primer; Supplementary Table 1 item 29',K.OLIGO,
                        state=forward_pcr_primer())
            r=g.product(key+'_r_'+str(i),'Copresent reverse PCR primer; Supplementary Table 1 RPI family with sample assignment open',K.OLIGO,
                        state=Construct(rpi_segments()))
            enzyme=g.product(key+'_taq_'+str(i),'CopresentPlatinumTaq fromsameactualpreparedreaction',K.CATALYST)
            nts=g.product(key+'_nt_'+str(i),'CopresentdNTPs fromsameactualpreparedreaction',K.MOLECULAR)
            target=g.product(key+'_template_'+str(i),'First-strand cDNA contribution of the same reaction tube',K.MOLECULAR,state=tube.state)
            g.react(key+'_components_'+str(i),'Reactioncomponent bookkeeping, nofreshreagentaddition',S.GENERIC,((tube,R.TEMPLATE),),(target,f,r,enzyme,nts),changes_molecule=False)
            product=g.product(key+'_amp_'+str(i),'SourcePCRDNAproducts plusoriginaltemplates/reagents',K.MOLECULAR,
                              state=footprint_amplicon, inferred=True)
            founding_contact = StrandPCRGeometry(
                target.state, (PCRStrandContact('cDNA strand', f.id, f.state, len(FORWARD_PRIMER_ARM)),),
                'INFERRED — the printed forward primer contacts the selected cDNA with a complete 5′ adapter copy. '
                'Reverse-primer occupancy and the population of native first-strand lengths remain unresolved.')
            g.react(key+'_pcr_'+str(i),'SourcePlatinumTaqPCR '+str(cycles[i])+'cycles' if key=='diagnostic' else 'SourcePlatinumTaqPCR atdiagnosticallyselectedcyclecount',S.PCR,((target,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST),(nts,R.STRUCTURAL)),(product,),geometry=founding_contact)
            g.declare_reviewed_scope((key+'_components_'+str(i), key+'_pcr_'+str(i)),
                                     'Published Supplementary Protocol, steps 103–107')
            outputs.append(product)
        return outputs
    diag_products=pcr_array('diagnostic',diagnostic,6,60,(9,11,13,15,17,19))
    gel = g.input('diagnostic_gel', '2.5% agarose for the analytical gel', K.CONDITION)
    results = []
    for i, product in enumerate(diag_products):
        qa = g.product('diagnostic_qa_'+str(i), 'Whole diagnostic PCR lane for cycle selection', K.QC)
        result = g.product('diagnostic_result_'+str(i), 'Gel observation for a diagnostic tube',
                           K.CONDITION)
        g.react('diagnostic_gel_'+str(i), 'Analyze the entire diagnostic tube by agarose electrophoresis',
                S.GENERIC, ((product, R.TEMPLATE), (gel, R.CONDITION)), (qa, result),
                changes_molecule=False, source='Published Supplementary Protocol, step 106')
        g.mark_terminal(Terminal(qa.id, Disposition.QC, 'Analyzed material stays on the diagnostic gel.'))
        results.append(result)
    g.declare_reviewed_scope(('diagnostic_gel', *(f'diagnostic_gel_{i}' for i in range(len(diag_products)))),
                             'Published Supplementary Protocol, step 106')
    decision = g.product('selected_cycle_count', 'Selected preparative PCR cycle count',
                         K.CONDITION)
    g.react('select_cycle_count', 'Select a cycle count from the diagnostic gel results',
            S.GENERIC, tuple((result, R.CONDITION) for result in results),
            (decision,), changes_molecule=False, source='Published Supplementary Protocol, step 106')
    prep_products = pcr_array('preparative', prep, 3, 300, (None,)*3, decision=decision)
    zymo = g.input('zymo_supplies', 'Zymo DNA Clean & Concentrator kit (D4014)', K.SELECTION)
    recovered = g.product('zymo_kept', 'Recovered preparative PCR library, concentrated to 70 µL',
                          K.LIBRARY, state=footprint_amplicon, inferred=True)
    rejects = g.product('zymo_rejects', 'Physically removed column workup fractions', K.WASTE)
    g.react('zymo', 'Purify and concentrate the preparative PCR products',
            S.CLEANUP, tuple((p, R.TEMPLATE) for p in prep_products)+((zymo, R.SELECTION),),
            (recovered, rejects), source='Published Supplementary Protocol, steps 107–108',
            reason='Aggregate workup. The order of tube combination and column cleanup remains open.')
    g.discard(rejects, 'Separated column workup fractions.')
    take=g.product('pippin_input','Source30ul of70ulrecoveredlibrary forPippin',K.LIBRARY,state=recovered.state,inferred=True);remain=g.product('library_remainder','Untransferredlibrary after30of70ulselection; nominal40ul, recoveryunassigned',K.LIBRARY,state=recovered.state,inferred=True)
    g.react('pippin_allocate','AllocateactualPippinlibrarycontribution',S.SPLIT,((recovered,R.TEMPLATE),),(take,remain));g.mark_terminal(Terminal(remain.id,Disposition.UNRESOLVED,'Untransferredsourcepreparation'))
    pippin_source = 'Published Supplementary Protocol materials and size selection; Sage Science CSD3010 Quick Guide'
    cassette = g.input('pippin_condition', 'Sage Science CSD3010 3% agarose cassette', K.SELECTION,
                       source=pippin_source)
    x = g.product('pippin_kept', 'Selected footprint library recovered from cassette eluate',
                  K.LIBRARY, state=recovered.state, inferred=True)
    excluded = g.product('pippin_excluded', 'Material outside the collected size fraction', K.WASTE)
    g.react('pippin', 'Recover the footprint-size library in the Pippin elution fraction',
            S.SELECTION, ((take, R.TEMPLATE), (cassette, R.SELECTION)), (x, excluded),
            source=pippin_source,
            reason='Expected classes are linker-linker at 126 bp, shorter footprint library at '
                   '146–166 bp, and longer footprint library at 166–196 bp. Actual programmed '
                   'windows and recovery remain unassigned.')
    g.discard(excluded, 'Physical material outside the collected cassette fraction.')
    footprint_read1 = SeqPrimer(
        'Read 1', 'Candidate TruSeq Small RNA Read 1 contact', TRUSEQ_SMALL_RNA_RA5,
        'Illumina TruSeq Small RNA chemistry; inferred under the standard-vendor rule',
        'The published 5′ RNA adapter and forward primer match this standard contact; '
        'the study run recipe is not printed.')
    g.sequence(x, SequencingPlan(library=Construct(footprint_amplicon.strands['top'].segs),
        primers=(footprint_read1,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        limitation='Reads were demultiplexed with bcl2fastq and cutadapt, then footprints were mapped and diagnostic T-to-C clusters called with PARalyzer. '
                   'The matched APEX2-NES footprint sample GSM2989391 has two single-end '
                   'HiSeq 3000 runs SRR6701090 and SRR6701091, with stored mean lengths 26.91 and 40.05 bases. The '
                   'archive is demultiplexed. These lengths leave physical cycles, '
                   'index reads and primers unresolved.'))
    g.declare_reviewed_scope(('cells','bp_reagent','bp_conditions','bp','uv_crosslink_reagent','uv_crosslink_conditions','uv_crosslink','harvest_condition','harvest','lysis_reagent','lysis','clarify_condition','clarify','beads','capture','bound_washes_condition','bound_washes','aliquot','rnase_t1_reagent','rnase_t1','t1_wash_condition','t1_wash','cip_reagent','cip','cip_wash_condition','cip_wash','pnk_enzyme','hot_atp','pnk_hot','cold_atp','pnk','pnk_wash_condition','pnk_wash','ligate3_adapter','ligate3_mix','ligate3_heat_condition','ligate3_heat','ligate3_enzyme','ligate3','ligate5_adapter','ligate5_mix','ligate5_heat_condition','ligate5_heat','ligate5_enzyme','ligate5','pcr_allocation','diagnostic_supplies','diagnostic_prepare','diagnostic_split','select_cycle_count','preparative_supplies','preparative_prepare','preparative_split','zymo_supplies','zymo','pippin_allocate','pippin_condition','pippin'),SOURCE)
    g.declare_reviewed_scope(('rt_primer', 'ssiii', 'rt_nt', 'rt', 'cdna',
                              'rt_heat', 'rt_heat_condition', 'pcr_dilution_water', 'pcr_dilution'),
                             'Published Supplementary Table 1, items 32–39, and '
                             'Supplementary Protocol Steps 99–103. Site occupancy is conditional.')
    g.declare_reviewed_scope(
        ('ligate3_gel', 'ligate3_gel_condition', 'ligate5_gel', 'ligate5_gel_condition', 'pippin_kept'),
        'Published Supplementary Protocol steps 88–91, 95–98 and final Pippin recovery.',
    )
    g.declare_reviewed_scope(
        ('foot_pk', 'foot_pk_reagent', 'foot_magnet', 'foot_magnet_condition',
         'foot_organic', 'foot_organic_condition', 'foot_ethanol', 'foot_ethanol_condition',
         'foot_ethanol_carrier'),
        'Published Supplementary Protocol, extraction of labelled RNA footprints, steps 58–68.',
    )
    g.add_source_item(SourceItem(
        'pending_originals', 'Published main, sample-specific 3′ oligo, kit and read geometry',
        'Published MOESM3 and Table 1 confirm the 5′ adapter. Sample-specific 3′ variant, '
        'exact end chemistry, and relevant predecessor and vendor originals remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending_originals', 'modelled', 'pippin_kept',
        'Reviewed 2026-12-20. The published Supplementary Protocol (MOESM3) and Supplementary '
        'Table 1 (MOESM1) supply the procedure and oligos. Re-reviewed 2026-12-21 against the '
        'version-of-record Nature Methods article (user-supplied publisher PDF): its Methods '
        '(RNA-seq and sRNA library preparation, sequencing) agree with the published protocol '
        'apart from the declared footprint size cutoff, and match the earlier-read accepted '
        'manuscript PMC6289640 in every chemistry value. The delegated predecessors Benhalevy et al. 2017 (PMC11145949, '
        'adapter and marker tables, sections 2.2.3–2.2.6) and Hafner et al. 2012 were read; '
        'the former prints its own 3′ adapter family with a 5′ App and a 3′ aminohexyl block, '
        'which supports a blocked 3′ end but does not assign the Proximity-CLIP block. The 3′ '
        'adapter is drawn as the two printed Table 1 candidates with their shared body; the '
        'per-sample choice is a study-specific assignment shown as a placeholder. The intact '
        'branch E7530 kit and the TruSeq Small RNA index and Read 1 contacts are standard '
        'vendor chemistry drawn as inferred without an exact historical manual revision.'))
    return g

def selftest():
    from checks import Check
    c=Check();x=SelectedCrosslinkedRNA('ACUU',frozenset({2,3}),frozenset({2}))
    first=x.first_dna(frozenset({2}))
    c('selected RNA diagnostic copy yields complementary firstDNA',first,'AGGT')
    c('RNA-oriented diagnostic C is a report, not physical U substitution',revcomp(first),'ACCT')
    c('full physical RNA and adduct positions preserved',x.sequence,'ACUU')
    try:x.first_dna(frozenset({3}));bad=False
    except ValueError:bad=True
    c('diagnostic selected class does not assume every4SU crosslinked',bad,True)
    g=protocol_graph();c('preparativePCR preparation uses separate unamplified aliquot',g.steps['preparative_prepare'].inputs[0].material,'preparative_cdna')
    c('six diagnostic reactions derive from actual source split',len(g.steps['diagnostic_split'].outputs),6)
    c('three preparative reactions derive from actual source split',len(g.steps['preparative_split'].outputs),3)
    c('All diagnostic gel products remain analytical',
      tuple(g.terminals['diagnostic_qa_'+str(i)].disposition for i in range(6)),
      (Disposition.QC,)*6)
    c('compound workup preserves all distinct preparative products',tuple(p.material for p in g.steps['zymo'].inputs if p.role==R.TEMPLATE),tuple('preparative_amp_'+str(i) for i in range(3)))
    c('coldATP uses produced retainedPNK, no second fresh stock',g.steps['pnk'].inputs[1].material,'retained_pnk')
    c('ligation uses adapter already carried through heating',g.steps['ligate3'].inputs[1].material,'ligate3_heated_adapter')
    c('actual Pippin aliquot leaves library stock remainder',tuple(g.steps['pippin_allocate'].outputs),('pippin_input','library_remainder'))
    c('radioactive wash marker survives as source QC rather than waste',g.terminals['pnk_wash_qc'].disposition,Disposition.QC)
    c('PNK cleanup partitions marker and remaining wash separately',tuple(g.steps['pnk_wash'].outputs),('pnk_wash_kept','pnk_wash_qc','pnk_wash_separated'))
    c('Each preparative PCR checks the printed forward primer against its own cDNA input',
      tuple(g.steps[f'preparative_pcr_{i}'].geometry.contacts[0].primer_id for i in range(3)),
      tuple(f'preparative_f_{i}' for i in range(3)))
    c('The conditional amplicon preserves the eight-base variable adapter interval',
      any('eight-base 3′ adapter prefix' in seg.name and len(seg.top) == 8
          for seg in g.materials['pippin_kept'].state.strands['top'].segs), True)
    c('reviewed graph satisfies the publication contract',g.publication_problems(),[])
    from checks import Source, have
    from storage import sources_root
    import re
    table = Source(sources_root()/HERE_DIR/'s41592-018-0220-y_41592_2018_220_MOESM1_ESM.pdf.txt',
                   'published Supplementary Table 1 (MOESM1)')
    if have(c, table, label='Supplementary Table 1 primer families'):
        text = table.path.read_text()
        def family(segs, width):
            fixed = [x.top for x in segs]
            return re.compile(fixed[0] + '[ACGT]{%s}' % width + fixed[2] + '$')
        lines = [x.strip() for x in text.splitlines()]
        nebnext = [lines[i + 2] for i, x in enumerate(lines) if x.startswith('NEBNext Index')]
        rpi = [lines[i + 2] for i, x in enumerate(lines) if x.startswith('3’ barcoded primer RPI')]
        c('Every printed NEBNext Index primer matches the drawn fixed arms',
          (len(nebnext) > 1, all(family(nebnext_index_segments(), '6,8').match(x) for x in nebnext)), (True, True))
        c('Every printed RPI matches the drawn fixed arms',
          (len(rpi), all(family(rpi_segments(), '6').match(x) for x in rpi)), (8, True))
    c.report()
if __name__=='__main__':selftest()
