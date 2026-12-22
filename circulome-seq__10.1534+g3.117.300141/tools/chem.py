"""Protocol-owned source-qualified Circulome-seq graph (exo/attenuated branch)."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, circle_rows, complement_segments, feature, revcomp
from protocol_model import Drawing
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition,DetailView
from pcr import PCRGeometry, PCRPrimer
import nextera as nx

EARLY_NEXTERA = 'Caruccio 2011, §3.2 and Figure 4, pp. 249–252'
XT_GUIDE = 'Illumina Nextera XT 15031942 Rev. C, Neutralize NTA and PCR Amplification'

def filled_xt_reference():
    """One filled A/B library class from a circular molecule with one insertion."""
    boundary = Segment('9-base target copy at Read 1', 'N' * nx.TAGMENTATION_GAP,
                       placeholder=True, inferred=True)
    return Construct([
        Segment('S5 adapter and mosaic end', nx.ADAPTOR_S5, inferred=True),
        boundary,
        Segment('remaining circle sequence', 'X' * 31, placeholder=True),
        replace(boundary, name='same 9-base target at Read 2'),
        Segment('S7 adapter and mosaic end complement', revcomp(nx.ADAPTOR_S7), inferred=True),
    ], name='INFERRED filled duplex for one insertion in a circle')


def tagged_xt_reference(filled: Construct) -> Scene:
    """The covalent strands before copying the two staggered ends."""
    s5, left, interior, _, _ = filled.segments
    s7, right, opposite_interior = complement_segments(filled.segments[-3:])
    tagged = Scene()
    tagged.strand('top', [s5, left, interior], label='one adapter-tagged strand')
    tagged.anneal('bottom', [s7, right, opposite_interior], to='top',
                  pair=(opposite_interior.name, interior.name),
                  unpaired=(s5.name, left.name, s7.name, right.name))
    tagged.junction('top', s5.name, left.name)
    tagged.junction('bottom', s7.name, right.name)
    return tagged


def input_circle_reference(filled: Construct) -> Drawing:
    target, interior = filled.segments[1:3]
    unit = (replace(target, name='target at the selected cut site'), interior)
    opposite = complement_segments(unit)
    return Drawing(tuple(
        circle_rows(Construct(unit), 'closed strand of the duplex')
        + circle_rows(Construct(opposite), 'closed complementary strand of the same duplex')
    ))


def indexed_xt_reference(filled):
    return Construct([
        Segment('P5 arm', nx.P5, inferred=True),
        Segment('Unassigned i5', 'N' * 8, placeholder=True, inferred=True,
                feature=feature('circulome_i5', 'sample_index', 'fixed')),
        *filled.segments,
        Segment('Unassigned i7 complement', 'N' * 8, placeholder=True, inferred=True,
                feature=feature('circulome_i7', 'sample_index', 'fixed')),
        Segment('P7 arm complement', revcomp(nx.P7), inferred=True),
    ], name='Conditional Nextera XT-compatible indexed duplex')


def xt_index_primer(which):
    """Standard Nextera XT index-primer family (inferred; study index members unassigned)."""
    if which == 'i5':
        return Construct([Segment('P5 arm', nx.P5, inferred=True),
                          Segment('Unassigned i5', 'N' * 8, placeholder=True, inferred=True,
                                  feature=feature('circulome_i5', 'sample_index', 'fixed')),
                          Segment('S5 primer arm', nx.S5, inferred=True)],
                         name='INFERRED Nextera XT i5 index primer family')
    return Construct([Segment('P7 arm', nx.P7, inferred=True),
                      Segment('Unassigned i7', 'N' * 8, placeholder=True, inferred=True,
                              feature=feature('circulome_i7', 'sample_index', 'fixed')),
                      Segment('S7 primer arm', nx.S7, inferred=True)],
                     name='INFERRED Nextera XT i7 index primer family')


def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

SOURCE='PublishedPMC5633380 Methods90–106/Fig1; originalPPTXSupplementFigureS1/S2slidecaptions; DOI10.1534/g3.117.300141. AnalyticalnativeeccDNA, noRCA.'
def selected_single_insertion_filled_insert(circle,cut):
    # Caller-selectedsingle-eventclassafterpolymerasegapfill, notanassayprediction.
    # This isinsert-only: fullTn5adapter/junction/readprimergeometryunassembled.
    if set(circle) - set('ACGT') or len(circle) < nx.TAGMENTATION_GAP or type(cut) is not int or not 0 <= cut < len(circle):
        raise ValueError('a circular DNA sequence and cut with a 9-base window are required')
    rotated = circle[cut:] + circle[:cut]
    return rotated + rotated[:nx.TAGMENTATION_GAP]

def graph_for_enrichment(enrichment='exo',attenuated=True):
    if enrichment not in {'exo','gradient','both'} or type(attenuated)is not bool:raise ValueError('sourceenrichmentandtagmentationbranchrequired')
    g=ProtocolGraph('Circulome-Seq — '+enrichment+('/attenuated' if attenuated else '/standardlowinput'),authority=SOURCE,representation='published_instance')
    x=g.input('genomic','SourceextractedtotalgenomicDNAwithnativecircles,linearDNAandothermaterial; controlDNApreparationseparate',K.MOLECULAR,primary=True)
    if enrichment in {'exo','both'}:
        added=g.input('exov_supplies','ActualsourceExoV-regimen additions; per-roundstockallocations/countunassembled, no continuousactivityafterheatasserted',K.MOLECULAR)
        enzyme=g.product('exov_enzyme','ActualsourceExoV catalystcontributions overregimen',K.CATALYST);atp=g.product('exov_atp','ActualsourceATP cofactor/substrate contribution, amountunassigned',K.MOLECULAR);other=g.product('exov_other','ActualsourceDTT/100ugmlampicillin molecularcomponents',K.MOLECULAR);cond=g.product('exov_conditions','Source400Uug3days/bufferpH7.9;70C30minafterrounds; humanprotocolseparate',K.CONDITION)
        g.react('exov_parts','Components ofactualsourceadditiongroups, notextrafreshdoses',S.GENERIC,((added,R.TEMPLATE),),(enzyme,atp,other,cond),changes_molecule=False)
        digested = g.product('exov_product', 'DNA and digestion fragments after the final '
                             'ExoV incubation, before final heat inactivation', K.MOLECULAR)
        g.react('exov', 'Digest linear DNA in successive ExoV rounds', S.DIGESTION,
                ((x, R.TEMPLATE), (enzyme, R.CATALYST), (atp, R.STRUCTURAL),
                 (other, R.STRUCTURAL), (cond, R.CONDITION)), (digested,),
                source='Published ExoV treatment Methods. Each earlier round ends with heat '
                       'inactivation. The source does not specify the round count or allocations.')
        heat = g.input('exov_final_heat', '70 °C for 30 min after the last digestion round',
                       K.CONDITION)
        x = g.product('exov_inactivated', 'DNA, digestion fragments and heat-treated reagent '
                      'carryover in the same mixture', K.MOLECULAR)
        g.react('exov_heat', 'Heat-inactivate the last ExoV reaction', S.THERMAL_TREATMENT,
                ((digested, R.TEMPLATE), (heat, R.CONDITION)), (x,))
        g.declare_reviewed_scope(('exov', 'exov_parts', 'exov_supplies', 'exov_final_heat', 'exov_heat'),
                                 'Published Circulome-seq Methods, ExoV treatment.')
    if enrichment in {'gradient','both'}:
        condition=g.input('gradient_condition','SourceCsCl1.55g/ml/ethidiumgradient500237g2.5h; separateplasmidreference tube',K.SELECTION);bottom=g.product('bottom_fraction','Sourcecollectedapproximateclosedcirclefraction; noabsolutecomposition/purityclaim',K.MOLECULAR);top=g.product('other_fractions','Actualothergradientfractionsincludinglinearandnicked/relaxedcircles; notallcirclescollected',K.MOLECULAR)
        g.react('gradient','Sourcebiophysicaltopologyfractionation',S.CLEANUP,((x,R.TEMPLATE),(condition,R.SELECTION)),(bottom,top));g.mark_terminal(Terminal(top.id,Disposition.UNRESOLVED,'Otherfractionsincludesrelaxed/nickedcircles; notforcedintopurelinearDNAwaste.'));x=bottom
        x=cleanup(g,'butanol',x,'SourceCsCl/TEsaturated1butanolethidiumextraction')
        x=cleanup(g,'dialyze',x,'SourceTEdialysis2days4°C')
    entry_source = "Published Circulome-seq Methods, ExoV treatment and Nextera library preparation"
    filled_reference = filled_xt_reference()
    tagmentation_input = g.product(
        'entry_boundary_product', 'One representative duplex circle in the enriched DNA',
        K.MOLECULAR, state=input_circle_reference(filled_reference), inferred=True, source=entry_source)
    g.react('entry_boundary', 'Carry the enriched DNA preparation into Nextera tagmentation',
            S.GENERIC, ((x, R.TEMPLATE),), (tagmentation_input,),
            changes_molecule=False, source=entry_source,
            reason='The source feeds enriched DNA into tagmentation. Any intervening transfer or '
                   'cleanup after ExoV is unresolved and no debris removal is asserted here.')
    g.declare_reviewed_scope(('entry_boundary',), entry_source)
    x = tagmentation_input
    tn5=g.input('nextera','Nextera XT tagmentase stock (loaded Tn5; no separate free Tn5 added)',K.MOLECULAR)
    enzyme=g.product('tagmentase','Tn5 transposase in the same loaded stock',K.CATALYST);adapters=g.product('tagment_adapters','Nextera XT A and B adapter classes loaded on the same Tn5 stock',K.ADAPTER);other=g.product('tagment_other','Other components of the loaded stock; free companion states unassigned',K.MOLECULAR)
    g.react('tagment_parts','Components of the same loaded tagmentase stock, not additional doses',S.GENERIC,((tn5,R.TEMPLATE),),(enzyme,adapters,other),changes_molecule=False)
    conditions=g.input('tagment_conditions','Attenuated tagmentation: 0.5 µl tagmentase, 37 °C, 3 min, no shaking' if attenuated else 'Low-input tagmentation: 0.5 µl tagmentase, 37 °C, 30 min',K.CONDITION)
    y = g.product('tagged', 'Covalently tagged strands from one insertion', K.MOLECULAR,
                  state=tagged_xt_reference(filled_reference), inferred=True, source=SOURCE)
    companions = g.product('other_tagmentation_outcomes', 'Other DNA in the tagmentation mixture', K.MOLECULAR)
    g.react('tagment','INFERRED — Tn5 opens one circle at a staggered site',S.TAGMENTATION,((x,R.TEMPLATE),(adapters,R.STRUCTURAL),(enzyme,R.CATALYST),(other,R.STRUCTURAL),(conditions,R.CONDITION)),(y, companions))
    g.mark_terminal(Terminal(companions.id, Disposition.UNRESOLVED,
        'Uncut DNA and other tagmentation outcomes can accompany the selected class. Their later fates are open.'))
    g.annotate(DetailView('tagged', 'Published Nextera and XT cleanup references',
        f'{EARLY_NEXTERA} uses a column after tagmentation and a four-primer PCR. '
        f'{XT_GUIDE} identifies a neutralizing buffer and dual-index PCR. '
        'The Circulome-seq study modifies the low-input XT route. Its handling between tagmentation '
        'and gap filling remains unassigned.', state=y.state))
    g.declare_reviewed_scope(('nextera', 'tagment_parts', 'tagment_conditions', 'tagment'),
                             'Published low-input Nextera preparation and Figure 1B, PMC5633380')
    supplies=g.input('pcr_supplies','Nextera XT PCR preparation (polymerase mix, nucleotides, buffer and index primers)',K.MOLECULAR)
    pol=g.product('pcr_polymerase','PCR polymerase of the preparation; identity not reported',K.CATALYST);nt=g.product('pcr_nt','PCR nucleotides of the preparation',K.MOLECULAR);f=g.product('pcr_f','INFERRED Nextera XT i5 index primer (member unassigned)',K.OLIGO,state=xt_index_primer('i5'),inferred=True);r=g.product('pcr_r','INFERRED Nextera XT i7 index primer (member unassigned)',K.OLIGO,state=xt_index_primer('i7'),inferred=True);buf=g.product('pcr_conditions','Buffer contribution of the PCR preparation; formulation unassigned',K.CONDITION)
    g.react('pcr_parts','Components of the one PCR preparation, not new stocks',S.GENERIC,((supplies,R.TEMPLATE),),(pol,nt,f,r,buf),changes_molecule=False)
    filled=g.product('gapfill_product','Filled duplex with the 9-base target at both ends',
                     K.MOLECULAR,state=filled_reference,inferred=True,source=SOURCE)
    retained_pol=g.product('retained_pcr_polymerase','Same PCR polymerase carried from the fill-in cycle',K.CATALYST);retained_nt=g.product('retained_pcr_nt','Same unincorporated nucleotides carried into cycling',K.MOLECULAR);retained_f=g.product('retained_pcr_f','Same i5 index primer carried into cycling',K.OLIGO,state=f.state,inferred=True);retained_r=g.product('retained_pcr_r','Same i7 index primer carried into cycling',K.OLIGO,state=r.state,inferred=True)
    retained_buffer = g.product('retained_pcr_buffer', 'Same reaction buffer carried into cycling', K.CONDITION)
    g.react('gapfill','INFERRED — fill-in leaves the same 9 bases at both ends',S.EXTENSION,((y,R.TEMPLATE),(pol,R.CATALYST),(nt,R.STRUCTURAL),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(buf,R.CONDITION)),(filled,retained_pol,retained_nt,retained_f,retained_r,retained_buffer))
    gel_source = 'Published Methods, Library preparation and low-input Nextera protocol, PMC5633380 line 106.'
    trial_products = g.input('cycle_trial_products', 'PCR products at varied cycle counts; allocation of trials unassigned',
                             K.MOLECULAR, source=gel_source)
    gel = g.input('cycle_gel', 'Analytical gel electrophoresis', K.CONDITION, source=gel_source)
    assayed = g.product('cycle_trial_gel', 'Amplification trial samples measured on the gel', K.QC)
    cycle_choice = g.product('cycle_choice', 'Cycle count chosen from the amplification trial', K.CONDITION)
    g.react('analytical_gel', 'Compare trial PCR products and choose a cycle count',
            S.GENERIC, ((trial_products,R.TEMPLATE), (gel,R.CONDITION)), (assayed,cycle_choice),
            changes_molecule=False, source=gel_source)
    g.mark_terminal(Terminal(assayed.id,Disposition.QC,'Gel-tested material is an analytical contribution.'))
    amplified=g.product('library_pcr_product','Indexed library for the selected single-insertion class',K.MOLECULAR,state=indexed_xt_reference(filled.state),inferred=True)
    g.react('library_pcr', 'PCR adds the indexed flow-cell arms', S.PCR,
            ((filled,R.TEMPLATE),(retained_f,R.STRUCTURAL),(retained_r,R.STRUCTURAL),
             (retained_pol,R.CATALYST),(retained_nt,R.STRUCTURAL),
             (retained_buffer,R.CONDITION),(cycle_choice,R.CONDITION)),
            (amplified,), geometry=PCRGeometry.unavailable(
                filled.state, reason='PCR continues on the selected native gap-filled fraction with primer components carried '
                'from the preceding step. The XT-compatible reference supports possible footprints; '
                'the selected ordered primer members and occupancy remain open.'))
    reference = PCRGeometry.exact(
        filled.state,
        PCRPrimer('Nextera XT-compatible S5 primer arm', nx.S5, len(nx.S5), inferred=True),
        PCRPrimer('Nextera XT-compatible S7 primer arm', nx.S7, len(nx.S7), inferred=True),
        statement='Conditional A/B duplex using the named Nextera XT family. The study stock and sample index assignments remain open.')
    g.annotate(DetailView('library_pcr', 'INFERRED — Nextera XT A/B primer reference',
                         reference.statement, state=reference.rows()[:-1]))
    x=amplified
    g.declare_reviewed_scope(('cycle_trial_products','cycle_gel','analytical_gel'),gel_source)
    loaded=g.product('loading_selected','ActualselectedsourceDNA-librarysequencingcontribution; amountunassigned',K.LIBRARY,state=x.state);rest=g.product('loading_remainder','UntransferredsourceDNAstock; fateunassigned',K.MOLECULAR)
    g.react('loading','ActualsourceDNA-libraryallocation afteranalyticalQA',S.SPLIT,((x,R.TEMPLATE),),(loaded,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actualuntransferredstock.'))
    g.sequence(loaded, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
        limitation='Figure 1B and the mapping Methods establish paired reads. The WTexo archive '
                   'lists 76 bases per mate on MiSeq. The original acquisition cycles, native '
                   'primer assignments and exact tagmentation branch for that file pair remain open.'))
    g.declare_reviewed_scope(('genomic', 'pcr_supplies', 'pcr_parts', 'gapfill', 'library_pcr',
                              'loading', 'loading_selected'),
                             'Published Methods, Library preparation and low-input Nextera, and paired-read analysis. '
                             'Kit geometry and exact selected loading conditions remain open.')
    g.add_source_item(SourceItem('xt_stock', 'Historical Nextera XT stocks in the selected route',
        'The representative A/B class follows the named chemistry. Circulome-seq leaves the '
        'historical stock, handling after tagmentation, index members and occupied sites open.'))
    if enrichment in {'exo', 'both'}:
        g.add_source_item(SourceItem('exov_transfer', 'ExoV-to-library transfer',
            'The Methods describe final heat inactivation and low-input tagmentation. '
            'The native intervening recovery or cleanup remains unresolved.'))
        g.cover_source_item(SourceCoverage('exov_transfer', 'modelled', 'entry_boundary'))
    # 2026-12-20 review: published Methods (ExoV treatment; Library preparation and low-input
    # Nextera), Figure 1 and Figures S1-S5 report no recovery between the final 70 °C heat step
    # and tagmentation. entry_boundary carries the heat-treated mixture unchanged and keeps that
    # handling open. Nextera XT is standard vendor chemistry (user rule 2026-12-20): the
    # A/B adapters, S5/S7 arms and P5/P7 come from lib/nextera as inferred, with index members open.
    g.cover_source_item(SourceCoverage('xt_stock', 'modelled', 'library_pcr'))
    return g

def protocol_graph():return graph_for_enrichment()
PAGE_FILE = 'circulome-seq.html'


def render_page():
    import html
    from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page
    from seqprimers import diagram, NEXTERA, read_spec, read_spec_table

    graph = protocol_graph()
    title = 'Circulome-seq native nematode eccDNA'
    parts = [
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + html.escape(title) + '</h1>',
        '<p>Circulome-seq enriches extrachromosomal circular DNA from nematode genomic DNA with '
        'exonuclease V and opens the circles with attenuated Nextera XT tagmentation. A circle '
        'cut once yields a linear insert whose two ends carry the same 9-base target copy. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('The adapter, index-primer and flow-cell arms are inferred from the standard Nextera XT '
             'chemistry named by the study. Its index members, the handling between ExoV heat '
             'inactivation and tagmentation, and the handling after tagmentation are not reported.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
    ]

    for endpoint, plan in graph.sequencing.items():
        parts.extend((
            '<h2>From the enriched DNA to the paired library</h2>',
            '<p>One staggered cut opens a representative circular duplex. '
            'Fill-in copies the same target interval at both ends of the '
            'linear insert. PCR preserves those intervals in the retained '
            'paired library.</p>',
            workflow_panel(workflow_from_protocol_graph(graph, 'library_pcr_product', stop_steps={'entry_boundary'})),
            '<details><summary>Full enrichment, library preparation and other outcomes</summary>',
            protocol_graph_panels(graph, collapse_precursors=True), '</details>',
            '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
            info('Read 1 and Read 2 sequence opposite ends of the exonuclease-enriched nematode '
                 'DNA insert. In the once-cut circle class in Figure 1B, fill-in duplicates the '
                 'same 9 bases so the two read starts match after reverse complementation. '
                 'The indexed structure below uses inferred Nextera XT arms.'),
            diagram(graph.materials[endpoint].state, (NEXTERA['R1'], NEXTERA['R2']),
                    caption='INFERRED — indexed library with a 9-base target copy at each end'),
            read_spec_table(
                (read_spec('Read 1', '76 in file metadata',
                           'Insert sequence from the S5 side in the inferred reference', 'include'),
                 read_spec('Read 2', '76 in file metadata',
                           'Oppositely oriented insert sequence from the S7 side in the inferred reference', 'include')),
                plan.limitation,
            ),
            '</section>',
            '<details><summary>WTexo archive and deposited read lengths</summary>',
            '<p>The first 4,096 synchronized pairs in the <a href="https://www.encodeproject.org/'
            'experiments/ENCSR289XJB/">ENCODE WTexo deposit</a> range from 35 to 76 bases '
            'per mate. The processing history behind that range is unassigned. The sample '
            'contains reciprocal 9-base prefixes whose genomic origin has not been checked.</p>',
            '</details>',
        ))
    parts.extend((
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '<p><a href="01_circulome_seq.html">Research notes and remaining sources</a></p></main>',
    ))
    return assemble_page(graph, parts, collapse_detail_views=True)


def selftest():
    from checks import Check
    from chemdraw import revcomp
    from seqprimers import NEXTERA, locate
    c=Check();circle='ACGTGCAATTGCCGTA';product=selected_single_insertion_filled_insert(circle,3)
    c('selectedone-insertionfilledinsertretainscircleonceplus9bp',len(product),len(circle)+9)
    c('duplicationconnectsbothinsertboundaries',product[:9],product[-9:])
    c('oppositeorientedreadstartiscomplementaryboundary',revcomp(product[-9:]),revcomp(product[:9]))
    try:selected_single_insertion_filled_insert('ACGT',0);bad=False
    except ValueError:bad=True
    c('single-insertionclassrejectsinadequateexplicitcircle',bad,True)
    g=protocol_graph();c('ExoVdebrisnotimplicitlydiscardedbeforeentry',g.steps['entry_boundary'].inputs[0].material,'exov_inactivated')
    library = g.materials['loading_selected'].state
    forward, reverse = (locate(library, NEXTERA[mate]) for mate in ('R1', 'R2'))
    c('Each read starts in a copy of the 9-base target',
      (forward.reads[:10], reverse.reads[:10].upper()), ('N' * 9 + 'X', 'N' * 9 + 'X'))
    c('gradientmethodkeepsotherphysicalfractions',graph_for_enrichment('gradient').terminals['other_fractions'].disposition,Disposition.UNRESOLVED)
    c('sourcealternativesremainbranchesnotnewentries',len({graph_for_enrichment(k).name for k in ('exo','gradient','both')}),3)
    c('Tagmentationusesproducedloaded-stockenzyme',g.steps['tagment'].inputs[2].material,'tagmentase')
    c('LoadedTn5notaseparatefreshinput','tagmentase' in g.steps['tagment_parts'].outputs,True)
    c('Other tagmentation material remains in an unresolved cohort',
      g.terminals['other_tagmentation_outcomes'].disposition, Disposition.UNRESOLVED)
    c('ExoVhasactualATPcontributor',g.steps['exov'].inputs[2].material,'exov_atp')
    c('PCRcontinueswithretainedsameenzyme',g.steps['library_pcr'].inputs[3].material,'retained_pcr_polymerase')
    c('PCRstocknotaddedagainaftergapfill',g.steps['gapfill'].inputs[1].material,'pcr_polymerase')
    c('FinalDNAstockremainder retained',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('Reviewed holds are discharged for publication',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
