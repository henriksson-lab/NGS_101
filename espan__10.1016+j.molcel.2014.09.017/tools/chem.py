"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      panel, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, DepositedReadLayout, SequencingPlan, DetailView, AnnotationSlot
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from pcr import PCRGeometry, PrimerExtension
from illumina import TRUSEQ_READ2
from protocol_views import render_annotations
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    from seqprimers import ReadContent, read_spec_table

    g = protocol_graph()
    plan = g.sequencing['submitted_library']
    states = g.materials
    route = Workflow(MolecularState('Denatured protein-ChIP DNA with an illustrative BrdU position',
                                    tuple(states['denature_nascent'].state.rows())),
                     track_graph=False)
    route.react('Select nascent ssDNA by BrdU capture', states['nascent'].state.rows(),
                name='Recovered BrdU-bearing strand')
    route.react('Attach a marker to the original 3′ end', states['marked_nascent'].state.rows(),
                name='Marked native strand')
    route.react('Copy the bead-retained marked strand', states['copy_marked_product'].state.rows(),
                name='INFERRED — regional duplex with the marked native strand')
    route.react('Attach the blunt CL53/CL73 adapter',
                states['second_adaptor_product'].state.rows(), name='Retained copy with CL73',
                note='T4 DNA polymerase supplies the blunt receiving end. CL53 blocks the opposed join.')
    route.react('Recover the copied library interval', states['library'].state.rows(),
                name='Indexed library interval',
                note='The copied strand supplies the amplification input after elution.')
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             '<p>Both mates map the nascent DNA recovered after protein ChIP and BrdU enrichment. '
             'The ligation marker preserves the original 3′ end through copying. The analysis '
             'compares Watson and Crick strand coverage around replication origins.</p>',
             read_spec_table(ReadContent(mate, "Not reported", "Strand-specific nascent yeast DNA interval",
                                        plan.read_uses[mate]) for mate in plan.acquired_roles),
             panel(g.materials["submitted_library"].state.rows(),
                   caption="INFERRED — retained copy with oligos named in the published supplement."),
             '<h2>From BrdU-selected nascent DNA to the sequencing library</h2>',
             workflow_panel(route)]
    for deposited in plan.deposited_reads:
        parts.append(info(f'<a href="{deposited.source_url}">{deposited.accession}</a> records '
                          '51 bases in each mate of the paired HiSeq 2000 PCNA ChIP-eSPAN repeat. '
                          'The defining method also reports HiSeq 2500.'))
    parts.append(info('Private incomplete model. ' + CAVEAT))
    for label, terminal in PREVIEWS:
        parts.extend(['<details><summary>' + html.escape(label) + '</summary>',
                      workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>'])
    parts.extend(['<details><summary>Primer and second adapter from the cited Meyer preparation</summary>',
                  info('The <a href="https://doi.org/10.1126/science.1224344">Meyer et al. 2012</a> '
                       'source supplies the orders of the oligos named in the published eSPAN supplement.'),
                  render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</details>', '</main>'])
    return '\n'.join(parts)

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role)),(product,),**kw)
    return product


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))


PAGE_FILE='espan.html'
TITLE='eSPAN'
NOTES='01_espan.html'
SOURCE='Yu et al., DOI 10.1016/j.molcel.2014.09.017, Figure 1A and published Supplemental Experimental Procedures pp. 12–15.'
CAVEAT='The recovered supplement confirms the named library oligos. The erratum, exact sample index and native amplification contacts remain open.'
LIBRARY_SOURCE = 'Published eSPAN Supplemental Experimental Procedures pp. 13–15 and cited Meyer et al. 2012 Supplementary Table S2.'
PREVIEWS = (('Protein ChIP, BrdU selection and library preparation', 'submitted_library'),)
def meyer_copy_reference():
    """Check the cited predecessor’s CL9 contact on a CL78-2-marked strand."""
    marker = Segment('CL78-2 DNA body', 'AGATCGGAAG', inferred=True)
    template = Construct((
        Segment('Predecessor ssDNA insert', 'X' * 12, placeholder=True),
        marker,
    ), name='Meyer CL78-2 ligation reference')
    copying_primer = Construct((Segment('CL9', TRUSEQ_READ2, inferred=True),))
    return PrimerExtension(
        template, copying_primer, len(marker),
        'The ten-base CL78-2 DNA body pairs with the 3′ end of CL9.',
        template_mod3='Ten C3 spacers and TEG–biotin',
    )


def meyer_second_adapter():
    """The predecessor's CL73 donor and CL53 blocking strand from Table S2."""
    donor = 'GGAAGAGCGTCGTGTAGGGAAAGAGTGTA'
    scene = Scene()
    scene.strand('donor', [
        Segment('CL73 duplex stem', donor[:12]),
        Segment('CL73 unpaired tail', donor[12:], note='Four terminal phosphorothioate bonds'),
    ], mod5='P', label='Meyer CL73 donor')
    scene.anneal('blocking strand', [Segment('CL53', 'CGACGCTCTTCC')], to='donor',
                 pair=('CL53', 'CL73 duplex stem'), mod3='ddC',
                 label='Meyer CL53 blocking strand')
    scene.ligation_end('donor', 'CL73 duplex stem', kind='blunt',
                       polarity='5-prime', owner='adapter')
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Original individually prepared yeastW303 strains, not pooledgenotypes',K.BIOLOGICAL,state=pop('yeastchromatin/cellular material; exact DNA/protein populations unassigned'),primary=True)
    brdu=g.input('brdu','Actual source BrdU nucleotide-analogue contribution during S-phase release; chemical form/dose/incorporation distribution unassembled',K.MOLECULAR)
    programme=g.input('label_stock','Source G1-release/S-phase programme; with/withoutHU are distinct conditions, actual parameters require detailedSI',K.CONDITION)
    x=g.product('label_product','Source cell preparation after BrdU exposure',K.MOLECULAR,state=pop('physical BrdU-containingnascentDNA, parental/unlabelledDNA and cellularcomponents'))
    g.react('label','Source Fig1A G1-release intoS with BrdU, with or withoutHU as distinctexperimentalconditions',S.MAGIC,((cells,R.TEMPLATE),(brdu,R.STRUCTURAL),(programme,R.CONDITION)),(x,),reason='Source physical analogue contribution is explicit; dose, incorporation extent and labelled polymers remain unassembled. No perfect labelling guarantee.')
    chip_source = "Published eSPAN Methods, PMC4362665 line 152 and Fig. 1A"
    antibody = g.input('chip_stock', 'Antibody to the selected protein of interest',
                       K.SELECTION, source=chip_source)
    chip = g.product('chip_product', 'Protein-associated DNA recovered by ChIP',
                     K.MOLECULAR, state=pop('selected chromatin complexes'))
    excluded = g.product('chip_nonselected', 'Material outside the recovered protein ChIP fraction',
                         K.MOLECULAR)
    g.react('chip', 'Recover chromatin by protein-specific immunoprecipitation',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (antibody, R.SELECTION)),
            (chip, excluded), source=chip_source,
            reason='The defining method identifies protein ChIP before protein digestion. '
                   'Fixation, fragmentation, wash and recovery conditions remain open.')
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             'Physical fate of material outside the recovered fraction is unassigned.'))
    g.declare_reviewed_scope((antibody.id, 'chip'), chip_source)
    g.declare_reviewed_scope(('cells', 'brdu', 'label_stock', 'label'),
                             'Published eSPAN Methods, Yeast Strains and Figure 1A. '
                             'The local G1-release preparation still depends on the supplement.')
    x = chip
    x=op(g,'proteolyze','Source proteins digested AFTER proteinChIP; resulting peptides remain physically present until actual sourceworkup',S.DEPROTEINIZATION,x,pop('source protein-associatedDNA with physical proteolyticremnants; no nativeDNA removal or assumed crosslink reversal'),'source protein-digestionreagent/conditions unreviewed',K.CATALYST,R.CATALYST)
    denaturing = g.input('denature_stock', 'DNA denaturation conditions; exact procedure unresolved',
                        K.CONDITION)
    nascent_insert = (
        Segment('Nascent DNA toward 5′', 'XXXX', placeholder=True),
        Segment('Illustrative BrdU position', 'T', note='T denotes physical BrdU at this representative position.'),
        Segment('Nascent DNA toward 3′', 'XXXX', placeholder=True),
    )
    label_view = Scene()
    label_view.strand('original', nascent_insert, label='Denatured BrdU-bearing DNA class')
    nascent = g.product('denature_nascent', 'Denatured BrdU-bearing DNA class', K.MOLECULAR,
                        state=label_view)
    companions = g.product('denature_companions', 'Other separated strands and reaction remnants',
                           K.MOLECULAR, state=pop('unlabelled single-stranded DNA and other material'))
    g.react('denature', 'Separate the ChIP DNA strands before anti-BrdU enrichment',
            S.STRAND_SEPARATION, ((x, R.TEMPLATE), (denaturing, R.CONDITION)),
            (nascent, companions),
            reason='The two classes describe material in the same denatured preparation.')
    ab = g.input('brdu_antibody', 'Anti-BrdU antibody; exact capture support unresolved', K.SELECTION)
    selected_view = Scene()
    selected_view.strand('original', nascent.state.strands['original'].segs,
                         label='Selected BrdU-bearing ssDNA')
    selected_view.ligation_end('original', nascent_insert[-1].name, kind='single-strand',
                               polarity='3-prime', owner='substrate',
                               text='Reported receiving 3′ end; terminal chemistry unassigned')
    g.declare_reviewed_scope(('proteolyze', 'proteolyze_stock', 'denature', 'denature_stock'), chip_source)
    selected = g.product('nascent', 'Recovered BrdU-enriched nascent ssDNA for library preparation',
                         K.MOLECULAR, state=selected_view)
    other = g.product('nonselected', 'Nonselected BrdU-IP fraction', K.MOLECULAR)
    g.react('brdu_ip', 'Isolate nascent ssDNA by BrdU immunoprecipitation', S.AFFINITY_CAPTURE,
            ((nascent, R.TEMPLATE), (companions, R.TEMPLATE), (ab, R.SELECTION)), (selected, other),
            reason='The associated manuscript reports isolation of ssDNA by BrdU-IP and delegates to '
                   'Viggiani et al. (2010), DOI 10.1101/pdb.prot5385. The local wash and recovery '
                   'procedure remains unresolved.')
    g.declare_reviewed_scope((ab.id, 'brdu_ip'), chip_source +
                             '. The original delegates detailed BrdU-IP conditions to Viggiani et al.')
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, 'Later fate of the nonselected material is unresolved.'))
    marker_region = Segment('CL78-2 strand marker', 'AGATCGGAAG')
    marked_view = Scene()
    marked_view.strand('original', (*nascent_insert, marker_region), mod5='OH',
                       mod3='10 C3 spacers–TEG–biotin',
                       label='Original BrdU-bearing strand with covalent 3′ marker')
    marked_view.junction('original', nascent_insert[-1].name, marker_region.name)
    copied_view = Scene()
    copied_view.strand('original', (*nascent_insert, marker_region),
                       mod3='10 C3 spacers–TEG–biotin', label='Marked original strand')
    copied_insert = complement_segments(nascent_insert)
    cl9_regions = (Segment('CL9 5′ arm', TRUSEQ_READ2[:-len(marker_region.top)]),
                   Segment('CL9 marker contact', TRUSEQ_READ2[-len(marker_region.top):]))
    copied_view.anneal('copy', (*cl9_regions, *copied_insert),
                       to='original', pair=(copied_insert[1].name, nascent_insert[1].name))
    copied_view.note('copy', 'The paired insert is schematic. The copied boundaries and '
                    'marker/primer junction remain unassigned.')
    marker_stock = Scene()
    marker_stock.strand('marker', (marker_region,), mod5='P', mod3='10 C3 spacers–TEG–biotin')
    marker_stock.ligation_end('marker', marker_region.name, kind='single-strand',
                              polarity='5-prime', owner='adapter')
    marker = g.input('strand_marker', 'Biotinylated CL78-2 marker', K.ADAPTER,
                     state=marker_stock, source=LIBRARY_SOURCE)
    ligase = g.input('marker_ligase', 'CircLigase II', K.CATALYST, source=LIBRARY_SOURCE)
    prepared = deepcopy(selected_view)
    prepared.strands['original'].mod5 = 'OH'
    prepared.strands['original'].mod3 = 'OH'
    dephosphorylated = op(
        g, 'dephosphorylate', 'Dephosphorylate retained ssDNA with FastAP', S.DEPHOSPHORYLATION,
        selected, prepared, 'FastAP', K.CATALYST, R.CATALYST)
    marked=g.product('marked_nascent','3′-marked original nascent ssDNA',K.MOLECULAR,
                     state=marked_view)
    g.react('mark_nascent_3p','Attach the strand marker to the original DNA 3′ end',S.LIGATION,
            ((dephosphorylated,R.TEMPLATE),(marker,R.STRUCTURAL),(ligase,R.CATALYST)),(marked,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', prepared, marker.state,
                statement='The selected strand 3′ hydroxyl accepts the 5′ phosphorylated marker.'),
            source=LIBRARY_SOURCE)
    beads = g.input('marker_beads', 'Prepared MyOne C1 streptavidin beads', K.SELECTION,
                    source=LIBRARY_SOURCE)
    immobilized = g.product('immobilized_marker', 'Bead-retained marked ssDNA', K.MOLECULAR,
                            state=marked_view)
    flow = g.product('marker_flowthrough', 'Nonretained products and reaction liquid', K.WASTE)
    g.react('immobilize_marker', 'Retain the biotin-marked original strand on beads',
            S.AFFINITY_CAPTURE, ((marked, R.TEMPLATE), (beads, R.SELECTION)),
            (immobilized, flow), source=LIBRARY_SOURCE)
    g.discard(flow, 'Separate nonretained fraction after bead capture.')
    copy_enzyme = g.input('copy_enzyme', 'Bst DNA polymerase', K.CATALYST, source=LIBRARY_SOURCE)
    copy_primer = g.input('copy_primer', 'CL9 extension primer', K.OLIGO,
                          state=meyer_copy_reference().primer, source=LIBRARY_SOURCE)
    duplex = g.product('copy_marked_product', 'Duplex with the original marked nascent strand',
                       K.MOLECULAR, state=copied_view, inferred=True)
    g.react('copy_marked', 'INFERRED — extend a primer to copy the marked nascent strand',
            S.EXTENSION, ((immobilized, R.TEMPLATE), (copy_primer, R.STRUCTURAL),
                          (copy_enzyme, R.CATALYST)), (duplex,),
            source=LIBRARY_SOURCE)
    reference = meyer_copy_reference()
    g.annotate(DetailView(
        'copy_marked', 'INFERRED — CL9 contact in the cited Meyer preparation',
        reference.statement + ' The recovered eSPAN supplement names both oligos and '
        'refers to Meyer Table S2 for their orders.',
        reference.rows(),
    ))
    polished_view = deepcopy(copied_view)
    polished_view.ligation_end('copy', copied_insert[-1].name, kind='blunt',
                               polarity='3-prime', owner='substrate')
    polished = op(g, 'polish_copy', 'Trim protruding 3′ ends with T4 DNA polymerase',
                  S.END_REPAIR, duplex, polished_view, 'T4 DNA polymerase', K.CATALYST, R.CATALYST)
    adapter = g.input('library_adapter', 'Preannealed CL53/CL73 adapter', K.ADAPTER,
                      state=meyer_second_adapter(), source=LIBRARY_SOURCE)
    joining = g.input('library_ligase', 'T4 DNA ligase for the blunt second attachment',
                      K.CATALYST, source=LIBRARY_SOURCE)
    donor = adapter.state.strands['donor'].segs
    library_view = Scene()
    library_view.strand('original', (*nascent_insert, marker_region),
                        mod3='10 C3 spacers–TEG–biotin', label='Bead-retained marked strand')
    library_view.anneal('copy', (*cl9_regions, *copied_insert, *donor), to='original',
                        pair=(copied_insert[1].name, nascent_insert[1].name),
                        label='INFERRED — copied strand with CL73 attached')
    library_view.anneal('separate CL53', adapter.state.strands['blocking strand'].segs,
                        to='copy', pair=('CL53', donor[0].name), mod3='ddC',
                        label='CL53 blocked strand')
    library_view.junction('copy', copied_insert[-1].name, donor[0].name)
    adapted = g.product('second_adaptor_product', 'CL73 attached to the retained copy',
                        K.MOLECULAR, state=library_view, inferred=True)
    g.react('library_prep','Ligate the sequencing adaptor after duplex formation',S.LIGATION,
            ((polished,R.TEMPLATE),(adapter,R.STRUCTURAL),(joining,R.CATALYST)),(adapted,),
            geometry=AdapterLigationGeometry.known(
                'blunt', polished_view, adapter.state,
                statement='The copied 3′ hydroxyl meets the CL73 5′ phosphate. '
                          'The CL53 3′ ddC end blocks the opposed join.'),
            source=LIBRARY_SOURCE)
    g.annotate(DetailView(
        'library_prep', 'Meyer predecessor — duplex donor for the second attachment',
        'Meyer Supplementary Figure S2C and Table S2 place the CL73 5′ phosphate '
        'at the blunt junction to the copied strand. CL53 ends with ddC, blocking '
        'that strand in the adapter named by the eSPAN supplement.',
        meyer_second_adapter().rows(),
    ))
    eluted_view = Scene()
    eluted_view.strand('copy', library_view.strands['copy'].segs,
                       label='INFERRED — recovered copy with CL9 and CL73 regions')
    elute_buffer = g.input('second_adaptor_elution_buffer', 'EBT buffer', K.CONDITION,
                           source=LIBRARY_SOURCE)
    eluted = g.product('second_adaptor_elution', 'Eluted DNA for library amplification',
                       K.MOLECULAR, state=eluted_view)
    beads_remaining = g.product('elution_beads', 'Beads with retained original strands',
                                K.WASTE, state=marked_view)
    g.react('elute_library', 'Heat-elute the copied DNA from the beads',
            S.EXTRACTION, ((adapted,R.TEMPLATE),(elute_buffer,R.CONDITION)),
            (eluted,beads_remaining), changes_molecule=False, source=LIBRARY_SOURCE)
    g.discard(beads_remaining, 'The eluate is the retained amplification input.')
    is4 = g.input('is4', 'IS4 amplification primer', K.OLIGO, source=LIBRARY_SOURCE)
    index = g.input('index_pcr_primer', 'Study index primer; selected index unassigned',
                    K.OLIGO, source=LIBRARY_SOURCE)
    enzyme = g.input('final_pcr_mix', 'PCR catalyst; local identity open', K.CATALYST)
    amplified_view = Scene.duplex(eluted_view.strands['copy'].segs,
                                 label='INFERRED — copied CL9–insert–CL73 interval')
    amplified = g.product('amplified_library', 'Amplified strand-specific nascent DNA library',
                          K.MOLECULAR, state=amplified_view, inferred=True)
    g.react('amplify_library', 'Amplify the eluted copy with IS4 and the index primer',
            S.PCR, ((eluted,R.TEMPLATE),(is4,R.STRUCTURAL),(index,R.STRUCTURAL),(enzyme,R.CATALYST)),
            (amplified,), geometry=PCRGeometry.unavailable(
                eluted.state, reason='The supplement names the primer families. Exact '
                'native contacts and the selected index remain open.'), source=LIBRARY_SOURCE)
    lib = cleanup(g, 'library', 'Recover amplified library with AMPure XP',
                  amplified, amplified_view)
    g.declare_reviewed_scope(
        (copy_enzyme.id, copy_primer.id, 'copy_marked', adapter.id, joining.id, 'library_prep'),
        LIBRARY_SOURCE,
    )
    g.declare_reviewed_scope(('strand_marker', 'mark_nascent_3p'), LIBRARY_SOURCE)
    g.declare_reviewed_scope((
        'dephosphorylate_stock', 'dephosphorylate', ligase.id, beads.id, 'immobilize_marker',
        'polish_copy_stock', 'polish_copy', elute_buffer.id, 'elute_library', is4.id,
        index.id, enzyme.id, 'amplify_library', lib.id, 'library_condition',
        'library_step'), LIBRARY_SOURCE)
    g.add_source_item(SourceItem('remaining_pcr', 'Native PCR footprints and acquired index roles',
                                'The recovered published supplement names IS4 and an index primer. '
                                'The physical primer contacts and selected sample index remain open.'))
    acquisition_source = 'Associated NIHMS667987 Methods, High-throughput sequencing, line 156'
    device = g.input('hiseq', 'Illumina HiSeq 2000 or 2500', K.CONDITION, source=acquisition_source)
    submitted = g.product('submitted_library', 'Paired-end eSPAN library at sequencing submission',
                          K.LIBRARY, state=lib.state)
    g.react('submit_library', 'Submit the strand-specific library for paired-end sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((device.id, 'submit_library', submitted.id), acquisition_source)
    g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Map with its mate to yeast sacCer3',
                   'Read 2': 'Map with its mate to yeast sacCer3'},
        deposited_reads=(DepositedReadLayout(
            'SRR1035340', (('Read 1', 51), ('Read 2', 51)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR1035340',
        ),),
        limitation='Reported paired-end HiSeq 2000 or 2500. The analysis retains consistently '
                   'aligned pairs and calculates Watson and Crick strand coverage separately. '
                   'Acquisition lengths and full primer contacts remain unassigned.'))
    g.add_source_item(SourceItem(
        'brdu_original', 'Delegated BrdU immunoprecipitation',
        'The cited Viggiani et al. protocol (10.1101/pdb.prot5385) is subscription-gated. '
        'Exact wash and selected ssDNA recovery remain open.',
    ))
    g.add_source_item(SourceItem(
        'erratum', 'Published correction to eSPAN',
        'PubMed links Molecular Cell 56(4):609. Crossref matches that page and the article title '
        'to 10.1016/j.molcel.2014.11.007 and publisher PII S1097276514008727. '
        'The publisher article returned HTTP 403, so the correction text and its scope remain unavailable.'))
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Source BrdU physically contributes rather than being only a condition',g.steps['label'].inputs[1].material,'brdu')
    c('Erratum obligation stays uncovered', 'erratum' in g.source_coverage, False)
    c('Protein digestion consumes selected proteinChIP preparation',g.steps['proteolyze'].inputs[0].material,'chip_product')
    c('BrdU selection follows DNAdenaturation',tuple(p.material for p in g.steps['brdu_ip'].inputs[:2]),g.steps['denature'].outputs)
    c('FastAP-treated nascent strand enters 3′ marking',
      g.steps['mark_nascent_3p'].inputs[0].material,'dephosphorylate_product')
    c('Duplex formation consumes the immobilized marked strand',
      g.steps['copy_marked'].inputs[0].material,'immobilized_marker')
    c('The subsequent adaptor ligation takes the polished duplex',
      g.steps['library_prep'].inputs[0].material,'polish_copy_product')
    copied = g.materials['copy_marked_product'].state
    c('Copy retains the original BrdU position across the pairing',
      (copied.strands['original'].segs[1].top, copied.strands['copy'].segs[3].top), ('T', 'A'))
    c('Selected deposited mates both contain 51 bases',
      g.sequencing['submitted_library'].deposited_reads[0].reads,
      (('Read 1', 51), ('Read 2', 51)))
    c('Companion capturematerial remains molecular',g.materials['nonselected'].kind,K.MOLECULAR)
    c('Actualgatedoriginal/correction prevents finishedpublication',bool(g.publication_problems()))
    c('Private preview has no finishedmarker','data-protocol-complete=' not in render_page())
    c.report()
