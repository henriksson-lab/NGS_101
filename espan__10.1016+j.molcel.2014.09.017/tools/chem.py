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
    route.react('Copy the marked strand', states['copy_marked_product'].state.rows(),
                name='INFERRED — regional duplex with the marked native strand')
    route.react('Attach the sequencing adaptor to the duplex',
                states['library'].state.rows(), name='Retained library window',
                note='The exact sequencing-adaptor ends remain unresolved.')
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>',
             '<p>Both mates map the nascent DNA recovered after protein ChIP and BrdU enrichment. '
             'The ligation marker preserves the original 3′ end through copying. The analysis '
             'compares Watson and Crick strand coverage around replication origins.</p>',
             read_spec_table(ReadContent(mate, "Not reported", "Strand-specific nascent yeast DNA interval",
                                        plan.read_uses[mate]) for mate in plan.acquired_roles),
             panel(g.materials["submitted_library"].state.rows(),
                   caption="Retained nascent DNA and its copy. The local adapter sequences remain open."),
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
                       'comparison supports the direction of copying. The eSPAN supplement is still '
                       'needed to assign these predecessor oligos to the selected library.'),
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
SOURCE='Associated manuscript NIHMS667987, Results, Methods and Figure 1A. DOI 10.1016/j.molcel.2014.09.017. The supplement and identified erratum body remain unavailable through tested routes.'
CAVEAT='Source-known serial proteinChIP and BrdU-IP retain strand-linked nascentDNA before the citedMeyer2012 ssDNA library. No generic ChIP/ancientDNA recipe, oligo or end chemistry is substituted. Original correction and detailed published preparation remain unresolved; no complete final-version equivalence assumed.'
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
    marker_region = role('3′ marker oligo')
    marked_view = Scene()
    marked_view.strand('original', (*nascent_insert, marker_region),
                       label='Original BrdU-bearing strand with covalent 3′ marker')
    copied_view = Scene()
    copied_view.strand('original', (*nascent_insert, marker_region), label='Marked original strand')
    copied_insert = complement_segments(nascent_insert)
    copied_view.anneal('copy', copied_insert,
                       to='original', pair=(copied_insert[1].name, nascent_insert[1].name))
    copied_view.note('copy', 'The paired insert is schematic. The copied boundaries and '
                    'marker/primer junction remain unassigned.')
    marker_stock = molecule('Strand marker stock', (marker_region,))
    marker=g.input('strand_marker','Oligo attached to the original nascent 3′ end',K.ADAPTER,
                   state=marker_stock)
    sample_source = 'GEO GSM1272631, Extraction protocol for the PCNA ChIP-eSPAN repeat'
    ligase=g.input('marker_ligase','RNA ligase class described for the archived ssDNA preparation',
                   K.CATALYST, source=sample_source)
    marked=g.product('marked_nascent','3′-marked original nascent ssDNA',K.MOLECULAR,
                     state=marked_view)
    g.react('mark_nascent_3p','Attach the strand marker to the original DNA 3′ end',S.LIGATION,
            ((selected,R.TEMPLATE),(marker,R.STRUCTURAL),(ligase,R.CATALYST)),(marked,),
            geometry=AdapterLigationGeometry.unavailable(
                'The original DNA 3′ end receives the marker. Local oligo sequence and full end chemistry remain open.',
                selected.state, marker.state))
    copy_enzyme = g.input('copy_enzyme', 'Polymerase for the delegated strand-copying step',
                          K.CATALYST, inferred=True)
    copy_primer = g.input('copy_primer', 'Primer for copying the marked nascent strand',
                          K.OLIGO, inferred=True)
    duplex = g.product('copy_marked_product', 'Duplex with the original marked nascent strand',
                       K.MOLECULAR, state=copied_view, inferred=True)
    g.react('copy_marked', 'INFERRED — extend a primer to copy the marked nascent strand',
            S.EXTENSION, ((marked, R.TEMPLATE), (copy_primer, R.STRUCTURAL),
                          (copy_enzyme, R.CATALYST)), (duplex,),
            source='eSPAN Results, Fig. 1A; Meyer et al. 2012 Fig. 1 and Fig. S2. '
                   'Local primer, enzyme identity and occupied junction remain unresolved.')
    reference = meyer_copy_reference()
    g.annotate(DetailView(
        'copy_marked', 'INFERRED — CL9 contact in the cited Meyer preparation',
        reference.statement + ' Table S2 describes the predecessor oligos. '
        'The eSPAN oligo orders and occupied contacts remain open.',
        reference.rows(),
    ))
    adapter=g.input('library_adapter','Subsequent sequencing adaptor for the duplex continuation',K.ADAPTER,
                    state=molecule('Sequencing adaptor stock', (role('ordered strands and ends unassigned'),)))
    joining=g.input('library_ligase','Catalyst for the subsequent adaptor ligation',K.CATALYST)
    library_view = deepcopy(copied_view)
    library_view.note('original', 'Subsequent adaptor attachment is reported. The retained insert '
                                  'and original marker are shown here. The occupied adaptor '
                                  'ends remain unresolved.')
    lib = g.product('library', 'Source strand-specific ssDNA-derived sequencing library',
                    K.LIBRARY, state=library_view, inferred=True)
    g.react('library_prep','Ligate the sequencing adaptor after duplex formation',S.LIGATION,
            ((duplex,R.TEMPLATE),(adapter,R.STRUCTURAL),(joining,R.CATALYST)),(lib,),
            geometry=AdapterLigationGeometry.unavailable(
                'Duplex formation precedes the second attachment. Exact eSPAN ligation-ready ends remain open.',
                duplex.state, adapter.state))
    g.annotate(DetailView(
        'library_prep', 'Meyer predecessor — duplex donor for the second attachment',
        'Meyer Supplementary Figure S2C and Table S2 place the CL73 5′ phosphate '
        'at the blunt junction to the copied strand. CL53 ends with ddC, blocking '
        'that strand in the predecessor adapter. The local eSPAN adapter remains open.',
        meyer_second_adapter().rows(),
    ))
    g.declare_reviewed_scope(
        (copy_enzyme.id, copy_primer.id, 'copy_marked', adapter.id, joining.id, 'library_prep'),
        'Associated eSPAN Results and Figure 1A establish copying and a second ligation. '
        'The cited Meyer Figure S2C and Table S2 support the comparator only.',
    )
    g.declare_reviewed_scope(('strand_marker', 'mark_nascent_3p'),
                             'Associated NIHMS667987 Results, strand marking and Fig. 1A; local marker order open')
    g.declare_reviewed_scope((ligase.id,), sample_source)
    g.add_source_item(SourceItem('meyer_details','Study-specific implementation of the cited ssDNA library method',
                                'Meyer et al. 2012 Fig. 1, Supplementary Fig. S2 and Table S2 give the CL9 sequence '
                                'in the predecessor. The eSPAN Supplemental Experimental Procedures remain '
                                'unavailable. The local Results and Fig. 1A establish 3′ marking of '
                                'nascent DNA followed by copying and a second adapter attachment. '
                                'The ten-base CL78-2 body and CL9 contact remain predecessor-reference '
                                'evidence until their adoption in the selected yeast library is verified.'))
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
    g.add_source_item(SourceItem('gated_si','Actual SupplementalExperimentalProcedures,sevenfigures/twotables','https://pmc.ncbi.nlm.nih.gov/articles/instance/4362665/bin/NIHMS667987-supplement-supplement_1.pdf; preparing-download gate.'))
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
    c('Original detailedSI and correction obligations stay uncovered',any(k in g.source_coverage for k in ('gated_si','erratum')),False)
    c('Protein digestion consumes selected proteinChIP preparation',g.steps['proteolyze'].inputs[0].material,'chip_product')
    c('BrdU selection follows DNAdenaturation',tuple(p.material for p in g.steps['brdu_ip'].inputs[:2]),g.steps['denature'].outputs)
    c('The original nascent strand enters 3′ marking',g.steps['mark_nascent_3p'].inputs[0].material,'nascent')
    c('Duplex formation consumes the marked original strand',g.steps['copy_marked'].inputs[0].material,'marked_nascent')
    c('The subsequent adaptor ligation takes the duplex',g.steps['library_prep'].inputs[0].material,'copy_marked_product')
    copied = g.materials['copy_marked_product'].state
    c('Copy retains the original BrdU position across the pairing',
      (copied.strands['original'].segs[1].top, copied.strands['copy'].segs[1].top), ('T', 'A'))
    c('Selected deposited mates both contain 51 bases',
      g.sequencing['submitted_library'].deposited_reads[0].reads,
      (('Read 1', 51), ('Read 2', 51)))
    c('Companion capturematerial remains molecular',g.materials['nonselected'].kind,K.MOLECULAR)
    c('Actualgatedoriginal/correction prevents finishedpublication',bool(g.publication_problems()))
    c('Private preview has no finishedmarker','data-protocol-complete=' not in render_page())
    c.report()
