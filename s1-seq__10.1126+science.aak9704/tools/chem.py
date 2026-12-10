"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,
                            MaterialKind as K, InputRole as R, StepKind as S, SourceItem,
                            SequencingPlan, Terminal, Disposition)
from protocol_views import render_annotations
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,molecular=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state,inferred=x.inferred)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

SOURCE='AssociatedacceptedmanuscriptNIHMS841208/PMC5234563 main30–38/Fig1A440; DOI10.1126/science.aak9704. ActualchemistrySIgated; no2018detailedprotocolsubstitution.'
@dataclass(frozen=True)
class SelectedResectedEnd:
    duplex_part:str
    tail:str
    def __post_init__(self):
        if not self.duplex_part or not self.tail or set(self.duplex_part+self.tail)-set('ACGT'):raise ValueError('explicitduplex-associatedstrandand3primeDNAtailexpected')
    def conditional_tail_removal(self):
        # A declared boundary class, not a prediction of exactS1cleavagesites/ends.
        return self.duplex_part,self.tail

STUDY_SAMPLE = ('Author-deposited S1-seq wt2.1 (GSM2263206), Extraction protocol.')
END_IT = 'Epicentre End-It DNA End-Repair Kit, Epicentre Enzymes and Kits catalogue, p. 46'
P5_EXTENSION = P5[:-4]
P7_CONTACT = TRUSEQ_READ2[:22]


def conditional_pcr_contacts(insert):
    template = Construct([
        Segment('First adapter', TRUSEQ_READ1, inferred=True),
        insert,
        Segment('Second adapter', revcomp(TRUSEQ_READ2[:-1]), inferred=True),
    ])
    return PCRGeometry.exact(
        template, PCRPrimer('GEO P5 universal primer', P5_EXTENSION + TRUSEQ_READ1),
        PCRPrimer('GEO example P7 index 1 primer', P7 + 'CGTGAT' + P7_CONTACT),
        statement='Both orders contact the candidate opposite-facing adapter arms. '
                  'The actual ligating strands, occupied registers and index member remain open.',
    )

def adapter_stock(seq, *, biotin):
    sc = Scene()
    sc.strand('adapter sense', [Segment('ordered sense', seq)],
              mod5='biotin' if biotin else '')
    sc.anneal('adapter antisense', [Segment('ordered antisense', revcomp(seq))],
              to='adapter sense', pair=('ordered antisense', 'ordered sense'),
              mod5='P', mod3='inverted dT')
    return sc


def pcr_substrate():
    """Regional diagram of the two-adapter fragment in Figure 1A."""
    sc = Scene()
    sc.strand('fragment', [
        Segment('first adapter region', TRUSEQ_READ1),
        Segment('genomic duplex', 'N' * 24, placeholder=True),
        Segment('second adapter region', '[second adapter]', placeholder=True),
    ], mod5='biotin', label='Representative adapter-bearing fragment')
    sc.anneal('genomic complement', [Segment('genomic complement', 'n' * 24, placeholder=True)],
              to='fragment', pair=('genomic complement', 'genomic duplex'),
              label='Genomic duplex portion')
    return sc

def first_tagged_fragment(label='Representative first-adapter-bearing fragment', *, repaired_end=False):
    """Regional first-adapter view for the retained DNA before or after shearing."""
    sc = Scene()
    adapter = Segment('first adapter region', TRUSEQ_READ1)
    genomic = Segment('paired genomic region', 'N' * 24, placeholder=True)
    complement = Segment('paired genomic complement', 'n' * 24, placeholder=True)
    sc.strand('tagged fragment', [adapter, genomic], mod5='biotin',
              label=label)
    sc.anneal('genomic complement', [complement], to='tagged fragment',
              pair=(complement.name, genomic.name), label='Paired genomic interval',
              mod5='P' if repaired_end else '')
    if repaired_end:
        sc.ligation_end('genomic complement', complement.name, kind='blunt',
                        polarity='5-prime', owner='substrate', text='Inferred repaired end')
    sc.note('genomic complement', 'The deposited adapter order identifies the marked strand. The '
            'exact junction and distal sheared end remain unresolved.')
    return sc


def protocol_graph():
    g=ProtocolGraph('S1-seq — sourcecoarseoperationalroute',authority=SOURCE,representation='published_instance')
    cells = g.input('meiotic_dna', 'Meiotic yeast cells containing genomic DNA', K.MOLECULAR, primary=True)
    agarose = g.input('plug_agarose', 'Low-melting-point agarose in the later S1-seq protocol', K.CONDITION)
    embedded = g.product('embedded_cells', 'Yeast cells immobilized in the agarose plug', K.MOLECULAR,
                         inferred=True)
    plug_source = 'Mimitou and Keeney 2018, S1-seq assay, Isolation of genomic DNA in agarose plugs'
    g.react('embed', 'INFERRED — immobilize yeast cells in low-melting-point agarose', S.GENERIC,
            ((cells, R.TEMPLATE), (agarose, R.CONDITION)), (embedded,), changes_molecule=False,
            source=plug_source)
    lysis = g.input('plug_lysis_conditions', 'Yeast cell lysis conditions in the later S1-seq protocol',
                   K.CONDITION, inferred=True)
    genomic = Segment('Genomic duplex interval before S1', 'N' * 24, placeholder=True)
    tail = Segment('Resected 3′ tail', 'N' * 6, placeholder=True)
    resected = Scene()
    resected.strand('resected strand', (genomic, tail), label='Selected resected meiotic DNA end')
    resected.anneal('partner', (Segment('Genomic complement before S1', 'N' * 24, placeholder=True),),
                    to='resected strand', pair=('Genomic complement before S1', genomic.name))
    resected.overhang('resected strand', tail.name, polarity='3-prime', owner='substrate',
                      text='Illustrative pre-existing 3′ tail')
    x = g.product('in_plug_dna', 'High-molecular-weight DNA retained in the plug', K.MOLECULAR,
                  state=resected, inferred=True)
    outside = g.product('plug_lysis_remainder', 'Material outside the retained DNA plug', K.MOLECULAR,
                        inferred=True)
    g.react('plug_lysis', 'INFERRED — release and retain high-molecular-weight DNA inside the plug',
            S.EXTRACTION, ((embedded, R.TEMPLATE), (lysis, R.CONDITION)), (x, outside), source=plug_source)
    g.mark_terminal(Terminal(outside.id, Disposition.UNRESOLVED, 'Composition and fate unassigned.'))
    g.declare_reviewed_scope(('meiotic_dna', agarose.id, 'embed', lysis.id, 'plug_lysis'), plug_source)
    processed = Scene.duplex(
        [genomic],
        label='Paired genomic interior after processing the single-stranded tails',
    )
    processed.note('top', 'The drawn interval omits the cleavage register and native ligatable ends.')
    processed.strand('released tail material', (tail,), label='Independent tail fragments')
    x = op(g, 'digest', x, 'Process the 3′ single-stranded tails in the plug', S.DIGESTION,
           reagent='S1 nuclease class from the author method; historical polishing conditions open',
           catalyst=True, state=processed,
           product='Processed genomic DNA and remaining cleavage products in the plug')
    g.declare_reviewed_scope(
        ('digest', 'digest_stock'),
        '2017 Science Fig. 1A caption reports in-plug ssDNA digestion. Mimitou and '
        'Keeney 2018 Fig. 1 identifies S1 nuclease and later T4 DNA polymerase polishing. '
        'The exact 2017 native end and polishing recipe remain open.')
    polishing_polymerase = g.input('plug_t4_polymerase', 'T4 DNA polymerase for in-plug polishing',
                                   K.CATALYST, source=STUDY_SAMPLE)
    polishing_nts = g.input('plug_t4_nucleotides', 'Nucleotides for in-plug end polishing',
                            K.MOLECULAR, source=STUDY_SAMPLE)
    polished = g.product('polished_plug_dna', 'End-polished genomic DNA retained in the plug',
                         K.MOLECULAR, state=processed)
    g.react('polish_in_plug', 'Polish the processed DNA ends in the plug',
            S.END_REPAIR, ((x, R.TEMPLATE), (polishing_polymerase, R.CATALYST),
                           (polishing_nts, R.STRUCTURAL)),
            (polished,), source=STUDY_SAMPLE)
    g.declare_reviewed_scope((polishing_polymerase.id, polishing_nts.id, 'polish_in_plug'),
                             STUDY_SAMPLE)
    x = polished
    donor = adapter_stock(TRUSEQ_READ1, biotin=True)
    a = g.input('first_adapter', 'Published wt2.1 P5 adapter duplex', K.ADAPTER,
                state=donor, source=STUDY_SAMPLE)
    lig = g.input('first_ligase', 'T4 DNA ligase for the first adapter', K.CATALYST,
                  source=STUDY_SAMPLE)
    y = g.product('first_ligated', 'First-adapter-bearing DNA and ligation companions',
                  K.MOLECULAR, state=first_tagged_fragment('Labeled genomic DNA before shearing'))
    g.react('first_ligation', 'Ligate the first adapter in the plug before sonication', S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (lig, R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.unavailable(
                'The deposit provides the ordered adapter duplex. The selected genomic '
                'end and its exact sealed junction remain unresolved.', x.state, a.state))
    extraction = g.input('plug_extraction_conditions', 'GELase extraction and recovery',
                         K.CONDITION, source=STUDY_SAMPLE)
    x = g.product('extract_product', 'Recovered DNA preparation before sonication',
                  K.MOLECULAR, state=y.state)
    nonretained = g.product('plug_nonretained', 'Material outside the recovered DNA preparation; '
                            'composition and physical form unassigned', K.MOLECULAR)
    g.react('extract', 'Extract DNA from the agarose plugs before shearing', S.EXTRACTION,
            ((y, R.TEMPLATE), (extraction, R.CONDITION)), (x, nonretained),
            source='Published Figure 1A caption.')
    g.mark_terminal(Terminal(nonretained.id, Disposition.UNRESOLVED,
                             'Nonretained material outside the sequenced route'))
    x=op(g,'sonicate',x,'Shear the DNA after first-adapter ligation',S.FRAGMENTATION,
         reagent='Covaris shearing of recovered adapter-bearing DNA',
         product='First-adapter-bearing fragments plus unlabelled DNA and other material',
         state=first_tagged_fragment())
    selection = g.input('biotin_select_stock', 'Streptavidin M-280 beads',
                        K.SELECTION, source=STUDY_SAMPLE)
    enriched = g.product('biotin_recover_product', 'Biotin-enriched fragments for second-adapter ligation',
                         K.MOLECULAR, state=x.state)
    other = g.product('biotin_nonselected', 'Source nonselected material; exact composition unresolved',
                      K.MOLECULAR)
    g.react('biotin_recover', 'Purify biotin-labelled fragments from the sheared material', S.SELECTION,
            ((x, R.TEMPLATE), (selection, R.SELECTION)), (enriched, other),
            source='Associated manuscript PMC5234563, Figure 1A caption, line 440')
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Nonselected fraction; original workup and disposal remain unreviewed.'))
    repair_mix = g.input('second_end_repair_mix', 'End-It DNA End-Repair enzyme mix',
                         K.CATALYST, source=STUDY_SAMPLE)
    repair_buffer = g.input('second_end_repair_buffer', 'End-It reaction buffer',
                            K.CONDITION, source=END_IT)
    nts = g.input('second_end_repair_nts', 'End-It ATP and dNTP contributions',
                  K.MOLECULAR, source=END_IT)
    repaired_view = first_tagged_fragment('Captured DNA, with an inferred blunt sheared end',
                                          repaired_end=True)
    repaired = g.product('second_repair_product', 'Bead-bound DNA with a representative repaired sheared end',
                         K.MOLECULAR, state=repaired_view, inferred=True)
    g.react('repair_captured_end', 'Repair the sheared end while DNA remains captured',
            S.END_REPAIR, ((enriched, R.TEMPLATE), (repair_mix, R.CATALYST),
                           (repair_buffer, R.CONDITION), (nts, R.STRUCTURAL)),
            (repaired,), source=STUDY_SAMPLE + '; ' + END_IT)
    x = cleanup(g, 'repair_bead_wash', repaired,
                'Wash the captured DNA before second-adapter ligation')
    g.declare_reviewed_scope(
        (selection.id, repair_mix.id, repair_buffer.id, nts.id, 'repair_captured_end',
         'repair_bead_wash_condition', 'repair_bead_wash'), STUDY_SAMPLE + '; ' + END_IT)
    # P7 has its phosphate and inverted dT on the antisense oligo in this view.
    second_donor = adapter_stock(TRUSEQ_READ2[:-1], biotin=False)
    second_donor.ligation_end('adapter antisense', 'ordered antisense',
                              kind='blunt', polarity='5-prime',
                              text='Phosphorylated blunt adapter end')
    a = g.input('second_adapter', 'Published wt2.1 P7 adapter duplex', K.ADAPTER,
                state=second_donor, source=STUDY_SAMPLE)
    lig = g.input('second_ligase', 'T4 DNA ligase for the second adapter', K.CATALYST,
                  source=STUDY_SAMPLE)
    y = g.product('second_ligated', 'Two-adapter DNA classes and ligation companions',
                  K.MOLECULAR, state=pcr_substrate())
    g.react('second_ligation', 'Ligate the second adapter at the repaired sheared end', S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (lig, R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.known(
                'blunt', x.state, second_donor,
                statement='GEO records End-It repair and fully complementary P7 oligos. The '
                          'matched end class is inferred; occupied nucleotide junctions remain open.'),
            source=STUDY_SAMPLE + '; ' + END_IT)
    forward_parts = (Segment('P5 universal 5′ extension', P5_EXTENSION),
                     Segment('P5 universal primer 3′ arm', TRUSEQ_READ1))
    reverse_arm = P7_CONTACT
    reverse_parts = (Segment('P7', P7),
                     Segment('Sample index', 'N' * 6, placeholder=True),
                     Segment('P7 indexed primer 3′ arm', reverse_arm))
    forward_scene, reverse_scene = Scene(), Scene()
    forward_scene.strand('P5 universal primer', forward_parts)
    reverse_scene.strand('P7 indexed primer', reverse_parts)
    reverse_scene.note('P7 indexed primer', 'The sample record illustrates index 1. '
                       'The actual member for this library remains open.')
    f = g.input('forward', 'P5 universal primer', K.OLIGO,
                state=forward_scene, source=STUDY_SAMPLE)
    r = g.input('reverse', 'P7 indexed primer', K.OLIGO,
                state=reverse_scene, source=STUDY_SAMPLE)
    poly = g.input('polymerase', 'Phusion HF DNA polymerase', K.CATALYST,
                   source=STUDY_SAMPLE)
    nt = g.input('pcr_nt', 'dNTPs for the PCR', K.MOLECULAR, source=STUDY_SAMPLE)
    buffer = g.input('pcr_buffer', 'Phusion HF buffer', K.CONDITION, source=STUDY_SAMPLE)
    program = g.input('pcr_program', '16-cycle amplification reported for wt2.1',
                      K.CONDITION, source=STUDY_SAMPLE)
    first = g.product('pcr_input_first', 'First aliquot of the adapter-ligated beads',
                      K.MOLECULAR, state=y.state)
    second = g.product('pcr_input_second', 'Second aliquot of the adapter-ligated beads',
                       K.MOLECULAR, state=y.state)
    g.react('allocate_library_pcr', 'Split the adapter-ligated beads between two PCRs',
            S.SPLIT, ((y, R.TEMPLATE),), (first, second),
            changes_molecule=False, source=STUDY_SAMPLE)
    _, genomic_interval, _ = y.state.strands['fragment'].segs
    amplified = Scene.duplex(
        (*forward_parts, genomic_interval,
         Segment('Complement of the P7 primer 3′ arm', revcomp(reverse_arm)),
         replace(reverse_parts[1], name='Sample index complement'),
         Segment('P7 complement', revcomp(P7))),
        label='INFERRED — primer-derived ends on a selected amplified fragment',
    )
    amplified.note('top', 'The native ligation junctions and occupied primer sites remain open.')
    products = []
    for step, template in (('pcr', first), ('pcr_second', second)):
        product = g.product(step + '_product', 'Library copies and PCR companions',
                            K.MOLECULAR, state=amplified, inferred=True)
        g.react(step, f'Amplify the {template.label.lower()}', S.PCR,
                ((template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                 (poly, R.CATALYST), (nt, R.STRUCTURAL), (buffer, R.CONDITION),
                 (program, R.CONDITION)),
                (product,), geometry=PCRGeometry.unavailable(
                    template.state,
                    reason='The sampled PCR primer orders are documented. Occupied sites on the '
                           'retained DNA and exact adapter junctions remain open.'),
                source=STUDY_SAMPLE)
        products.append(product)
    g.annotate(DetailView(
        'pcr', 'INFERRED — wt2.1 PCR contacts on the opposed adapter reference',
        'The locally paired primer arms follow the deposited orders. The native '
        'ligation junctions and index member remain unresolved.',
        conditional_pcr_contacts(genomic_interval),
    ))
    pooled = g.product('pcr_pool', 'Pooled PCR products from the same yeast sample',
                       K.MOLECULAR, state=amplified, inferred=True)
    g.react('pool_library_pcrs', 'Pool the two PCRs for the selected sample', S.POOL,
            tuple((product, R.TEMPLATE) for product in products), (pooled,),
            changes_molecule=False, source=STUDY_SAMPLE)
    recovered = cleanup(g, 'precipitate_library', pooled, 'Precipitate and recover pooled PCR DNA')
    selected = cleanup(g, 'select_library_band', recovered,
                       'Excise and recover the source 200–600 bp native PAGE region')
    out = cleanup(g, 'precipitate_selected_library', selected,
                  'Filter the gel eluate and precipitate the selected library DNA')
    g.declare_reviewed_scope(
        (f.id, r.id, poly.id, nt.id, buffer.id, program.id, 'allocate_library_pcr',
         'pcr', 'pcr_second', 'pool_library_pcrs', 'precipitate_library',
         'precipitate_library_condition', 'select_library_band',
         'select_library_band_condition', 'precipitate_selected_library',
         'precipitate_selected_library_condition'),
        STUDY_SAMPLE)
    sequencing_source = 'Author-deposited S1-seq wt2.1 (GSM2263206), platform and acquisition.'
    sequencer = g.input('hiseq2000', 'Illumina HiSeq 2000', K.CONDITION,
                        source=sequencing_source)
    loaded = g.product('loading_selected', 'Selected S1-seq library at acquisition',
                       K.LIBRARY, state=out.state)
    g.react('loading', 'Submit the low-cycle PCR library for sequencing',
            S.GENERIC, ((out, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((sequencer.id, 'loading'), sequencing_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        deposited_reads=(DepositedReadLayout('SRR4005214', (('Read 1', 50),),
                                              'https://www.ncbi.nlm.nih.gov/sra/SRR4005214'),),
        read_uses={'Read 1': 'Trim the library adapter and map the processed endpoint to SacCer2.'},
        limitation='GSM2263206 reports 50-base single-end Illumina HiSeq 2000 acquisition. '
                   'The matched SRR4005214 archive independently stores one fixed 50-base read. '
                   'Occupied sequencing and index contacts remain open.'))
    g.declare_reviewed_scope(('first_adapter', 'second_adapter', 'first_ligase', 'second_ligase',
                              'plug_extraction_conditions', 'sonicate_stock'), STUDY_SAMPLE)
    g.declare_reviewed_scope(('first_ligation', 'extract', 'sonicate', 'biotin_recover',
                              'second_ligation', loaded.id),
                             'Associated Science manuscript PMC5234563 Figure 1A caption, line 440')
    g.add_source_item(SourceItem(
        'gated_si', '2017 Supplemental_material.pdf (NIHMS841208)',
        'The PMC attachment and Science supplement route did not return the original '
        'Materials and Methods and Tables S1–2. The wt2.1 sample protocol independently '
        'establishes the PCR reagents, example indexing primer, two PCRs and final gel '
        'recovery. Native occupied contacts and study index acquisition remain open.'))
    return g

PAGE_FILE = 's1-seq.html'


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['loading_selected']
    start = graph.materials['in_plug_dna']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('digest_product', 'Remove the resected single-stranded tail',
         'The retained duplex ends at the processed boundary in this representative class.'),
        ('first_ligated', 'Polish the duplex and label its processed end in the plug',
         'The first adapter carries biotin at the end used to locate the junction.'),
        ('biotin_recover_product', 'Shear the genomic DNA and capture the labelled fragments',
         'The captured material retains the first adapter near the original processed boundary.'),
        ('second_repair_product', 'Repair the sheared end while its opposite end stays captured',
         'The named End-It kit supports a blunt, 5′-phosphorylated candidate end.'),
        ('second_ligated', 'Attach the second adapter to the repaired end',
         'The fully paired P7 adapter meets the repaired DNA. Exact occupied junctions remain open.'),
        ('loading_selected', 'Amplify and recover the sequencing library',
         'The primer-derived library endpoints are inferred from the deposited orders.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=output.label, note=note)
    return '\n'.join((
        head('S1-seq'), '<main class="wrap"><h1>S1-seq</h1>',
        '<p><a href="01_s1_seq.html">Research notes</a></p>',
        info('Private schematic of the selected meiotic yeast library. Figure 1A and '
             'GSM2263206 supply the route, adapter orders and PCR roles. The original '
             'methods supplement and occupied adapter and primer contacts remain open.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'], plan.read_uses['Read 1'], 'include'),
        ), 'The reported wt2.1 acquisition and the matched SRR4005214 deposit each '
           'have a single 50-base read. Its genomic start after adapter trimming maps the '
           'processed single-strand to duplex junction.'),
        '<h2>From the resected DNA end to the sequencing library</h2>',
        workflow_panel(route),
        '<details><summary>Original acquisition and occupied-site limits</summary>',
        info(plan.limitation), '</details>',
        '<details><summary>Full yeast library preparation and recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loading_selected')),
        '</details>',
        '<details><summary>Conditional PCR contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();r=SelectedResectedEnd('ACGT','GGA');retained,debris=r.conditional_tail_removal()
    c('selectedtailremovalretainsexplicitreleasednucleotides',retained+debris,r.duplex_part+r.tail)
    c('selectedreleasedtailisnotapredictednativeDSBcoordinate',debris,'GGA')
    try:SelectedResectedEnd('ACGT','');bad=False
    except ValueError:bad=True
    c('tailclassrequiresactualtail',bad,True)
    g=protocol_graph();c('Cell embedding precedes lysis', g.steps['plug_lysis'].inputs[0].material, 'embedded_cells')
    c('PCR consumes source supply nucleotidefunction',g.steps['pcr'].inputs[4].material,'pcr_nt')
    c('Both library PCRs contribute before physical gel selection',
      tuple(port.material for port in g.steps['pool_library_pcrs'].inputs),
      ('pcr_product', 'pcr_second_product'))
    c('The recovered PAGE fraction supplies acquisition',
      g.steps['loading'].inputs[0].material, 'precipitate_selected_library_kept')
    c('firstadapterprecedessonication',g.steps['sonicate'].inputs[0].material,'extract_product')
    c('Biotin selection retains an explicit nonselected fraction',
      g.terminals['biotin_nonselected'].disposition,Disposition.UNRESOLVED)
    c('Opposite adapter follows the retained repaired material',
      g.steps['second_ligation'].inputs[0].material,'repair_bead_wash_kept')
    exact_forward = ''.join(seg.top for seg in g.materials['forward'].state.strands['P5 universal primer'].segs)
    c('GEO universal primer carries the shared ACAC sequence only once', exact_forward,
      'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT')
    contact = conditional_pcr_contacts(Segment('Test duplex', 'N' * 24, placeholder=True))
    c('Conditional source orders face inward on opposite strands',
      (contact.forward_hit.strand, contact.reverse_hit.strand), ('bottom', 'top'))
    c('actualgatedoriginalpreventscompletepublication',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
