"""Source-local 2013 DNA circle-sequencing preparation, with explicit unresolved SI."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, panel,
                      workflow_from_protocol_graph, workflow_panel)
from page import head
from protocol_model import Drawing, molecule, role
from circular import circularize_ssdna,rolling_circle,RCAProduct,CircularizationGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan
SOURCE='Printed finalPNAS2013 DOI10.1073/pnas.1319590110, UC repository original: Results128–177/215–260,Methods499–513. SI MaterialsMethods unavailable via printed index403; exact wet-workup/adapter details unassembled.'

@dataclass(frozen=True)
class SelectedRCAReference:
    """Caller-selected exact pairing/traversal, not a genomic product or yield prediction."""
    product:RCAProduct
    inferred:bool=True
    def scene(self):
        s=Scene();s.strand('caller-selected ideal copy',[Segment('selected traversal '+str(i+1),self.product.unit,inferred=self.inferred)for i in range(self.product.copies)]);return s

def selected_reference(template,primer,copies,*,five_prime_phosphate,three_prime_oh):
    if not template or set(template+primer)-set('ACGT') or type(copies)is not int or copies<1:raise ValueError('Explicit DNA, primer and positive integer traversal count required')
    c=Construct([Segment('caller-selected strand',template,inferred=True)],'Caller-selected hypothetical circular substrate')
    circle=circularize_ssdna(c,five_prime_phosphate=five_prime_phosphate,three_prime_oh=three_prime_oh)
    return SelectedRCAReference(rolling_circle(circle,primer,copies=copies))

def separated_strand(label, duplex, strand):
    incoming = duplex.strands[strand]
    scene = Scene()
    scene.strand(label, incoming.segs, mod5=incoming.mod5, label=label)
    return scene


def concatemer_population():
    scene=Scene()
    repeats=[Segment(f'representative copy {i}','N'*12,placeholder=True,inferred=True)
             for i in (1,2,3)]
    scene.strand('single strand',repeats,label='Single-stranded tandem-copy product')
    scene.strand('duplex template',repeats,label='Product with secondary priming')
    opposite=[Segment(f'opposite copied span {i}','N'*12,placeholder=True,inferred=True)
              for i in (3,2,1)]
    scene.anneal('secondary copy',opposite,to='duplex template',
                 pair=('opposite copied span 1','representative copy 1'),
                 label='Representative complementary span')
    return scene


def sheared_concatemer(concatemers):
    """Illustrate one cut phase with a retained repeat between partial repeats."""
    first, middle, last = concatemers.strands['duplex template'].segs
    parts = (
        replace(first, name='Partial repeat at the first sheared end', top=first.top[-5:]),
        middle,
        replace(last, name='Partial repeat at the second sheared end', top=last.top[:7]),
    )
    result = Scene.duplex(parts, label='INFERRED — fragment spanning one repeat and parts of its neighbors')
    result.note('top', 'Symbolic cut positions and repeat lengths. The fragment may start '
                        'at a different phase from either end.')
    return result


def protocol_graph():
    g=ProtocolGraph('DNA circle sequencing — finalmain glycosylase-containing route',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','Source extractedS288C yeastgDNA; reference sequence/cut coordinates unassigned',K.MOLECULAR,primary=True)
    shear=g.input('shearing','Source shearing conditions unassigned in inspected main',K.CONDITION);y=g.product('sheared','Fragmented genomicDNA plus all fragments; no exact boundaries predicted',K.MOLECULAR);g.react('shear','Source genomicDNA shearing',S.FRAGMENTATION,((x,R.TEMPLATE),(shear,R.CONDITION)),(y,))
    gel=g.input('gel','Source1.5percentlowmeltingagarose/narrow150bpslice; full extraction workup unreviewed',K.SELECTION);x=g.product('selected','Source physically selected DNA fraction; no perfect length cutoff or purity assertion',K.MOLECULAR);w=g.product('outside_slice','Actual material outside selected gel slice',K.WASTE);g.react('gel_select','Source narrow150bp nominal slice',S.SELECTION,((y,R.TEMPLATE),(gel,R.SELECTION)),(x,w));g.discard(w,'Physical gel selection, not computationally deleted reads.')
    e = g.input('phosphorylation_stock', 'DNA phosphorylation stock; composition unassigned',
                K.CATALYST)
    end_source = 'Published PNAS Circle Sequencing, Materials and Methods lines 499–504'
    span = Segment('unknown genomic span', 'N' * 20, placeholder=True, inferred=True)
    duplex = Scene()
    duplex.strand('top', [span], mod5='p')
    duplex.anneal('bottom', [span], to='top', pair=(span.name, span.name), mod5='p')
    y = g.product('phosphorylated', 'Representative phosphorylated duplex and other reaction classes',
                  K.MOLECULAR, state=duplex, inferred=True, source=end_source)
    g.react('phosphorylate', 'INFERRED end view — phosphorylate the selected yeast DNA',
            S.PHOSPHORYLATION, ((x, R.TEMPLATE), (e, R.CATALYST)), (y,),
            source=end_source, reason='The Methods specify phosphorylation. The duplex '
            'represents the selected ligation-competent class; exact termini and occupancy are open.')
    heat = g.input('denature_condition', 'Source DNA denaturation conditions', K.CONDITION)
    top = g.product('denature_top', 'Original top-strand class in the denatured preparation',
                    K.MOLECULAR, state=separated_strand('Original top strand', duplex, 'top'))
    bottom = g.product('denature_bottom', 'Original bottom-strand class in the same preparation',
                       K.MOLECULAR, state=separated_strand('Original bottom strand', duplex, 'bottom'))
    remaining=g.product('denature_remaining','Residual duplex and reaction companions',
                         K.MOLECULAR)
    g.react('denature','INFERRED — expose both original phosphorylated strands in one preparation',
            S.STRAND_SEPARATION,((y,R.TEMPLATE),(heat,R.CONDITION)),(top,bottom,remaining))
    ligase = g.input('circligase', 'Source CircLigase II ssDNA ligase', K.CATALYST)
    circles = tuple(
        circularize_ssdna(Construct(strand.state.strands[label].segs, name=label),
                          five_prime_phosphate=True, three_prime_oh=True)
        for strand, label in ((top, 'Original top strand'), (bottom, 'Original bottom strand'))
    )
    closed_rows = tuple(row for circle in circles for row in circle.rows())
    recovery_source = 'Published PNAS Circle Sequencing, Materials and Methods lines 499–506'
    closure_mixture = g.product(
        'closure_mixture', 'Separately closed strands and other reaction material',
        K.MOLECULAR, state=Drawing((*closed_rows, *molecule('Other closure classes', (
            role('Unclosed DNA and reaction companions'),)).rows())), inferred=True)
    g.react('circle', 'INFERRED — close selected single strands intramolecularly',
            S.CIRCULARIZATION, ((top, R.TEMPLATE), (bottom, R.TEMPLATE),
                                 (remaining, R.STRUCTURAL), (ligase, R.CATALYST)),
            (closure_mixture,), geometry=CircularizationGeometry.known(
                'single-strand intramolecular ligation',
                statement='Figure 1B and Methods establish separate strand closure. The selected '
                          'ligation-compatible ends are modeled, with native sequence and yield unassigned.'),
            source=recovery_source)
    exo = g.input('exonuclease', 'Source exonuclease treatment of uncircularized DNA', K.CATALYST)
    survivors = g.product(
        'post_exo', 'Closed strands and remaining material after exonuclease',
        K.MOLECULAR, state=Drawing((*closed_rows, *molecule('Other post-exonuclease classes', (
            role('Hydrolysis products, reagents and possible surviving open DNA'),)).rows())),
        inferred=True)
    g.react('digest_linear', 'Digest uncircularized DNA', S.DIGESTION,
            ((closure_mixture, R.TEMPLATE), (exo, R.CATALYST)), (survivors,),
            source=recovery_source)
    primer = g.input('random_primers', 'Source exonuclease-resistant random DNA primers', K.OLIGO)
    conditions = g.input('anneal_conditions', 'Source annealing conditions, detailed workup unassigned',
                         K.CONDITION)
    y = g.product('primed_mixture', 'Primed and unprimed circles and remaining preparation',
                  K.MOLECULAR, state=survivors.state, inferred=True)
    g.react('anneal', 'Anneal random primers to the retained circles', S.HYBRIDIZATION,
            ((survivors, R.TEMPLATE), (primer, R.STRUCTURAL), (conditions, R.CONDITION)),
            (y,), source=recovery_source,
            reason='Random priming does not assign a unique occupied template position.')
    g.declare_reviewed_scope(('phosphorylate', 'denature', 'circle', 'digest_linear', 'random_primers', 'anneal'),
                             recovery_source)
    pol=g.input('phi29','SourcePhi29DNApolymerase',K.CATALYST);ppase=g.input('pyrophosphatase','Sourceinorganicpyrophosphatase',K.CATALYST);glyco=g.input('glycosylases','MainselectedUDG+Fpg; earlier/noenzyme comparator remains separate; excision is not faithful base repair',K.CATALYST);mix=g.input('rca_mix','Source reaction buffer and BSA; exact composition unreviewed',K.CONDITION);nts=g.input('rca_dntps','Source dNTPs',K.MOLECULAR)
    x=g.product('rca_mixture','Source tandemcopy ss/dsDNA products, original circles/otherDNA, primers and reagent/lesion-processing remnants; no copy-number/yield/independent-error guarantee',K.MOLECULAR,state=concatemer_population())
    g.react('rca','INFERRED — Phi29 strand displacement and secondary priming; UDG/Fpg co-treatment',S.EXTENSION,((y,R.TEMPLATE),(pol,R.CATALYST),(ppase,R.CATALYST),(glyco,R.CATALYST),(mix,R.CONDITION),(nts,R.NUCLEOTIDES)),(x,))
    g.declare_reviewed_scope((
        'genomic', 'shearing', 'shear', 'gel', 'gel_select', 'phosphorylation_stock',
        'denature_condition', 'circligase', 'exonuclease', 'anneal_conditions',
        'phi29', 'pyrophosphatase', 'glycosylases', 'rca_mix', 'rca_dntps', 'rca',
    ), 'Published PNAS Circle Sequencing: Results, Circle Sequencing Library Preparation, '
       'Figure 1B and Materials and Methods. The original specifies the preparation and '
       'reagent functions. Exact early reagent identities and doses remain open.')
    fragmentation_source = ('Published PNAS 2013, Figure 1B and Results, '
                            'paragraph beginning “We next examined the theoretical efficiency of circle sequencing”')
    shear_condition = g.input('concatemer_shearing', 'Random fragmentation of tandem-copy DNA',
                              K.CONDITION, source=fragmentation_source)
    sheared = g.product('sheared_concatemer', 'Sheared tandem-copy fragments for standard library preparation',
                        K.MOLECULAR, state=sheared_concatemer(x.state), inferred=True)
    g.react('shear_concatemer', 'Fragment the tandem-copy DNA', S.FRAGMENTATION,
            ((x, R.TEMPLATE), (shear_condition, R.CONDITION)), (sheared,), source=fragmentation_source)
    g.declare_reviewed_scope((shear_condition.id, 'shear_concatemer'), fragmentation_source)
    acquisition_source = ('Published PNAS 2013, Circle Sequencing: Library Preparation and '
                          'Materials and Methods, lines 128–157 and 499–508')
    library = g.product('library', 'MiSeq library prepared from the yeast tandem-copy reaction',
                        K.LIBRARY, state=sheared.state, source=acquisition_source)
    g.react('ngs_boundary', 'Prepare a sequencing library from the sheared tandem-copy products',
            S.MAGIC, ((sheared, R.TEMPLATE),), (library,),
            reason='The article identifies ordinary library preparation after circle copying. '
                   'The linked supplement remains needed to establish workup and adapter chemistry.',
            source=acquisition_source)
    g.declare_reviewed_scope(('ngs_boundary', library.id), acquisition_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={
            'Read 1': 'Sequence tandem copies from one fragment end.',
            'Read 2': 'Sequence tandem copies from the opposite fragment end for joint consensus.',
        },
        limitation='The published yeast experiment reports MiSeq 2 × 150 and 2 × 250 configurations. '
                   'The run assignment for this library, index cycles and primer contacts remain open.',
    ))
    g.add_source_item(SourceItem('pending','ActualSI MaterialsMethods/FigS1 detailed preparation and end/workup/library inventories','Printed supplement index returned403; main repositoryoriginalread. The barcoded-sample clause delegates to Schmitt et al. 2012 (PMC3437896, Sequencing Library Preparation), which documents its own blunt-end repair, T-tailing and Duplex Tag adapter workflow. The defining Circle Sequencing Methods do not establish that the selected unassigned yeast tandem-copy library is one of those barcoded samples. No primer lengths, junctions or stock sequences are transferred.'))
    return g

PAGE_FILE = 'dna-circle-sequencing.html'


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    first = graph.materials['phosphorylated']
    route = Workflow(MolecularState('Selected phosphorylated yeast genomic duplex',
                                    tuple(first.state.rows())), track_graph=False)
    for material, title in (
        ('closure_mixture', 'Denature the duplex and close eligible strands separately'),
        ('post_exo', 'Digest unclosed DNA'),
        ('rca_mixture', 'Copy retained circles into tandem repeats and prime complementary strands'),
        ('sheared_concatemer', 'Fragment the tandem-copy DNA at variable positions'),
        ('library', 'Recover a sequencing library bearing the tandem-copy insert'),
    ):
        route.react(title, graph.materials[material].state.rows())
    return '\n'.join((
        head('DNA circle sequencing'), '<main class="wrap"><h1>DNA circle sequencing</h1>',
        '<p><a href="01_dna_circle.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> sample repeated copies from opposite '
        'ends of one sheared tandem-copy fragment. The alignments can begin within '
        'different repeat positions. The analysis uses periodicity and paired '
        'alignment to derive a consensus of the original yeast DNA strand.</p>',
        panel(graph.materials['library'].state.rows(),
              caption='INFERRED — tandem-copy insert geometry. Sequencing adapter and primer positions remain open.'),
        '<h2>From the selected yeast duplex to the tandem-copy library</h2>',
        workflow_panel(route),
        '<details><summary>Mate assignments and acquisition scope</summary>',
        read_spec_table((read_spec(role, None, plan.read_uses[role], 'include')
                         for role in plan.acquired_roles), plan.limitation),
        '</details>',
        '<details><summary>Full yeast circle preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();ref=selected_reference('ACGTTGCA','AAC',2,five_prime_phosphate=True,three_prime_oh=True)
    c('Selectedcopycandidate inferredbydefault',ref.inferred,True);c('Selectedcopy scene inherits uncertainty',bool(ref.scene()),True)
    try:selected_reference('ACGTTGCA','AAC',2,five_prime_phosphate=False,three_prime_oh=True);bad=False
    except ValueError:bad=True
    c('No ideal closure without explicitphosphate',bad,True)
    g=protocol_graph();c('Main exonuclease not drawn as invented beadcleanup',g.steps['anneal'].inputs[0].material,'post_exo');c('RCA uses already annealed primers without a second addition',not any(i.material=='random_primers'for i in g.steps['rca'].inputs),True);c('Glycosylases remain source co-treatment inputs',any(i.material=='glycosylases'for i in g.steps['rca'].inputs),True);c('Downstream comparator library not silently inherited',bool(g.publication_problems()),True)
    src=Source(sources_root()/'dna-circle-sequencing__10.1073+pnas.1319590110'/'source_pdf_25b44e781411953c4d40.pdf.txt','UC published2013original,Methods499–505')
    if have(c,src,label='PublishedMain'):
        t=src.path.read_text();c('Printed definingtitle/DOI identity','High-throughput DNA sequencing errors are reduced'in t and'10.1073/pnas.1319590110'in t,True);c('ActualCircleMethods catalyst inventory','CircLigase II ssDNA ligase'in t and'inorganic pyrophosphatase, uracil-DNA glycosylase'in t,True)
    c.report()
if __name__=='__main__':selftest()
