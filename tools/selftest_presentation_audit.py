#!/usr/bin/env python3
"""Meaningful failure modes for offline presentation-priority heuristics."""
from dataclasses import replace
import json
from pathlib import Path
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'lib')]
from checks import Check
from chemdraw import (
    Construct, MolecularState, Reaction, Scene, Segment, Workflow, circle_rows, duplex_rows, feature, feature_rows, panel,
    protocol_graph_panels, revcomp, strand_row, workflow_from_protocol_graph, workflow_panel,
)
from dumbbell import Dumbbell
from presentation_audit import (
    has_contiguous_sequence_step, has_sequence_step, measure, priority,
    sequencing_end_problems, split_graph_flows,
)
from model_completeness import SIGNALS
from lint_pairing import lint_text
from audit_sequencing_readouts import closed_details_removed, figures, in_figures
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_views import SequencingReadout
from seqprimers import SeqPrimer, diagram
from readout_order import put_output_views_after_reactions

c=Check()
def row(sequence='ACGTACGT'):
    return '<polygon class="chem-strand-box"/><text class="chem-strand-text"><tspan><title>primer 100 nt</title>'+sequence+'</tspan></text>'
def workflow(sequences=('ACGTACGT','ACGTACGT'),label='Extend'):
    return '<svg class="chem-svg chem-workflow">'+row(sequences[0])+''.join(
        '<text class="chem-reaction-label">'+label+str(i)+'</text>'+row(s) for i,s in enumerate(sequences[1:]))+'</svg>'
visible=workflow(('ACGTACGT',)*4)
hidden='<details><summary>Details</summary>'+visible+'</details>'
c('Closed workflow is not initially visible',measure(hidden)['visible_steps'],0)
c('Closed workflow stays available in separate hidden metrics',measure(hidden)['hidden_steps'],3)
c('Opening details makes its steps visible',measure(hidden.replace('<details>','<details open>'))['visible_steps'],3)
c('Open inner details do not override a closed outer details',measure('<details><details open>'+visible+'</details></details>')['visible_steps'],0)
c('Repeated display spines do not inflate unique coverage',measure(visible+visible)['visible_steps'],3)
weak_output = workflow(('ACGTACGT','[barcoded cDNA]','AGTC'))
c('One sequenced reaction does not excuse a later placeholder-only product',
  (has_sequence_step(weak_output), measure(weak_output)['visible_placeholder_outputs']),
  (True, ['Extend0']))
c('Folded and standalone reference workflows do not enter the output check',
  measure('<details>' + weak_output + '</details>' + weak_output.replace(
      '<svg ', '<svg data-chem-reference="true" '))['visible_placeholder_outputs'], [])

def sequencing_view(sequence):
    return ('<section id="sequencing-readout"><h2>Sequencing readout</h2>'
            '<svg aria-label="Final library">' + row(sequence) + '</svg></section>')

produces_library = workflow(('GGCA', 'ACTGNNNNGGTA'))
c('The readout gate passes two concrete ends carried through production',
  sequencing_end_problems(produces_library + sequencing_view('ACTGNNNNGGTA')), [])
c('The readout gate rejects a role-only terminal figure even after a sequenced workflow',
  sequencing_end_problems(produces_library + sequencing_view('[library role only]')),
  ['Final library: no strand has known 5′ and 3′ ends'])
c('One known library end can never substitute for the opposite end',
  sequencing_end_problems(produces_library + sequencing_view('ACTGNNNN')),
  ['Final library: no strand has known 5′ and 3′ ends'])
c('A hidden terminal stretch cannot promote an internal sequence to a known end',
  sequencing_end_problems(produces_library + sequencing_view('ACTGNNNNGGTA').replace(
      'GGTA</tspan>', 'GGTA</tspan><tspan hidden>AAAA</tspan>')),
  ['Final library: no strand has known 5′ and 3′ ends'])
c('A concrete readout must match the retained production ends',
  sequencing_end_problems(produces_library + sequencing_view('ACTGNNNNCCGT')),
  ['Final library: no visible production output supports both readout ends'])
shared_caps = 'ACGTACGTACGT', 'TGCATGCATGCA'
cap_workflow = workflow(('GGCA', shared_caps[0] + 'AGCTNNNNCGAT' + shared_caps[1]))
c('Matching twelve-base caps cannot hide a different known adapter arm',
  sequencing_end_problems(cap_workflow + sequencing_view(
      shared_caps[0] + 'ACGTNNNNCGAT' + shared_caps[1])),
  ['Final library: no visible production output supports both readout ends'])
c('Matching twelve-base caps cannot hide a different known opposite arm',
  sequencing_end_problems(cap_workflow + sequencing_view(
      shared_caps[0] + 'AGCTNNNNCCAT' + shared_caps[1])),
  ['Final library: no visible production output supports both readout ends'])
c('An abbreviated view can match the displayed portion of both known ends',
  sequencing_end_problems(cap_workflow + sequencing_view(
      shared_caps[0] + 'AGNNNNAT' + shared_caps[1])), [])
c('Shared caps cannot certify longer readout arms absent from production',
  sequencing_end_problems(workflow(('GGCA', shared_caps[0] + 'NNNN' + shared_caps[1]))
                          + sequencing_view(shared_caps[0] + 'AGCTNNNNCGAT' + shared_caps[1])),
  ['Final library: no visible production output supports both readout ends'])
c('A folded candidate cannot supply production evidence for the open readout',
  sequencing_end_problems(workflow(('AAAC', 'NNNN')) + '<details>' + produces_library
                          + '</details>' + sequencing_view('ACTGNNNNGGTA')),
  ['Final library: no visible production output supports both readout ends'])
c('Terminal checking permits the opposite orientation of the same duplex',
  sequencing_end_problems(produces_library + sequencing_view('TACCNNNNCAGT')), [])
c('A read table may refer to a final workflow drawing with two known ends',
  sequencing_end_problems(produces_library), [])
def _raises(fn):
    try:
        fn()
    except ValueError:
        return True
    return False
# Narrow direct-RNA exception (user decision, 2026-12-21): native 5′ end + known 3′ adapter
# bases + optional undisclosed vendor adapter, declared on the segments themselves.
def direct_rna_page(*, native=True, adapter=True, bases='GGTTC', rev=False, readout_bases=None):
    def strand(bases_here):
        segs = [Segment('Native RNA 5′ end', '[RNA]', placeholder=True,
                        terminus='native-5prime' if native else ''),
                Segment('Poly(A)', 'AAAAA'), Segment('Adapter arm', bases_here),
                Segment('Motor adapter', '[motor]', placeholder=True,
                        terminus='undisclosed-adapter' if adapter else '')]
        sc = Scene()
        sc.strand('molecule', segs, label='RNA', rev=rev)
        return sc.rows()
    work = Workflow(MolecularState('Native RNA', tuple(strand(bases))))
    work.react('Ligate the adapter', strand(bases), name='Adapted RNA')
    readout = ('<section id="sequencing-readout"><h2>Sequencing readout</h2>'
               + panel(strand(readout_bases or bases), caption='Loaded RNA') + '</section>')
    return workflow_panel(work) + readout
c('A native 5′ end and drawn adapter bases before an undisclosed adapter pass the ends gate',
  sequencing_end_problems(direct_rna_page()), [])
c('The direct-RNA exception holds for a strand drawn 3′→5′',
  sequencing_end_problems(direct_rna_page(rev=True)), [])
c('Without the native 5′ declaration the strand still has no known ends',
  sequencing_end_problems(direct_rna_page(native=False, adapter=False)) != [], True)
c('The readout must carry the same adapter bases as production',
  sequencing_end_problems(direct_rna_page(readout_bases='CCAAG')),
  ['Loaded RNA: no visible production output supports both readout ends'])
try:
    sc = Scene(); sc.strand('x', [Segment('A', 'ACGT'), Segment('Motor', '[m]', placeholder=True,
                                                               terminus='undisclosed-adapter')])
    sc.rows(); stray = None
except ValueError as e:
    stray = str(e)
c('An undisclosed adapter alone (no native 5′ end) is refused at construction',
  'native 5′ end' in (stray or ''), True)
try:
    sc = Scene(); sc.strand('x', [Segment('A', 'ACGT'), Segment('RNA', '[r]', placeholder=True,
                                                               terminus='native-5prime')])
    sc.rows(); misplaced = None
except ValueError as e:
    misplaced = str(e)
c('A native 5′ mark on the 3′ segment is refused at construction',
  'first segment' in (misplaced or ''), True)
c('A declared terminus must be a placeholder',
  _raises(lambda: Segment('x', 'ACGT', terminus='native-5prime')), True)
template = strand_row(Construct([Segment("open motor arm", "NNNNGGTA")]))
companion = strand_row(Construct([Segment("other strand", "ACTGNNNNGGTA")]))
template_markup = ('<section id="sequencing-readout"><h2>Sequencing readout</h2>'
                   + panel([replace(template, sequencing_template=True), companion],
                           caption="Motor-bearing strand") + '</section>')
c('A companion strand cannot supply the ends of the indicated sequenced strand',
  sequencing_end_problems(produces_library + template_markup),
  ['Motor-bearing strand: the sequenced strand needs known 5′ and 3′ ends'])
c('A hidden sequenced strand cannot fall back to the visible companion',
  sequencing_end_problems(produces_library + template_markup.replace(
      ' data-chem-sequencing-template="true"', ' data-chem-sequencing-template="true" hidden')),
  ['Motor-bearing strand: the sequenced strand needs known 5′ and 3′ ends'])
complete_template = replace(companion, sequencing_template=True)
c('A complete indicated template is checked against the retained output',
  sequencing_end_problems(produces_library + '<section id="sequencing-readout">'
                          '<h2>Sequencing readout</h2>'
                          + panel([template, complete_template]) + '</section>'), [])
closed_comparison = ('<details><summary>Reference geometry</summary>'
                     '<h2>Sequencing primers</h2><figure>Candidate diagram</figure></details>')
c('Reordering the readout preserves closed primer-only figures',
  put_output_views_after_reactions(closed_comparison + produces_library),
  closed_comparison + produces_library)
flow = measure(visible + '<p>Incubate for 20 min.</p>' + hidden + '<p>Transfer.</p>' +
               workflow(label='Hold at 42 °C, step ') +
               visible.replace('<svg ', '<svg data-chem-reference="true" '))
c('Flow screen finds open production workflow panels and prose between them',
  (flow['visible_workflows'], flow['visible_interleaved_prose']),
  (2, ['Incubate for 20 min.', 'Transfer.']))
c('Flow screen detects condition text embedded in a graphical action',
  bool(flow['visible_diagram_condition_text']), True)
c('Flow screen detects setting text in the open prose',
  flow['visible_condition_prose'], ['Incubate for 20 min.'])
c('Flow screen marks open handwritten workflows without graph identity',
  flow['visible_untracked_workflows'], 2)
c('Flow screen surfaces visible transposase geometry caveats without looking inside disclosures',
  measure('<p>The Nextera adapter junction remains unresolved.</p>'
          '<details><summary>Evidence</summary><p>Tn5 end occupancy remains unknown.</p></details>')
  ['visible_nextera_uncertainty'], ['The Nextera adapter junction remains unresolved.'])
c('SVG/CSS words do not masquerade as prose',measure('<style>word '*100+'</style>'+visible)['visible_words'],0)
c('Final-state diagrams alone are not reaction steps',measure('<svg>'+row()+'</svg>')['visible_steps'],0)
index = feature('fixture_index', 'sample_index', 'fixed')
indexed = Construct([Segment('adapter', 'ACGT'), Segment('index', 'ACGT', inferred=True, feature=index)])
markers = feature_rows(indexed, prefix_width=6, labels={index.id: 'example i5'})
c('Index callout starts at its graph-derived coordinate', markers[0].plain(), ' ' * 10 + '^ example i5')
c('Inferred index callout leaves its alignment spaces outside the dotted underline',
  ' ' * 10 + '<tspan class="chem-inferred">^ example i5</tspan>' in panel(markers), True)
duplex_labels = duplex_rows(indexed, label='Library')[2:]
c('Final duplex marks an identifier once at the segment coordinate',
  (sum(row.plain().count('^ index') for row in duplex_labels),
   sum(row.plain().count('sample index') for row in duplex_labels),
   next(row.plain().index('^') for row in duplex_labels if '^' in row.plain())),
  (1, 0, len("Library 5'- ACGT")))
legacy_part = Segment('UMI end', 'ACGT', feature=feature('umi_end', 'umi', 'random',
                                                           group='umi_parts', part=1))
c('A numerical identifier part renders in both the tooltip and primer diagram',
  (legacy_part.hover_text(), feature_rows(Construct([legacy_part]))[0].plain()),
  ('UMI end · UMI · 1 · 4 bp', '^ UMI · 1'))
readout = '<h2>Sequencing readout</h2>'
c('Readout depth counts visible unique reactions preceding the readout heading',
  measure(hidden + visible + visible + readout + workflow(label='Later'))['visible_steps_before_readout'], 3)
c('A closed readout does not take precedence over a visible one',
  measure('<details>' + readout + '</details>' + visible + '<h3>Read layout</h3>')['visible_readout_heading'],
  'Read layout')
c('Unrecognized heading leaves depth unassigned',
  measure(visible + '<h2>Output</h2>')['visible_steps_before_readout'], None)
readout_link = '<a href="#reads">Sequencing readout</a>'
readout_target = '<section id="reads"><h2>Sequencing readout</h2></section>'
for label, markup, target in [
    ('visible named section', readout_link + visible + readout_target, '#reads'),
    ('visible heading', readout_link + visible + '<h2 id="reads">Read layout</h2>', '#reads'),
    ('section with readout label', readout_link + visible +
     '<section id="reads" aria-label="Sequencing readout"><h2>Final library</h2></section>', '#reads'),
    ('closed target', readout_link + visible + '<details>' + readout_target + '</details>', ''),
    ('section with closed readout content', readout_link + visible +
     '<section id="reads" aria-label="Sequencing readout"><details><h2>Read layout</h2></details></section>', ''),
    ('link after reactions', visible + readout_link + readout_target, ''),
    ('closed link', '<details>' + readout_link + '</details>' + visible + readout_target, ''),
    ('duplicate target', readout_link + visible + readout_target + '<div hidden id="reads"></div>', ''),
    ('target without readout meaning', readout_link + visible + '<h2 id="reads">Oligos</h2>', ''),
    ('target with hidden label', readout_link + visible +
     '<h2 id="reads"><span hidden>Sequencing readout</span>Oligos</h2>', ''),
]:
    c(f'Early readout link with {label}', measure(markup)['visible_readout_link'], target)

secondary = ('<section data-graph-disposition="discard"><p>Side product</p></section>'
             '<ol class="reaction-notes"><li>Repeat</li></ol><h2>Molecular <em>details</em></h2>')
for collapsed in (False, True):
    markup = '<details><summary>Supporting details</summary>' + secondary + '</details>' if collapsed else secondary
    metrics = measure(visible + markup)
    c(f'Supplementary material contributes only when expanded (collapsed={collapsed})',
      (metrics['visible_material_outcomes'], metrics['visible_reaction_note_lists'],
       metrics['visible_supplementary_headings']),
      (0, 0, []) if collapsed else (1, 1, ['Molecular details']))


def rendered_reaction_rows(rows, *, reference=False, note='', sequencing_endpoint=None):
    state = MolecularState('Template', tuple(rows))
    workflow = Workflow(state, track_graph=False)
    workflow.reactions.append(Reaction('Carry the displayed strand', state, state, note=note))
    workflow.graph_sequencing_endpoint = sequencing_endpoint
    return workflow_panel(workflow, reference=reference)

def closed_readout(molecule):
    return ('<section id="sequencing-readout"><h2>Sequencing readout</h2>'
            + panel(molecule.rows(), caption='Closed library') + '</section>')


closed_insert = Construct([Segment('previous insert ends', 'ACGTACGT')])
known_bell = Dumbbell(closed_insert, 'ACCGTGGT', 'ACCTCCTG')
unknown_bell = replace(known_bell, right_adapter='NNNNNNNN')
c('Known insert sequences do not establish both hairpin junctions',
  sequencing_end_problems(rendered_reaction_rows(unknown_bell.rows()) + closed_readout(unknown_bell)),
  ['Closed library: closed template has unresolved hairpin junction sequence'])
c('Two known hairpin boundary sequences match the retained closed production output',
  sequencing_end_problems(rendered_reaction_rows(known_bell.rows()) + closed_readout(known_bell)), [])
c('A resolved hairpin library cannot cover a second sequenced library with incomplete caps',
  sequencing_end_problems(rendered_reaction_rows(known_bell.rows(), sequencing_endpoint=True)
                          + rendered_reaction_rows(unknown_bell.rows(), sequencing_endpoint=True)
                          + closed_readout(known_bell)),
  ['a visible sequencing endpoint lacks two resolved hairpin junctions'])
other_bell = replace(known_bell, right_adapter='TTGAGGCA')
c('A second resolved dumbbell needs a corresponding sequencing readout',
  sequencing_end_problems(rendered_reaction_rows(known_bell.rows(), sequencing_endpoint=True)
                          + rendered_reaction_rows(other_bell.rows(), sequencing_endpoint=True)
                          + closed_readout(known_bell)),
  ['a visible sequencing endpoint has no readout with matching hairpin junctions'])
c('A linear workflow with matching insert ends cannot establish a closed hairpin library',
  sequencing_end_problems(workflow(('GGCA', 'ACGTACGT')) + closed_readout(known_bell)),
  ['Closed library: no visible production output supports both hairpin junctions'])
c('Hidden cap glyphs cannot turn a closed template into a linear endpoint',
  sequencing_end_problems(rendered_reaction_rows(known_bell.rows()) + closed_readout(known_bell).replace(
      '<polygon class="chem-routed-strand chem-hairpin-cap"', '<polygon hidden class="chem-routed-strand chem-hairpin-cap"')),
  ['Closed library: closed template has unresolved hairpin junction sequence'])


def circular_readout(template):
    return ('<section id="sequencing-readout"><h2>Sequencing readout</h2>'
            + panel(circle_rows(template), caption='Circular library') + '</section>')


closed_strand = Construct([Segment('closure start', 'ACTG'),
                           Segment('insert', 'NNNN', placeholder=True),
                           Segment('closure end', 'GGTA')])
closed_product = rendered_reaction_rows(circle_rows(closed_strand))
c('Circular readout matches the ligation seam in the retained circular product',
  sequencing_end_problems(closed_product + circular_readout(closed_strand)), [])
c('A compatible-looking linear strand cannot supply the circular ligation seam',
  sequencing_end_problems(produces_library + circular_readout(closed_strand)),
  ['Circular library: no visible production output supports the circular ligation seam'])
wrong_seam = Construct((*closed_strand.segments[:-1], Segment('different seam', 'CTCG')))
c('A different circular ligation seam is rejected',
  sequencing_end_problems(closed_product + circular_readout(wrong_seam)),
  ['Circular library: no visible production output supports the circular ligation seam'])
extended_circle = Construct([Segment('closure start', 'ACTGAC'),
                             closed_strand.segments[1], closed_strand.segments[2]])
c('The retained circle must carry all known bases displayed at its readout seam',
  sequencing_end_problems(closed_product + circular_readout(extended_circle)),
  ['Circular library: no visible production output supports the circular ligation seam'])
c('A second resolved circle needs a corresponding sequencing readout',
  sequencing_end_problems(rendered_reaction_rows(circle_rows(closed_strand), sequencing_endpoint=True)
                          + rendered_reaction_rows(circle_rows(wrong_seam), sequencing_endpoint=True)
                          + circular_readout(closed_strand)),
  ['a visible sequencing endpoint has no readout with a matching circular ligation seam'])
unknown_seam = Construct((*closed_strand.segments[:-1],
                          Segment('unknown closure end', 'NNNN', placeholder=True)))
c('Known sequence elsewhere on a circle cannot cover an unresolved ligation seam',
  sequencing_end_problems(closed_product + circular_readout(unknown_seam)),
  ['Circular library: circular template has unresolved sequence at the ligation seam'])
c('A resolved circular route cannot cover a second sequenced library with an unknown seam',
  sequencing_end_problems(closed_product
                          + rendered_reaction_rows(circle_rows(unknown_seam), sequencing_endpoint=True)
                          + circular_readout(closed_strand)),
  ['a visible sequencing endpoint lacks a resolved circular ligation seam'])
mixed_rows = circle_rows(closed_strand) + [complete_template]
mixed_product = rendered_reaction_rows(mixed_rows, sequencing_endpoint=True)
mixed_view = '<section id="sequencing-readout">' + panel(mixed_rows) + '</section>'
c('The readout of a mixed endpoint must also cover its indicated linear strand',
  sequencing_end_problems(mixed_product + circular_readout(closed_strand)),
  ['a visible sequencing endpoint has no readout with matching 5′ and 3′ ends'])
c('A circular seam cannot stand in for unknown ends on a co-retained sequenced strand',
  sequencing_end_problems(rendered_reaction_rows(
      circle_rows(closed_strand) + [replace(template, sequencing_template=True)],
      sequencing_endpoint=True) + circular_readout(closed_strand)),
  ['the sequenced strand needs known 5′ and 3′ ends'])
c('A mixed readout can show both the retained circle and linear strand',
  sequencing_end_problems(mixed_product + mixed_view), [])
c('An incidental unmarked strand does not require a separate readout',
  sequencing_end_problems(rendered_reaction_rows(circle_rows(closed_strand) + [companion],
                                                sequencing_endpoint=True)
                          + circular_readout(closed_strand)), [])

repeat_scene = Scene()
repeat_scene.strand('Tandem copies', [Segment('two copies', 'ACTGGGTAACTGGGTA')],
                    repeat_template=True)
repeat_route = rendered_reaction_rows(repeat_scene.rows())
repeat_panel = panel(repeat_scene.rows(), caption='Repeated template')
repeat_view = '<section id="sequencing-readout">' + repeat_panel + '</section>'
c('The displayed bounds of tandem copies cannot serve as sequencing boundaries',
  sequencing_end_problems(repeat_route + repeat_view),
  ['Repeated template: the repeat template needs source-supported read boundaries within the repeat'])
c('A read table cannot use a displayed repeat unit as a bounded library',
  sequencing_end_problems(repeat_route),
  ['the repeat template needs source-supported read boundaries within the repeat'])
c('A displayed repeat edge cannot support a linear readout',
  sequencing_end_problems(repeat_route + sequencing_view('ACTGGGTAACTGGGTA')),
  ['Final library: no visible production output supports both readout ends'])

def repeat_example(reverse=False, uncalled=(), read_bases=4):
    scene = Scene()
    scene.strand("repeat", [Segment("lead", "GG"), Segment("first contact", "CCGT"),
                            Segment("first insert", "NNNN", placeholder=True),
                            Segment("second contact", "CCGT"),
                            Segment("second insert", "NNNN", placeholder=True),
                            Segment("tail", "CC")], rev=reverse, repeat_template=True)
    scene.anneal("primer", [Segment("read primer", "ACGG")], to="repeat",
                 pair=("read primer", "second contact"))
    scene.mark_repeat_read("repeat", "primer", read_bases, "Internal read", uncalled=uncalled)
    return scene


bounded_repeat = repeat_example()
bounded_route = rendered_reaction_rows(bounded_repeat.rows())
bounded_view = '<section id="sequencing-readout">' + panel(bounded_repeat.rows()) + '</section>'
c('The retained repeat supports the known internal primer and a source-sized variable span',
  sequencing_end_problems(bounded_route + bounded_view), [])
c('Each graph-declared repeat supports an internal read span in the readout',
  sequencing_end_problems(bounded_route
                          + rendered_reaction_rows(repeat_scene.rows(), sequencing_endpoint=True)
                          + bounded_view),
  ['a visible repeat endpoint lacks matching internal read boundaries'])
short_repeat = repeat_example(read_bases=2)
short_route = rendered_reaction_rows(short_repeat.rows(), sequencing_endpoint=True)
short_panel = panel(short_repeat.rows(), caption='Short internal read')
c('A longer read on the same repeat does not cover a different declared endpoint',
  sequencing_end_problems(short_route + bounded_view),
  ['a visible repeat endpoint lacks matching internal read boundaries'])
c('Both declared repeat windows can be shown at their matching boundaries',
  sequencing_end_problems(short_route + rendered_reaction_rows(bounded_repeat.rows())
                          + bounded_view.replace('</section>', short_panel + '</section>')), [])


def repeat_with_split(primer_size):
    interval = 'CCGTACC'
    scene = Scene()
    scene.strand('repeat', [Segment('left flank', 'GG'), Segment('contact', interval[:primer_size]),
                            Segment('read bases', interval[primer_size:]), Segment('right flank', 'TT')],
                 repeat_template=True)
    scene.anneal('primer', [Segment('repeat primer', revcomp(interval[:primer_size]))],
                 to='repeat', pair=('repeat primer', 'contact'))
    scene.mark_repeat_read('repeat', 'primer', len(interval) - primer_size, 'Declared read',
                           primer_end='5-prime')
    return scene


equal_extent_route = rendered_reaction_rows(repeat_with_split(4).rows(), sequencing_endpoint=True)
equal_extent_view = '<section id="sequencing-readout">' + panel(repeat_with_split(5).rows()) + '</section>'
c('The same combined sequence cannot stand in for a different contact and read split',
  sequencing_end_problems(equal_extent_route + equal_extent_view),
  ['a visible repeat endpoint lacks matching internal read boundaries'])
second_product = Scene()
second_product.strand('repeat', [Segment('retained second repeat', 'GGCCGTACCTT')],
                      repeat_template=True)
two_templates = rendered_reaction_rows(bounded_repeat.rows() + second_product.rows(),
                                      sequencing_endpoint=True)
c('One bounded strand cannot supply the read boundary for a different retained repeat strand',
  sequencing_end_problems(two_templates + bounded_view),
  ['a visible repeat endpoint lacks matching internal read boundaries'])
c('Each retained repeat strand can use its own visible readout',
  sequencing_end_problems(two_templates + bounded_view.replace(
      '</section>', panel(repeat_with_split(4).rows()) + '</section>')), [])

c('A repeat workflow can carry the full read span without redrawing the readout primer',
  sequencing_end_problems(rendered_reaction_rows(bounded_repeat.rows(omit=("primer",)),
                                                sequencing_endpoint=True) + bounded_view), [])
c('An internal repeat read also matches a production strand drawn in the other orientation',
  sequencing_end_problems(rendered_reaction_rows(repeat_example(reverse=True).rows(),
                                                sequencing_endpoint=True) + bounded_view), [])
c('The readout primer contact remains valid when the entire repeat is drawn leftward',
  sequencing_end_problems(bounded_route + '<section id="sequencing-readout">'
                          + panel(repeat_example(reverse=True).rows()) + '</section>'), [])
c('The read table can use the repeat window drawn on the final workflow product',
  sequencing_end_problems(bounded_route), [])
c('One bounded workflow cannot establish an unknown repeat read in a separate workflow',
  sequencing_end_problems(bounded_route + repeat_route),
  ['the repeat template needs source-supported read boundaries within the repeat'])
c('An omitted primer cannot certify the internal repeat boundaries',
  sequencing_end_problems(bounded_route + '<section id="sequencing-readout">'
                          + panel(bounded_repeat.rows(omit=("primer",))) + '</section>'),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
hidden_primer_view = bounded_view.replace('data-chem-strand="primer"', 'hidden data-chem-strand="primer"')
c('Retained read metadata cannot certify a hidden repeat primer',
  sequencing_end_problems(bounded_route + hidden_primer_view),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
c('A visible repeat primer has to pair across the declared template contact',
  sequencing_end_problems(bounded_route + bounded_view.replace('>GGCA</tspan>', '>GGTA</tspan>')),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
shifted_primer_view = re.sub(
    r'(data-chem-strand="primer" data-chem-partner="repeat" data-chem-sequence-start=")([0-9]+)'
    r'(" data-chem-sequence-end=")([0-9]+)',
    lambda m: f'{m[1]}{int(m[2]) + 1}{m[3]}{int(m[4]) + 1}', bounded_view)
c('An identical primer shifted out of its declared repeat register is rejected',
  sequencing_end_problems(bounded_route + shifted_primer_view),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
c('A primer associated with a different strand cannot certify a workflow-only readout',
  sequencing_end_problems(bounded_route.replace('data-chem-partner="repeat"', 'data-chem-partner="stock"')),
  ['the repeat template needs source-supported read boundaries within the repeat'])
invalid_repeat_endpoint = rendered_reaction_rows(bounded_repeat.rows(), sequencing_endpoint=True)
c('A matching readout cannot rescue an invalid declared contact on the production endpoint',
  sequencing_end_problems(invalid_repeat_endpoint.replace('data-chem-partner="repeat"',
                                                          'data-chem-partner="stock"') + bounded_view),
  ['a visible repeat endpoint lacks matching internal read boundaries'])
c('A bounded repeat read requires a corresponding repeated production output',
  sequencing_end_problems(produces_library + bounded_view),
  ['Molecular construct diagram: no visible repeat product supports the internal read boundaries'])
c('A mismatching repeat register cannot supply a read merely by being a repeat',
  sequencing_end_problems(repeat_route + bounded_view),
  ['Molecular construct diagram: no visible repeat product supports the internal read boundaries'])
c('The rendered repeat cannot use a forged interval touching its drawing edge',
  sequencing_end_problems(bounded_route + bounded_view.replace('[10, 14, 6, 10, []]', '[10, 14, 0, 10, []]')),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
gapped_repeat = repeat_example(uncalled=(2, 3))
gapped_view = '<section id="sequencing-readout">' + panel(gapped_repeat.rows()) + '</section>'
c('Deliberately skipped internal positions retain the source-defined repeat boundaries',
  sequencing_end_problems(bounded_route + gapped_view), [])
gapped_endpoint = rendered_reaction_rows(gapped_repeat.rows(), sequencing_endpoint=True)
c('A continuous read does not match an endpoint with source-declared skipped positions',
  sequencing_end_problems(gapped_endpoint + bounded_view),
  ['a visible repeat endpoint lacks matching internal read boundaries'])
c('Skipped positions match in primer-relative order when the repeat is drawn leftward',
  sequencing_end_problems(rendered_reaction_rows(repeat_example(reverse=True, uncalled=(2, 3)).rows(),
                                                sequencing_endpoint=True) + gapped_view), [])
c('A rendered read cannot skip a declared boundary position',
  sequencing_end_problems(bounded_route + gapped_view.replace('[2, 3]', '[1, 3]')),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
c('Hidden template bases cannot supply the visible production repeat register',
  sequencing_end_problems(bounded_route.replace(' data-chem-repeat-bases="true"',
                                                ' hidden data-chem-repeat-bases="true"')
                          + bounded_view),
  ['Molecular construct diagram: no visible repeat product supports the internal read boundaries'])

def optical_repeat(reverse=False):
    scene = Scene()
    scene.strand("repeat", [Segment("lead", "NN", placeholder=True),
                            Segment("register", "GCACCGG"),
                            Segment("tail", "NN", placeholder=True)],
                 rev=reverse, repeat_template=True)
    return scene


optical = optical_repeat()
optical_reversed = optical_repeat(reverse=True)
for scene in (optical, optical_reversed):
    scene.mark_repeat_dinucleotide_read("repeat", "register", "register",
                                       ("GC", "CA", "AC", "CC", "CG", "GG"), "Optical calls")
optical_route = rendered_reaction_rows(optical_reversed.rows(), sequencing_endpoint=True)
optical_view = '<section id="sequencing-readout">' + panel(optical.rows()) + '</section>'
c('Overlapping optical calls define an internal window in either template orientation',
  sequencing_end_problems(optical_route + optical_view), [])
c('The optical production output must declare the supported optical window',
  sequencing_end_problems(rendered_reaction_rows(optical_repeat().rows()) + optical_view),
  ['Molecular construct diagram: no visible repeat product supports the internal read boundaries'])
c('Rendered optical calls must cover the entire window in register',
  sequencing_end_problems(optical_route + optical_view.replace('&quot;AC&quot;', '&quot;AT&quot;')),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
c('An optical interval cannot reach the edge of the drawn template',
  sequencing_end_problems(optical_route + optical_view.replace('[[2, 9,', '[[0, 9,')),
  ['Molecular construct diagram: the repeat template needs source-supported read boundaries within the repeat'])
c.raises('Optical calls must agree with the drawn template bases',
         lambda: optical.mark_repeat_dinucleotide_read("repeat", "register", "register",
                                                      ("GC", "CC"), "Wrong register"))


pair = Scene.duplex([Segment('checked contact', 'ACGTAC')])
pair.strand('independent', [Segment('separate stock', 'AAAAAA')])
rows = pair.rows()
c('Independent material has an empty separator below the duplex',
  [row.plain() == '' for row in rows], [False, False, True, False])
c('Workflow pairing lint accepts Scene contacts and ignores independent material',
  lint_text(rendered_reaction_rows(rows)), [])
noted_step = rendered_reaction_rows(rows, note='ACGT at pH < 8')
c('Conditions are keyboard-accessible without a delayed native tooltip',
  ('class="chem-reaction-condition" tabindex="0"' in noted_step,
   '<desc>ACGT at pH &lt; 8</desc>' in noted_step,
   '<title>ACGT at pH &lt; 8</title>' in noted_step),
  (True, True, False))
c('Conditions no longer add an intervening figure caption', '<figcaption' in noted_step, False)
c('Conditions leave reaction and pairing counts intact',
  (measure(noted_step)['visible_steps'], lint_text(noted_step)), (1, []))
_settings_state = MolecularState('Template', tuple(rows))
_settings_flow = Workflow(_settings_state, track_graph=False)
_settings_flow.react('Extend the primer (42 °C for 20 min)', rows, note='Source condition')
_settings_flow.react('Select 300 bp fragments', rows)
_settings_flow.react('Recover the ribosomal fragment (16S)', rows)
_settings_html = workflow_panel(_settings_flow)
c('A settings-only suffix becomes a note and molecular qualifiers stay visible',
  (measure(_settings_html)['visible_diagram_condition_text'],
   '<desc>42 °C for 20 min. Source condition</desc>' in _settings_html,
   '>Select 300 bp fragments</text>' in _settings_html,
   '>Recover the ribosomal fragment (16S)</text>' in _settings_html),
  ([], True, True, True))
_settings_flow.reactions.append(Reaction('Disconnected state', _settings_state, _settings_state))
c.raises('Workflow renderer rejects a reaction with a different previous state',
         lambda: workflow_panel(_settings_flow))

graph = ProtocolGraph('A route with an intervening change', authority='Test fixture')
start = graph.input('start', 'Starting DNA', MaterialKind.MOLECULAR, primary=True,
                    state=Construct([Segment('input', 'ACGT')]))
prior = start
for identifier, label, bases in [
    ('first', 'Modify the first end', 'ACGTACGT'),
    ('handled', 'Handle the unchanged material', 'ACGTACGT'),
    ('second', 'Restore the second end', 'TACGTA'),
    ('library', 'Add the read site', 'TACGTAGTA'),
]:
    same = identifier == 'handled'
    state = prior.state if same else Construct([Segment(identifier, bases)])
    product = graph.product(identifier, label, MaterialKind.MOLECULAR, state=state)
    graph.react(f'{identifier}_step', label, StepKind.GENERIC,
                ((prior, InputRole.TEMPLATE),), (product,), changes_molecule=not same)
    prior = product
graph.sequence(prior, SequencingPlan(limitation='Test fixture'))
stitched = protocol_graph_panels(graph, first_view=(('first', 'start'), ('library', 'second')),
                                 private_preview=True)
open_route, full_route = stitched.split('<summary>Full preparation and material outcomes</summary>')
c('Graph windows rejoin across the handoff and keep the intervening molecular change',
  (measure(stitched)['visible_workflows'], 'Restore the second end</text>' in open_route,
   'Handle the unchanged material</text>' in open_route,
   'Handle the unchanged material</text>' in full_route),
  (1, True, False, True))
first_panel = workflow_panel(workflow_from_protocol_graph(graph, 'first'))
last_panel = workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'second_step'}))
c('Flow report records the selected graph start and endpoint',
  measure(last_panel)['visible_workflow_routes'],
  [{'caption': 'Reaction workflow', 'start': 'second', 'end': 'library'}])
c('A workflow that stops at a graph precursor cannot certify a readout',
  sequencing_end_problems(first_panel + sequencing_view('ACGTACGT')),
  ['Final library: no visible production output supports both readout ends'])
c('The retained graph endpoint can support a read table without a duplicate drawing',
  sequencing_end_problems(first_panel + last_panel), [])
with_prose = first_panel + '<p>Explanation of the omitted reaction.</p>' + last_panel
c('Known sequence cannot hide a split graph route',
  (has_sequence_step(with_prose), split_graph_flows(with_prose)), (True, [('first', 'library')]))
c('Hiding supporting panels prevents a false split finding',
  split_graph_flows(first_panel + '<details><summary>Full path</summary>' + last_panel + '</details>'), [])
c('One connected graph workflow passes the split check', split_graph_flows(stitched), [])
separate = graph.product('independent', 'Independent library', MaterialKind.MOLECULAR,
                         state=start.state)
graph.react('make_independent', 'Prepare a separate library', StepKind.GENERIC,
            ((start, InputRole.TEMPLATE),), (separate,), changes_molecule=False)
graph.sequence(separate, SequencingPlan(limitation='Test fixture'))
independent = protocol_graph_panels(graph, first_view=(('library', 'start'), ('independent', 'start')),
                                    private_preview=True)
c('Independent library routes do not trigger the split check', split_graph_flows(independent), [])
c('Independent routes that share a starting state stay separate and named',
  (measure(independent)['visible_workflows'], '<h3>Independent library</h3>' in independent),
  (2, True))
open_product = graph.product('open_ends', 'Library with open ends', MaterialKind.MOLECULAR,
                             state=Construct([Segment('unresolved endpoint', 'NNNN')]))
graph.react('make_open_ends', 'Recover a library with open ends', StepKind.GENERIC,
            ((start, InputRole.TEMPLATE),), (open_product,))
graph.sequence(open_product, SequencingPlan(limitation='Test fixture'))
open_panel = workflow_panel(workflow_from_protocol_graph(graph, 'open_ends'))
c('A resolved library alone cannot support a table for two open graph workflows',
  sequencing_end_problems(last_panel + open_panel),
  ['a visible sequencing endpoint lacks known 5′ and 3′ ends'])
c('Identical ends in two drawings cannot hide an unresolved second endpoint',
  sequencing_end_problems(last_panel + open_panel + sequencing_view('TACGTAGTA')
                          + sequencing_view('TACGTAGTA')),
  ['a visible sequencing endpoint lacks known 5′ and 3′ ends'])
loading = ProtocolGraph('A selected library in a loading mixture')
insert = loading.input('insert', 'Insert', MaterialKind.MOLECULAR, state=start.state)
indexed = loading.product('indexed', 'Indexed library', MaterialKind.LIBRARY, state=prior.state)
loading.react('index', 'Add the two library arms', StepKind.GENERIC,
              ((insert, InputRole.TEMPLATE),), (indexed,))
selected = loading.product('selected', 'Selected library', MaterialKind.LIBRARY, state=indexed.state)
beads = loading.input('beads', 'Selection beads', MaterialKind.SELECTION)
reject = loading.product('reject', 'Rejected fraction', MaterialKind.WASTE)
loading.react('select', 'Recover a selected fraction', StepKind.SELECTION,
              ((indexed, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (selected, reject))
mix = loading.product('mix', 'Loading mixture', MaterialKind.LIBRARY, state=open_product.state,
                      chemical_state=(indexed.state, open_product.state))
loading.react('load', 'Mix the library with loading material', StepKind.GENERIC,
              ((selected, InputRole.TEMPLATE),), (mix,), changes_molecule=False)
component = loading.product('library', 'Library in the same mixture', MaterialKind.LIBRARY,
                            state=indexed.state)
loading.react('identify_component', 'Identify the sequenced class in the mixture', StepKind.GENERIC,
              ((mix, InputRole.TEMPLATE),), (component,), changes_molecule=False)
loading.sequence(component, SequencingPlan(library=indexed.state, limitation='Test fixture'))
c('An indexed library before size selection and mixing supplies its retained boundaries',
  sequencing_end_problems(workflow_panel(workflow_from_protocol_graph(loading, 'indexed'))
                          + sequencing_view('TACGTAGTA')), [])
first_linear = Scene()
first_linear.strand('First library', [Segment('known first strand', 'ACTGACAGGTA')])
second_linear = Scene()
second_linear.strand('Second library', [Segment('known second strand', 'GAACCATTCAA')])
two_linear_routes = (rendered_reaction_rows(first_linear.rows(), sequencing_endpoint=True)
                     + rendered_reaction_rows(second_linear.rows(), sequencing_endpoint=True))
c('A complete linear endpoint cannot be absent from an explicit readout',
  sequencing_end_problems(two_linear_routes + sequencing_view('ACTGACAGGTA')),
  ['a visible sequencing endpoint has no readout with matching 5′ and 3′ ends'])
c('Two completed linear endpoints can each have an explicit readout',
  sequencing_end_problems(two_linear_routes + sequencing_view('ACTGACAGGTA')
                          + sequencing_view('GAACCATTCAA')), [])
damaged = list(rows)
strands = list(rows[1].chunks)
strands[1] = ('AAAAAA', strands[1][1], strands[1][2])
damaged[1] = replace(rows[1], chunks=strands)
c('Workflow pairing lint rejects a damaged declared duplex',
  bool(lint_text(rendered_reaction_rows(damaged))), True)
modified = Scene()
modified.strand('adapter', [Segment('stem', 'ACGTAC'), Segment('extension', 'AAAAAA')])
modified.anneal('modified strand', [Segment('stem complement', 'GTACGT')],
                to='adapter', pair=('stem complement', 'stem'), mod5='AmMC6')
c('Workflow pairing lint ignores strand-end modification labels beside a longer partner',
  lint_text(rendered_reaction_rows(modified.rows())), [])


def rendered_reaction(segments):
    scene = Scene()
    scene.strand('template', segments)
    return rendered_reaction_rows(scene.rows())

c('Base-looking placeholder cannot pass publication',
  has_sequence_step(rendered_reaction([Segment('unknown', 'AAAA', placeholder=True)])), False)
c('Placeholder breaks a run between two known fragments',
  has_sequence_step(rendered_reaction([Segment('known 5′ end', 'AC'),
                                      Segment('unknown', 'A', placeholder=True),
                                      Segment('known 3′ end', 'GT')])), False)
c('Known sequence adjacent to a placeholder still passes publication',
  has_sequence_step(rendered_reaction([Segment('known 5′ end', 'ACT'),
                                      Segment('unknown', 'AAAA', placeholder=True)])), True)
assay = Scene()
assay.strand('assay primer', [Segment('known primer', 'ACGTACGT')])
assay_markup = rendered_reaction_rows(assay.rows(), reference=True)
symbolic_route = rendered_reaction([Segment('unassigned library', 'XXXX', placeholder=True)])
c('A visible reference assay next to a symbolic workflow cannot pass publication',
  has_sequence_step(symbolic_route + assay_markup), False)
c('A visible reference assay still contributes to presentation metrics',
  measure(assay_markup)['visible_sequence_steps'], 1)
scene = Scene()
scene.strand('host', [Segment('known two-base end', 'AC')])
scene.strand('guest', [Segment('guest placeholder', 'AAAA', placeholder=True)], label='', at=20)
scene.same_line('host', 'guest')
c('Collinear placeholder strand cannot supply known bases',
  has_sequence_step(rendered_reaction_rows(scene.rows())), False)
read_primer = SeqPrimer("Read 1", "fixture read primer", "GATGACCTGTACGGA")
partial_library = Construct([
    Segment("Unknown 5′ end", "N" * 10, placeholder=True),
    Segment("Internal read contact", read_primer.seq),
    Segment("Unknown 3′ end", "N" * 10, placeholder=True),
])
c('An internal sequencing primer cannot supply the physical library ends',
  sequencing_end_problems(
      workflow(('GGCA', read_primer.seq))
      + '<section id="sequencing-readout">'
      + diagram(partial_library, (read_primer,), caption="Partial library")
      + '</section>'),
  ['Partial library: no strand has known 5′ and 3′ ends'])
candidate_primer = SeqPrimer("Index 1 (i7)", "fixture compatible index primer", "TTCGCATCCGTGACT")
readout_library = Construct([
    Segment("Read 1 site", read_primer.seq),
    Segment("insert", "X" * 24, placeholder=True),
    Segment("index entry", candidate_primer.seq),
    Segment("sample index", "ATGGCGCC", feature=feature("fixture_index", "sample_index", "fixed")),
])
readout_graph = ProtocolGraph("Synthetic sequencing readout")
readout_graph.input("library", "Example library", MaterialKind.LIBRARY, state=readout_library)
readout_graph.sequence("library", SequencingPlan(
    library=readout_library, primers=(read_primer, candidate_primer),
    acquired_roles=("Read 1",), unassigned_roles=("Index 1 (i7)",)))
readout_page = SequencingReadout("library").render(readout_graph)
visible_readout = closed_details_removed(readout_page)
c("Unified readout shows the primer sequence and marks a candidate index contact",
  (in_figures(read_primer.role, read_primer.seq, figures(visible_readout)),
   "Index 1 (i7) (candidate)" in visible_readout, visible_readout.count("<figure"),
   "fixture compatible index primer" in readout_page),
  (True, True, 1, True))
c("The catalogue audit excludes contacts confined to a folded section",
  in_figures(read_primer.role, read_primer.seq,
             figures(closed_details_removed("<details>" + readout_page + "</details>"))), False)
merged = Scene()
merged.strand("insert top", [Segment("core", "ACCG")], label="")
merged.anneal("insert bottom", [Segment("core mate", "CGGT")], to="insert top",
              pair=("core mate", "core"), label="")
merged.strand("right satellite", [Segment("short DNA", "AAGT")], label="", at=20)
merged.same_line("insert top", "right satellite", inner_ends=False)
merged_markup = rendered_reaction_rows(merged.rows())
c("Pairing lint checks the insert even when a short strand shares its row",
  (lint_text(merged_markup), bool(lint_text(merged_markup.replace(">ACCG</tspan>", ">GCCG</tspan>")))),
  ([], True))
insert = Construct([Segment('unknown insert', 'AAAA', placeholder=True)])
for unavailable in (True, False):
    cap = Dumbbell(insert, 'ACGT', 'ACGT', insert_overhang='', adapter_overhang='',
                   junction_unavailable=unavailable)
    c(f'Only known routed caps supply fixed sequence (unavailable={unavailable})',
      has_sequence_step(rendered_reaction_rows(cap.rows())), not unavailable)
empty=measure(workflow(('[unassembled product]',)*4))
c('Placeholder text is not fixed sequence',empty['visible_sequence_steps'],0)
c('Concrete bases alongside a variable insert count',measure(workflow(('ACGTACGTNNNNNN','ACTGACTGNNNNNN')))['visible_sequence_steps'],1)
letters='<polygon class="chem-strand-box"/><text class="chem-strand-text">'+''.join('<tspan>'+b+'</tspan>'for b in 'ACGTACGT')+'</text>'
c('Nucleotide-resolved individual tspans still count',measure('<svg class="chem-workflow"><text class="chem-reaction-label">Copy</text>'+letters+'</svg>')['visible_sequence_steps'],1)
c('Descriptive text in tooltip cannot invent fixed sequence',measure(workflow(('[unknown]','[unknown]')).replace('primer 100 nt','ACGTACGTACGT'))['visible_sequence_steps'],0)
c('Hidden long sequences cannot improve visible sequence coverage',measure(hidden)['visible_sequence_steps'],0)
c('Inline-hidden diagrams are separate from visible ones',measure('<div style="display:none">'+visible+'</div>')['visible_steps'],0)
c('Publication requires a sequence in a visible reaction step',has_sequence_step(visible),True)
c('Final state cannot satisfy the publication check',has_sequence_step('<svg>'+row()+'</svg>'),False)
c('A concrete input to a visible reaction satisfies publication',
  has_sequence_step(workflow(('GATC','GA'))),True)
c('A concrete state next to a hidden reaction cannot satisfy publication',
  has_sequence_step(workflow(('GATC','GA')).replace(
      'class="chem-reaction-label"', 'class="chem-reaction-label" hidden')),False)
c('A short intact recognition motif satisfies publication',
  has_sequence_step(workflow(('XXX','XXXCCAXXX'))),True)
c('Isolated bases or two-base end fragments alone cannot satisfy publication',
  has_sequence_step(workflow(('NGA','ANANANANANAN'))),False)
c('The advisory aggregate still reports the six dispersed bases',
  measure(workflow(('NGA','ANANANANANAN')))['visible_sequence_steps'],1)
c('Hidden sequence cannot satisfy the publication check',has_sequence_step(hidden),False)
c('Inline-hidden SVG sequence spans cannot satisfy publication',
  has_sequence_step(visible.replace('<tspan>', '<tspan style="display: none !important">')),False)
c('SVG visibility attributes apply to sequence text',
  has_sequence_step(visible.replace('class="chem-strand-text"', 'class="chem-strand-text" visibility="hidden"')),False)
c('Hidden descendants of a visible sequence span do not supply bases',
  has_sequence_step(visible.replace('ACGTACGT', '<tspan hidden>ACGTACGT</tspan>')),False)
c('A hidden strand glyph cannot turn visible text into a rendered strand',
  has_sequence_step(visible.replace('<polygon', '<polygon hidden')),False)

c('A placeholder-only workflow cannot satisfy the publication check',
  has_sequence_step(workflow(('[unassembled product]',)*4)),False)
c('Dispersed concrete bases cannot satisfy publication',
  has_contiguous_sequence_step(workflow(('ANANANANANAN',)*2)),False)
c('Short runs on different strands cannot satisfy publication',
  has_contiguous_sequence_step('<svg class="chem-workflow"><text class="chem-reaction-label">Copy</text>'
                    +row('ACG')+row('TGC')+'</svg>'),False)
c('Visible bases spanning adjacent colored segments can satisfy publication',
  has_contiguous_sequence_step('<svg class="chem-workflow"><text class="chem-reaction-label">Copy</text>'
                    +letters+'</svg>'),True)
c('Hidden sequence interrupts a visible concrete run',
  has_contiguous_sequence_step(visible.replace('ACGTACGT','ACG<tspan hidden>A</tspan>CGT')),False)
routed = ('<svg class="chem-workflow"><text class="chem-reaction-label">Ligate</text>'
          '<g><polygon class="chem-routed-strand"/>'
          + ''.join('<text class="chem-routed-base">'+b+'</text>' for b in 'ACGTAC')
          + '</g></svg>')
c('One routed strand can satisfy the contiguous check',
  has_contiguous_sequence_step(routed),True)
c('A hidden routed base breaks the visible run',
  has_contiguous_sequence_step(routed.replace('>T</text>', ' hidden>T</text>')),False)
c('Hidden routed geometry cannot establish a displayed strand',
  has_contiguous_sequence_step(routed.replace('<polygon','<polygon hidden')),False)
c('A visible molecular walkthrough ranks ahead of a hidden one',priority(measure(visible))['score']<priority(measure(hidden))['score'],True)
c('Many empty reaction arrows do not earn a low score',priority(empty)['score']>priority(measure(visible))['score'],True)
report={'version':1,'signals':{s:0 for s in SIGNALS}}
def metadata(value):return '<script type="application/json" data-model-completeness="1">'+json.dumps(value)+'</script>'
before=priority(measure(visible+metadata(report)))['score']
report['signals']['inferred_objects']=1000
c('Legitimate inference alone is not penalized',priority(measure(visible+metadata(report)))['score'],before)
c('Old completeness formats stay unassessed',measure(visible+metadata({'version':0}))['model_level'],'unassessed')
c('Scores never exceed their documented range',0<=priority(measure('<p>'+'words '*10000+'</p>'))['score']<=100,True)
# A missing deployment/build output is a separate repair queue, even when a
# good sibling page exists. Inspection must not execute a protocol to fill it.
sys.path[:0]=[str(ROOT),str(ROOT/'tools')]
import audit_protocol_presentation as audit
from tempfile import TemporaryDirectory
from unittest.mock import patch
first_view_fixture = {'page_status': 'built', 'score': 0, 'protocol': 'Fixture', 'dir': 'fixture'}
first_view = [dict(first_view_fixture, dir=name, **measure(markup)) for name, markup in [
    ('early', readout + visible), ('late', visible + readout),
    ('linked', readout_link + visible + readout_target),
    ('secondary', readout + visible + secondary),
]]
c('First-view ordering prioritizes supplementary clutter and unlinked late readouts',
  [row['dir'] for row in sorted(first_view, key=audit.first_view_order)], ['secondary', 'late', 'early', 'linked'])
fixture={'dir':'presentation_fixture','protocol':'Fixture','status':'documented'}
with TemporaryDirectory() as tmp:
    site=Path(tmp)
    with patch.object(audit.build_index,'diagram_out',return_value=ROOT/'presentation_fixture/page.html'):
        missing=audit.inspect(fixture,site=site)
        c('Missing site output is labelled unbuilt',missing['page_status'],'unbuilt')
        c('Missing output is explicitly a build queue',missing['score_components'],{'page_unavailable':100.0})
        target=site/'presentation_fixture/page.html';target.parent.mkdir();target.write_text(visible)
        built=audit.inspect(fixture,site=site)
        c('Explicit site root is actually inspected',built['visible_steps'],3)
        c('Input content is fingerprinted for later comparisons',len(built['html_sha256']),64)
c('Weak reaction labels are exposed for targeted follow-up',empty['visible_weak_step_labels'],['Extend0','Extend1','Extend2'])
c('An unavailable relevant original blocks the optional source filter',audit.review_flags({'status':'in_progress','source_checklist':[{'relevance':'relevant','availability':'unavailable'}]})['source_blocked'],True)
c('Ordinary unread originals remain a review queue, not automatic source blockers',audit.review_flags({'source_checklist':[{'relevance':'relevant','availability':'unread'}]})['source_blocked'],False)
c('An unavailable irrelevant original does not block available-source triage',audit.review_flags({'source_checklist':[{'relevance':'irrelevant','availability':'unavailable'}]})['source_blocked'],False)
wide='<svg class="chem-workflow" viewBox="0 0 2400 600"><polygon class="chem-strand-box"/><text class="chem-strand-text">A lengthy label 5′-<tspan><title>Tooltip must not count as label</title>ACGTACGT</tspan>-3′</text></svg>'
c('Native SVG width is exposed as an advisory metric',measure(wide)['visible_max_diagram_width'],2400.0)
c('Only the prefix before sequence contributes to the label metric',measure(wide)['visible_max_strand_prefix_columns'],len('A lengthy label 5′-'))
native_prefix=wide.replace('A lengthy label 5′-','<tspan>A lengthy label 5′-</tspan>')
c('Native Scene prefixes in a tspan remain measurable',measure(native_prefix)['visible_max_strand_prefix_columns'],len('A lengthy label 5′-'))
c('Hidden wide diagrams do not dominate the visible geometry metric',measure('<details>'+wide+'</details>')['visible_max_diagram_width'],0.0)
c('Long biological diagrams are not automatically penalized',priority(measure(wide))['score'],priority(measure(wide.replace('2400','400')))['score'])
c.report()
