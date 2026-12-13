#!/usr/bin/env python3
"""Meaningful failure modes for offline presentation-priority heuristics."""
from dataclasses import replace
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'lib')]
from checks import Check
from chemdraw import (
    Construct, MolecularState, Reaction, Scene, Segment, Workflow, duplex_rows, feature, feature_rows, panel,
    protocol_graph_panels, workflow_from_protocol_graph, workflow_panel,
)
from dumbbell import Dumbbell
from presentation_audit import has_contiguous_sequence_step,has_sequence_step,measure,priority,split_graph_flows
from model_completeness import SIGNALS
from lint_pairing import lint_text
from audit_sequencing_readouts import closed_details_removed, figures, in_figures
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_views import SequencingReadout
from seqprimers import SeqPrimer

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


def rendered_reaction_rows(rows, *, reference=False, note=''):
    state = MolecularState('Template', tuple(rows))
    workflow = Workflow(state, track_graph=False)
    workflow.reactions.append(Reaction('Carry the displayed strand', state, state, note=note))
    return workflow_panel(workflow, reference=reference)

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
    ('first', 'Modify the first end', 'ACGTA'),
    ('handled', 'Handle the unchanged material', 'ACGTA'),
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
