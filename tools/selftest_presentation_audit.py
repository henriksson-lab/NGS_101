#!/usr/bin/env python3
"""Meaningful failure modes for offline presentation-priority heuristics."""
from dataclasses import replace
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'lib')]
from checks import Check
from chemdraw import Construct, MolecularState, Reaction, Scene, Segment, Workflow, workflow_panel
from dumbbell import Dumbbell
from presentation_audit import has_contiguous_sequence_step,has_sequence_step,measure,priority
from model_completeness import SIGNALS
from lint_pairing import lint_text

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
c('SVG/CSS words do not masquerade as prose',measure('<style>word '*100+'</style>'+visible)['visible_words'],0)
c('Final-state diagrams alone are not reaction steps',measure('<svg>'+row()+'</svg>')['visible_steps'],0)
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
c('Condition tooltip stays on its reaction label',
  '<g class="chem-reaction-condition"><title>ACGT at pH &lt; 8</title>'
  in noted_step.replace('\n', ''), True)
c('Conditions no longer add an intervening figure caption', '<figcaption' in noted_step, False)
c('Conditions leave reaction and pairing counts intact',
  (measure(noted_step)['visible_steps'], lint_text(noted_step)), (1, []))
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
