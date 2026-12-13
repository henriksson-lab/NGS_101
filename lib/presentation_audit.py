"""Offline triage of rendered molecular explanations, never quality certification.

Counts native diagram semantics rather than '<svg' strings or words in source
code. Closed details are separate from the initially visible page. No browser,
protocol imports, source downloads or chemistry execution are needed.
"""
from collections import Counter
from html.parser import HTMLParser
import json
import re
from urllib.parse import unquote

from model_completeness import level, SIGNALS

VOID={'area','base','br','col','embed','hr','img','input','link','meta','param','source','track','wbr'}
NONPROSE={'head','script','style','nav','header','footer','svg','pre','code','seq'}
SUPPLEMENTARY_HEADINGS = {'experimental procedure', 'molecular details', 'other material outcomes',
                          'step by step protocol', 'step-by-step protocol', 'written procedure',
                          'bench procedure', 'reaction conditions', 'protocol steps',
                          'additional molecular diagrams'}
READOUT_HEADING = re.compile(r"^(?:sequencing\b|readout\b|read (?:structure|layout|content)\b)")
FIXED_RUN = re.compile(r"[ACGTU]+", re.IGNORECASE)
CONTIGUOUS_BASES = 6
MIN_PUBLISHED_SEQUENCE = 3
CONDITION_CUE = re.compile(
    r"\b(?:overnight|room temperature|on ice|pH\s*\d+(?:\.\d+)?)\b"
    r"|(?<!\w)\d+(?:\.\d+)?(?:\s*°\s*[CF]\b|\s*(?:min(?:ute)?s?|sec(?:ond)?s?|hr|hours?|"
    r"rpm|rcf|[µμu]l|ml|[µμu]g|ng|pg|mg|[µμu]m|cycles?)\b|\s+[hs]\b)"
    r"|\b\d+\.\d+\s*[×x]\s*(?:AMPure|SPRI|beads?)\b", re.I)
NEXTERA_CUE = re.compile(r"\b(?:Nextera|Tn5|transposase)\b", re.I)
GEOMETRY_CUE = re.compile(r"\b(?:adapter|arm|end|sequence|primer|gap|junction|contact|register)s?\b", re.I)
UNCERTAINTY_CUE = re.compile(r"\b(?:unknown|unresolved|unassigned|uncertain|unverified|proprietary|undisclosed)\b", re.I)


def _step(label=None):
    return {'label':label,'strands':0,'fixed_bases':0,'longest_sequence':0}


def _record_sequence(strand):
    length = max(map(len, FIXED_RUN.findall(''.join(strand['chunks']))), default=0)
    group = strand['group']
    group['longest_sequence'] = max(group['longest_sequence'], length)


class Presentation(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.stack=[];self.diagrams=[];self.words=[];self.reports=[];self.legacy_panels=0
        self.visible_outcomes = 0
        self.visible_reaction_notes = 0
        self.visible_supplementary_headings = []
        self.visible_prose_blocks = []
        self.visible_diagram_condition_text = []
        self.readout_heading = ''
        self.diagrams_before_readout = None
        self.ids = Counter()
        self.readout_targets = set()
        self.readout_links = []

    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs);classes=set(attrs.get('class','').split())
        closed=(tag=='details' and 'open' not in attrs)
        hidden=any(f['hidden'] for f in self.stack) or closed or 'hidden' in attrs
        hidden=hidden or attrs.get('display')=='none' or attrs.get('visibility') in ('hidden','collapse')
        hidden=hidden or bool(re.search(
            r'(?:^|;)\s*(?:display\s*:\s*none|visibility\s*:\s*(?:hidden|collapse))'
            r'\s*(?:!important\s*)?(?:;|$)', attrs.get('style',''), re.I))
        f={'tag':tag,'hidden':hidden,'classes':classes,'text':[]}
        svg=next((f['svg'] for f in reversed(self.stack) if 'svg' in f),None)
        if tag=='svg':
            svg={'hidden':hidden,'workflow':'chem-workflow' in classes,
                 'reference':attrs.get('data-chem-reference')=='true',
                 'caption':attrs.get('aria-label', ''),
                 'lineage':attrs.get('data-chem-lineage'),
                 'start':attrs.get('data-chem-start'),
                 'groups':[_step()],
                 'width':0.0,'label_columns':0}
            try:
                svg['width']=float(attrs.get('viewbox','').split()[2])
            except (ValueError,IndexError):
                try:svg['width']=float(attrs.get('width','0'))
                except ValueError:pass
            self.diagrams.append(svg);f['svg']=svg
        group=svg['groups'][-1] if svg and hidden==svg['hidden'] else None
        if svg and tag=='text' and 'chem-reaction-label' in classes:
            group=_step('');svg['groups'].append(group)
            if hidden == svg['hidden']:
                f['reaction']=group
            else:
                group['label']=None
                group=None
        if group is not None and (('chem-strand-box' in classes and tag=='polygon')
                                   or ('fold-strand' in classes and tag=='g')):
            group['strands']+=1
        row=next((f['row'] for f in reversed(self.stack) if 'row' in f),None)
        if group is not None and 'chem-strand-text' in classes:
            row={'group':group,'svg':svg,'text':[],'chunks':[]};f['row']=row
        if row is not None and tag=='tspan' and 'row' in self.stack[-1]:
            f['bases']=row
        if tag=='g' and group is not None:
            f['routed_strand']={'group':group,'chunks':[],'drawn':'fold-strand' in classes}
        if classes & {'fold-base','chem-routed-base','chem-routed-strand'}:
            strand=next((frame['routed_strand'] for frame in reversed(self.stack)
                         if 'routed_strand' in frame),None)
            if strand is not None:
                if 'chem-routed-strand' in classes:
                    strand['drawn'] |= group is not None
                else:
                    f['routed_base']=strand
            if group is not None and classes & {'fold-base','chem-routed-base'}:
                f['fold_bases']=group
        if tag=='script' and 'data-model-completeness' in attrs:f['report']=True
        if tag=='pre' and not hidden:self.legacy_panels+=1
        identifier = attrs.get('id')
        if identifier:
            self.ids[identifier] += 1
        if not hidden and svg is None:
            f['id'] = identifier
            if tag == 'section':
                label = ' '.join((attrs.get('aria-label') or '').casefold().split())
                f['readout_section'] = bool(READOUT_HEADING.match(label))
            if tag == 'a' and (href := attrs.get('href', '') or '').startswith('#'):
                if not any(d['workflow'] and not d['hidden'] and
                           any(g['label'] for g in d['groups']) for d in self.diagrams):
                    self.readout_links.append(unquote(href[1:]))
        if not hidden:
            self.visible_outcomes += 'data-graph-disposition' in attrs
            self.visible_reaction_notes += 'reaction-notes' in classes
            f['heading'] = tag in {'h2', 'h3', 'h4'} and svg is None
            if svg is None and (tag in {'p', 'li', 'figcaption', 'pre'}
                                or (tag == 'div' and 'caveat' in classes)):
                f['prose_at'] = len(self.diagrams)
            if svg and svg['workflow'] and not svg['reference'] and tag == 'text':
                f['condition_candidate'] = True
        if tag not in VOID:self.stack.append(f)

    def handle_startendtag(self,tag,attrs):
        self.handle_starttag(tag,attrs)
        if tag not in VOID:self.handle_endtag(tag)

    def handle_data(self,data):
        # Ignore tooltips when counting sequence characters and reaction labels.
        tooltip=any(f['tag']=='title' for f in self.stack)
        svg=next((frame['svg'] for frame in reversed(self.stack) if 'svg' in frame),None)
        hidden_in_visible_svg = (svg is not None and not svg['hidden']
                                 and self.stack[-1]['hidden'])
        if hidden_in_visible_svg and not tooltip:
            for frame in self.stack:
                if 'bases' in frame or 'routed_base' in frame:
                    frame['text'].append(' ')
        if not tooltip and not hidden_in_visible_svg:
            row=next((f['row']for f in reversed(self.stack)if 'row'in f),None)
            if row is not None:row['text'].append(data)
            visible = self.stack and not self.stack[-1]['hidden']
            for frame in self.stack:
                if (any(k in frame for k in ('reaction','bases','fold_bases','routed_base','report'))
                        or (visible and (frame.get('heading') or 'prose_at' in frame
                                         or frame.get('condition_candidate')))):
                    frame['text'].append(data)
        if (self.stack and not any(f['hidden'] or f['tag'] in NONPROSE for f in self.stack)):
            self.words.extend(re.findall(r"[A-Za-z][A-Za-z’'-]*",data))

    def handle_endtag(self,tag):
        index=next((i for i in range(len(self.stack)-1,-1,-1) if self.stack[i]['tag']==tag),None)
        if index is None:return
        closing=self.stack[index:];del self.stack[index:]
        for frame in reversed(closing):
            text=''.join(frame['text']).strip()
            if 'row' in frame:
                row=frame['row']
                # Scene puts its label/end marker in a first tspan, while
                # strand_row may use raw prefix text. Accept both layouts.
                marker=re.search(r"[35]['′][-−–]",''.join(row['text']))
                if marker is not None:
                    row['svg']['label_columns']=max(row['svg']['label_columns'],marker.end())
                if row['group']['strands']:
                    _record_sequence(row)
            if 'routed_strand' in frame:
                strand=frame['routed_strand']
                if strand['drawn']:
                    _record_sequence(strand)
            if 'reaction' in frame:frame['reaction']['label']=' '.join(text.split())
            if text and 'prose_at' in frame:
                self.visible_prose_blocks.append((frame['prose_at'], ' '.join(text.split())))
            if frame.get('condition_candidate') and CONDITION_CUE.search(text):
                self.visible_diagram_condition_text.append(' '.join(text.split()))
            if 'bases' in frame:
                # A literal adapter alongside N/X insert placeholders still counts.
                # Descriptive role tokens and tooltip lengths never become bases.
                row=frame['bases']
                if 'chem-placeholder' in frame['classes']:
                    row['chunks'].append(' ')
                    continue
                if re.fullmatch('[ACGTUNRYSWKMBDHVXacgtunryswkmbdhvx]+',text):
                    row['group']['fixed_bases']+=sum(c in 'ACGTUacgtu' for c in text)
                visible_text=''.join(frame['text'])
                if re.fullmatch('[ACGTUNRYSWKMBDHVXacgtunryswkmbdhvx ]+',visible_text):
                    row['chunks'].append(visible_text)
                else:
                    row['chunks'].append(' ')
            if 'fold_bases' in frame and 'chem-placeholder' not in frame['classes']:
                frame['fold_bases']['fixed_bases']+=sum(c in 'ACGTUacgtu' for c in text)
            if 'routed_base' in frame:
                strand=frame['routed_base']
                strand['chunks'].append(text if len(text)==1
                                        and 'chem-placeholder' not in frame['classes'] else ' ')
            if frame.get('heading'):
                heading = ' '.join(text.casefold().split())
                if heading in SUPPLEMENTARY_HEADINGS:
                    self.visible_supplementary_headings.append(text)
                is_readout = READOUT_HEADING.match(heading)
                section = next((parent for parent in reversed(self.stack)
                                if parent['tag'] == 'section'), None)
                if section is not None and not section.get('has_heading'):
                    section['has_heading'] = True
                    if section.get('id') and (is_readout or section.get('readout_section')):
                        self.readout_targets.add(section['id'])
                if is_readout and frame.get('id'):
                    self.readout_targets.add(frame['id'])
                if not self.readout_heading and is_readout:
                    self.readout_heading = text
                    self.diagrams_before_readout = len(self.diagrams)
            if 'report' in frame:
                try:self.reports.append(json.loads(text))
                except (ValueError,TypeError):self.reports.append(None)

    def open_workflows(self):
        return [(index, diagram) for index, diagram in enumerate(self.diagrams)
                if diagram['workflow'] and not diagram['hidden'] and not diagram['reference']
                and any(group['label'] for group in diagram['groups'])]

    def split_graph_flows(self):
        """Find separate open panels on the same retained template lineage."""
        routes = []
        findings = []
        for _, diagram in self.open_workflows():
            if not diagram['lineage']:
                continue
            graph, lineage = json.loads(diagram['lineage'])
            for other_graph, other in routes:
                if graph == other_graph and (other[-1] in lineage or lineage[-1] in other):
                    findings.append((other[-1], lineage[-1]))
            routes.append((graph, lineage))
        return list(dict.fromkeys(findings))

    def metrics(self):
        workflows = self.open_workflows()
        routes = []
        for _, diagram in workflows:
            lineage = json.loads(diagram['lineage'])[1] if diagram['lineage'] else None
            routes.append({'caption': diagram['caption'], 'start': diagram['start'],
                           'end': lineage[-1] if lineage else None})
        interleaved = [text for location, text in self.visible_prose_blocks
                       if workflows and workflows[0][0] < location <= workflows[-1][0]]
        steps_before_readout = None
        if self.diagrams_before_readout is not None:
            steps_before_readout = len({
                group['label']
                for diagram in self.diagrams[:self.diagrams_before_readout]
                if diagram['workflow'] and not diagram['hidden']
                for group in diagram['groups'] if group['label']
            })
        readout_link = next(('#' + target for target in self.readout_links
                             if target in self.readout_targets and self.ids[target] == 1), '')
        result={'visible_words':len(self.words),'legacy_panels':self.legacy_panels,
                'visible_readout_heading': self.readout_heading,
                'visible_readout_link': readout_link,
                'visible_steps_before_readout': steps_before_readout,
                'visible_material_outcomes': self.visible_outcomes,
                'visible_reaction_note_lists': self.visible_reaction_notes,
                'visible_supplementary_headings': self.visible_supplementary_headings,
                'visible_workflows': len(workflows),
                'split_graph_flows': self.split_graph_flows(),
                'visible_workflow_captions': [diagram['caption'] for _, diagram in workflows],
                'visible_workflow_routes': routes,
                'visible_untracked_workflows': sum(route['end'] is None for route in routes),
                'visible_interleaved_prose': list(dict.fromkeys(interleaved)),
                'visible_condition_prose': list(dict.fromkeys(
                    text for _, text in self.visible_prose_blocks if CONDITION_CUE.search(text))),
                'visible_diagram_condition_text': list(dict.fromkeys(self.visible_diagram_condition_text)),
                'visible_nextera_uncertainty': list(dict.fromkeys(
                    text for _, text in self.visible_prose_blocks
                    if all(pattern.search(text) for pattern in (NEXTERA_CUE, GEOMETRY_CUE, UNCERTAINTY_CUE))))}
        for hidden,prefix in [(False,'visible'),(True,'hidden')]:
            diagrams=[d for d in self.diagrams if d['hidden']==hidden]
            # A repeated display spine is not extra reaction coverage. For each
            # identical label retain its most informative drawn occurrence.
            steps={}
            for d in diagrams:
                if not d['workflow']:continue
                for g in d['groups']:
                    if g['label'] is None:continue
                    old=steps.get(g['label'])
                    if old is None or (g['fixed_bases'],g['strands'])>(old['fixed_bases'],old['strands']):steps[g['label']]=g
            result.update({prefix+'_diagrams':len(diagrams),prefix+'_steps':len(steps),
                prefix+'_molecular_steps':sum(g['strands']>0 for g in steps.values()),
                prefix+'_sequence_steps':sum(g['strands']>0 and g['fixed_bases']>=6 for g in steps.values()),
                prefix+'_strand_states':sum(g['strands']>0 for d in diagrams for g in d['groups']),
                prefix+'_sequence_states':sum(g['strands']>0 and g['fixed_bases']>=6 for d in diagrams for g in d['groups'])})
            longest_by_step = {}
            for diagram in diagrams:
                if diagram['workflow']:
                    for group in diagram['groups']:
                        label = group['label']
                        if label is not None:
                            longest_by_step[label] = max(longest_by_step.get(label, 0),
                                                         group['longest_sequence'])
            result[prefix+'_longest_sequence'] = max(longest_by_step.values(), default=0)
            result[prefix+'_contiguous_sequence_steps'] = sum(
                length >= CONTIGUOUS_BASES for length in longest_by_step.values())
            # Advisory geometry counters: real long sequences legitimately need
            # scrolling, so these do not change the reaction/sequence priority.
            result[prefix+'_max_diagram_width']=max((d['width']for d in diagrams),default=0.0)
            result[prefix+'_max_strand_prefix_columns']=max((d['label_columns']for d in diagrams),default=0)
            result[prefix+'_weak_step_labels']=[label for label,g in steps.items()
                if not g['strands'] or g['fixed_bases']<6]
        result['model_level']='unassessed'
        result['model_signals']={k:0 for k in SIGNALS}
        levels=[level(r) for r in self.reports]
        for candidate in ('unassessed','unresolved','limited','inferred','declared'):
            if candidate in levels:result['model_level']=candidate;break
        for report in self.reports:
            if level(report)!='unassessed':
                for key in SIGNALS:result['model_signals'][key]+=report['signals'][key]
        result['visible_sequence_gate'] = self.has_sequence_step()
        result['visible_placeholder_outputs'] = self.placeholder_outputs()
        return result

    def has_sequence_step(self):
        return any(
            diagram['workflow'] and not diagram['hidden'] and not diagram['reference']
            and any(output['label']
                    and max(input_state['longest_sequence'], output['longest_sequence'])
                    >= MIN_PUBLISHED_SEQUENCE
                    for input_state, output in zip(diagram['groups'], diagram['groups'][1:]))
            for diagram in self.diagrams
        )

    def placeholder_outputs(self):
        """Find visible production reactions whose output has no concrete sequence."""
        return list(dict.fromkeys(
            group['label']
            for _, diagram in self.open_workflows()
            for group in diagram['groups'][1:]
            if group['label'] and group['longest_sequence'] < MIN_PUBLISHED_SEQUENCE
        ))


def placeholder_outputs(text: str) -> list[str]:
    presentation = Presentation()
    presentation.feed(text)
    presentation.close()
    return presentation.placeholder_outputs()


def measure(text):
    p=Presentation();p.feed(text);p.close();return p.metrics()


def has_sequence_step(text: str) -> bool:
    """Require a concrete interval in the input or output of a visible, non-reference reaction."""
    presentation=Presentation()
    presentation.feed(text)
    presentation.close()
    return presentation.has_sequence_step()


def split_graph_flows(text: str):
    """Audit graph-derived visible panels independently of the sequence gate."""
    presentation = Presentation()
    presentation.feed(text)
    presentation.close()
    return presentation.split_graph_flows()


def has_contiguous_sequence_step(text: str) -> bool:
    """Check for six consecutive concrete bases on one strand in a visible step."""
    return measure(text)["visible_contiguous_sequence_steps"] > 0


def priority(metrics):
    """A bounded 0–100 review-need heuristic with additive explanations.

    Raw model gaps can add only 12 points; invisible / non-molecular steps
    dominate. Unknown biological sequences and inference alone are not faults.
    """
    parts={};reasons=[]
    def add(key,points,reason):
        if points>0:parts[key]=round(points,1);reasons.append(reason)
    steps=metrics['visible_steps'];drawn=metrics['visible_molecular_steps'];seq=metrics['visible_sequence_steps']
    if not steps:
        add('no_visible_steps',30,'no initially visible native reaction steps')
    elif steps==1:add('single_step',12,'only one initially visible reaction step')
    if not metrics['visible_strand_states']:
        add('no_strand_states',25,'no initially visible native strand states')
    if steps:
        add('undrawn_steps',25*(1-drawn/steps),f'{steps-drawn}/{steps} visible steps have no native strand drawing')
        add('sequence_sparse_steps',15*(1-seq/steps),f'{steps-seq}/{steps} visible steps have no detected fixed sequence')
    elif not metrics['visible_sequence_states']:
        add('no_sequence_states',15,'no initially visible sequence-bearing native states')
    if metrics['hidden_steps'] and steps<3:
        add('collapsed_walkthrough',10,'reaction workflow is mainly inside closed details')
    outcomes = metrics.get('visible_material_outcomes', 0)
    add('visible_material_outcomes', min(12, outcomes * 2),
        f'{outcomes} material outcome entries are initially expanded')
    lists = metrics.get('visible_reaction_note_lists', 0)
    add('visible_reaction_note_lists', min(8, lists * 3),
        f'{lists} supplemental reaction lists are initially expanded')
    headings = metrics.get('visible_supplementary_headings', [])
    add('visible_supplementary_headings', min(6, len(headings) * 3),
        'initially visible supplementary sections: ' + ', '.join(headings))
    density=metrics['visible_words']/max(seq,1)
    add('prose_density',min(10,max(0,(density-250)/75)),
        f'{metrics["visible_words"]} visible prose words for {seq} sequence-bearing reaction steps')
    signals=metrics['model_signals']
    add('unmodelled_steps',min(6,signals['unmodelled_steps']),
        str(signals['unmodelled_steps'])+' explicitly unmodelled graph steps')
    add('model_limits',min(6,signals['unrepresented_molecules']/5+signals['limited_geometry']/3+signals['limited_readouts']),
        'declared molecular / geometry / readout limits; inspect source availability')
    return {'score':round(min(100,sum(parts.values())),1),'score_components':parts,'reasons':reasons}
