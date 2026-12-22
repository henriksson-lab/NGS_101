"""Offline triage of rendered molecular explanations, never quality certification.

Counts native diagram semantics rather than '<svg' strings or words in source
code. Closed details are separate from the initially visible page. No browser,
protocol imports, source downloads or chemistry execution are needed.
"""
from collections import Counter
from dataclasses import dataclass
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
    return {'label':label,'strands':0,'fixed_bases':0,'longest_sequence':0,
            'ends':set(),'template_ends':[],'hairpins':[],'closed_hairpin_view':False,
            'circles':[],'closed_circle_view':False,'repeat_template_view':False,
            'repeat_templates':[],'repeat_templates_without_declaration':[],
            'repeat_reads':[],'repeat_dinucleotide_reads':[],
            'invalid_repeat_declaration':False}


_DNA_COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class _RepeatRead:
    extent: str
    read_bases: int
    primer_at_start: bool
    uncalled: tuple[int, ...]


def _drawn_pairing(attrs):
    scope = attrs.get('data-chem-pairing-scope')
    strand = attrs.get('data-chem-strand')
    if scope is None or not strand:
        return None
    try:
        start = int(attrs.get('data-chem-sequence-start'))
        stop = int(attrs.get('data-chem-sequence-end'))
    except (TypeError, ValueError):
        return None
    return scope, strand, attrs.get('data-chem-partner'), start, stop


def _has_drawn_repeat_contact(strand, start, stop, contact, visible_contacts):
    pairing = strand['pairing']
    if pairing is None:
        return False
    scope, name, _, origin, end = pairing
    if origin + stop > end:
        return False
    return (scope, name, origin + start, origin + stop,
            contact.translate(_DNA_COMPLEMENT)) in visible_contacts


def _record_repeat_dinucleotides(metadata, sequence, reverse, reads):
    try:
        records = json.loads(metadata)
    except (TypeError, ValueError):
        records = []
    if not isinstance(records, list) or not records:
        reads.append(None)
        return
    for fields in records:
        if not (isinstance(fields, list) and len(fields) == 3):
            reads.append(None)
            continue
        start, stop, pairs = fields
        if not (type(start) is int and type(stop) is int
                and 0 < start < stop < len(sequence)):
            reads.append(None)
            continue
        window = sequence[start:stop]
        if reverse:
            window = window[::-1]
        expected = [window[index:index + 2] for index in range(len(window) - 1)]
        if not (len(expected) >= 2 and pairs == expected and re.fullmatch(r"[ACGT]+", window)):
            reads.append(None)
        else:
            reads.append(window)


def _record_repeat(strand, visible_contacts):
    group = strand['group']
    sequence = ''.join(strand['repeat_chunks']).upper().replace('U', 'T')
    reverse = strand['repeat_direction'] == 'left'
    template = sequence[::-1] if reverse else sequence
    if not strand.get('hidden_repeat_bases'):
        group['repeat_templates'].append(template)
    if strand['repeat_ranges'] is None and strand['repeat_dinucleotide_ranges'] is None:
        group['repeat_templates_without_declaration'].append(
            "" if strand.get('hidden_repeat_bases') else template)
    if strand['repeat_dinucleotide_ranges'] is not None:
        visible = "" if strand.get('hidden_repeat_bases') else sequence
        _record_repeat_dinucleotides(strand['repeat_dinucleotide_ranges'], visible, reverse,
                                    group['repeat_dinucleotide_reads'])
        if strand['repeat_ranges'] is None:
            return
    try:
        records = json.loads(strand['repeat_ranges'])
    except (TypeError, ValueError):
        records = []
    if not isinstance(records, list) or not records or strand.get('hidden_repeat_bases'):
        group['repeat_reads'].append(None)
        return
    for fields in records:
        if not (isinstance(fields, list) and len(fields) in (4, 5)
                and all(type(value) is int for value in fields[:4])):
            group['repeat_reads'].append(None)
            continue
        primer_start, primer_stop, start, stop = fields[:4]
        uncalled = fields[4] if len(fields) == 5 else []
        if (not isinstance(uncalled, list)
                or any(type(position) is not int or not 1 < position < stop - start
                       for position in uncalled)
                or sorted(set(uncalled)) != uncalled):
            group['repeat_reads'].append(None)
            continue
        lo, hi = min(primer_start, start), max(primer_stop, stop)
        extent = sequence[lo:hi]
        contact = sequence[primer_start:primer_stop]
        if not (0 < lo < hi < len(sequence) and start < stop
                and (primer_stop == start or stop == primer_start)
                and primer_stop - primer_start >= MIN_PUBLISHED_SEQUENCE
                and FIXED_RUN.fullmatch(contact)
                and re.fullmatch(r"[ACGT?]+", extent)
                and _has_drawn_repeat_contact(strand, primer_start, primer_stop,
                                              contact, visible_contacts)):
            group['repeat_reads'].append(None)
        else:
            group['repeat_reads'].append(
                _RepeatRead(extent[::-1] if reverse else extent, stop - start,
                            (primer_stop == start) != reverse, tuple(uncalled)))


# Declared open termini (chemdraw.TERMINUS_KINDS). They stand for a strand end only in
# _declared_open_ends; anywhere else they are unknown bases.
NATIVE_5PRIME_MARK = '^'
UNDISCLOSED_ADAPTER_MARK = '|'
TERMINUS_MARKS = {'native-5prime': NATIVE_5PRIME_MARK,
                  'undisclosed-adapter': UNDISCLOSED_ADAPTER_MARK}


def _declared_open_ends(sequence):
    """Ends of a direct-RNA strand: native 5′ end plus a known 3′ adapter interval.

    The narrow exception (user decision, 2026-12-21) needs the native 5′ mark at one
    drawn end. The other end must be at least MIN_PUBLISHED_SEQUENCE known bases,
    optionally followed by one undisclosed-adapter mark. The marks stay in the
    returned ends, so a readout matches only a production output that declares
    the same open termini.
    """
    native, adapter = NATIVE_5PRIME_MARK, UNDISCLOSED_ADAPTER_MARK
    if sequence.count(native) != 1 or sequence.count(adapter) > 1:
        return None
    reverse = sequence.endswith(native)
    oriented = sequence[::-1] if reverse else sequence
    if not oriented.startswith(native):
        return None
    tail = oriented[1:]
    has_adapter = tail.endswith(adapter)
    if adapter in tail and not has_adapter:
        return None
    body = tail[:-1] if has_adapter else tail
    run = FIXED_RUN.match(body[::-1])
    if not run or run.end() < MIN_PUBLISHED_SEQUENCE:
        return None
    three = run[0][::-1] + (adapter if has_adapter else '')
    return (three[::-1], native) if reverse else (native, three)


def _record_sequence(strand):
    sequence = ''.join(strand['chunks']).strip().upper().replace('U', 'T')
    length = max(map(len, FIXED_RUN.findall(sequence)), default=0)
    group = strand['group']
    group['longest_sequence'] = max(group['longest_sequence'], length)
    left = FIXED_RUN.match(sequence)
    right = FIXED_RUN.match(sequence[::-1])
    ends = None
    if (left and right and len(sequence) >= 2 * MIN_PUBLISHED_SEQUENCE
            and min(left.end(), right.end()) >= MIN_PUBLISHED_SEQUENCE):
        ends = left[0], right[0][::-1]
    elif ends is None and NATIVE_5PRIME_MARK in sequence:
        ends = _declared_open_ends(sequence)
    if strand.get('hairpin'):
        group['hairpins'].append(ends)
    elif strand.get('ligation_seam'):
        group['circles'].append(ends)
    elif strand.get('repeat_template'):
        group.setdefault('pending_repeats', []).append(strand)
    elif strand.get('sequencing_template'):
        group['template_ends'].append(ends)
    elif ends is not None and not strand.get('sequencing_primer'):
        group['ends'].add(ends)
    if pairing := strand.get('pairing'):
        scope, _, partner, start, stop = pairing
        if partner and stop - start == len(sequence) and FIXED_RUN.fullmatch(sequence):
            group.setdefault('visible_contacts', set()).add((scope, partner, start, stop, sequence))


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
                 'position':self.getpos(),
                 'reference':attrs.get('data-chem-reference')=='true',
                 'caption':attrs.get('aria-label', ''),
                 'lineage':attrs.get('data-chem-lineage'),
                 'start':attrs.get('data-chem-start'),
                 'sequencing_endpoint':attrs.get('data-chem-sequencing-endpoint'),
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
        if svg is not None and 'chem-hairpin-cap' in classes:
            svg['groups'][-1]['closed_hairpin_view'] = True
        ligation_seam = attrs.get('data-chem-ligation-seam') == 'true'
        if svg is not None and ('chem-circle-closure' in classes or ligation_seam):
            svg['groups'][-1]['closed_circle_view'] = True
        repeat_template = attrs.get('data-chem-repeat-template') == 'true'
        if svg is not None and repeat_template and 'chem-strand-text' in classes:
            svg['groups'][-1]['repeat_template_view'] = True
        sequencing_template = attrs.get('data-chem-sequencing-template') == 'true'
        if (svg is not None and not svg['hidden'] and hidden
                and 'chem-strand-text' in classes and sequencing_template):
            svg['groups'][-1]['template_ends'].append(None)
        row=next((f['row'] for f in reversed(self.stack) if 'row' in f),None)
        if group is not None and 'chem-strand-text' in classes:
            row={'group':group,'svg':svg,'text':[],'chunks':[],'ligation_seam':ligation_seam,
                 'sequencing_primer':attrs.get('data-chem-sequencing-primer')=='true',
                 'sequencing_template':sequencing_template,
                 'repeat_template':repeat_template,'repeat_chunks':[],
                 'repeat_ranges':attrs.get('data-chem-repeat-reads'),
                 'repeat_dinucleotide_ranges':attrs.get('data-chem-repeat-dinucleotide-reads'),
                 'pairing':_drawn_pairing(attrs),
                 'repeat_direction':attrs.get('data-chem-repeat-direction')}
            f['row']=row
        if row is not None and tag=='tspan' and 'row' in self.stack[-1]:
            f['bases']=row
            f['repeat_bases'] = attrs.get('data-chem-repeat-bases') == 'true'
            f['terminus'] = attrs.get('data-chem-terminus')
        if tag=='g' and group is not None:
            f['routed_strand']={'group':group,'chunks':[],'drawn':'fold-strand' in classes}
        if classes & {'fold-base','chem-routed-base','chem-routed-strand'}:
            strand=next((frame['routed_strand'] for frame in reversed(self.stack)
                         if 'routed_strand' in frame),None)
            if strand is not None:
                if 'chem-routed-strand' in classes:
                    strand['drawn'] |= group is not None
                    if group is not None and 'chem-hairpin-cap' in classes:
                        strand['hairpin'] = True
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
                    frame['text'].append('?')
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
            if 'svg' in frame:
                # The primer row can follow its template in the SVG.
                for group in frame['svg']['groups']:
                    contacts = group.pop('visible_contacts', ())
                    for strand in group.pop('pending_repeats', ()):
                        first_read = len(group['repeat_reads'])
                        _record_repeat(strand, contacts)
                        if strand['repeat_ranges'] is not None and None in group['repeat_reads'][first_read:]:
                            group['invalid_repeat_declaration'] = True
            if 'reaction' in frame:frame['reaction']['label']=' '.join(text.split())
            if text and 'prose_at' in frame:
                self.visible_prose_blocks.append((frame['prose_at'], ' '.join(text.split())))
            if frame.get('condition_candidate') and CONDITION_CUE.search(text):
                self.visible_diagram_condition_text.append(' '.join(text.split()))
            if 'bases' in frame:
                # A literal adapter alongside N/X insert placeholders still counts.
                # Descriptive role tokens and tooltip lengths never become bases.
                row=frame['bases']
                if frame['repeat_bases']:
                    if frame['hidden']:
                        row['hidden_repeat_bases'] = True
                    elif not re.fullmatch(r"[ACGTUNRYSWKMBDHVX]+", text, re.I):
                        row['repeat_chunks'].append('!' * len(text))
                    elif 'chem-placeholder' in frame['classes']:
                        row['repeat_chunks'].append('?' * len(text))
                    else:
                        row['repeat_chunks'].append(re.sub('[^ACGTUacgtu]', '?', text))
                if 'chem-placeholder' in frame['classes']:
                    row['chunks'].append(TERMINUS_MARKS.get(frame.get('terminus'), '?'))
                    continue
                if re.fullmatch('[ACGTUNRYSWKMBDHVXacgtunryswkmbdhvx]+',text):
                    row['group']['fixed_bases']+=sum(c in 'ACGTUacgtu' for c in text)
                visible_text=''.join(frame['text'])
                if re.fullmatch('[ACGTUNRYSWKMBDHVXacgtunryswkmbdhvx? ]+',visible_text):
                    row['chunks'].append(visible_text)
                else:
                    row['chunks'].append(' ')
            if 'fold_bases' in frame and 'chem-placeholder' not in frame['classes']:
                frame['fold_bases']['fixed_bases']+=sum(c in 'ACGTUacgtu' for c in text)
            if 'routed_base' in frame:
                strand=frame['routed_base']
                strand['chunks'].append(text if len(text)==1
                                        and 'chem-placeholder' not in frame['classes'] else '?')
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


def _same_library_ends(readout, produced, *, require_full_readout=False):
    """Compare termini in either strand orientation, with optional readout coverage."""
    reverse = tuple(end.translate(_DNA_COMPLEMENT)[::-1] for end in reversed(produced))
    prefix, suffix = readout
    for left, right in (produced, reverse):
        if require_full_readout:
            if left.startswith(prefix) and right.endswith(suffix):
                return True
            continue
        prefix_nt = min(len(prefix), len(left))
        suffix_nt = min(len(suffix), len(right))
        if prefix[:prefix_nt] == left[:prefix_nt] and suffix[-suffix_nt:] == right[-suffix_nt:]:
            return True
    return False


def _closed_hairpin_pair(group):
    hairpins = group['hairpins']
    if len(hairpins) == 2 and all(end is not None for end in hairpins):
        return tuple(hairpins)
    return ()


def _same_hairpin_pair(readout, produced, *, require_full_readout=False):
    return any(all(_same_library_ends(a, b, require_full_readout=require_full_readout)
                   for a, b in zip(readout, pair, strict=True))
               for pair in (produced, produced[::-1]))


def _checks_linear_ends(group) -> bool:
    return bool(group['template_ends']) or not (
        group['closed_hairpin_view'] or group['closed_circle_view'] or group['repeat_template_view'])


def sequencing_end_problems(text: str) -> list[str]:
    """Compare linear ends, closures or internal repeat reads with the retained product."""
    from readout_order import output_view_spans

    presentation = Presentation()
    presentation.feed(text)
    presentation.close()
    route_ends = set()
    route_hairpins = set()
    route_circles = set()
    route_repeats = set()
    incomplete_template = False
    incomplete_endpoints = []
    sequenced_endpoints = []
    closed_route = False
    circular_route = False
    repeat_route = []
    route_dinucleotides = set()
    for _, diagram in presentation.open_workflows():
        if diagram['sequencing_endpoint'] == 'false':
            continue
        sequenced = diagram['sequencing_endpoint'] == 'true'
        final = next(group for group in reversed(diagram['groups']) if group['label'])
        if sequenced:
            sequenced_endpoints.append(final)
        if final['closed_hairpin_view']:
            closed_route = True
            if ends := _closed_hairpin_pair(final):
                route_hairpins.add(ends)
            elif sequenced:
                incomplete_endpoints.append("a visible sequencing endpoint lacks two resolved hairpin junctions")
        if final['closed_circle_view']:
            circular_route = True
            route_circles.update(seam for seam in final['circles'] if seam is not None)
            if sequenced and (not final['circles'] or None in final['circles']):
                incomplete_endpoints.append("a visible sequencing endpoint lacks a resolved circular ligation seam")
        if final['repeat_template_view']:
            route_repeats.update(final['repeat_templates'])
            dinucleotides = final['repeat_dinucleotide_reads']
            route_dinucleotides.update(dinucleotides)
            reads = final['repeat_reads'] + dinucleotides
            repeat_route.append(bool(reads) and None not in reads)
        if _checks_linear_ends(final):
            if templates := final['template_ends']:
                incomplete_template |= any(ends is None for ends in templates)
                route_ends.update(ends for ends in templates if ends is not None)
                if sequenced and None in templates:
                    incomplete_endpoints.append("the sequenced strand needs known 5′ and 3′ ends")
            else:
                route_ends.update(final['ends'])
                if sequenced and not final['ends']:
                    incomplete_endpoints.append("a visible sequencing endpoint lacks known 5′ and 3′ ends")

    spans = output_view_spans(text)
    line_offsets = [0, *(match.end() for match in re.finditer(r"\n", text))]
    readout_diagrams = []
    for diagram in presentation.diagrams:
        if (diagram['hidden'] or diagram['reference'] or diagram['workflow']
                or not any(group['strands'] for group in diagram['groups'])):
            continue
        line, column = diagram['position']
        offset = line_offsets[line - 1] + column
        if any(start <= offset < end for start, end in spans):
            readout_diagrams.append(diagram)

    if not readout_diagrams:
        if incomplete_template:
            return ["the sequenced strand needs known 5′ and 3′ ends"]
        if incomplete_endpoints:
            return list(dict.fromkeys(incomplete_endpoints))
        if repeat_route:
            return ([] if all(repeat_route) else
                    ["the repeat template needs source-supported read boundaries within the repeat"])
        if route_ends or route_hairpins or route_circles:
            return []
        if circular_route:
            return ["no visible final library has a resolved circular ligation seam"]
        if closed_route:
            return ["no visible final library has two resolved hairpin junctions"]
        return ["no visible final library has known 5′ and 3′ ends"]

    problems = []
    readout_ends = set()
    readout_hairpins = set()
    readout_circles = set()
    readout_repeat_reads = set()
    readout_dinucleotides = set()
    for diagram in readout_diagrams:
        group = diagram['groups'][0]
        shown = group['ends']
        label = diagram['caption'] or "Sequencing readout"
        if group['closed_hairpin_view']:
            hairpins = _closed_hairpin_pair(group)
            if not hairpins:
                problems.append(f"{label}: closed template has unresolved hairpin junction sequence")
            elif not any(_same_hairpin_pair(hairpins, produced, require_full_readout=True)
                         for produced in route_hairpins):
                problems.append(f"{label}: no visible production output supports both hairpin junctions")
            else:
                readout_hairpins.add(hairpins)
        if group['closed_circle_view']:
            circles = group['circles']
            if not circles or any(seam is None for seam in circles):
                problems.append(f"{label}: circular template has unresolved sequence at the ligation seam")
            elif any(not any(_same_library_ends(seam, produced, require_full_readout=True)
                             for produced in route_circles)
                     for seam in circles):
                problems.append(f"{label}: no visible production output supports the circular ligation seam")
            else:
                readout_circles.update(circles)
        if group['repeat_template_view']:
            reads = group['repeat_reads']
            dinucleotides = group['repeat_dinucleotide_reads']
            if not (reads or dinucleotides) or None in reads + dinucleotides:
                problems.append(f"{label}: the repeat template needs source-supported read boundaries within the repeat")
            elif (any(not any(read.extent in produced[1:-1] for produced in route_repeats) for read in reads)
                  or not route_dinucleotides.issuperset(dinucleotides)):
                problems.append(f"{label}: no visible repeat product supports the internal read boundaries")
            else:
                readout_repeat_reads.update(reads)
                readout_dinucleotides.update(dinucleotides)
        if _checks_linear_ends(group):
            if templates := group['template_ends']:
                if any(ends is None for ends in templates):
                    problems.append(f"{label}: the sequenced strand needs known 5′ and 3′ ends")
                elif any(not any(_same_library_ends(ends, produced, require_full_readout=True)
                                 for produced in route_ends)
                         for ends in templates):
                    problems.append(f"{label}: no visible production output supports both readout ends")
                else:
                    readout_ends.update(templates)
            elif not shown:
                problems.append(f"{label}: no strand has known 5′ and 3′ ends")
            elif not any(_same_library_ends(readout, produced, require_full_readout=True)
                         for readout in shown for produced in route_ends):
                problems.append(f"{label}: no visible production output supports both readout ends")
            else:
                readout_ends.update(shown)
    if problems or incomplete_endpoints:
        return list(dict.fromkeys(problems or incomplete_endpoints))

    for endpoint in sequenced_endpoints:
        if endpoint['closed_hairpin_view']:
            ends = _closed_hairpin_pair(endpoint)
            if not any(_same_hairpin_pair(shown, ends) for shown in readout_hairpins):
                problems.append("a visible sequencing endpoint has no readout with matching hairpin junctions")
        if endpoint['closed_circle_view']:
            if any(not any(_same_library_ends(shown, seam) for shown in readout_circles)
                   for seam in endpoint['circles']):
                problems.append("a visible sequencing endpoint has no readout with a matching circular ligation seam")
        if endpoint['repeat_template_view']:
            dinucleotides = endpoint['repeat_dinucleotide_reads']
            declared_reads = {read for read in endpoint['repeat_reads'] if read is not None}
            templates_without_declaration = endpoint['repeat_templates_without_declaration']
            if (endpoint['invalid_repeat_declaration']
                    or not (declared_reads or dinucleotides or templates_without_declaration)
                    or not readout_repeat_reads.issuperset(declared_reads)
                    or not readout_dinucleotides.issuperset(dinucleotides)
                    or any(not any(read.extent in template[1:-1] for read in readout_repeat_reads)
                           for template in templates_without_declaration)):
                problems.append("a visible repeat endpoint lacks matching internal read boundaries")
        if _checks_linear_ends(endpoint):
            if templates := endpoint['template_ends']:
                matches = all(any(_same_library_ends(shown, ends) for shown in readout_ends)
                              for ends in templates)
            else:
                matches = any(_same_library_ends(shown, ends) for shown in readout_ends
                              for ends in endpoint['ends'])
            if not matches:
                problems.append("a visible sequencing endpoint has no readout with matching 5′ and 3′ ends")
    return list(dict.fromkeys(problems))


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
