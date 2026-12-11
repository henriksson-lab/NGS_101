#!/usr/bin/env python3
"""Rank protocol pages needing a step-by-step molecular presentation review.

Read generated HTML, without executing protocol modules or fetching sources.
Run build_site.py first for a complete current snapshot. Scores prioritize
inspection, never certify scientific accuracy, completeness or source absence.
"""
import argparse
import csv
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'lib')]
import build_index
from presentation_audit import measure,priority

FINISHED={'documented','construct','assay'}
COLUMNS=('score','protocol','dir','catalogue_status','page_status','page','model_level',
    'visible_steps','visible_molecular_steps','visible_sequence_steps','visible_sequence_gate',
    'visible_contiguous_sequence_steps','visible_longest_sequence','hidden_steps',
    'visible_strand_states','visible_sequence_states','visible_words','legacy_panels',
    'visible_readout_heading','visible_steps_before_readout','visible_readout_link',
    'visible_material_outcomes','visible_reaction_note_lists','visible_supplementary_headings',
    'visible_workflows','visible_workflow_captions','visible_interleaved_prose','split_graph_flows',
    'visible_workflow_routes','visible_untracked_workflows',
    'visible_diagram_condition_text','visible_condition_prose','visible_nextera_uncertainty',
    'visible_max_diagram_width','visible_max_strand_prefix_columns',
    'source_review_status','unread_relevant_sources','unavailable_relevant_sources','historical_disposition','reasons')


def review_flags(data):
    relevant=[s for s in data.get('source_checklist',[]) if s.get('relevance')=='relevant']
    unavailable=sum(s.get('availability')=='unavailable' for s in relevant)
    status=data.get('status','unreviewed')
    return {'source_review_status':status,
            'unread_relevant_sources':sum(s.get('availability')!='read' for s in relevant),
            'unavailable_relevant_sources':unavailable,
            'source_blocked':status=='blocked' or unavailable>0}


def inspect(record,*,site=None):
    name=record['dir']
    row={'dir':name,'protocol':record['protocol'],'catalogue_status':record['status']}
    review=ROOT/'catalogue/source_reviews'/ (name+'.json')
    row.update(review_flags(json.loads(review.read_text()) if review.exists() else {}))
    try:page=build_index.diagram_out(name)
    except (ValueError,SyntaxError) as error:
        page=None;row['discovery_error']=str(error)
    path=(site/page.relative_to(ROOT)) if site and page else page
    row['page']=str(page.relative_to(ROOT)) if page else ''
    row['page_status']='built' if path and path.is_file() else 'unbuilt' if page else 'no_builder'
    text=path.read_text() if row['page_status']=='built' else ''
    row['html_sha256']=hashlib.sha256(text.encode()).hexdigest() if text else ''
    row.update(measure(text))
    row.update(priority(row))
    if row['page_status']!='built':
        row.update(score=100.0,score_components={'page_unavailable':100.0},
                   reasons=['generated schematic unavailable; build or inspect the entry before grading presentation'])
    return row


def first_view_order(row):
    secondary = bool(row['visible_material_outcomes'] or row['visible_reaction_note_lists']
                     or row['visible_supplementary_headings'])
    depth = row['visible_steps_before_readout']
    unlinked = not row['visible_readout_link']
    needs_readout_review = unlinked and (
        bool(depth) or (depth is None and row.get('catalogue_status') == 'documented'))
    return (row['page_status'] != 'built', not secondary, not needs_readout_review,
            -(depth or 0) if unlinked else 0,
            -row['visible_steps'], -row['score'], row['protocol'].casefold(), row['dir'])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('protocols',nargs='*',help='Exact catalogue directories; default: all published finished schematics')
    p.add_argument('--include-unfinished',action='store_true',help='Also inventory notes/draft entries; missing pages are a separate build queue')
    p.add_argument('--exclude-source-blocked',action='store_true',help='Exclude blocked reviews or explicitly unavailable relevant originals; ordinary unread sources stay reported')
    queue = p.add_mutually_exclusive_group()
    queue.add_argument('--first-view', action='store_true',
                       help='Rank open secondary material and late or unrecognized readouts without an early link')
    queue.add_argument('--flow', action='store_true',
                       help='Find multiple open workflows and possible condition or prose interruptions')
    queue.add_argument('--restoration-queue',action='store_true',help='Rank disabled published entries by locally rendered sequence and recorded source blockers')
    p.add_argument('--built-only',action='store_true',help='Exclude missing pages from the presentation ranking')
    p.add_argument('--site',type=Path,help='Read pages from an assembled site directory instead of sibling build outputs')
    p.add_argument('--format',choices=['table','tsv','json'],default='table')
    p.add_argument('--limit',type=int,default=None,help='Default: 30 rows for table, all rows for TSV/JSON; 0 means all')
    p.add_argument('--output',type=Path,help='Write report to this path; no files changed by default')
    a=p.parse_args(argv)
    if a.limit is not None and a.limit<0:p.error('--limit must be nonnegative')
    if a.site is not None and not a.site.is_dir():p.error('--site must be an existing assembled-site directory')
    records=list(build_index.cat.ours());known={r['dir']:r for r in records}
    unknown=set(a.protocols)-known.keys()
    if unknown:p.error('Unknown protocol directories: '+', '.join(sorted(unknown)))
    if a.restoration_queue:
        if a.site is not None:
            p.error('--restoration-queue reads private previews from the checkout')
        records = [known[n] for n in a.protocols] if a.protocols else records
        selected = [r for r in records if r['section'] == 'published' and r['status'] == 'disabled']
    else:
        selected=[known[n] for n in a.protocols] if a.protocols else [r for r in records if r['section']=='published' and (a.include_unfinished or r['status'] in FINISHED)]
    historical={}
    with (ROOT/'catalogue/molecular_state_audit.tsv').open() as handle:
        historical={r['slug']:r for r in csv.DictReader(handle,delimiter='\t')}
    rows=[]
    for record in selected:
        row=inspect(record,site=a.site)
        row['historical_disposition']=historical.get(row['dir'],{}).get('disposition','')
        row['historical_finding']=historical.get(row['dir'],{}).get('finding','')
        if a.built_only and row['page_status']!='built':continue
        if a.exclude_source_blocked and row['source_blocked']:continue
        rows.append(row)
    screened = len(rows)
    if a.restoration_queue:
        rows.sort(key=lambda r: (
            r['page_status'] != 'built', not r['visible_sequence_gate'],
            r['source_blocked'], r['source_review_status'] == 'unreviewed',
            r['unread_relevant_sources'], r['protocol'].casefold(), r['dir']))
    elif a.flow:
        rows = [r for r in rows if r['page_status'] != 'built'
                or r['visible_workflows'] > 1 or r['visible_interleaved_prose']
                or r['visible_diagram_condition_text'] or r['visible_condition_prose']
                or r['visible_reaction_note_lists'] or r['visible_nextera_uncertainty']
                or r['visible_supplementary_headings']]
        rows.sort(key=lambda r: (r['page_status'] == 'built', -len(r['split_graph_flows']),
                                not (r['visible_workflows'] > 1 and r['visible_untracked_workflows']),
                                -r['visible_workflows'],
                                -len(r['visible_diagram_condition_text']),
                                -len(r['visible_interleaved_prose']), r['dir']))
    elif a.first_view:
        rows.sort(key=first_view_order)
    else:
        rows.sort(key=lambda r:(-r['score'],r['protocol'].casefold(),r['dir']))
    total=len(rows);limit=(30 if a.format=='table' else 0) if a.limit is None else a.limit
    if limit:rows=rows[:limit]
    import io
    out=io.StringIO()
    if a.format=='json':
        json.dump({'schema_version':1,'generated_at':datetime.now(timezone.utc).isoformat(),
                   'scope':'Heuristic rendered-page review queue, not scientific validation or a human visual audit.',
                   'queue':('restoration' if a.restoration_queue else 'flow' if a.flow else
                            'first-view' if a.first_view else 'presentation'),
                   'input':'site:'+str(a.site) if a.site else 'sibling generated protocol HTML',
                   'screened_protocols':screened,'matching_protocols':total,'rows':rows},out,indent=2);out.write('\n')
    elif a.format=='tsv':
        writer=csv.DictWriter(out,fieldnames=COLUMNS,delimiter='\t',extrasaction='ignore',lineterminator='\n');writer.writeheader()
        for row in rows:writer.writerow({**row,
                'visible_supplementary_headings':'; '.join(row['visible_supplementary_headings']),
                'visible_workflow_captions':' | '.join(row['visible_workflow_captions']),
                'visible_workflow_routes':' | '.join(format_route(route) for route in row['visible_workflow_routes']),
                'visible_interleaved_prose':' | '.join(row['visible_interleaved_prose']),
                'split_graph_flows':' | '.join(f'{a} → {b}' for a, b in row['split_graph_flows']),
                'visible_condition_prose':' | '.join(row['visible_condition_prose']),
                'visible_diagram_condition_text':' | '.join(row['visible_diagram_condition_text']),
                'visible_nextera_uncertainty':' | '.join(row['visible_nextera_uncertainty']),
                'reasons':'; '.join(row['reasons'])})
    else:
        if a.restoration_queue:
            out.write('Restoration queue uses private previews and recorded source checks. Verify current graph and source coverage before promotion.\n')
            out.write(f'{len(rows)} of {total} disabled entries.\n\n')
        elif a.flow:
            out.write('Check material handoffs between open workflows, condition cues, and Nextera or Tn5 uncertainty.\n')
            out.write(f'{screened} screened, {total} flagged, {len(rows)} shown.\n\n')
        elif a.first_view:
            out.write('First-view queue puts open secondary material and late or unrecognized readouts without an early link first.\n')
            out.write(f'{len(rows)} of {total} entries.\n\n')
        else:
            out.write('Priority = review need (0–100), not a quality verdict. Rebuild pages before comparing changes.\n')
            out.write(f'{len(rows)} of {total} entries; larger score = earlier inspection.\n\n')
        for r in rows:
            if a.flow:
                out.write(f'{r["protocol"]} ({r["dir"]})\n')
                if r['page_status'] != 'built':
                    out.write(f'       {r["page_status"]}; workflow could not be screened\n')
                    continue
                out.write(f'       {r["visible_workflows"]} open workflows\n')
                for earlier, later in r['split_graph_flows']:
                    out.write(f'       Split graph lineage: {earlier} → {later}\n')
                if r['visible_workflows'] > 1:
                    for route in r['visible_workflow_routes']:
                        out.write(f'       {format_route(route)}\n')
                for field in ('visible_interleaved_prose', 'visible_condition_prose', 'visible_nextera_uncertainty',
                              'visible_diagram_condition_text', 'visible_supplementary_headings'):
                    for item in r[field]:
                        out.write(f'       {item}\n')
                if r['visible_reaction_note_lists']:
                    out.write(f'       {r["visible_reaction_note_lists"]} open condition lists\n')
                continue
            if a.restoration_queue:
                gate = ('passes' if r['visible_sequence_gate'] else 'fails') if r['page_status'] == 'built' else 'unchecked'
                out.write(f'{r["protocol"]}  [{r["dir"]}]\n')
                out.write(f'       {r["page_status"]}; sequence gate {gate}; '
                          f'{r["source_review_status"]} source review; '
                          f'{r["unread_relevant_sources"]} relevant originals unread, '
                          f'of which {r["unavailable_relevant_sources"]} unavailable\n')
                continue
            out.write(f'{r["score"]:5.1f}  {r["protocol"]}  [{r["page_status"]}; model {r["model_level"]}]\n')
            out.write(f'       steps {r["visible_steps"]} visible / {r["hidden_steps"]} hidden; '
                      f'{r["visible_sequence_steps"]} sequence-bearing, '
                      f'{r["visible_contiguous_sequence_steps"]} with six consecutive known bases; '
                      f'longest sequence {r["visible_longest_sequence"]} bases; '
                      f'{r["visible_words"]} prose words\n')
            out.write('       '+('; '.join(r['reasons']) or 'No weighted flags; still requires visual/source review.')+'\n')
            if r['visible_readout_heading']:
                out.write(f'       {r["visible_steps_before_readout"]} visible reaction labels before '
                          f'“{r["visible_readout_heading"]}”\n')
            if r['visible_readout_link']:
                out.write(f'       Early readout link to {r["visible_readout_link"]}\n')
    if a.output:
        a.output.write_text(out.getvalue());print(f'Wrote {len(rows)} of {total} entries to {a.output}')
    else:print(out.getvalue(),end='')


def format_route(route):
    if route['end'] is None:
        return f"{route['caption']} (graph identity unavailable)"
    return f"{route['caption']} ({route['start'] or 'start unavailable'} → {route['end']})"


if __name__=='__main__':main()
