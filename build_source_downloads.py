#!/usr/bin/env python3
"""Build the unlisted source-request page from the outstanding-document ledger."""
from collections import OrderedDict
import csv
from dataclasses import dataclass
import html
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'lib'))
from page import head

OUT = ROOT / 'source-downloads.html'
SEQUENCING_REVIEW_QUEUE = ROOT / 'catalogue/curation_rounds/2026-12-19-sequencing-library-ends.tsv'
URL = re.compile(r'https?://[^\s<>]+')


@dataclass(frozen=True)
class Request:
    number: int
    title: str
    directory: str
    links: tuple[tuple[str, str], ...]
    details: str
    recovered: bool
    withdrawn: bool = False


def parse_requests(text):
    starts = list(re.finditer(r'(?m)^(\d+)\.\s+(.+)$', text))
    requests = []
    for i, start in enumerate(starts):
        block = text[start.end():starts[i+1].start() if i+1 < len(starts) else len(text)]
        destination = re.search(r'(?m)^\s+Directory:\s*(\S+)\s*$', block)
        if destination is None:
            raise ValueError(f'request {start[1]} needs a Directory field')
        directory = destination[1]
        if not re.fullmatch(r'[A-Za-z0-9_+().-]+', directory) or directory in {'.', '..'}:
            raise ValueError(f'unsafe source directory: {directory}')
        lines = [line.strip() for line in block[:destination.start()].strip().splitlines()]
        disposition = [line.partition(':')[2].strip() for line in lines
                       if line.startswith('Disposition:')]
        if disposition not in ([], ['recovered'], ['withdrawn']):
            raise ValueError(f'request {start[1]} has an invalid Disposition field')
        lines = [line for line in lines if not line.startswith('Disposition:')]
        title = start[2].rstrip(':')
        # Preserve a wrapped title/revision before the first link label or URL.
        while lines and lines[0] and not URL.search(lines[0]) and not lines[0].endswith(':'):
            if re.match(r'(Status|Needed|DOI|PDF|Published original):', lines[0]):
                break
            title += ' ' + lines.pop(0)
        links = OrderedDict()
        previous = ''
        for line in lines:
            for match in URL.finditer(line):
                url = match[0]
                prefix = line[:match.start()].strip().rstrip(':')
                label = prefix or (previous.rstrip(':') if previous.endswith(':') else '')
                if not label:
                    parsed = urlsplit(url)
                    label = 'DOI' if parsed.netloc.lower() == 'doi.org' else 'PDF' if parsed.path.lower().endswith('.pdf') else parsed.netloc
                links.setdefault(url, label)
            previous = line
        if not links:
            raise ValueError(f'request {start[1]} needs at least one source URL')
        requests.append(Request(int(start[1]), title, directory,
                                tuple(links.items()), '\n'.join(lines), disposition == ['recovered'],
                                disposition == ['withdrawn']))
    if len({r.number for r in requests}) != len(requests):
        raise ValueError('request numbers must be unique')
    return tuple(requests)


def render_page(text, flagged_protocols=()):
    requests = parse_requests(text)
    outstanding = [request for request in requests if not (request.recovered or request.withdrawn)]
    withdrawn = [request for request in requests if request.withdrawn]
    recovered = [request for request in requests if request.recovered]
    flagged = [request for request in outstanding if request.directory in flagged_protocols]
    parts = ['<!doctype html><html lang="en"><head>',
             '<meta name="robots" content="noindex,nofollow">',
             head('Source downloads · NGS 101', home='index.html', include_header=False),
             '<style>.source-links{display:flex;flex-wrap:wrap;gap:8px 16px;list-style:none;padding:0}'
             '.source-details{white-space:pre-line;overflow-wrap:anywhere}'
             '.source-request{border-top:1px solid var(--rule);padding:16px 0}'
             '.source-directory{color:var(--ink-muted);overflow-wrap:anywhere}</style>',
             '</head><body><main class="wrap"><h1>Source downloads</h1>',
             '<p>Download the specified published version or manual revision.</p>']
    if flagged:
        parts.append('<nav id="sequencing-boundary-requests" aria-labelledby="sequencing-boundary-title">')
        parts.append(f'<h2 id="sequencing-boundary-title">Flagged sequencing diagrams ({len(flagged)})</h2>')
        parts.append('<ul>')
        for request in flagged:
            parts.append(f'<li><a href="#request-{request.number}">{html.escape(request.title)}</a></li>')
        parts.extend(('</ul>', '</nav>'))
    if outstanding:
        directories = {request.directory for request in outstanding}
        parts.append(f'<p>{len(outstanding)} outstanding requests · {len(directories)} protocols</p>')
        parts.extend(render_requests(outstanding))
    else:
        parts.append('<p>No outstanding document requests.</p>')
    if recovered:
        parts.append(f'<details><summary>Recovered originals ({len(recovered)})</summary>')
        parts.extend(render_requests(recovered))
        parts.append('</details>')
    if withdrawn:
        parts.append(f'<details><summary>Withdrawn: standard chemistry documented elsewhere ({len(withdrawn)})</summary>')
        parts.extend(render_requests(withdrawn))
        parts.append('</details>')
    return '\n'.join([*parts, '</main></body></html>']) + '\n'


def render_requests(requests):
    groups = OrderedDict()
    for request in requests:
        groups.setdefault(request.directory, []).append(request)
    for directory, group in groups.items():
        for request in group:
            links = ''.join(f'<li><a href="{html.escape(url, quote=True)}">{html.escape(label)}</a></li>'
                            for url, label in request.links)
            yield (f'<section class="source-request" id="request-{request.number}">'
                   f'<h2>{html.escape(request.title)}</h2>'
                   f'<p class="source-directory">Source folder: <code>{html.escape(directory)}</code></p>'
                   f'<ul class="source-links">{links}</ul>'
                   '<details><summary>Request details</summary>'
                   f'<p class="source-details">{html.escape(request.details)}</p></details></section>')


def main():
    with SEQUENCING_REVIEW_QUEUE.open(encoding='utf-8', newline='') as queue:
        flagged_protocols = {row['protocol'] for row in csv.DictReader(queue, delimiter='\t')
                             if row['status'] == 'queued'}
    requests = (ROOT / 'geturl.txt').read_text(encoding='utf-8')
    OUT.write_text(render_page(requests, flagged_protocols), encoding='utf-8')
    print(OUT.name)


if __name__ == '__main__':
    main()
