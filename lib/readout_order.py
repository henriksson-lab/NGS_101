"""Keep sequencing output views after the diagrams that produce their libraries."""

from __future__ import annotations

import html
import re
from dataclasses import dataclass

REACTION_LABEL = 'class="chem-reaction-label"'
DECLARED_READ_CONTENT = 'data-read-content="declared"'
_READOUT_ID = re.compile(r'(?:^|\s)id\s*=\s*["\']sequencing-readout["\']')
_DETAIL_ATTRIBUTES = re.compile(r"""[^\s=<>]+(?:\s*=\s*(?:"[^"]*"|'[^']*'|[^\s>]+))?""")
_TAG = re.compile(
    r"<!--.*?-->|<(?P<opaque>script|style)\b[^>]*>.*?</(?P=opaque)\s*>"
    r"|<h2\b(?P<heading_attrs>[^>]*)>(?P<heading>.*?)</h2\s*>"
    r"|<(?P<close>/)?(?P<block>main|div|section|details|figure|body)\b(?P<attrs>[^>]*)>",
    re.IGNORECASE | re.DOTALL,
)
_READOUT_HEADING = re.compile(
    r"^(?:sequencing(?:$| (?:readout|entry|primers?|run)\b)|"
    r"read(?:\s*\d+)? (?:layout|content)\b|(?:.*\b)?readout\b|"
    r"deposited read lengths\b|.*\bprimer (?:positions|sites)\b)",
    re.IGNORECASE,
)
_LIBRARY_HEADING = re.compile(r"\blibrar(?:y|ies)\s*(?:$|[:·—(])", re.IGNORECASE)
_PREPARATION_HEADING = re.compile(
    r"^(?:from|how|build|prepare|make|recover|enrich|select|finish|generate|"
    r"link|capture|assemble|copy|index|amplify|ligate|digest|fragment|input|starting|precursor)\b",
    re.IGNORECASE,
)


@dataclass
class _Container:
    tag: str
    start: int
    declared: bool = False
    closed: bool = False
    heading: tuple[int, str, bool] | None = None


@dataclass(frozen=True)
class _View:
    start: int
    end: int
    label: str


def _output_views(markup: str) -> list[_View]:
    """Recognize declared sections and the old heading-based output blocks."""
    containers = [_Container("", 0)]
    views: list[_View] = []

    def end_heading(container: _Container, end: int) -> None:
        if container.heading is None:
            return
        start, label, declared = container.heading
        container.heading = None
        section = markup[start:end]
        if container.closed and DECLARED_READ_CONTENT not in section:
            return
        if REACTION_LABEL in section:
            if declared:
                raise ValueError(f"{label}: mark off the sequencing view from its reaction workflow")
            return
        if declared or (
            not _PREPARATION_HEADING.match(label)
            and (_READOUT_HEADING.match(label)
                 or DECLARED_READ_CONTENT in section
                 or (_LIBRARY_HEADING.search(label) and "<figure" in section))
        ):
            views.append(_View(start, end, label))

    for token in _TAG.finditer(markup):
        if token["heading"] is not None:
            container = containers[-1]
            end_heading(container, token.start())
            label = html.unescape(re.sub(r"<[^>]*>", "", token["heading"])).strip()
            container.heading = (
                token.start(), label, bool(_READOUT_ID.search(token["heading_attrs"])),
            )
        elif token["block"]:
            name = token["block"].lower()
            if token["close"]:
                if containers[-1].tag != name:
                    continue
                container = containers.pop()
                end_heading(container, token.start())
                section = markup[container.start:token.start()]
                if container.declared and (not container.closed or DECLARED_READ_CONTENT in section):
                    if REACTION_LABEL in section:
                        raise ValueError("the declared sequencing readout contains a reaction workflow")
                    views.append(_View(container.start, token.end(), "Sequencing readout"))
            else:
                attrs = token["attrs"]
                closed = containers[-1].closed or (
                    name == "details" and not any(
                        attr.partition("=")[0].strip().casefold() == "open"
                        for attr in _DETAIL_ATTRIBUTES.findall(attrs)
                    )
                )
                containers.append(_Container(
                    name, token.start(),
                    declared=name == "section" and bool(_READOUT_ID.search(attrs)),
                    closed=closed,
                ))

    for container in containers:
        end_heading(container, len(markup))

    # A declared group can contain several library headings. Move the group once.
    outer = []
    for view in sorted(views, key=lambda span: (span.start, -span.end)):
        if not outer or view.start >= outer[-1].end:
            outer.append(view)
    return outer


def put_output_views_after_reactions(markup: str) -> str:
    """Move complete legacy readout sections, keeping each library's evidence together."""
    last_reaction = markup.rfind(REACTION_LABEL)
    if last_reaction < 0:
        return markup
    early = [view for view in _output_views(markup) if view.start < last_reaction]
    if not early:
        return markup

    chunks, readouts = [], []
    cursor = 0
    for view in early:
        chunks.append(markup[cursor:view.start])
        readouts.append(markup[view.start:view.end].strip())
        cursor = view.end
    chunks.append(markup[cursor:])
    page = "".join(chunks)
    closing = page.rfind("</body>")
    placement = closing if closing >= 0 else len(page)
    group = '<div class="wrap">\n' + "\n".join(readouts) + "\n</div>\n"
    return page[:placement] + group + page[placement:]


def early_output_views(markup: str) -> tuple[str, ...]:
    """Find output view headings that still precede a molecular reaction."""
    last_reaction = markup.rfind(REACTION_LABEL)
    return tuple(view.label for view in _output_views(markup) if view.start < last_reaction)


def output_view_spans(markup: str) -> tuple[tuple[int, int], ...]:
    """Offsets of the declared and legacy sequencing-output views."""
    return tuple((view.start, view.end) for view in _output_views(markup))
