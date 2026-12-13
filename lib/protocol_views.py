"""Render graph-targeted explanations; chemistry validation stays independent."""
from __future__ import annotations

import html
from dataclasses import dataclass
from typing import Iterable

from chemdraw import Construct, MolecularState, Row, Scene, Segment, oligo, panel, protocol_graph_panels
from page import caveat, info, table
import seqprimers as sp
from protocol_graph import (AnnotationSlot, DetailStyle, DetailView, Highlight, ProtocolGraph,
                            SourceDiscrepancy)


@dataclass(frozen=True)
class OligoEntry:
    name: str
    segments: tuple[Segment, ...]
    mods: str = ""


@dataclass(frozen=True)
class OligoSection:
    title: str
    entries: tuple[OligoEntry, ...]
    note_html: str = ""
    multiline: bool = False

    def render(self) -> str:
        if not self.entries:
            raise ValueError("oligo section needs at least one entry")
        sep = "\n" if self.multiline else ""
        opening = f"<h2>{html.escape(self.title)}</h2>" + ("\n<seq>\n" if self.multiline else "<seq>")
        closing = "\n</seq>\n" if self.multiline else "</seq>"
        body = sep.join(oligo(item.name, item.segments, mods=item.mods)
                        for item in self.entries)
        return opening + body + closing + (info(self.note_html) if self.note_html else "")


@dataclass(frozen=True)
class WorkflowSection:
    title: str
    cls: str = "long"
    paths: tuple[tuple[str, tuple[str, ...]], ...] | None = None
    first_view: tuple[tuple[str, str], ...] = ()

    def render(self, graph: ProtocolGraph) -> str:
        return f"<h2>{html.escape(self.title)}</h2>\n" + protocol_graph_panels(
            graph, cls=self.cls, paths=self.paths, first_view=self.first_view)


def _sequencing_plan(graph: ProtocolGraph, terminal: str):
    if terminal not in graph.sequencing:
        raise ValueError(f"page readout has no sequencing plan for {terminal!r}")
    return graph.sequencing[terminal]


@dataclass(frozen=True)
class PrimerBindingSection:
    """Display primer landing and computed reads from an exact graph plan."""

    terminal: str
    title: str
    heading: str
    intro_html: str = ""
    after_html: str = ""
    show_read_content: bool = True

    def render(self, graph: ProtocolGraph) -> str:
        plan = _sequencing_plan(graph, self.terminal)
        if plan.library is None or not plan.primers:
            raise ValueError("primer binding view needs exact graph sequencing geometry")
        return (f'<h2 id="seq-primers">{html.escape(self.title)}</h2>\n'
                + (info(self.intro_html) if self.intro_html else "")
                + sp.section(plan.library, plan.primers, heading=self.heading,
                             required_roles=plan.required_roles,
                             read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                             show_read_content=self.show_read_content,
                             unplaced_reads=plan.unplaced_reads,
                             acquisition_unspecified=plan.acquisition_unspecified,
                             unassigned_roles=plan.unassigned_roles,
                             read_length_basis=plan.read_length_basis)
                + sequencing_limitation(plan)
                + self.after_html)


def sequencing_limitation(plan, label: str = "") -> str:
    """Render a sequencing plan's declared limitation, or nothing when it has none."""
    text = (getattr(plan, "limitation", "") or "").strip()
    if not text:
        return ""
    title = "Sequencing limitation" + (f" — {html.escape(label)}" if label else "")
    return info(f"<strong>{title}.</strong> {html.escape(text)}")


def deposited_read_layouts(plan, label: str = "") -> str:
    """Render archive lengths independently of the sequencing cycle recipe."""
    if not plan.deposited_reads:
        return ""
    rows = [
        (f'<a href="{html.escape(layout.source_url, quote=True)}">{html.escape(layout.accession)}</a>',
         html.escape(role), str(length))
        for layout in plan.deposited_reads
        for role, length in layout.reads
    ]
    title = "Deposited read lengths" + (f" — {html.escape(label)}" if label else "")
    return f"<h2>{title}</h2>" + table(("Run", "Read", "Bases"), rows)


@dataclass(frozen=True)
class PlanLimitationSection:
    """Show the limitation recorded on one terminal's graph sequencing plan."""

    terminal: str
    label: str = ""

    def render(self, graph: ProtocolGraph) -> str:
        plan = _sequencing_plan(graph, self.terminal)
        if not plan.limitation.strip():
            raise ValueError(f"sequencing plan for {self.terminal!r} records no limitation")
        return sequencing_limitation(plan, self.label)


@dataclass(frozen=True)
class SourceRead:
    """One source-declared read; display cycles may include dark-cycle recipes."""

    role: str
    cycles: int | str | None
    content: str
    use: str

    def spec(self):
        return sp.read_spec(self.role, self.cycles, self.content, self.use)


@dataclass(frozen=True)
class SequencingReadout:
    """Render one terminal library and its displayed primer sites from the same plan."""

    terminal: str
    note: str = ""
    caption: str = "Final library and sequencing primers"
    reads: tuple[SourceRead, ...] = ()
    label_segments: bool = True
    after_html: str = ""

    def render(self, graph: ProtocolGraph) -> str:
        return ('<section id="sequencing-readout" class="sequencing-run">\n'
                '<h2>Sequencing readout</h2>\n'
                + self.render_library(graph) + '\n</section>')

    def render_library(self, graph: ProtocolGraph) -> str:
        """Render a library inside a page's shared, possibly multimodal readout."""
        plan = _sequencing_plan(graph, self.terminal)
        if self.reads and tuple(read.role for read in self.reads) != plan.acquired_roles:
            raise ValueError("source read rows disagree with graph sequencing roles")
        body = []
        if self.note:
            body.append(info(html.escape(self.note)))
        if plan.primers:
            roles = plan.required_roles
            labels = {p.role: f"{p.role} (candidate)" for p in plan.primers
                      if plan.acquisition_unspecified or p.role not in roles
                      or p.role in plan.unassigned_roles}
            body.append(sp.diagram(plan.library, plan.primers, caption=self.caption,
                                   short_labels=True, label_segments=self.label_segments,
                                   role_labels=labels))
        elif graph.materials[self.terminal].state is not None:
            body.append(_detail_panel(graph.materials[self.terminal].state, self.caption))
        if self.reads:
            body.append(sp.read_spec_table([read.spec() for read in self.reads],
                                           "Read layout declared from the protocol sources."))
        elif plan.primers:
            body.append(sp.read_content_table(
                plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                plan.acquired_roles, unplaced_reads=plan.unplaced_reads,
                acquisition_unspecified=plan.acquisition_unspecified,
                unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis))
        elif plan.unplaced_reads:
            body.append(sp.read_spec_table(plan.unplaced_reads))
        else:
            raise ValueError("sequencing readout needs primer geometry or source-declared reads")
        if plan.limitation:
            body.append(sequencing_limitation(plan))
        if plan.deposited_reads:
            body.append(deposited_read_layouts(plan))
        body.append(self.after_html)
        if plan.primers:
            body.extend(('<details><summary>Sequencing primer orders and binding sites</summary>',
                         sp.section(
                             plan.library, plan.primers, heading="",
                             required_roles=plan.required_roles,
                             read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                             show_read_content=False, show_diagram=False,
                             unplaced_reads=plan.unplaced_reads,
                             acquisition_unspecified=plan.acquisition_unspecified,
                             unassigned_roles=plan.unassigned_roles,
                             read_length_basis=plan.read_length_basis),
                         '</details>'))
        return "\n".join(body)


@dataclass(frozen=True)
class OffsetPrimerSection:
    """Display a repeated-template primer series without claiming unique read sites."""

    terminal: str
    primers: tuple[tuple[str, str], ...]
    intro: str
    read_content: str
    note: str

    def render(self, graph: ProtocolGraph) -> str:
        plan = _sequencing_plan(graph, self.terminal)
        if not plan.limitation or plan.acquired_roles != ("Sequencing output",):
            raise ValueError("offset-primer view needs a limited sequencing-output plan")
        if not self.primers or any(not name or not sequence for name, sequence in self.primers):
            raise ValueError("offset-primer view needs named primer sequences")
        first = self.primers[0][1]
        if any(sequence != first[offset:] for offset, (_, sequence) in
               enumerate(self.primers)):
            raise ValueError("offset-primer sequences must be successive 5-prime truncations")
        rows = [(name, f"5′-p {sequence}-3′", len(sequence))
                for name, sequence in self.primers]
        return (info(self.intro) + "\n"
                + table(("Primer", "Sequence", "Length"), rows, scroll=False) + "\n"
                + sp.read_spec_table([
                    sp.read_spec("Sequencing output", None, self.read_content, "include")],
                    self.note) + "\n")


def _detail_panel(state, caption: str) -> str:
    if isinstance(state, Construct):
        unknown = tuple(segment.name + "'" for segment in state
                        if segment.is_role_token())
        rows = Scene.duplex(list(state), label=state.name,
                            unpaired=unknown).rows()
    elif isinstance(state, MolecularState):
        rows = state.rows
    elif callable(getattr(state, "rows", None)):
        rows = state.rows()
    elif isinstance(state, (tuple, list)) and all(isinstance(row, Row) for row in state):
        rows = state
    else:
        raise TypeError(f"unsupported graph detail state {type(state).__name__}")
    return panel(rows, cls="long", caption=caption)


def render_annotations(graph: ProtocolGraph, slot: AnnotationSlot, *,
                       collapse_detail_views: bool = False) -> str:
    """Render each annotation once in declaration order at its declared page slot."""
    if not isinstance(slot, AnnotationSlot):
        raise ValueError("unknown annotation slot")
    rendered = []
    for annotation in graph.annotations:
        if annotation.slot is not slot:
            continue
        target = html.escape(annotation.target, quote=True)
        title = html.escape(annotation.title)
        if isinstance(annotation, Highlight):
            body = info(f"<strong>{title}.</strong> {html.escape(annotation.explanation)}")
        elif isinstance(annotation, SourceDiscrepancy):
            claims = " ".join(
                f"<li><strong>{html.escape(claim.location)}:</strong> "
                f"{html.escape(claim.claim)}</li>" for claim in annotation.claims)
            body = caveat(
                f"<strong>{title}.</strong><ul>{claims}</ul>"
                f"<p><strong>Modelled:</strong> {html.escape(annotation.model_choice)} "
                f"<strong>Evidence:</strong> {html.escape(annotation.evidence)} "
                f"<strong>Remaining uncertainty:</strong> "
                f"{html.escape(annotation.uncertainty)}</p>")
        else:
            assert isinstance(annotation, DetailView)
            state = annotation.state
            if state is None:
                state = graph.materials[annotation.target].state
            if annotation.style is DetailStyle.FOLDED:
                body = state.folded_panel(annotation.caption)
            else:
                body = _detail_panel(state, annotation.caption)
            if collapse_detail_views:
                body = f"<details><summary>{title}</summary>{body}</details>"
            else:
                body = f"<h2>{title}</h2>\n{body}"
        rendered.append(f'<section data-graph-target="{target}">{body}</section>')
    return "\n".join(rendered)


@dataclass(frozen=True)
class HandoffSection:
    """Place source-owned material links at a deliberate point in a dense page."""
    def render(self,graph):return handoff_section(graph)


def _protocol_title(identifier):
    from pathlib import Path
    import csv
    with (Path(__file__).resolve().parents[1]/'catalogue'/'ours.tsv').open()as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            if row['dir']==identifier:return row['protocol']
    return identifier


def handoff_section(graph: ProtocolGraph) -> str:
    """Show actual material provenance, never inferred method ancestry."""
    rows=[]
    for identifier,binding in graph.imports.items():
        ref=binding.reference
        rows.append((html.escape(graph.materials[identifier].label),
            '<a href="'+html.escape(ref.href,quote=True)+'">'+html.escape(_protocol_title(ref.protocol)+' · '+ref.version)+'</a>',
            html.escape(binding.export.material.label),html.escape(ref.limitation)))
    for identifier,ref in graph.input_origins.items():
        rows.append((html.escape(graph.materials[identifier].label),
            '<a href="'+html.escape(ref.href,quote=True)+'">'+html.escape(ref.title or _protocol_title(ref.protocol))+'</a>',
            html.escape(ref.stage)+' (source-named handoff; no imported molecular state)',
            html.escape(ref.limitation)))
    result=('<section class="protocol-handoffs"><h2>Starting material from another protocol</h2>'+table(('Material','Upstream preparation','Intermediate','Validation scope'),rows)+'</section>')if rows else''
    for identifier,binding in graph.imports.items():
        state=graph.materials[identifier].state
        if state is not None:
            result+=_detail_panel(state,
                'Starting molecule from '+_protocol_title(binding.reference.protocol)+' '+binding.reference.version+'. The imported intermediate retains its declared variable regions and identifier features.')
    if graph.exports:
        result+='<section class="protocol-exports"><h2>Reusable molecular intermediates</h2>'
        for export in graph.exports.values():result+=export_section(export)
        result+='</section>'
    return result


def export_section(export) -> str:
    ref=export.reference
    return ('<section id="export-'+html.escape(ref.name,quote=True)+'"><h3>'+html.escape(export.material.label)+' — '+html.escape(ref.version)+'</h3>'
        +info('Defined after '+html.escape(ref.producer)+'. '+html.escape(ref.limitation))
        +(_detail_panel(export.material.state,'Source-owned intermediate; variable regions retain their declared uncertainty.')if export.material.state is not None else'')+'</section>')


def assemble_page(graph: ProtocolGraph, parts: Iterable[str | AnnotationSlot |
                                                       OligoSection | WorkflowSection |
                                                       PrimerBindingSection | SequencingReadout |
                                                       OffsetPrimerSection |
                                                       PlanLimitationSection | HandoffSection], *,
                  collapse_detail_views: bool = False) -> str:
    """Place declared view slots and reject annotations a page forgot to render."""
    parts=tuple(parts)
    output = []
    seen = set()
    handoffs=''if any(isinstance(part,HandoffSection)for part in parts)else handoff_section(graph)
    placed_handoffs=False
    for part in parts:
        if isinstance(part, AnnotationSlot):
            if part in seen:
                raise ValueError(f"annotation slot {part.value!r} appears twice")
            seen.add(part)
            output.append(render_annotations(graph, part, collapse_detail_views=collapse_detail_views))
        elif isinstance(part, OligoSection):
            output.append(part.render())
        elif isinstance(part, (WorkflowSection, PrimerBindingSection, SequencingReadout,
                               OffsetPrimerSection,
                               PlanLimitationSection,HandoffSection)):
            output.append(part.render(graph))
        elif isinstance(part, str):
            if handoffs and not placed_handoffs and '</h1>'in part:
                at=part.index('</h1>')+len('</h1>')
                part=part[:at]+handoffs+part[at:];placed_handoffs=True
            output.append(part)
        else:
            raise TypeError("page part must be HTML or a declared view")
    missing = {annotation.slot for annotation in graph.annotations} - seen
    if missing:
        raise ValueError("page omits graph annotation slots: " +
                         ", ".join(sorted(slot.value for slot in missing)))
    return "\n".join(output)
