"""Diagram-first page renderer for protocols producing several sequencing libraries."""
from __future__ import annotations

import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_sections, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import deposited_read_layouts, render_annotations, handoff_section, sequencing_limitation


def render(m, *, compact_first_view: bool = False, link_readout: bool = False,
           first_view: tuple[tuple[str, str], ...] = (),
           compact_readouts: bool = False) -> str:
    graph_factory = getattr(m, "protocol_graph", None)
    graph = graph_factory() if callable(graph_factory) else None
    if graph is not None:
        graph.require_publishable()
    graph_attr = ' data-protocol-complete="true"' if graph is not None else ""
    parts = [head(m.TITLE), f'<div class="wrap"{graph_attr}>', f'<h1>{m.TITLE}</h1>',
             f'<p class="research-notes"><a href="{m.NOTES}">Research notes</a></p>',
             info(m.SOURCE), info(m.SUMMARY)]
    if graph is not None:parts.append(handoff_section(graph))
    def annotations(slot):
        if graph is not None:
            markup = render_annotations(graph, slot, collapse_detail_views=(
                compact_first_view and slot is AnnotationSlot.AFTER_WORKFLOW))
            if markup:
                parts.append(markup)
    if getattr(m, "CAVEAT", ""):
        parts.append(f'<div class="caveat">{m.CAVEAT}</div>')
    annotations(AnnotationSlot.INTRO)
    finals = tuple(getattr(m, "FINAL_LIBRARIES", ()))
    if not finals:
        raise ValueError(f"{m.TITLE}: no final sequencing libraries declared")
    if compact_first_view:
        links = (f'<a href="#sequencing-library-{i}">{heading}</a>'
                 for i, (heading, *_rest) in enumerate(finals, start=1))
        parts.append('<p>Sequencing readouts · ' + ' · '.join(links) + '</p>')
    elif link_readout:
        parts.append('<p><a href="#sequencing-readout">Sequencing readout</a></p>')
    order_markup = []
    if callable(getattr(m, "oligos", None)):
        rows = oligo_rows(m.oligos())
        if rows:
            if compact_first_view:
                order_markup = ['<details><summary>Oligo orders</summary><seq>',
                                *rows, '</seq></details>']
            else:
                parts.extend(['<h2>Key oligos</h2>', '<seq>', *rows, '</seq>'])
    if graph is not None:
        workflow = None
    elif callable(getattr(m, "workflow", None)):
        workflow = m.workflow()
    else:
        sections = list(m.sections())
        workflow = workflow_from_sections(sections) if sections else None
    if graph is not None:
        annotations(AnnotationSlot.BEFORE_WORKFLOW)
        parts.extend(['<h2>Reaction workflow</h2>', protocol_graph_panels(graph, cls="long", first_view=first_view)])
        annotations(AnnotationSlot.AFTER_WORKFLOW)
    elif workflow is not None:
        parts.extend(['<h2>Reaction workflow</h2>',
                      workflow_panel(workflow, cls="long")])
    parts.extend(order_markup)
    parts.append('<section id="sequencing-readout" class="sequencing-run" aria-label="Sequencing readout">')
    for index, (heading, library, primers, caption, intro) in enumerate(finals):
        if index == 0:
            annotations(AnnotationSlot.SEQUENCING)
        plan = None
        if graph is not None:
            matches = [candidate for candidate in graph.sequencing.values()
                       if candidate.library is library or candidate.library == library]
            if len(matches) > 1:
                raise ValueError(f"{m.TITLE}: multiple graph readouts match {heading}")
            plan = matches[0] if matches else None
        if plan is not None:
            library = plan.library
            primers = plan.primers
        specs = getattr(m, "READ_SPECS", {}).get(heading, ())
        limitations = getattr(m, "SEQUENCING_UNAVAILABLE", {})
        limitation = (plan.limitation if plan is not None else "") or (
            limitations.get(heading, "") if isinstance(limitations, dict) else limitations)
        if not primers and not (limitation and specs):
            raise ValueError(f"{m.TITLE}: {heading} needs sequencing primers or a limitation and source-declared reads")
        # Bracketed role tokens stand for undisclosed sequence; they are placed by the
        # Scene but are not base-paired as if "[adapter]" had a complement.
        unknown = tuple(s.name + "'" for s in library if s.is_role_token())
        anchor = f' id="sequencing-library-{index + 1}"' if compact_first_view else ""
        parts.append(f'<h2{anchor}>{heading}</h2>')
        exact_plan = plan is not None and bool(plan.primers)
        read_lengths = (plan.read_lengths if plan is not None and plan.read_lengths else
                        getattr(m, "READ_LENGTHS", {}).get(heading))
        read_uses = (plan.read_uses if plan is not None and plan.read_uses else
                     getattr(m, "READ_USES", {}).get(heading))
        roles = plan.required_roles if exact_plan else tuple(p.role for p in primers)
        if compact_readouts and primers:
            parts.append(sp.diagram(library, primers, caption=caption, short_labels=True))
            if not specs and getattr(m, "SHOW_READ_CONTENT", True):
                parts.append(sp.read_content_table(library, primers, read_lengths, read_uses,
                    None if exact_plan and plan.acquisition_unspecified else roles,
                    unplaced_reads=plan.unplaced_reads if exact_plan else (),
                    acquisition_unspecified=bool(exact_plan and plan.acquisition_unspecified),
                    unassigned_roles=plan.unassigned_roles if exact_plan else (),
                    read_length_basis=plan.read_length_basis if plan else ""))
        else:
            parts.append(panel(duplex_rows(library, label="library", unpaired=unknown),
                               cls="long", caption=caption))
        if primers:
            if compact_readouts:
                parts.append('<details><summary>Primer sites and first bases read</summary>')
            parts.append(sp.section(library, primers, heading="" if compact_readouts else "Sequencing primers",
                                 intro=intro,
                                 required_roles=roles, read_lengths=read_lengths, read_uses=read_uses,
                                 show_read_content=(not compact_readouts and not specs and
                                                    getattr(m, "SHOW_READ_CONTENT", True)),
                                 show_diagram=not compact_readouts,
                                 unplaced_reads=plan.unplaced_reads if exact_plan else (),
                                 acquisition_unspecified=bool(exact_plan and
                                                              plan.acquisition_unspecified),
                                 unassigned_roles=plan.unassigned_roles if exact_plan else (),
                                 read_length_basis=plan.read_length_basis if plan else ""))
            if compact_readouts:
                parts.append('</details>')
        if exact_plan and plan.limitation:
            parts.append(sequencing_limitation(plan))
        elif limitation:
            parts.append(sp.unavailable_diagram(library, limitation))
        if specs:
            notes = getattr(m, "READ_SPECS_NOTE", {})
            note = (notes.get(heading, "") if isinstance(notes, dict) else notes) or (
                sp.PARTIAL_GEOMETRY_NOTE if primers else "")
            parts.append(sp.read_spec_table(specs, note))
        if plan is not None and plan.deposited_reads:
            parts.append(deposited_read_layouts(plan, heading))
    parts.extend(('</section>', '</div>'))
    return "\n".join(parts)
