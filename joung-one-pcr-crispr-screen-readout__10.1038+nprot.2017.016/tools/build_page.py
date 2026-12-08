#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import joung_one_pcr as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "joung-one-pcr-crispr-screen-readout.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    rows = duplex_rows(library, label="One representative readout molecule", unpaired=unpaired)
    retained = Workflow(MolecularState("Representative purified library molecule", tuple(rows)),
                        track_graph=False)
    retained.react("Pool the purified library populations", rows, name=graph.materials["library"].label,
                  note="One member is drawn. The pool retains all ten independently prepared populations.")
    return assemble_page(graph, (
        head(P.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The source’s 80-base forward Read 1 includes the guide identifier. '
        'The eight-base Index 1 identifies the sample. The diagram shows one '
        'representative library member, with its particular leading offset.</p>',
        panel(rows, cls="long", caption=P.FINAL_CAPTION),
        '<p>Primer placement uses a compatible reference. The study’s exact loaded '
        'primer identity remains unverified.</p>',
        '<h2>Retained sequencing library</h2>', workflow_panel(retained, cls="long"),
        '<details><summary>Read assignments, primer sites and acquisition settings</summary>',
        AnnotationSlot.SEQUENCING,
        sp.section(library, plan.primers, intro=P.SEQUENCING_INTRO, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses or None,
                   unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis),
        info(plan.limitation), '</details>',
        '<details><summary>Preparation, source scope and supporting molecular views</summary>',
        info(P.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        *oligo_rows(P.oligos()), protocol_graph_panels(graph, collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW, '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
