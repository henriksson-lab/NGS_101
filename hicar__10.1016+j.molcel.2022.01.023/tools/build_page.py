#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "hicar.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    rows = duplex_rows(
        plan.library, label="sequencing library",
        unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token()),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 enters from the TruSeq side and maps the CviQI-cut contact '
        'partner. Read 2 enters from the Nextera side and maps the Tn5-tagged '
        'accessible anchor. The pair maps the contact. Read 2 also supports '
        'the one-dimensional accessibility track. The i5 and i7 in the '
        'reference label sample libraries. Their acquisition remains open.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the accessible anchor to the PCR library</h2>',
        '<p>Tn5 adds the engineered adapter to the accessible anchor. The TruseqR1 '
        'splint holds its TA flank against a CviQI-cut partner for proximity '
        'ligation. Released DNA is gap-repaired, trimmed with NlaIII and '
        'circularized. PmeI then cuts the adapter, opening each circle between the '
        'TruseqR1 site and the mosaic end, and PCR from those two sites produces '
        'the linear contact library recovered by gel selection.</p>',
        info('The 2022 defining implementation uses CviQI and the oligos printed in '
             'its published Table S1. The later Current Protocols method uses MseI '
             'and a different HiCAR7 adapter family; it is not drawn here.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged_chromatin", "fixed_nuclei"),
            ("contact", "digestion_ready"),
            ("repaired_contact", "linear_contact"),
            ("nlaiii_fragments", "heat_stopped"),
            ("circles", "diluted_circle_input"),
            ("sequencing_library", "pmei_aliquot"),
            ("selected_gel_slice", "sequencing_library"),
        )),
        '<details><summary>Sequencing-primer sites and source notes</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>Table S1 adapter, splint and PCR primer orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
