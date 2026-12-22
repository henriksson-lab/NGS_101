#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scihic as M
import seqprimers as sp
from chemdraw import panel, duplex_rows, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "sci-hi-c.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    return "\n".join([
        head(M.TITLE),
        '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.CITATION),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 sequence 250 bases from opposite ends of one '
        'contact molecule. Each starts with the eight-base BC2 barcode from the '
        'second well. Two BC1 copies flank the internal bridge and record the '
        'first well. The analysis checks agreement within each barcode pair, '
        'combines BC1 and BC2 to group reads by candidate nucleus and maps the '
        'trimmed genomic arms separately to call the contact. The separate '
        'ten-base PCR barcode has no index read reported by the source.</p>',
        panel(duplex_rows(plan.library, label="sequencing library"), cls="long",
              caption=M.LIBRARY_CAPTION),
        info(M.LIBRARY_CAVEAT),
        '<h2>From the indexed bridge to the retained contact library</h2>',
        '<p>Biotinylated bridge ligation adds BC1 to DpnII fragments. Proximity '
        'ligation joins bridged fragments in the same nucleus. After nuclei '
        'are redistributed, the detailed protocol cuts and end-prepares '
        'contact-bearing DNA before BC2 Y-adapter ligation. Streptavidin '
        'retains bridge-bearing junctions for library PCR. The PCR products '
        'are pooled and recovered as the sequencing stock.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("bridged", "round1_a1"),
            ("contacts", "pooled_round1"),
            ("da_tailed_a1", "purified_a1"),
            ("adapter_ligated", "da_tailed_a1"),
            ("capture_bead_fraction", "pre_capture_dna"),
            ("library", "library_pcr_input_1"),
            ("pooled_pcr_library", "library"),
            ("sequencing_pool", "library_wash_4_retained"),
        )),
        '<details><summary>Adapter-end geometry</summary>',
        workflow_panel(M.adapter_workflow(), cls="long", reference=True),
        '</details>',
        '<details><summary>Read table, computed primer positions and index limits</summary>',
        sp.read_content_table(plan.library, plan.primers,
                              read_lengths=plan.read_lengths,
                              acquired_roles=plan.acquired_roles),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, show_read_content=False),
        sequencing_limitation(plan),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
