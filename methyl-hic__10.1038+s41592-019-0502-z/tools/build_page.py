#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import methyl_hic as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "methyl-hic.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    rows = duplex_rows(
        plan.library, label="selected daughter duplex",
        unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token()),
    )
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two genomic mates locate the joined contact arms. C/T calls in '
        'the amplified reads report cytosine methylation at covered sites. '
        'The bulk protocol mentions a 2×100 preparation, while the actual cycle '
        'counts, index width and index acquisition remain open.</p>',
        sp.read_spec_table(M.READ_SPECS),
        panel(rows, cls="long",
              caption="INFERRED — representative daughter with a copied converted contact junction. "
                      "Native primer-derived strands and the index-bearing end remain regional."),
        info(M.SEQUENCING_ENDING),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the bulk DpnII contact to the bisulfite library</h2>',
        '<p>Filled DpnII ends are joined in nuclei. Shearing and biotin capture '
        'retain contact-bearing fragments for end repair and adapter ligation. '
        'Bisulfite converts cytosines in the original DNA to deoxyuridine where '
        'conversion occurs. Uracil-tolerant PCR copies the converted strand as DNA '
        'and yields the representative daughter above.</p>',
        info('The article describes purified converted DNA. The published bulk '
             'supplement instead recombines column eluate with treated beads before '
             'PCR. The workflow follows that recombination. Recovery of the individual '
             'molecule classes across the two fractions remains open.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contact_ligation_out", "heat_inactivate_out"),
            ("sonicate_out", "precipitate_out"),
            ("captured", "spri_out"),
            ("end_repair_out", "capture_wash_out"),
            ("da_tail_out", "repair_wash_out"),
            ("adapter_ligation_out", "bisulfite_aliquot"),
            ("convert_out", "adapter_wash_out"),
            ("purified_converted", "conversion_eluate"),
            ("size_selection_out", "purified_converted"),
        )),
        '<details><summary>Adapter, conversion and control evidence</summary>',
        info(M.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<p>The <a href="../scmethyl-hic__10.1038+s41592-019-0502-z/scmethyl-hic.html">'
        'single-nucleus scMethyl-HiC library</a> uses an independent Adaptase route. '
        'The WGBS and optional conventional Hi-C preparations are separate controls.</p>',
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
