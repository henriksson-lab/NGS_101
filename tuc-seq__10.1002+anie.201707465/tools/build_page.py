#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "tuc-seq.html"


def primer_core_table():
    rows = ''.join(
        f'<tr><th scope="row">{gene}</th><td><code>{forward}</code></td>'
        f'<td><code>{reverse}</code></td></tr>'
        for gene, forward, reverse in chem.AMPLICON_PRIMERS
    )
    return ('<table><thead><tr><th scope="col">Target</th><th scope="col">Forward core (5′→3′)</th>'
            f'<th scope="col">Reverse core (5′→3′)</th></tr></thead><tbody>{rows}</tbody></table>')


def retained_route(graph):
    route = workflow_from_protocol_graph(
        graph, "submitted_hiseq_library", stop_steps=frozenset({"precipitate_rna"}),
    )
    return workflow_panel(route, cls="long")


def render_page():
    graph = chem.protocol_graph().require_publishable()
    readout = SequencingReadout(
        "submitted_hiseq_library", caption=chem.FINAL_CAPTION,
        reads=(SourceRead("Sequencing output", "Unassigned", chem.SEQUENCING_CONTENT, "include"),),
        after_html=(
            "<p>After sequencing, Flexbar 2.5 sorted the multiplexed data using the two sample "
            "barcodes carried into GATC Biotech on the pooled CCNA2 amplicon. The sequencing "
            "positions of those barcodes and any service-added index remain open.</p>"
            "<p>The short CCNA2 windows next to the primer cores are taken from the "
            "versioned reference. C93 in the sense-equivalent amplicon is called as a T-to-C change "
            "relative to the reference. The analysis considers bases within "
            f"{chem.ANALYSIS_END_DISTANCE} bases of either amplicon end "
            f"at base quality Q{chem.ANALYSIS_MIN_BASE_QUALITY} or higher.</p>"
        ),
    )
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        '<p><a href="https://doi.org/10.1002/anie.201707465">Riml et al. (2017)</a> '
        'measured pulse-labelled transcripts in HEK293 cells. The selected route follows '
        'endogenous CCNA2. <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<details><summary>Full RNA preparation, amplicon workup and sequencing handoff</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        readout.render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Gene-specific primer cores</summary>',
        '<p>Supporting Table 4 gives these cores. Each ordered primer also carried an '
        'unresolved 5′ sample barcode.</p>',
        primer_core_table(),
        '</details>',
        '<details><summary>Supporting Information, original-article access and provider limits</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
