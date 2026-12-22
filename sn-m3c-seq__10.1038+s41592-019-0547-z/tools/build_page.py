#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from chemdraw import Construct, MolecularState, Workflow, strand_row, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, WorkflowSection
import snm3c as M

OUT = HERE.parent / "sn-m3c-seq.html"


def retained_route(graph):
    start = graph.materials["inactive"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ("contacts", "Join DpnII contact ends",
         "Compatible cohesive ends ligate directly without an intervening biotin fill-in."),
        ("released", "Recover contact DNA from one sorted nucleus",
         "The companion library procedure uses Proteinase K after sorting, before bisulfite conversion."),
        ("converted", "Bisulfite-convert contact DNA from one sorted nucleus",
         "The selected example shows a physical U at the converted junction cytosine."),
        ("copied", "Copy a converted strand with the blocked RP-H primer",
         "The new DNA encodes the conversion signal in copied bases. The primer contributes "
         "a six-base inline nucleus barcode ahead of its H9 priming tract."),
        ("adapted", "Tail the denatured copy and ligate the P7-side stub",
         "After pooled primer cleanup, the inherited Adaptase step supplies the 3′ PCR side. "
         "The depicted tail and stub have unassigned native bases and extent."),
        ("pcr_copied_rp", "Copy the template with the P7 primer",
         "The inferred first PCR daughter carries the full ordered P7 arm and copies through "
         "the RP-H region. The original P7 binding footprint remains open."),
        ("amplified", "Copy from the RP-H side with P5",
         "The P5 primer binds the copied RP-H region across 18 bases. Reciprocal amplification "
         "retains both ordered primer ends and the inline nucleus barcode."),
        ("submitted_pool", "Recover and combine the indexed pools for sequencing",
         "SPRI recovery, concentration measurement and normalization precede PE150 sequencing."),
    ):
        output = graph.materials[endpoint]
        rows = [strand_row(output.state)] if isinstance(output.state, Construct) else output.state.rows()
        workflow.react(label, rows, name=output.label, note=note)
    return workflow_panel(workflow, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "submitted_pool", caption=M.FINAL_CAPTION,
        note="The selected single-nucleus product follows the cited Luo ending chemistry. "
             "The example uses published RP-H and PCR members, with native assignments open.",
        after_html=(
            "<p>" + M.READ1_DESCRIPTION + " is read from the RP-H side. "
            "Read 2 enters from the Adaptase side. The two outer indexes belong to the "
            "library pool. Both mates are 150 bases in the source.</p>"
        ),
    )
    return "\n".join((
        head(M.TITLE),
        '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2>Retained molecular route</h2>',
        retained_route(graph),
        '<details><summary>Full contact preparation, QC and inherited finishing</summary>',
        WorkflowSection("Complete molecular preparation").render(graph),
        '<p>The separate conventional MiSeq QC aliquot evaluates the contact preparation. '
        'The cultured-cell libraries used MiSeq or HiSeq 4000, and human cortex libraries used '
        'HiSeq 4000 or NovaSeq 6000.</p>',
        f'<p>The <a href="{M.PROTOCOL_EXCHANGE_PDF}">cited Protocol Exchange v1</a> describes '
        'NlaIII tissue digestion and the shared single-nucleus library workup. The illustrated '
        'DpnII restriction and inactivation follow the defining Methods.</p>',
        '</details>',
        readout.render(graph),
        '<details><summary>Representative oligo orders and Adaptase limits</summary>',
        info(M.CAVEAT), '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
