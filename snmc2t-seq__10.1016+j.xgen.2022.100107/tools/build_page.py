#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snmc2t_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import handoff_section, sequencing_limitation

OUT = HERE.parent / "snmc2t-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    final = Scene()
    final.strand("library order", plan.library.segments,
                 label="representative indexed-end and insert order for either class")
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>Genomic DNA and transcript-derived DNA from the same nucleus are '
        'sequenced in a shared bisulfite library.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map either genomic DNA or transcript-derived '
        'DNA from the shared library. Non-CG methylation helps assign reads to the two outputs. '
        'The inline barcode identifies the nucleus in combination with the library indexes. '
        'Native index cycles remain unassigned.</p>',
        panel(final.rows(), cls="long", caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        '<h2>How RNA-derived and genomic DNA reach the same library</h2>',
        '<p>Reverse transcription and amplification with methylated dCTP provide '
        'a protected copy of the RNA for bisulfite treatment. The same conversion '
        'reports genomic methylation as base sequence. Random priming adds the '
        'inline cell-barcode region to copies of both classes.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library_amp",
            omit_unchanged=frozenset({"bind_converted", "recover_bs", "purify_primed"})),
            caption="From the nucleus to a shared library of separate genomic and RNA-derived copies"),
        '<details><summary>Full nuclear preparation, library recovery and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings and assignment of RNA and genomic DNA</summary>',
        info(M.SEQUENCING_INTRO), sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE), '</details>',
        '<details><summary>Oligo orders, nuclear finish and whole-cell variant</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
