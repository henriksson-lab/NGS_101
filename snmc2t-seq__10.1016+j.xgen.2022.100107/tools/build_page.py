#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snmc2t_seq as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, SourceRead, handoff_section

OUT = HERE.parent / "snmc2t-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "library",
        caption="The selected AD001 barcode and inherited nuclear library termini",
        note="Genomic DNA-derived and RNA-derived molecules share this library structure. "
             "The paper reports 150-base paired reads. The matched archive contains "
             "variable lengths, including 151-base mates.",
        reads=(
            SourceRead("Read 1", 150, "From the RP-H side through AD001 and the random priming tract "
                       "into the copied insert.", "extract_then_include"),
            SourceRead("Read 2", 150, "From the Adaptase side through its short, low-complexity tail "
                       "into the opposite end of the insert.", "include"),
        ),
        after_html="<p>After demultiplexing, read-level non-CG methylation distinguishes "
                   "methylome and transcriptome reads.</p>",
    )
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>How RNA-derived and genomic DNA reach the same library</h2>',
        '<p>Reverse transcription and amplification with methylated dCTP provide '
        'a protected copy of the RNA for bisulfite treatment. The same conversion '
        'reports genomic methylation as base sequence. Random priming adds the '
        'inline barcode to copies of both classes. Adaptase and the inherited P5L '
        'and P7L PCR primer families supply the library ends.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library_amp",
            omit_unchanged=frozenset({"bind_converted", "purify_primed"})),
            caption="From the nucleus to a shared library of separate genomic and RNA-derived copies"),
        readout.render(graph),
        '<details><summary>Full nuclear preparation, library recovery and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders, nuclear finish and whole-cell variant</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
