#!/usr/bin/env python3
"""Build native small-RNA PANDORA-seq readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "pandora-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="historical E7330S library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        info("A single read reports small-RNA-derived cDNA after adapter trimming. "
             "End repair and demethylation improve recovery of compatible fragments. "
             "The readout reports the recovered RNA sequence."),
        sequencing_limitation(plan),
        '<h2>From size-selected endogenous RNA to a small-RNA library</h2>',
        info("The selected mammalian route first isolates 15–50 nt RNA. PNK repairs "
             "ends and AlkB reduces internal methylation barriers. The second selection "
             "retains 15–45 nt RNA for sequential adapter attachment, reverse "
             "transcription and PCR."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("repaired_rna", "total_rna"),
            ("demethylated_rna", "pnk_clean"),
            ("library_rna", "treated_clean"),
            ("library", "library_rna"),
        )),
        '<details><summary>Treatment-order comparison and E7330S historical scope</summary>',
        info(M.CAVEAT), '</details>',
        '<details><summary>Historical PCR stocks and conditional later-kit primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
