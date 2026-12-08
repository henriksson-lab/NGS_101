#!/usr/bin/env python3
"""Build original GRO-seq library chemistry and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "gro-seq.html"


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
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(library, label="library", unpaired=unpaired), caption=M.FINAL_CAPTION),
        info("The original Illumina 1G run reads from the fragmented BrU-labelled RNA "
             "5′ end toward the insert. Analysis uses the mapped 5′ coordinate. Exact "
             "historical primer landing sites remain open."),
        '<h2>From BrU-labelled RNA to the selected library</h2>',
        info(M.SUMMARY),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("labelled_rna", "nuclei"),
            ("fragmented", "recover_rna_rna"),
            ("first_bound", "quenched_dnase_mixture"),
            ("five_prime_p", "first_extract_rna"),
            ("second_bound", "repair_extract_rna"),
            ("third_bound", "second_extract_rna"),
            ("gel_band", "rt_input"),
        )),
        '<details><summary>Historical adapter ends and candidate GX2 contact</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Alignment trimming and rRNA filtering</summary>',
        info(M.SEQUENCING_ENDING), AnnotationSlot.SEQUENCING, '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
