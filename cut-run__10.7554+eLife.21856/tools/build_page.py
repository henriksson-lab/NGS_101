#!/usr/bin/env python3
"""Build the soluble-fragment CUT&RUN protocol page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cut_run as S
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "cut-run.html"


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    plan = graph.sequencing["submitted_cut_run_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>',
        info(S.SOURCE),
        f'<p class="research-notes"><a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(S.READ_SPECS[:2]),
        panel(duplex_rows(library, label="soluble-branch library", unpaired=unpaired),
              caption=S.FINAL_CAPTION),
        info("The two HiSeq 2500 mates read opposite ends of the released chromatin "
             "fragment. The diagram shows shared adapter intervals from the two cited "
             "Illumina preparations. Exact loaded primer positions and index acquisition "
             "remain open."),
        '<h2>From antibody-targeted chromatin to soluble DNA</h2>',
        info(S.SUMMARY),
        info("The deposited record labelled total DNA describes collecting supernatant, "
             "while Appendix 2 describes whole-reaction extraction for that branch. "
             "The route below follows Appendix 2’s soluble yeast preparation."),
        render_annotations(graph, AnnotationSlot.INTRO),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("bind_mnase_product", "bind_secondary_washed"),
            ("soluble_fraction", "selected_digest_aliquot"),
            ("adapter_ligated_dna", "recovered_dna"),
            ("cut_run_library", "retained_ligation_precursor"),
        )),
        '<details><summary>Extraction variants and acquisition comparisons</summary>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
