#!/usr/bin/env python3
"""Build the ACE-treated genomic DNA library view."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
from seqprimers import read_spec, read_spec_table
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, deposited_read_layouts

OUT = HERE.parent / "ace-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["submitted_ace_library"]
    library = graph.materials["submitted_ace_library"].state
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    base_paths = [S.ace_path(base).states for base in ("C", "5mC", "5hmC")]
    return assemble_page(graph, (
        head(S.SPEC.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.SPEC.TITLE}</h1>', info(S.SPEC.SOURCE),
        f'<p><a href="{S.SPEC.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> maps the converted genomic insert. Readout C represents '
        'protected 5hmC. Unmodified C and 5mC become U and read as T after copying. '
        'Exact read and index cycles are unassigned.</p>',
        '<p>Both archived runs for mouse cortical neuron replicate 1 deposit one 150-base read.</p>',
        panel(duplex_rows(library, label="Set A reference", unpaired=unpaired),
              cls="long", caption=S.SPEC.FINAL_CAPTION),
        '<h2>From the protected base to a genomic sequencing read</h2>',
        '<p>Glucosylation protects the original 5hmC. The illustrated '
        'deamination turns C and 5mC into physical U, which is copied as T. '
        'The retained converted DNA enters the Swift library workflow.</p>',
        '<p>The truncated adapter arms are inferred from the full-length Swift '
        'adapters. The study kit revision, truncation boundaries and sample-index '
        'choice remain open. The sources also report different conversion-control '
        'amounts.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "amplified_library", stop_steps=frozenset({"fragment"}),
            omit_unchanged=frozenset({"recover_extension_eluate", "clean_ligation", "allocate_cycle_test"})),
            caption="From the fragmented genomic DNA to the indexed ACE-treated library"),
        '<details><summary>Full base-conversion preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings and expected base calls</summary>',
        read_spec_table(
            [read_spec("Read 1", plan.read_lengths.get("Read 1"),
                       "ACE-treated mammalian genomic insert", "include")],
            "Published single-end NextSeq 500 run. The 150-cycle kit identifies "
            "the reagent pack; the acquired Read 1 and index cycles remain open."),
        table(("Starting base", "After protection", "Before PCR", "Expected call"), base_paths),
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Reference kit and conversion controls</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        '<p>These primers assay conversion controls and do not construct the library.</p>',
        '<seq>', *S.SPEC.oligos(), '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
