#!/usr/bin/env python3
"""Build the published RIC-seq library route and the selected archived readout."""
from dataclasses import replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "ric-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    deposit, = plan.deposited_reads
    mates = dict(deposit.reads)
    read_specs = tuple(replace(row, cycles=f"{mates[row.read]} deposited bases")
                       if row.read in mates else row for row in M.READ_SPECS)
    layout = sp.read_spec_table(
        read_specs,
        "HiSeq X Ten, HeLa rRNA-depleted replicate 1 (GSM3629915). The deposited run reports only Read 1 and Read 2.")
    unpaired = tuple(seg.name + "'" for seg in plan.library if seg.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map opposite ends of the retained RNA-derived insert. '
        'Split and gapped alignments support contacts after splicing is filtered out. '
        'Labelled single RNA fragments can also be sequenced. The deposited run reports only Read 1 and Read 2.</p>',
        f'<p>The matched HeLa archive reports {mates["Read 1"]} bases for Read 1 and {mates["Read 2"]} '
        'for Read 2. The workflow below follows the published preparation, whose depletion, USER '
        'and size-selection details differ from the archive description.</p>',
        panel(duplex_rows(plan.library, label="chimera library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<h2>From labelled RNA fragments to a directional DNA library</h2>',
        '<p>A cytidine carrying biotin becomes internal when two nearby RNAs join. The label '
        'retains the fragment during affinity selection. Reverse transcription copies that '
        'cytidine as G. USER treatment removes the uracil-marked second strand before PCR. '
        'The Y-adapter contacts shown are inferred from the dA-tailed substrate. The historical '
        'adapter orders and the first PCR contacts remain open.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library_library", stop_steps=frozenset({"fragment_rna"}),
            omit_unchanged=frozenset({"ds_clean_step", "repair_clean_step",
                                      "adapted_cleanup_1", "adapted_cleanup_2"})),
            caption="From biotin-labelled RNA through affinity capture to the selected library"),
        '<details><summary>Full in situ joining, library preparation and other outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Archived read settings and processing</summary>', layout,
        f'<p><a href="{deposit.source_url}">Archive run {deposit.accession}</a> reports the two mate lengths.</p>',
        AnnotationSlot.INTRO,
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Published PE1.0 and sample index primer family</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
