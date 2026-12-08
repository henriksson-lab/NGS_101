#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "modified-smart-seq.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>Modified SMART-Seq counts RNA molecules in individual wells from the '
        'transcript’s 3′ end.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Read 1", f"at least {plan.read_lengths['Read 1']}",
                         "Eight-base well barcode and ten-base UMI", plan.read_uses["Read 1"]),
            sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"],
                         "Plate barcode", plan.read_uses["Index 1 (i7)"]),
            sp.read_spec("Index 2 (i5)", "8 if used", "No barcode", "technical"),
            sp.read_spec("Read 2", f"{plan.read_lengths['Read 2']} typical, at least 50",
                         "Transcript-derived 3′ cDNA", plan.read_uses["Read 2"]),
        ], "The chapter gives minimum read lengths and its usual Read 2 setting. "
           "Index 2 is optional under Note 13."),
        panel(duplex_rows(plan.library, label="3′ counting library"), cls="long",
              caption="Read 1 starts at the well barcode and UMI. Read 2 enters the 3′ cDNA from the tagmented end."),
        '<h2>How well identifiers survive the pooled library preparation</h2>',
        '<p>The RT primer adds the well barcode and UMI before template switching and '
        'per-well amplification. After pooling and tagmentation, PCR selects the '
        'oligo(dT)-derived end and adds the plate index. The illustrated Tn5-side '
        'end is inferred from the indexing primer’s printed overlap.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched_cdna", "primed_lysate"),
            ("amplified_cdna", "paired_cdna"),
            ("tagmented_cdna", "tagmentation_aliquot"),
            ("raw_library", "tagmented_clean"),
        )),
        '<details><summary>Oligo orders, primer contacts and transposome evidence</summary>',
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False,
                   read_length_basis=plan.read_length_basis),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
