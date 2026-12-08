#!/usr/bin/env python3
"""Build a sequencing-first schematic for the bulk SHERRY preparation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sherry
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import sequencing_limitation
from seqprimers import diagram, read_spec, read_spec_table

OUT = HERE.parent / "sherry.html"


def render() -> str:
    graph = sherry.protocol_graph()
    plan = graph.sequencing["sequencing_stock"]
    return "\n".join((
        head(sherry.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{sherry.TITLE}</h1>',
        f'<p class="research-notes"><a href="{sherry.NOTES}">Research notes</a></p>',
        info(sherry.SOURCE),
        '<h2>Sequencing readout</h2>',
        f'<p>For the selected 200-ng HEK293T RNA preparation, the '
        f'<a href="{sherry.RUN}">CRX071830 archive record</a> identifies a paired-end '
        'NextSeq 500 experiment. The project metadata lists 75 bases for each mate.</p>',
        read_spec_table((
            read_spec("Read 1", "75 (archive metadata)", "Transcript sequence from the adaptor A end", "include"),
            read_spec("Read 2", "75 (archive metadata)", "Transcript sequence from the adaptor B end", "include"),
        ), note="The archive metadata describes the matched bulk experiment. HiSeq 4000 configurations in the study include separate tests."),
        diagram(plan.library, tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles),
                caption="INFERRED — Figure S2 library with reference flow-cell arms and compatible mate directions"),
        sequencing_limitation(plan),
        '<h2>How the library is built</h2>',
        '<p>The first strand remains paired to RNA when Tn5 adds the adaptors. In the '
        'Figure S2 example, the cDNA carries adaptor A and copies adaptor B from the '
        'opposite strand. PCR amplifies that insert into an indexed duplex. The '
        'physical fates of the other products remain open.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "rna"),)),
        '<details><summary>Adaptor and RT oligo orders</summary><seq>',
        *oligo_rows(sherry.oligos()),
        '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
