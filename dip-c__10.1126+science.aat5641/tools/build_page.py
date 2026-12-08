#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dipc as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "dip-c.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    readout = sp.read_spec_table(
        (sp.read_spec(role, "unassigned",
                      f"First {M.META_READ_PREFIX_NT} bases assigned to the META prefix by the later protocol, then genomic contact sequence",
                      "include") for role in plan.acquired_roles),
        "The original SRP149125 deposit records paired HiSeq 2500 acquisition with a mean of "
        "500 bases per spot. Exact mate and index cycle allocations remain open.",
    )
    return "\n".join([
        head(M.TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>Dip-C</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.CITATION),
        info(M.SUMMARY),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        readout,
        '<p>Mapped read segments identify genomic loci joined during proximity '
        'ligation. Diploid structure and haplotype assignments are inferred from '
        'contacts and sequence variation. The later protocol identifies a '
        '39-base META prefix in each mate and aligns the remaining genomic portion.</p>',
        panel(duplex_rows(graph.materials["library"].state, label="sequencing library"),
              caption=M.LIBRARY_CAPTION),
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>How the reads are built</h2>',
        '<p>Restriction digestion and proximity ligation join the genomic partners '
        'before a single nucleus is selected. META tags and copies the retained '
        'contact. The illustrated amplification stages are conditional; their '
        'occupied primer sites remain open.</p>',
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("contacts", "sample"), ("tagged", "nucleus"),
                        ("library", "meta_pcr_2_retained")),
        ),
        '<details><summary>Conditional proximity-ligation and historical META evidence</summary>',
        info(M.LIBRARY_CAVEAT),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
