#!/usr/bin/env python3
"""Build the native EM-seq v2 library schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import emseq as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "nebnext-em-seq-v2.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(library, label="one converted sample duplex", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<p>Both mates of a paired-end run read the converted insert. Sample indexes identify the library. '
        'The manual lists 2 × 76, 2 × 100 and 2 × 150 as typical choices. '
        'The instrument, acquired cycles and i5 orientation depend on the run.</p>',
        AnnotationSlot.INTRO,
        '<h2>How the sample gains its methylation readout</h2>',
        '<p>This view follows the 0.1–10 ng route. The sample, unmethylated lambda control '
        'and CpG-methylated pUC19 control share a tube as separate DNA populations. '
        'Carrier DNA enters after adaptor ligation. '
        'The indicated adaptor contact is inferred from the dA-tailed end. '
        'The PCR view labels the manufacturer’s A1 i7 example separately.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("adapted", "dna"),
            ("protected", "carrier_added"),
            ("pcr_product", "protected_cleanup_retained"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Adapter-trimming motifs and index orientation</summary>',
        info(M.SEQUENCING_ENDING),
        "<p>Read 1 trim motif <code>" + M.TRIM_READ1 + "</code><br>"
        "Read 2 trim motif <code>" + M.TRIM_READ2 + "</code></p>",
        '</details>', '</div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
