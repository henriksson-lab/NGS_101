#!/usr/bin/env python3
"""Build the TrAEL-seq native-end library and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "trael-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["submitted_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="sequencing library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        '<h2>From the native DNA 3′ end to the UMI-bearing library</h2>',
        info("A short rA tail enables ligation of the biotinylated first hairpin. "
             "Extension copies the UMI, tail and genomic sequence before fragmentation. "
             "The tagged fragment is captured. End preparation and the second hairpin "
             "precede USER opening, release and index PCR."),
        info("The paper describes polishing, and the named kit’s guide includes dA tailing. "
             "The dA:dT contact is a kit-qualified inference. The source rA tail range "
             "and the read-processing limit of three removed T bases describe different stages."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tailed", "native_dna"),
            ("tagged", "ligation_ready_plug"),
            ("filled", "recovered"),
            ("captured", "recovered2"),
            ("dual", "captured"),
            ("user_treated_1", "clean"),
            ("amplified", "main_input"),
        )),
        '<details><summary>Printed hairpin structures and adapter orders</summary>',
        M.ADAPTER1_TOPOLOGY.folded_panel(
            "Published adapter 1 has a 23-bp stem. The 8-nt UMI and ligating 5′ end are outside the stem."),
        M.ADAPTER2_TOPOLOGY.folded_panel(
            "Published adapter 2 has a 31-bp stem, a four-dU loop and a terminal phosphorothioate-protected T."),
        '<seq>', *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Kit revision and USER/PCR contact limits</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
