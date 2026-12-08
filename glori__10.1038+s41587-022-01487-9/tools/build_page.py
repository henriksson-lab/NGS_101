#!/usr/bin/env python3
"""Build the GLORI modified-eCLIP workflow and readout."""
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
from protocol_views import assemble_page

OUT = HERE.parent / "glori.html"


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
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(library, label="modified-eCLIP library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        info("The original modified-eCLIP branch reports HiSeq X Ten paired 150-base "
             "reads. RNA-sense Read 2 supplies the ten-base UMI and the A/G conversion "
             "signal. After removing the UMI, converted adenosines appear as G; retained "
             "A supports candidate m6A. The archive reports a single stored read per spot "
             "without an identified mate or sample-specific library-kit assignment."),
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>From chemically converted RNA to the Read 2 UMI library</h2>',
        info("Fragmented RNA undergoes guanosine protection and adenosine conversion. "
             "The RNA linker supplies the reverse-transcription contact. The cDNA then "
             "receives the UMI adapter, which supplies the Read 2 end, before index PCR "
             "and size selection."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("deaminate_product", "input"),
            ("deprotect_product", "conversion_precipitation_product"),
            ("repair_product", "deprotect_column_product"),
            ("ligate_product", "repair_precipitation_product"),
            ("rt_product", "linker_precipitation_product"),
            ("ligate_cdna_product", "cdna_purification_product"),
            ("library_amplified", "adapted_purification_product"),
            ("library_library", "library_cleanup_product"),
        )),
        '<details><summary>Printed RNA linker, RT primer and UMI adapter orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Conditional PCR contacts and recovery scope</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Modified-eCLIP branch, alternate kits and archive scope</summary>',
        info(M.CAVEAT), info(plan.limitation), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
