#!/usr/bin/env python3
"""Build the GLORI modified-eCLIP workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "glori.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    readout = SequencingReadout(
        "submitted_library", caption=M.FINAL_CAPTION,
        note="The modified-eCLIP branch used paired 150-base reads on HiSeq X Ten. "
             "Converted adenosines appear as G in the RNA-sense Read 2. Retained A "
             "supports m6A estimates.",
        reads=(
            SourceRead("Read 1", 150, "Antisense paired-end mate, excluded from GLORI site quantification.",
                       "not_used"),
            SourceRead("Read 2", 150, "Ten-base UMI followed by RNA-sense insert. Deduplicate using "
                       "the UMI and trim it before measuring the conversion signal.", "extract_then_include"),
        ),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From chemically converted RNA to the Read 2 UMI library</h2>',
        info("Fragmented RNA undergoes guanosine protection and adenosine conversion. "
             "The RNA linker supplies the reverse-transcription contact. The cDNA then "
             "receives the UMI adapter, which supplies the Read 2 end, before index PCR "
             "and size selection. The E7335 example accounts for both sequencing ends "
             "using the primer family specified in the authors’ detailed procedure."),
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
        readout.render(graph),
        '<details><summary>Printed RNA linker, RT primer and UMI adapter orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Conditional PCR contacts and recovery scope</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Modified-eCLIP branch, alternate kits and archive scope</summary>',
        info(M.CAVEAT), info(M.SEQUENCING_ENDING), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
