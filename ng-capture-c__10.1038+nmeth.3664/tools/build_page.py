from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "ng-capture-c.html"


def render():
    graph = chem.protocol_graph()
    library = graph.sequencing["sequencing_library"].library
    rows = duplex_rows(library, label="library",
                       unpaired=tuple(part.name + "'" for part in library if part.is_role_token()))
    return "\n".join((
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.SPEC.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two mates read opposite ends of one sonicated DpnII 3C fragment. '
        'Together they locate the selected viewpoint and a contacted reporter '
        'across the ligation junction. The library index identifies the pooled '
        'sample. The native index-read setup remains open.</p>',
        read_spec_table(chem.READ_SPECS, "MiSeq 150-base paired-end in most runs and "
                        "100-base paired-end on one HiSeq run. Duplicate removal follows "
                        "mapping and uses identical endpoint coordinates."),
        panel(rows, cls="long", caption=chem.SPEC.FINAL_CAPTION),
        info('The Online Methods place indexing in the first PCR, before pooling. '
             'The cited NEBNext workflow supports a primer-borne index. The '
             'study-specific TruSeq oligo order, index width and primer contacts remain open.'),
        '<h2>From the sheared DpnII contact duplex to the captured library</h2>',
        '<p>The indexed library is captured with biotinylated viewpoint probes. '
        'Both captures retain DNA on streptavidin beads for PCR. The recovered '
        'first-round products feed recapture, and the final library pools the '
        'recovered second-round products.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(
                ("capture_round1", "recover_datailed_dna_eluate"),
                ("capture_round2", "second_capture_input"),
                ("sequencing_library", "capture_round2_pcr_aliquot"),
            ),
        ),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Published viewpoint probe order</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Adapter and capture reagent provenance</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO), '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
