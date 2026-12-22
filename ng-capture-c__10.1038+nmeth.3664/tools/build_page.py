from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations

OUT = HERE.parent / "ng-capture-c.html"


def render():
    graph = chem.protocol_graph()
    readout = SequencingReadout(
        "sequencing_library",
        caption="Twice-captured DpnII contact with inferred fixed TruSeq arms",
        reads=(
            SourceRead("Read 1", "150 MiSeq or 100 HiSeq", "Enters one sonicated 3C "
                       "fragment end. Either end can be on the viewpoint side.", "include"),
            SourceRead("Read 2", "150 MiSeq or 100 HiSeq", "Enters the opposite fragment "
                       "end. Mapped DpnII subfragments distinguish the viewpoint and reporter.",
                       "include"),
        ),
    )
    return "\n".join((
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(chem.SOURCE),
        '<h2>From DpnII contacts to the twice-captured library</h2>',
        '<p>DpnII fragments are proximity-ligated and sheared. The indexed '
        'library is captured with biotinylated viewpoint probes. Both captures '
        'retain DNA on streptavidin beads. PCR uses the washed bead fraction. '
        'The recovered first-round products feed recapture, and the final '
        'library pools the recovered second-round products.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(
                ("contact_product", "restriction_fragments"),
                ("sonicated_3c_dna", "contact_product"),
                ("end_repaired_dna", "sonicated_3c_dna"),
                ("da_tailed_dna", "recover_end_repair_eluate"),
                ("adapter_ligated_dna", "recover_datailed_dna_eluate"),
                ("indexed_library", "cleaned_adapter_ligated_dna"),
                ("capture_round1", "indexed_library"),
                ("second_capture_input", "capture_round1_pcr_aliquot"),
                ("capture_round2", "second_capture_input"),
                ("sequencing_library", "capture_round2_pcr_aliquot"),
            ),
        ),
        readout.render(graph),
        '<details><summary>Read processing and duplicate filtering</summary>',
        '<p>Analysis joins overlapping mates where possible. Identical mapped endpoints '
        'identify duplicate molecules for computational removal.</p></details>',
        '<details><summary>Published viewpoint probe order</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Adapter and capture reagent provenance</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
