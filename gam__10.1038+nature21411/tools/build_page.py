"""Build the GAM workflow and the shared readout of its two lanes."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "gam.html"


def render() -> str:
    graph = chem.protocol_graph().require_publishable()
    first, second = graph.sequencing
    supporting = (
        ('wga_forward', ()),
        ('ht_forward', ()),
        ('wga_concentration', ('wga_allocate_qc',)),
        ('indexed_concentration', ('indexed_allocate_qc',)),
    )
    paths = ((first, ()), (second, ('allocate_hiseq_lanes',)), *supporting)
    library = graph.sequencing[first].library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Each pool was sequenced across two HiSeq rapid-run lanes. The paper reports '
        '100-base single-end reads and 30 initial dark cycles. Whether those cycles count '
        'toward the 100 bases remains unresolved. Exact read-primer sites and index acquisition '
        'are unassigned.</p>',
        sp.read_spec_table(chem.READ_SPECS), AnnotationSlot.SEQUENCING,
        panel(duplex_rows(library, label="F5C2 library", unpaired=unpaired), caption=chem.FINAL_CAPTION),
        info("The F5C2 i7/i5 pair identifies one nuclear-profile library. Read 1 supplies "
             "genomic sequence for that profile. Spatial association is inferred from "
             "co-segregation across independently collected profiles."),
        '<h2>From one nuclear profile to an indexed library</h2>',
        info("Each thin nuclear profile yields one whole-genome-amplified DNA stock. "
             "The selected TruSeq HT route adds the profile indexes and size-selects "
             "the library. A pool of indexed profiles is divided across the two HiSeq lanes."),
        info("The published isolation method names E14 mESC DNA as the positive control. "
             "The whole-genome amplification section names human genomic DNA."),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, paths=paths, first_view=(
            ("isolated", "nucleus"),
            ("prepared", "wga_denatured"),
            ("amplified", "wga_spun_precursor"),
            ("ht_adapted", "ht_input"),
            ("selected_profile_library", "ht_recovered"),
            ("first_pooled_lane", "indexed_pool_contribution"),
        )),
        '<details><summary>F5C2 index-arm reference and WGA4 boundaries</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(chem.CAVEAT),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
