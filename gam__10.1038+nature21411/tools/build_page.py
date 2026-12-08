"""Build the GAM workflow and the shared readout of its two lanes."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "gam.html"


def retained_route(graph, library_rows):
    states = graph.materials
    route = Workflow(MolecularState("Native genomic regions in a fixed nucleus",
                                    tuple(states["nucleus"].state.rows())),
                     track_graph=False)
    route.react("Collect one thin nuclear profile", states["isolated"].state.rows(),
                name="Separated DNA regions from the same collected section",
                note="Each collected section is processed by itself until its indexed library is pooled.")
    route.react("Prepare and amplify the profile DNA with WGA4",
                states["amplified"].state.rows(), name="Amplified loci retained as independent molecules",
                note="WGA4 adds universal handles so the DNA in the profile can be amplified. "
                     "The exact WGA4 adapters and primer contacts remain unassigned.")
    route.react("Prepare fragment ends and ligate the TruSeq HT adapters",
                states["ht_adapted"].state.rows(), name="INFERRED — adapter-bearing profile fragments",
                note="Fragmentation, end repair and dA tailing prepare the profile DNA for adapter ligation.")
    route.react("Finish the indexed profile library and recover the selected size fraction",
                library_rows, name="Representative F5C2 contribution to the lane pool",
                note="The profile index stays with each fragment during pooling and allocation across two lanes.")
    return workflow_panel(route, cls="long")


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
    library_rows = duplex_rows(library, label="F5C2 library", unpaired=unpaired)
    return assemble_page(graph, [
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        '<p>Sequence DNA from separate mouse embryonic stem-cell nuclear sections to '
        'ask which genomic regions occur together across sections.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Each pool was sequenced across two HiSeq rapid-run lanes. The paper reports '
        '100-base single-end reads and 30 initial dark cycles. Whether those cycles count '
        'toward the 100 bases remains unresolved. Exact read-primer sites and index acquisition '
        'are unassigned.</p>',
        sp.read_spec_table(chem.READ_SPECS), AnnotationSlot.SEQUENCING,
        panel(library_rows, caption=chem.FINAL_CAPTION),
        '<p>Read 1 maps one fragment to a genomic window. The F5C2 index pair identifies '
        'its nuclear-profile library. Proximity is inferred from how often loci are detected '
        'together across independently collected profiles. The library retains those loci as '
        'separate molecules, so each read reports one genomic interval.</p>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full section collection, WGA4, library preparation and lane allocation</summary>',
        protocol_graph_panels(graph, paths=paths, collapse_precursors=True),
        '</details>',
        '<details><summary>F5C2 index-arm reference and WGA4 boundaries</summary>',
        info(chem.SOURCE), AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        info("The published isolation method names E14 mESC DNA as the positive control. "
             "The whole-genome amplification section names human genomic DNA."),
        info(chem.CAVEAT),
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
