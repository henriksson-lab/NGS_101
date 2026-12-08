#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import ss_adna as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "single-stranded-library.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_stock"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The published Neanderthal bone example converts individual ancient DNA '
        'strands into a double-indexed Illumina library.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The paired MiSeq reads enter opposite fragment ends. Custom Read 1 primer CL72 '
        'fits the shortened P5-side arm. Overlapping mates are merged after acquisition.</p>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              caption="Double-indexed representative duplex. The physical indexes are seven bases each."),
        '<p>Exact acquired cycle counts and selected index members remain open. The Index 2 '
        'primer site is inferred from the published supplementary diagram.</p>',
        '<h2>How one ancient DNA strand becomes a paired-end library</h2>',
        '<p>A biotinylated adapter captures an individual strand by its 3′ end. '
        'Copying and blunt-end ligation attach the second adapter to the copied strand. '
        'The anchored template and released copy remain distinguishable before indexing PCR.</p>',
        '<p>The corrected Table 1 specifies a 5′ phosphate on the CL78 ligation adapter.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("cl78_ligated", "single_strands"),
            ("copied_duplex", "cl78_ligated"),
            ("dual_adapter", "copied_duplex"),
            ("released_library", "dual_adapter"),
            ("amplified_library", "library_stock_for_pcr"),
        )),
        '<details><summary>Oligo orders, CL78 correction and primer placement</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{M.CAVEAT}</div><seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
