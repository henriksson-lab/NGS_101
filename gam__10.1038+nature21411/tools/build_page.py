"""Build the GAM workflow and the shared readout of its two lanes."""
import html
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
    graph = chem.protocol_graph()
    first, second = graph.sequencing
    supporting = (
        ('wga_forward', ()),
        ('ht_forward', ()),
        ('wga_concentration', ('wga_allocate_qc',)),
        ('indexed_concentration', ('indexed_allocate_qc',)),
    )
    paths = ((first, ()), (second, ('allocate_hiseq_lanes',)), *supporting)
    # The explicit paths validate coverage of both lanes and all support steps.
    rendered = protocol_graph_panels(graph, paths=paths)
    support_label = html.escape(graph.materials[supporting[0][0]].label)
    main, support_heading, supporting_markup = rendered.partition(f"<h3>{support_label}</h3>")
    if not support_heading:
        raise ValueError("GAM support workflows were omitted")
    library = graph.sequencing[first].library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>Sequence separate nuclear profiles and infer spatial association '
        'from the co-segregation of genomic regions across profiles.</p>',
        '<p class="caveat">The published isolation method names E14 mESC DNA as the '
        'positive control. The whole-genome amplification method names human genomic DNA.</p>',
        AnnotationSlot.INTRO,
        '<h2>Library preparation</h2>', AnnotationSlot.BEFORE_WORKFLOW,
        main,
        '<h2>Final sequencing library</h2>',
        panel(duplex_rows(library, label="F5C2 library", unpaired=unpaired), caption=chem.FINAL_CAPTION),
        '<h2>Sequencing readout</h2>',
        '<p>Each pool was sequenced across two HiSeq rapid-run lanes. The paper reports '
        '100-base single-end reads and 30 initial dark cycles. Whether those cycles count '
        'toward the 100 bases remains unresolved. Exact read-primer sites and index acquisition '
        'are unassigned.</p>',
        sp.read_spec_table(chem.READ_SPECS), AnnotationSlot.SEQUENCING,
        '<details><summary>Supporting reactions, materials and index-arm reference</summary>',
        support_heading, supporting_markup, AnnotationSlot.AFTER_WORKFLOW,
        '<p>The displayed TruSeq HT branch uses the F5C2 index pair and inferred outer arms. '
        'Exact WGA4 adapter and primer sequences and the retention of original ends remain open.</p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
