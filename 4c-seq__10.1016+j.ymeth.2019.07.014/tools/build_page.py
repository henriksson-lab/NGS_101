import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "4c-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan, = graph.sequencing.values()
    unpaired = tuple(part.name + "'" for part in plan.library if part.is_role_token())
    return "\n".join([
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 starts at the fixed viewpoint end and continues into '
        'the captured genomic partner. Mapping that partner measures '
        'contacts with the viewpoint. The exact primer registers and '
        'acquired index cycles remain unassigned for this example.</p>',
        sp.read_spec_table(chem.READ_SPECS,
                           chem.SEQUENCING_ENDING + " " + chem.SEQUENCING_UNAVAILABLE),
        panel(duplex_rows(plan.library, label="regional one-viewpoint library",
                          unpaired=unpaired), cls="long", caption=chem.FINAL_CAPTION),
        '<h2>From the first ligation to the sequenced reporter</h2>',
        '<p>DpnII followed by proximity ligation marks the genomic contact '
        'in this example. The Csp6I digest and recircularization enable '
        'outward-facing viewpoint PCR. The four first-PCR products are '
        'pooled before universal indexed PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contact", "fixed_chromatin"), ("secondary_fragments", "clean_3c"),
            ("circle", "second_ligation_stock"), ("first_amplicon", "first_pcr_template_1"),
            ("library", "second_pcr_input"),
        )),
        '<details><summary>Oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()),
        '</seq>', info(chem.CAVEAT), '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
