import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout

OUT = HERE.parent / "4c-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    return "\n".join([
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>Read 1 starts at the fixed viewpoint end and continues into the captured '
        'genomic partner; mapping that partner measures contacts with the viewpoint. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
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
        SequencingReadout('purified_library', caption=chem.FINAL_CAPTION,
                          note=chem.SEQUENCING_ENDING).render(graph),
        '<details><summary>Oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()),
        '</seq>', info(chem.CAVEAT), '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
