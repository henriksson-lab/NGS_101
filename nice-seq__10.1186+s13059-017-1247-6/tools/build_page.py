#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout


OUT = HERE.parent / "nice-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readout = SequencingReadout(
        "sequencing_library", caption=chem.FINAL_CAPTION,
        note=("The genomic mates enter at opposite ends of each amplified fragment. "
              "Their endpoints reflect shearing. Streptavidin selection for internal "
              "biotin provides the accessibility signal."),
    )
    return "\n".join([
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p>{chem.SUMMARY} <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From labelled chromatin to sequencing library</h2>',
        '<p>The article and HCT116 deposit give different polymerase I amounts, '
        'deproteinization times and detergent concentrations. They agree on the '
        'retained route from adapter ligation through bead-bound PCR.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("labelled_chromatin", "nuclei"), ("fragments", "purified_dna"),
                        ("pcr_aliquot", "fragments"), ("sequencing_library", "pcr_aliquot")),
        ),
        readout.render(graph),
        '<details><summary>Compatible adaptor and PCR contacts after hairpin opening</summary>',
        '<p>The historical NEBNext model explains both primer contributions if the '
        'ligated hairpins were opened. The paper takes the ligated material into '
        'streptavidin capture and leaves the timing of any USER treatment open.</p>',
        panel(chem.INDEX_COPY.rows(), cls="long", caption=chem.INDEX_COPY.statement),
        panel(chem.UNIVERSAL_COPY.rows(), cls="long", caption=chem.UNIVERSAL_COPY.statement),
        '</details>',
        '<details><summary>HCT116 read evidence and article–deposit differences</summary>',
        f'<div class="caveat">{chem.CAVEAT}</div>',
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
