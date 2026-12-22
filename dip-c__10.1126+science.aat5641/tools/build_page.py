#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dipc as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "dip-c.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "library",
        caption="Inferred P5/P7 library carrying different META tags on the two genomic ends",
        note=M.LIBRARY_CAVEAT,
        reads=tuple(
            SourceRead(role, 250,
                       f"{M.META_TAG_NT}-base META tag and {len(M.META_MOSAIC_END)}-base mosaic end, then genomic DNA from {end} of the amplified fragment.",
                       "include")
            for role, end in (("Read 1", "one end"), ("Read 2", "the opposite end"))
        ),
        after_html=("<p>Mapped genomic segments identify loci joined during proximity ligation. "
                    "The analysis trims the META prefix before genomic alignment. Chromatin "
                    "contacts and sequence variation support haplotype imputation.</p>"),
    )
    return "\n".join([
        head(M.TITLE),
        '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>Dip-C</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(M.CITATION),
        '<h2>From chromatin contact to META library</h2>',
        '<p>The MboI example uses compatible GATC ends to join genomic loci without biotin enrichment. '
        'A representative linear contact continues through single-cell sorting and DNA release. '
        'META transfers mosaic ends to the contact DNA. Three amplification rounds retain the tagged region, '
        'with exonuclease treatment between rounds. The selected productive orientation follows the '
        'original oligo orders and retains P5 and P7 during library recovery.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "sample"), ("tagged", "released"), ("library", "tagged"),
        )),
        readout.render(graph),
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
