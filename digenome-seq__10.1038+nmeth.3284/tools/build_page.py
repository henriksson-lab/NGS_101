#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout

OUT = HERE.parent / "digenome-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the recovered DNA to the whole-genome library</h2>',
        '<p>The library retains both fragments with an existing break end and '
        'fragments with two sheared ends. The Methods report blunt polishing and '
        'adapter ligation. The dA tail and TruSeq Y adapters are inferred from the '
        'TruSeq family assigned to this study. The 2016 companion reports no PCR before WGS.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False,
                              first_view=(("submitted_library", "clean"),)),
        SequencingReadout(
            "submitted_library", caption=M.FINAL_CAPTION,
            note="Whole-genome reads report the sequence and mapped starts of fragments across "
                 "the sample. Repeated starts at one genomic coordinate support a candidate "
                 "cleavage site against randomly sheared background. The original study used "
                 "HiSeq X Ten; the cited SRX743626 archive contains separate MiSeq validation "
                 "amplicons. Neither paper reports the HiSeq X Ten read lengths or index cycles.",
        ).render(graph),
        '<details><summary>TruSeq adapter inference</summary>',
        info(M.CAVEAT),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
