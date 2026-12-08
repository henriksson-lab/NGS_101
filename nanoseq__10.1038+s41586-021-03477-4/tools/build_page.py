#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "nanoseq.html"


def render():
    graph = M.protocol_graph()
    spec = M.SPEC
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{spec.TITLE}</h1>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        info(spec.SOURCE),
        '<p>The HpyCH4V NanoSeq route groups paired reads into strand families '
        'and compares the two strands of the original genomic DNA duplex.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(spec.READ_SPECS,
                           "HiSeq 2500, HiSeq X or NovaSeq. Read families are grouped using both "
                           "end barcodes, fragment breakpoints and read orientation. "
                           "UDI acquisition and native sequencing-primer sites remain open."),
        panel(duplex_rows(plan.library, label="NanoSeq library",
                          unpaired=tuple(part.name + "'" for part in plan.library
                                         if part.is_role_token())),
              cls="long", caption=spec.FINAL_CAPTION),
        '<h2>How the duplex acquires its two molecular barcodes</h2>',
        '<p>HpyCH4V creates blunt genomic ends. Modified dA-tailing supplies the '
        'ligation ends. Duplex adapters add the random tags that are read from '
        'opposite fragment ends. Production PCR supplies the expected UDI arms.</p>',
        '<p>The published analytical NanoPCR2 is two bases longer than the accepted '
        'manuscript and Protocol Exchange versions. This drawing uses the published '
        'analytical reagent. Historical qPCR and UDI primer contacts remain open.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("fragments", "bead_bound"),
            ("a_tailed", "fragments_clean"),
            ("adapted", "a_tailed"),
            ("amplified", "diluted"),
        )),
        '<details><summary>Oligo orders, analytical qPCR and source evidence</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{spec.CAVEAT}</p><p>{spec.SEQUENCING_INTRO}</p><seq>',
        *oligo_rows(spec.oligos()),
        '</seq></details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
