#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "i-bless.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>Map native double-strand DNA breaks in yeast protected in agarose beads. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The study used paired 75-base reads on HiSeq 2500 and 4000. The proximal tag '
        'identifies the native break. The distal tag marks the fragmentation end. iSeq removes '
        'tags and maps proximal-tagged DNA. Mate-to-tag assignment and technical index '
        'acquisition remain open.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>A proximal hairpin marks the native break. Fragmentation creates the opposite '
        'end for the distal hairpin. Both hairpins close the selected molecule before '
        'I-SceI opens it. The trimmed tagged insert enters the ThruPLEX preparation.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("proximal_labelled", "repaired_breaks"),
                                          ("dual", "recovered_dna"),
                                          ("trimmed", "dual"))),
        '<details><summary>Hairpin topology, oligo orders and ThruPLEX reference</summary>',
        chem.PROXIMAL_TOPOLOGY.folded_panel(
            "The i-BLESS workflow retains the published BLESS L1 sequence: a 42-bp stem "
            "surrounding a seven-base loop, with the proximal tag at its molecular end."),
        chem.DISTAL_TOPOLOGY.folded_panel(
            "The distinct L3 adaptor has the same stem-loop topology and a different terminal "
            "tag, preserving which sequenced end arose during fragmentation."),
        f'<p>{chem.CAVEAT}</p>',
        f'<p>{chem.SEQUENCING_ENDING}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
