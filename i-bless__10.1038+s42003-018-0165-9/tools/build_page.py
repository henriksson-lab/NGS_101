#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "i-bless.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        f'<p>Map native double-strand DNA breaks in yeast protected in agarose beads. {chem.SOURCE}</p>',
        '<h2>Retained molecular route</h2>',
        '<p>A proximal hairpin marks the native break. Fragmentation creates the opposite '
        'end for the distal hairpin. Both hairpins close the selected molecule before '
        'I-SceI opens it. The trimmed tagged insert enters the ThruPLEX preparation.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("proximal_labelled", "repaired_breaks"),
                                          ("dual", "recovered_dna"),
                                          ("trimmed", "dual"),
                                          ("kit_ready", "trimmed"),
                                          ("kit_ligated", "kit_ready"),
                                          ("kit_extended", "kit_ligated"),
                                          ("kit_indexed", "kit_extended"))),
        SequencingReadout(
            "library",
            note="The study acquired paired 75-base reads on HiSeq 2500 and 4000. "
                 "The proximal tag locates the native break. The distal tag marks the "
                 "fragmentation end. iSeq maps the reads carrying the proximal tag.",
            caption=chem.FINAL_CAPTION,
            reads=tuple(SourceRead(row.read, row.cycles, row.content, "extract_then_include")
                        for row in chem.READ_SPECS),
            after_html="<p>" + chem.CAVEAT + "</p>",
        ).render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Hairpin topology, oligo orders and ThruPLEX reference</summary>',
        chem.PROXIMAL_TOPOLOGY.folded_panel(
            "The i-BLESS workflow retains the published BLESS L1 sequence: a 42-bp stem "
            "surrounding a seven-base loop, with the proximal tag at its molecular end."),
        chem.DISTAL_TOPOLOGY.folded_panel(
            "The distinct L3 adaptor has the same stem-loop topology and a different terminal "
            "tag, preserving which sequenced end arose during fragmentation."),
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
