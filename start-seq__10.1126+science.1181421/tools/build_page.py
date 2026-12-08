#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "start-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    five = graph.sequencing["five_loaded_library"].library
    three = graph.sequencing["three_loaded_library"].library
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map initiation and promoter-proximal pausing from the ends of short capped nuclear RNAs. '
        '<a href="https://doi.org/10.1126/science.1181421">Nechaev et al. (2010)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>One single-end library reports the RNA 5′ end at initiation, and a separate single-end '
        'library reports the RNA 3′ end near paused polymerase. The displayed deposits use different '
        'sample conditions. Analysis trimmed each read to 26 bases. Acquired cycles, primers and '
        'index acquisition remain open.</p>',
        panel(duplex_rows(five, label='library',
                          unpaired=tuple(segment.name + "'" for segment in five
                                         if segment.is_role_token())), cls='long',
              caption="5′-end library from untreated Drosophila cells (GSM463298). "
                      "The standard 5′ linker body is inferred."),
        AnnotationSlot.SEQUENCING,
        '<h2>From cap-enriched RNA to the 5′-end library</h2>',
        '<p>The 3′ linker is added before '
        'decapping and 5′ linker ligation. The standard branch also has reference PAGE recovery.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("five_library", "five_cap_enriched"),)),
        '<details><summary>Independent 3′-end library for the pausing readout</summary>',
        panel(duplex_rows(three, label='library',
                          unpaired=tuple(segment.name + "'" for segment in three
                                         if segment.is_role_token())), cls='long',
              caption="3′-end library from LacZ-depleted Drosophila cells (GSM463301). "
                      "The custom linker and primer roles are retained with their sequences open."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "three_library", stop_steps={"three_digest_uncapped"}), cls="long"),
        '</details>',
        '<details><summary>Read lengths and processing for both preparations</summary>',
        read_spec_table(chem.READ_SPECS),
        '</details>',
        '<details><summary>Historical kit evidence and separate primer contacts</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
