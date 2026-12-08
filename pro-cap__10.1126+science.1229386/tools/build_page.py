#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import pro_cap as chem
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "pro-cap.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["purified_library"].library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    parts = [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Map native transcription starts from capped Drosophila run-on RNA. '
        '<a href="https://doi.org/10.1126/science.1229386">Kwak et al. (2013)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> reports the RNA initiation coordinate at its mapped '
        '5′ boundary. PRO-cap analyzes the read in its sequenced orientation. '
        'Acquired cycles, loaded primers and index acquisition remain open.</p>',
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<p>The shared GEO record lists reverse complementation and fragmentation. '
        'The original PRO-cap-specific instructions govern the orientation and retained route shown here.</p>',
        '<h2>From capped run-on RNA to the initiation library</h2>',
        '<p>The selected RNA already carries the 3′ adapter and the run-on affinity label. '
        'AP blocks uncapped ends before TAP exposes capped 5′ ends for ligation. '
        'The adapter-bearing RNA is copied and amplified.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("library", "enriched_three_prime_ligated_rna"),)),
        '<details><summary>Historical acquisition and read processing</summary>',
        '<p>The defining study names Genome Analyzer 2 and HiSeq 2000.</p>',
        read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        '</details>',
        '<details><summary>Historical kit candidates and separate later PRO-cap references</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ]
    return assemble_page(graph, parts, collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
