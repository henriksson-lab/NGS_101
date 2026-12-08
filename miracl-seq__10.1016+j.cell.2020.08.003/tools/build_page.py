#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "miracl-seq.html"


def render():
    graph = M.protocol_graph()
    spec = M.SPEC
    plan = graph.sequencing["retained_library"]
    return assemble_page(graph, (
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{spec.TITLE}</h1>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        info(spec.SOURCE),
        '<p>MIRACL-seq deliberately overloads droplets with nuclei to capture rare '
        'enteric cell types from mammalian tissue.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(spec.READ_SPECS, spec.READ_SPECS_NOTE),
        panel(duplex_rows(plan.library, label="GemCode v2 reference"), cls="long",
              caption="Inferred v2 library. Read 1 enters from the bead-derived end. "
                      "Read 2 enters from the opposite end and reads transcript cDNA."),
        '<h2>How more than one nucleus can share a barcode</h2>',
        '<p>Reverse transcription from a shared bead labels its cDNA with one '
        'partition barcode. Transcript signatures identify mixed-cell profiles '
        'after sequencing. The bead-derived end persists through amplification, '
        'fragment selection and indexed library finishing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("occupied_gems", "raisin_particles"),
            ("switched_cdna", "occupied_gems"),
            ("amplified_cdna", "paired_cdna"),
            ("selected_cdna", "amplified_cdna"),
            ("adapter_ligated", "selected_cdna"),
            ("library_library", "recovered_ligated_cdna"),
        )),
        '<details><summary>GemCode v2 reference, primer contacts and source scope</summary>',
        f'<p>{spec.CAVEAT}</p>',
        sp.section(plan.library, plan.primers, intro=spec.SEQUENCING_INTRO,
                   required_roles=plan.required_roles, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
