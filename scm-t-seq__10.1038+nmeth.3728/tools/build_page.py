#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "scm-t-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna_plan = graph.sequencing["dna_sequencing_pool"]
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The same cell supplies separate RNA and methylome pools. '
        'Both used 125-base paired reads on HiSeq 2000.</p>',
        table(("Library", "What Read 1 and Read 2 report", "Sample identification"), (
            ("RNA", "Opposite ends of the transcript-derived cDNA for expression analysis",
             "Nextera XT library index"),
            ("DNA", "Opposite genomic ends for methylation calling after removing the first six priming bases from both mates",
             "iPCRTag-associated library index"),
        )),
        panel(duplex_rows(dna_plan.library, label="methylome",
                          unpaired=tuple(seg.name + "'" for seg in dna_plan.library if seg.is_role_token())),
              cls="long", caption=chem.FINAL_LIBRARIES[1][3]),
        '<p>Both index regions identify libraries. The source leaves the selected '
        'members, actual index reads and loaded primer placements open.</p>',
        '<h2>From the recovered DNA fraction to the methylome library</h2>',
        '<p>Oligo(dT) beads retain poly(A) RNA. The supernatant and retained washes '
        'supply a distinct DNA fraction. Below, bisulfite changes the original '
        'DNA before copying. The final library also carries primer-derived, non-genomic DNA.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_final_library", stop_steps={"dna_recovery"},
            omit_unchanged={"dna_first_cleanup", "dna_extra_cleanup"}), cls="long"),
        '<details><summary>Independent bead-captured RNA library</summary>',
        panel(duplex_rows(chem.RNA, label="RNA library",
                          unpaired=tuple(seg.name + "'" for seg in chem.RNA if seg.is_role_token())),
              cls="long", caption=chem.FINAL_LIBRARIES[0][3]),
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_sequencing_pool", stop_steps={"separate"}), cls="long"),
        '</details>',
        '<details><summary>Read tables, primer orders and analytical limits</summary>',
        *(f'<h3>{name}</h3>' + read_spec_table(specs) for name, specs in chem.READ_SPECS.items()),
        '<p>The bisulfite analysis trims both mates before single-end, '
        'non-directional alignment. Paired-end acquisition and alignment mode are separate.</p>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Complete preparation, separate pools and material outcomes</summary>',
        WorkflowSection("Source molecular workflows and material outcomes"), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
