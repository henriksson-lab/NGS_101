#!/usr/bin/env python3
"""Build the two Seq-Scope readouts and the retained expression library route."""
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

OUT = HERE.parent / "seq-scope.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    unpaired = tuple(seg.name + "'" for seg in plan.library if seg.is_role_token())
    coordinate_reads = sp.read_spec_table((
        sp.read_spec("Read 1", M.FIRST_READ_CYCLES, "HDMI20 followed by five bases copied from TR1", "extract"),
    ), "MiSeq v3, HDMI-DraI20. The flow cell is retained after this read.")
    expression_reads = sp.read_spec_table((
        sp.read_spec("Read 1", None, "Cycles 1–20 identify the HDMI cluster", plan.read_uses["Read 1"]),
        sp.read_spec("Read 2", None, "Cycles 1–9 give the random-primer UMI, followed by transcript sequence",
                     plan.read_uses["Read 2"]),
        sp.read_spec("Index 1 (i7)", "unassigned", "Eight-base sample-index window on the library",
                     "undetermined"),
    ), "The study reports paired reads of 100–150 bases. Exact mate and index cycles for the selected colon run remain unassigned.")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>First run — spatial coordinates</h3>', coordinate_reads,
        '<p>The first read records the cluster barcode and its tile and XY coordinates. '
        'The reverse-complemented barcodes from the retained bottom tiles form the whitelist for the expression run.</p>',
        '<h3>Second run — transcript expression</h3>', expression_reads,
        panel(duplex_rows(plan.library, label="expression library", unpaired=unpaired), cls="long",
              caption="Final library reference derived from the printed PCR primers. "
                      "Read 1 enters from the P5 side. Read 2 enters from the P7 side."),
        '<p>GEO GSM5212845 and SRA SRX10457009 identify the paired HiSeq 4000 expression runs '
        'for the selected wild-type mouse colon sample.</p>',
        '<h2>From the decoded flow cell to the expression library</h2>',
        '<p>The first workflow starts with the decoded clusters after the flow cell is retrieved. '
        'INFERRED — the Read1-DraI daughter shows the local contact and its copied barcode. '
        'The on-instrument strand-selection steps remain unresolved.</p>',
        AnnotationSlot.INTRO,
        '<p>DraI leaves the oligo(dT) ends on the attached strands. After single-strand digestion and removal of the '
        'Read1-DraI strand, the bottom tiles capture tissue RNA. The array-anchored first cDNA '
        'carries the spatial barcode. Its N9-primed copy supplies the UMI and leaves the array '
        'for library PCR. The two PCR rounds install the final sequencing arms and sample index.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("drai_cut", "washed_flow_cell"),
            ("hdmi_array", "exo1_array_kept"),
            ("rt_hybrid", "bottom_array"),
            ("first_strand", "tissue_cleared"),
            ("eluted", "first_strand"),
            ("pcr1", "pcr1_paired"),
            ("gel_select_kept", "pcr2_template"),
        )),
        '<details><summary>Expression primer placement and read processing</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        info(plan.limitation), '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Printed DraI and alternative array oligos</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq></details>',
        '</div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
