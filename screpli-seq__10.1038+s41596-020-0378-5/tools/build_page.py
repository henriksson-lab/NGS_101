import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from seqprimers import read_spec_table

OUT = HERE.parent / "screpli-seq.html"


def render_page():
    graph = chem.protocol_graph()
    plan = graph.sequencing["s_phase_sequencing_pool"]
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.SPEC.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        read_spec_table(chem.SPEC.READ_SPECS, (
            "The HiSeq 1500 example sequences one 80-base genomic read per cluster. "
            "After demultiplexing and trimming, genomic coverage in each S-phase cell is "
            "normalized using separately prepared G1 controls to estimate replication timing."
        )),
        info("The NEXTflex kit reference shows the local ligation junction. The study's exact "
             "adapter member, index width and native primer contacts remain unassigned."),
        '<h2>Attach the sample index and amplify the S-phase library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "s_phase_pcr_product", stop_steps={"s_phase_tail_cleanup"}), cls="long"),
        '<details><summary>Sequencing example, G1 archive and index scope</summary>',
        info(plan.limitation), '</details>',
        '<details><summary>Independent G1 control library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "g1_sequencing_pool"), cls="long"),
        '</details>',
        '<details><summary>Whole-genome amplification, diagnostic PCR and complete material routes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders and regional geometry limits</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq>', info(chem.CAVEAT), '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
