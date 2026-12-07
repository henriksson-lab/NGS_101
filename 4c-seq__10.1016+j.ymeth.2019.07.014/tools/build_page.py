import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT = HERE.parent / "4c-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    workflow = workflow_from_protocol_graph(
        graph, "purified_library", stop_steps={"purify_3c"})
    return "\n".join([
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Read layout</h2>',
        sp.read_spec_table(chem.READ_SPECS,
                           chem.SEQUENCING_ENDING + " " + chem.SEQUENCING_UNAVAILABLE),
        info(chem.CAVEAT),
        '<h2>From the recovered 3C contact to the sequencing library</h2>',
        info("The retained 3C DNA contains ligated genomic contacts from the first digest. "
             "The second digest and recircularization make the template for four "
             "outward-primer PCRs. Their pooled products feed the second PCR."),
        workflow_panel(workflow, cls="long"),
        '<details><summary>Full workflow, contributing PCRs and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()),
        '</seq></details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
