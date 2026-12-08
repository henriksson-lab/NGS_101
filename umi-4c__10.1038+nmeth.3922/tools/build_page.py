"""Build the UMI-4C library chemistry page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info

OUT = HERE.parent / "umi-4c.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["retained_library"]
    mates = tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles)
    read_content = {
        "Read 1": "Viewpoint primer and pad, followed toward the ligated contact partner",
        "Read 2": "Starts at the random sonication break and reads inward. "
                  "Its genomic start identifies the original molecule.",
    }
    read_specs = [
        sp.read_spec(role, plan.read_lengths.get(role), read_content[role], plan.read_uses[role])
        for role in plan.acquired_roles
    ]
    return "\n".join([
        head(chem.SPEC.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>UMI-4C &mdash; targeted chromatin contacts</h1>',
        info(chem.SPEC.SOURCE),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(read_specs, "Paired-end reads from the viewpoint and sheared ends."),
        sp.diagram(plan.library, mates,
                   caption="INFERRED — final duplex from the printed primer and adapter arms"),
        '<p class="caveat">The adapter contains a six-base index window. '
        'The inspected sources leave index acquisition and read lengths open.</p>',
        '<h2>How the library is built</h2>',
        '<p>The route starts with recovered proximity-ligated DNA. '
        'Shearing establishes the genomic identifier. The forked adapter supplies '
        'one sequencing arm, and the nested viewpoint primer supplies the other.</p>',
        '<p class="caveat">The <a href="' + chem.SAMPLE_URL + '">GSM2037356 sample record</a> '
        'lists the two PCRs before the tailing and ligation text. The drawing places the '
        'PCRs after ligation because Universal Primer 2 requires the ligated adapter site. '
        'The illustrated primer sequences are the published G1p1 example.</p>',
        protocol_graph_panels(
            graph, first_view=(("sequencing_library", "deproteinized_3c_dna"),)),
        '<details><summary>Adapter strands and G1p1 oligo orders</summary><seq>',
        *oligo_rows(chem.OLIGOS),
        '</seq></details>',
        '<details><summary>G1p1 model and evidence for the adapter junction</summary>',
        info(chem.SPEC.CAVEAT),
        '<p><a href="01_umi_4c.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
