#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels, strand_row
from page import head, info

OUT = HERE.parent / "nice-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The paired genomic reads map DNA copied from the biotin-enriched '
        'fragments. Accessibility is inferred from capture of the internally '
        'labeled DNA. The read endpoints follow later random shearing. The '
        'matched HCT116 deposit reports NextSeq 500 paired reads; '
        'the cycle counts, indexing and exact primer entry remain unassigned.</p>',
        sp.read_spec_table(chem.READ_SPECS),
        panel([strand_row(plan.library, prefix="5'- ", suffix=" -3'")], cls="long",
              caption="Regional view of the sequencing copy with both "
                      "Illumina-compatible ends unassigned."),
        '<p>The paper and sample deposit give different DNA polymerase I amounts, '
        'deproteinization times and wash-detergent concentrations.</p>',
        '<h2>How the reads are built</h2>',
        '<p>Nicking and nick translation mark exposed chromatin with internal '
        'biotin. After shearing and adapter addition, streptavidin selects the '
        'marked fragments. PCR makes the sequencing copies from the selected '
        'bead-bound DNA.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("labelled_chromatin", "nuclei"), ("fragments", "purified_dna"),
                        ("bound_library", "fragments"), ("sequencing_library", "pcr_aliquot")),
        ),
        '<details><summary>Run evidence and differences between the sources</summary>',
        info(plan.limitation), f'<div class="caveat">{chem.CAVEAT}</div>',
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
