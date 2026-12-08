#!/usr/bin/env python3
"""Build the plate, well and receptor readout for TIRTL-seq."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head

OUT = HERE.parent / "tirtl-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    definition = chem.DEFINITION
    plan = graph.sequencing["sequencing_library"]
    deposit, = plan.deposited_reads
    lengths = dict(deposit.reads)
    first_pcr = workflow_from_protocol_graph(
        graph, "pcr1_product", stop_steps=frozenset({"reverse_transcription"}),
    )
    second_pcr = workflow_from_protocol_graph(
        graph, "well_indexed_products", stop_steps=frozenset({"dilute_pcr1"}),
    )
    readings = (
        sp.read_spec("Read 1", None, "Starts at the plate barcode, then reads from the C side into the TCR insert", "extract_then_include"),
        sp.read_spec("Index 1 (i7)", None,
                     f"One {len(chem.WELL_I7)}-base member of the PCR II well-index pair", "undetermined"),
        sp.read_spec("Index 2 (i5)", None,
                     f"Second {len(chem.WELL_I5)}-base member of the same well-index pair", "undetermined"),
        sp.read_spec("Read 2", None, "Enters the TCR insert from the V side", "include"),
    )
    return "\n".join((
        head(definition.title), '<div class="wrap" data-protocol-complete="true">',
        '<h1>TIRTL-seq</h1>',
        f'<p class="research-notes"><a href="{definition.notes}">Research notes</a></p>',
        f'<p><a href="https://doi.org/{definition.doi}">{definition.citation}</a>. '
        'The schematic follows the reported 384-well library preparation.</p>',
        '<h2>Sequencing readout</h2>',
        '<p>Each amplicon carries sequence from one TCR chain. The inline barcode identifies the plate, '
        'and the dual index identifies the well. In the pooled-cell assay, α and β chains '
        'are paired computationally from their co-occurrence across replicate wells.</p>',
        sp.diagram(plan.library, plan.primers,
                   caption="INFERRED — compatible Nextera read directions for the published A1 index pair."),
        sp.read_spec_table(readings, plan.limitation),
        f'<p>The healthy-donor library <a href="{deposit.source_url}">{deposit.accession}</a> '
        f'contains {lengths["Read 1"]}-base Read 1 and {lengths["Read 2"]}-base Read 2 deposits '
        'from the 384-well preparation. These are archived mate lengths.</p>',
        '<h2>From separate TCR cDNAs to the plate- and well-indexed library</h2>',
        workflow_panel(first_pcr, cls="long", caption="PCR I marks the individual plate."),
        workflow_panel(second_pcr, cls="long", caption="PCR II marks the individual well before pooling."),
        '<details><summary>Full preparation, pooling and cleanup</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<details><summary>Primer orders and the separate manual preparation</summary>',
        *chem.oligos(),
        '<p>The separate <a href="https://doi.org/10.17504/protocols.io.kqdg3k6xpv25/v2">'
        'manual 96-well protocol v2</a> recommends 2 × 150 bases in step 50.</p>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
