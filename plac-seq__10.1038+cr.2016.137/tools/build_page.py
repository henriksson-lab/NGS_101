#!/usr/bin/env python3
"""Build native PLAC-seq library workflow and paired-read interpretation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "plac-seq.html"


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    reads = sp.read_spec_table(tuple(
        sp.read_spec(role, "unassigned", "Genomic mate aligned independently before contact pairing",
                     plan.read_uses[role])
        for role in plan.acquired_roles
    ), plan.limitation)
    return assemble_page(graph, (
        head(spec.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE), info(spec.SUMMARY),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two genomic mates come from opposite ends of one enriched '
        'contact fragment. Separate alignments are paired computationally '
        'to identify the genomic loci.</p>',
        reads,
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption="Representative indexed-library order with "
                                  "unassigned ends around the copied MboI GATCGATC junction."),
        '<h2>From proximity ligation to a protein-anchored library</h2>',
        '<p>After in-nucleus ligation and shearing, immunoprecipitation selects '
        'chromatin associated with the antibody target. Streptavidin then '
        'retains the biotin-bearing DNA junctions from that fraction. The '
        'selected DNA is repaired, adapter-ligated and copied for sequencing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "digested"), ("sheared", "contacts"),
            ("chip", "chip_input"), ("purified_chip_dna", "chip"),
            ("enriched", "purified_chip_dna"), ("end_repaired", "capture_workup_retained"),
            ("a_tailed", "end_repair_workup_retained"),
            ("adapter_ready", "tailing_workup_retained"),
            ("library_amplified", "washed_contacts"),
        )),
        '<details><summary>Source scope and contact-pair filtering</summary>',
        info(spec.FINAL_CAPTION), info(spec.CAVEAT), HandoffSection(),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
