#!/usr/bin/env python3
"""Build the readout and retained SMRTbell route for Express 2.0."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import smrtbell2 as M
import seqprimers as sp
from chemdraw import (annotation_rows, panel, protocol_graph_panels, strand_row,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info

OUT = HERE.parent / "smrtbell-express-2-0.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_complex"]
    workflow = workflow_from_protocol_graph(
        graph, "sequencing_complex", stop_steps=frozenset({"repair_damage"}),
        omit_unchanged=frozenset({"allocate_library_quant"}),
    )
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<p>The example follows sheared human genomic DNA through the unbarcoded Express 2.0 '
        'route without additional size selection or optional cleanup of the polymerase-bound complex.</p>',
        '<h2>From repaired DNA to the Sequel loading complex</h2>',
        '<p>A concentration measurement on a separate library aliquot informs Sequel Sample Setup. '
        'Sample Setup uses the library and reagent choices to set up primer annealing and polymerase '
        'binding for the retained stock.</p>',
        workflow_panel(workflow, cls="long",
                       caption="Genomic duplex to polymerase-bound template for Sequel diffusion loading"),
        '<details><summary>Full preparation, library fractions and loading</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel((*M.closed_template_rows(), *M.local_primer_rows()), cls="long",
              caption="INFERRED — closed SMRTbell with standard hairpins at the two source-supported A/T contacts"),
        '<p>Both hairpins carry the adapter dT paired to the insert dA. They are drawn as the '
        'standard SMRTbell overhang hairpin (inferred), because PacBio does not print the '
        'Overhang Adapter v3 body. Sequencing Primer v4 pairs once within the 27-base loop, '
        'and the polymerase extends from its 3′ end into the stem and then the insert. '
        'The drawn hairpin widths are schematic.</p>',
        sp.read_spec_table((
            sp.ReadContent(role, "movie-dependent; repeated passes",
                           "Loop, stem, adapter dT and insert, then the opposite insert strand "
                           "after the second hairpin", plan.read_uses[role])
            for role in plan.acquired_roles),
            "One continuous polymerase read follows the closed template from the primed loop. "
            "Successive insert passes alternate between the two strands. The primer contact is "
            "computed on the inferred standard hairpin."),
        '<p>A polymerase repeatedly follows both strands of the closed template. '
        'Circular consensus combines the insert passes into one sequence. '
        'The first recorded base depends on run setup, including optional pre-extension.</p>',
        '<p>The contemporary training recommends 2–8 pM on plate for the selected Sequel '
        'diffusion-loading route without further size selection and depicts a 10-hour movie. '
        'These are setup recommendations.</p>',
        '</section>',
        '<details><summary>One polymerase traversal</summary>',
        panel([strand_row(plan.library), *annotation_rows(plan.library)], cls="long",
              caption="Traversal order through the two insert strands on one closed molecule."),
        '</details>',
        '<details><summary>Adapter-end evidence and Sequencing Primer v4</summary>',
        info(M.SOURCE), f'<p>{M.PRIMER_EVIDENCE} {M.SAMPLE_SETUP} '
        f'<a href="{M.KIT_SDS}">PacBio 2018 stock table</a></p>',
        panel(M.barcoded_reference_rows(), cls="long",
              caption="Sequencing Primer v4 on the published 27-base barcoded comparator loop"),
        '<p>Both adapter diagrams on slide 14 show the same 27-base loop next to distinct '
        'barcoded stems. This reference supports the local match while leaving the exact loop '
        'and ligation seams of unbarcoded adapter 101-654-000 open.</p>',
        '<seq>', *M.oligos(), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
