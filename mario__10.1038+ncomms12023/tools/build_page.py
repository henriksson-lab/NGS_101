#!/usr/bin/env python3
"""Build the ES-1 production workflow and readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "mario.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> starts with the copied sample index and random '
        'bases for duplicate removal, then reads one end of the RNA chimera. '
        '<strong>Read 2</strong> reads the opposite end. The Read 2 primer site '
        'and the read lengths remain unassigned.</p>',
        panel(duplex_rows(library, label="ES-1 library", unpaired=unpaired), caption=chem.FINAL_CAPTION),
        '<details><summary>ES-1 inline barcode and read handling</summary>',
        sp.read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        '</details>',
        AnnotationSlot.SEQUENCING,
        AnnotationSlot.INTRO,
        '<h2>From the RNA–linker junction to the selected ES-1 library</h2>',
        '<p>The two RNAs are joined by a biotinylated linker. The chimera '
        'is copied from its 3′ adapter and captured by the '
        'internal biotin. Released cDNA is circularized and reopened for the first '
        'PCR. Duplex-specific digestion removes rapidly reannealing templates. '
        'The recovered survivors feed the final PCR and size selection. Their native '
        'strand pairing remains unassigned.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("chimera", "p5_rna"),
            ("captured", "ligation_rna"),
            ("linear", "captured"),
            ("dsn_digest_mixture", "dsn_preamp_eluate"),
            ("selected_library", "production_pcr_template"),
        )),
        '<details><summary>Read 1 primer placement</summary>',
        sequencing_limitation(plan),
        sp.section(library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unplaced_reads=plan.unplaced_reads, show_read_content=False),
        '</details>',
        '<details><summary>DP5 and DP3 primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Oligo orders and research notes</summary>',
        '<seq>', *oligo_rows(chem.SPEC.oligos()), '</seq>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
