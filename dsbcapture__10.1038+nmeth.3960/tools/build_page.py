#!/usr/bin/env python3
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info

OUT = HERE.parent / "dsbcapture.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    acquired_primers = tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles)
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>For native breaks in NHEK cells, Read 1 starts at the repaired break. '
        'Read 2 enters from the other end, created by shearing. Both mates '
        'contribute to duplicate identification, and the proximal mate supplies '
        'break positions. The physical i7 sequence is known for the AD06 example; '
        'its instrument acquisition is unassigned.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, acquired_primers, caption=chem.FINAL_CAPTION),
        '<h2>How the reads are built</h2>',
        '<p>In situ repair and modified P5 ligation label the break before DNA is '
        'extracted and sheared. Streptavidin selects the fragments that retain that '
        'end. The distal end receives modified P7, and PCR adds the sample index.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("labelled", "nuclei"), ("captured", "extracted"),
                        ("amplified", "captured"),
                        ("library_library", "pcr_cleanup_eluate")),
        ),
        '<details><summary>Oligo orders, run variants and primer sites</summary><seq>',
        *chem.oligos(), '</seq>',
        info(chem.CAVEAT), info(chem.SEQUENCING_INTRO),
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False,
                   read_length_basis=plan.read_length_basis),
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
