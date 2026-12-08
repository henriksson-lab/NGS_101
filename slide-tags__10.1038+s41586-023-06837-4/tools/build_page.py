#!/usr/bin/env python3
"""Build branch-qualified Slide-tags sequencing and molecular views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import slide_tags as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "slide-tags.html"


def render() -> str:
    graph = M.protocol_graph()
    branch_views = {}
    primer_details = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
        branch_views[heading] = (
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption), info(intro),
        )
        if primers:
            primer_details.append(sp.section(
                library, primers, heading=heading, required_roles=(),
                acquisition_unspecified=True, show_read_content=False,
            ))
    caveat, discrepancy = M.CAVEAT.split("<b>Published discrepancy:</b>", 1)
    readout = sp.read_spec_table((
        sp.read_spec("Sequencing output", "unassigned",
                     "Gene expression: nuclear cDNA with droplet barcode and UMI", "include"),
        sp.read_spec("Sequencing output", "unassigned",
                     "TAGS cell-barcode FASTQ: 16-base cell barcode and 12-base feature UMI",
                     "extract"),
        sp.read_spec("Read 2", "unassigned",
                     "TAGS spatial library, inferred guide-based layout: puck code at bases 1–8 and 27–32",
                     "extract"),
        sp.read_spec("Read 1", "unassigned", "Multiome ATAC guide: genomic fragment from the Read 1N end",
                     "include"),
        sp.read_spec("Read 2", "unassigned", "Multiome ATAC guide: genomic fragment from the Read 2N end",
                     "include"),
        sp.read_spec("Sequencing output", "unassigned",
                     "SLAC and Multiome spatial libraries: native read placement unassigned",
                     "undetermined"),
    ), M.RNA_TAG_RUN_SCOPE)
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The droplet cell barcode links gene-expression reads to separate spatial-tag '
        'reads. The TAGS parser recovers a 14-base puck code from positions 1–8 and '
        '27–32 of its spatial FASTQ input. That code identifies the bead location. '
        'The Multiome branch also produces ATAC reads from tagged nuclei.</p>',
        readout, info(M.ATAC_RUN_SCOPE),
        *branch_views["RNA library (3′ branch)"],
        *branch_views["Spatial-tag library (3′ branch, TAGS arrays)"],
        '<p>TAGS read placement follows the 10x feature-library guide and the authors’ '
        'parser. Study-specific cycle masks remain unassigned.</p>',
        '<h2>From the mapped TAGS puck to the 3′ RNA and spatial libraries</h2>',
        '<p>Photoreleased bead oligos enter nearby nuclei. In each droplet, the RNA '
        'and feature primers copy the two molecule classes with a common cell '
        'barcode. A size split retains the cDNA fraction and the short spatial '
        'copies on separate paths into their library PCRs.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tags_freed", "tags_array"),
            ("tags_tagged", "tags_tissue"),
            ("tags_rt_mixture", "tags_gem"),
            ("tags_cdna_fraction", "tags_cdna_pcr_product"),
            ("tags_gex_end_prepared", "tags_cdna_fraction"),
            ("tags_gex_adapted", "tags_gex_fragment_spri_retained"),
            ("tags_gex_index_pcr_product", "tags_gex_post_ligation_retained"),
            ("tags_tag_pcr_product", "tags_supernatant_cleanup_retained"),
        )),
        '<div class="caveat"><b>Published SLAC discrepancy.</b>' + discrepancy + '</div>',
        '<details><summary>SLAC brain RNA and spatial library endpoints</summary>',
        *branch_views["RNA library (SLAC brain)"],
        *branch_views["Spatial-tag library (SLAC brain)"], '</details>',
        '<details><summary>Multiome RNA, ATAC and spatial library endpoints</summary>',
        *branch_views["RNA library (Multiome branch)"],
        *branch_views["ATAC library (Multiome branch)"],
        *branch_views["Spatial-tag library (Multiome branch)"], '</details>',
        '<details><summary>Primer placement, parser and guide evidence</summary>',
        info(caveat), *primer_details, '</details>',
        '<details><summary>Key oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>', '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
