#!/usr/bin/env python3
"""Build branch-qualified Slide-tags sequencing and molecular views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import slide_tags as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "slide-tags.html"


def render() -> str:
    graph = M.protocol_graph()
    rna_route = workflow_from_protocol_graph(
        graph, "tags_rna_library", stop_steps=frozenset({"allocate_experiments"}),
        omit_unchanged=frozenset({
            "tags_allocate_recovery_tubes", "tags_pellet600", "tags_pool_pellets",
            "tags_filter40", "tags_stain", "tags_pellet200", "tags_gem_break",
            "tags_gem_recovery", "tags_gex_post_ligation", "tags_gex_post_pcr",
            "tags_rna_library_retain",
        }),
    )
    tag_route = workflow_from_protocol_graph(
        graph, "tags_tag_library", stop_steps=frozenset({"tags_spri_split"}),
        omit_unchanged=frozenset({"tags_supernatant_cleanup", "tags_tag_library_retain"}),
    )
    slac_route = workflow_from_protocol_graph(
        graph, "slac_tag_library", stop_steps=frozenset({"slac_partition"}),
        omit_unchanged=frozenset({"slac_gem_break", "slac_gem_recovery", "slac_tag_library_retain"}),
    )
    multi_tag_route = workflow_from_protocol_graph(
        graph, "multi_tag_library", stop_steps=frozenset({"multi_tag_take"}),
        omit_unchanged=frozenset({"multi_tag_library_retain"}),
    )
    multi_atac_route = workflow_from_protocol_graph(
        graph, "multi_atac_library", stop_steps=frozenset({"multi_split_eluate"}),
        omit_unchanged=frozenset({"multi_atac_library_retain"}),
    )
    branch_views = {}
    primer_details = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
        branch_views[heading] = (
            f'<h3>{heading}</h3>',
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption), info(intro),
        )
        if primers and heading not in ("RNA library (3′ branch)",
                                       "Spatial-tag library (3′ branch, TAGS arrays)",
                                       "ATAC library (Multiome branch)"):
            primer_details.append(sp.section(
                library, primers, heading=heading, required_roles=(),
                acquisition_unspecified=True, show_read_content=False,
            ))
    caveat, discrepancy = M.CAVEAT.split("<b>Published discrepancy:</b>", 1)
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From the mapped TAGS puck to the 3′ RNA and spatial libraries</h2>',
        '<p>Photoreleased bead oligos enter nearby nuclei. Recovered nuclei enter droplets, where the RNA '
        'and feature primers copy the two molecule classes with a common cell '
        'barcode. A size split retains the cDNA fraction and the short spatial '
        'copies on separate paths into their library PCRs.</p>',
        workflow_panel(rna_route, caption="Tissue section to the retained 3′ RNA library"),
        '<h2>From the short fraction to the spatial tag library</h2>',
        workflow_panel(tag_route, caption="Retained short spatial copies to the indexed TAGS library"),
        '<h2>From captured SLAC tags to the mouse hippocampus spatial library</h2>',
        '<p>The inferred puck–FB1 join puts the printed capture complement at the end of the tag. '
        'The 10x feature primer adds the cell barcode and UMI when it copies the tag. The short '
        'supernatant supplies the custom PCR. The inventors’ '
        f'<a href="{M.SLAC_US_PATENT}#page=5">Figure 2C</a> places the P5 hybrid on the puck side '
        'and the eight-index-base STAG primer family on the gel-bead side.</p>',
        workflow_panel(slac_route, caption="SLAC capture to the retained spatial-tag library"),
        '<h2>Index the retained Multiome spatial-tag fraction</h2>',
        '<p>The short spatial-tag material comes from the step 4.3 supernatant. '
        'The two custom PCR primers supply the P5 and P7 ends and their indexes.</p>',
        workflow_panel(multi_tag_route, caption="Cleaned Multiome supernatant to the indexed spatial-tag library"),
        '<h2>Index the retained Multiome ATAC fraction</h2>',
        '<p>The separate bead eluate supplies the ATAC indexing PCR. The resulting '
        'library retains its GEM barcode on the P5 side.</p>',
        workflow_panel(multi_atac_route, caption="Bead eluate to the indexed Multiome ATAC library"),
        '<details><summary>Array photorelease, full preparation and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<div class="caveat"><b>Published SLAC discrepancy.</b>' + discrepancy + '</div>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The droplet cell barcode links nuclear gene-expression reads to separate spatial-tag '
        'reads. The puck barcode identifies the bead location.</p>',
        '<h3>RNA library from the 3′ TAGS experiment</h3>',
        SequencingReadout(
            "tags_rna_library",
            caption="3′ v3.1 RNA library from the study-cited CG000317 Rev C",
            note="The guide-based Read 1 site enters the 16-base cell barcode followed by a "
                 "12-base UMI. Read 2 enters cDNA. The study-selected index members and "
                 "cycle allocations remain unspecified.",
        ).render_library(graph),
        '<h3>Spatial-tag library from the 3′ TAGS experiment</h3>',
        SequencingReadout(
            "tags_tag_library",
            caption="Derived Cell Surface Protein library with the copied TAGS puck sequence",
            note="The author parser reconstructs a 14-base puck code from positions 1–8 and 27–32 "
                 "of its spatial FASTQ input. The seventh J7 base is carried by the molecule.",
        ).render_library(graph),
        '<h3>Spatial-tag library from the mouse hippocampus SLAC experiment</h3>',
        SequencingReadout(
            "slac_tag_library", caption=M.SLAC_CAPTION,
            note="The PCR arms define both ends. The STAG bases are inferred from the "
                 "figure and the matching Nextera and P7 arms. The compatible puck-side contact reads "
                 "into J8, and the opposite contact enters the 16-base cell barcode "
                 "followed by the 12-base UMI. The contact names are candidate mate assignments.",
        ).render_library(graph),
        info("The 42-base field fits the printed J8, 18-base linker, J7, N7 and VV block. "
             "The spatial parser takes positions 1–8 and 27–32 for the puck barcode. "
             "The 28-base field fits the 16-base cell barcode followed by the 12-base UMI. "
             "These candidate assignments use the "
             '<a href="https://github.com/broadchenf/Slide-tags/blob/main/cell_barcode_matcher.R">authors’ processing code</a> '
             "and the deposited field lengths. The actual mate labels, index bases and trimming remain open."),
        '<h3>Spatial-tag library (Multiome branch)</h3>',
        SequencingReadout(
            "multi_tag_library",
            caption="Multiome spatial-tag PCR product",
            note="The published custom primers define the outer ends. The puck design, "
                 "capture junction, Read 1 and Read 2 contacts and index cycles remain open. "
                 "The shown i7 entry is compatible with the printed P7-side sequence.",
        ).render_library(graph),
        '<h3>ATAC library (Multiome branch)</h3>',
        SequencingReadout(
            "multi_atac_library",
            caption="Multiome ATAC library from the study-cited CG000338 Rev F",
            note="The guide-based mate contacts flank the accessible fragment. The guide "
                 "places the GEM barcode and spacer next to the i5 entry. The study's "
                 "ATAC index member and read cycles remain open.",
        ).render_library(graph),
        '</section>',
        '<details><summary>SLAC brain RNA library endpoint</summary>',
        *branch_views["RNA library (SLAC brain)"], '</details>',
        '<details><summary>Multiome RNA library endpoint</summary>',
        *branch_views["RNA library (Multiome branch)"], '</details>',
        '<details><summary>Primer placement, parser and guide evidence</summary>',
        info(caveat), *primer_details, AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Key oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>', '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
