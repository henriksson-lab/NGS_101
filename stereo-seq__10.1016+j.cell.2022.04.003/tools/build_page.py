#!/usr/bin/env python3
"""Build the Stereo-seq expression-library route and sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import stereo_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "stereo-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    circle = graph.materials["library_circle"].chemical_state
    if M.expression_read2_match(circle):
        raise ValueError("The printed Read 2 order unexpectedly lands on the expression circle model")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The patterned capture array gives each captured transcript a spatial '
        'coordinate and a molecular identifier.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>From surface capture to expression-library nanoballs</h2>',
        '<p>A separate SE25 run first maps each 25-base CID to a chip coordinate. '
        'The surface oligo subsequently contributes the CID and MID to the captured cDNA.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("switched", "capture_surface"),
                        ("linear", "library_pcr_aliquot"),
                        ("library", "linear")),
        ),
        '<details><summary>Source discrepancies, contacts and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(M.expression_repeat(circle, show_read1=True).rows(), cls="long",
              caption="Expression-library DNA nanoball with a candidate Read 1 contact"),
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        '<p>Library F reconstructs the beginning of the published Read 1 site. On this '
        'candidate repeat, the primer’s 3′ end reaches the first CID base. '
        'The inferred read path crosses 25 CID bases, 15 dark cycles over the capture '
        'handle, and 10 MID bases. The dark cycles account for the difference between '
        'the physical span and the reported 35 bases. The original DNBSEQ-Tx settings '
        'remain open.</p>',
        '<p>The article-period SAW workflow reads CID and MID as adjacent fields in its '
        'Read 1 FASTQ input. The workflow consumes those fields after acquisition and '
        'leaves open where the handle was skipped or removed in the selected run. '
        f'<a href="{M.SAW_ARTICLE_PERIOD_URL}">Author workflow input offsets</a>.</p>',
        f'<p>The matched mouse section {M.EXPRESSION_SECTION} includes four paired runs on '
        f'{M.EXPRESSION_INSTRUMENT}, from {M.EXPRESSION_RUN} through {M.EXPRESSION_TRIM_NAMED_RUN}. '
        f'Only the deposited filenames for {M.EXPRESSION_TRIM_NAMED_RUN} contain <code>read_trim</code>. '
        'The trim coordinates, instrument submodel and sequencing reagent revision remain open. '
        f'<a href="{M.EXPERIMENT_METADATA_URL}">CNSA experiment metadata</a></p>',
        '<p>The drawing shows the candidate complementary repeat. The original RCA initiation '
        'site is unassigned. The printed MDA primer fits one arm of this candidate repeat and '
        'could initiate second-strand copying. The printed Read 2 oligo matches the separate chip '
        'circle seam. Its contact for reading expression cDNA and the physical Read 2 entry '
        'remain open.</p>',
        '<details><summary>Candidate MDA contact and printed Read 2 oligo</summary>',
        panel(M.expression_mda_reference(circle).rows(), cls="long",
              caption="Candidate MDA contact on the expression-library DNB"),
        f'<p><a href="{M.MDA_PLATFORM_SOURCE}#page=3">MGI paired-end MDA example, '
        'Figure 2</a>. The historical Tx primer assignments remain unverified.</p>',
        panel(M.chip_seam_read2_reference().rows(),
              cls="long", caption="Printed Read 2 oligo paired to the chip circle seam"),
        f'<p><a href="{M.PATENT_URL}">BGI patent Example 2 and its dark cycles</a> · '
        f'<a href="{M.FF_MANUAL_URL}">Later STOmics library handbook, Figure 2</a></p>',
        '</details>',
        AnnotationSlot.SEQUENCING, '</section></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
