#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "stlfr.html"


def render() -> str:
    graph = chem.protocol_graph()
    tag_contact, bead_contact = graph.materials["captured"].state.strands["bridge"].segs
    retained = workflow_from_protocol_graph(
        graph, "library", stop_steps=frozenset({"tagment"}),
        omit_unchanged=frozenset({
            "wash_capture", "wash_sds", "udg_high_salt", "wash_udg",
            "branch_magnetic_recovery", "branch_high_salt", "wash_branch", "pcr_gel_allocation",
        }),
    )
    circle_input = graph.materials[graph.steps["circle"].inputs[0].material]
    dnb_view = chem.dnb_reference(circle_input.state, show_contacts=True)
    run_links = ' · '.join(f'<a href="{chem.ENA_XML_ENDPOINT}{accession}">{name} run {accession}</a>'
                           for name, accession in chem.ARCHIVE_RUNS)
    return "\n".join([
        head(chem.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>stLFR &mdash; linked reads from long genomic DNA</h1>',
        info('<a href="https://doi.org/10.1101/gr.245126.118">Wang et al. (2019)</a> · '
             '<a href="https://doi.org/10.1038/protex.2018.116">Cheng et al. (2018)</a>'),
        '<p>The selected human GM12878 preparation follows the single-transposon route '
        'used for stLFR-1–3. Three bead codes link short reads from captured long molecules. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>How the reads acquire their co-barcode</h2>',
        f'<p>The workbook RNA bridge pairs with {len(bead_contact)} bases of the bead adapter and '
        f'{len(tag_contact)} bases of the transferred transposon tag. The two DNA ends meet at '
        'the nick that ligation seals. The branch adapter supplies the opposite PCR end.</p>',
        workflow_panel(retained, caption="Tagged genomic DNA to loaded DNA nanoballs"),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<details><summary>Full bead processing and nanoball preparation</summary>',
        protocol_graph_panels(graph),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(dnb_view.rows(), cls="long",
              caption="Candidate DNB repeat with compatible Read 2 and co-barcode contacts"),
        sp.read_spec_table(chem.READ_SPECS, 'Reported BGISEQ-500 output for the selected stLFR-1–3 route.'),
        '<p>Paired short-insert reads in the stLFR-1 and stLFR-3 archives corroborate the '
        'transferred-arm and bead-common regions. Read 2 reaches the common arm after '
        '<code>TCTGCTGAGTCGAGAACGTCTC</code>. The source leaves its physical origin and the '
        'native Read 1 primer contact open.</p>',
        '<p>The archive lists two submitted split-read files per run. '
        'The stLFR-3 experiment records 3′ branch ligation and paired BGISEQ-500. '
        'No instrument cycle allocation is assigned here. '
        f'{run_links} · <a href="{chem.ENA_XML_ENDPOINT}{chem.STLFR3_EXPERIMENT}">'
        'stLFR-3 experiment</a></p>',
        f'<p>The authors’ CNSA deposit lists stLFR-1 as {chem.CNSA_RUNS["ERR2755195"]} '
        f'and stLFR-3 as {chem.CNSA_RUNS["ERR2755200"]}. All four submitted mate-file '
        'checksums match the ENA originals. The co-deposit contains the same split-read '
        f'FASTQs for these runs. <a href="{chem.CNSA_EXPERIMENT_TABLE}">CNSA file metadata</a>.</p>',
        '<p>Three 10-base bead codes and two six-base linkers form the 42-position field. '
        'The original protocol places this field after Read 1 in the demultiplexer’s input. '
        'The resulting FASTQ headers carry the three numeric code IDs. '
        'The later author software associates barcode data with Read 2.</p>',
        '<p>The authors describe an optional sample barcode at the branch-adapter join, '
        'beside the genomic insert. Its use and bases are unassigned for these runs. '
        '<a href="https://patentimages.storage.googleapis.com/92/c5/98/0534aaf8e394b9/EP3790967B1.pdf">'
        'Inventor disclosure, paragraph 0052</a>.</p>',
        sequencing_limitation(graph.sequencing["library"]),
        '</section>',
        '<details><summary>Commercial cycle-count comparisons</summary>',
        '<p>The BGISEQ-500RS commercial recipe configures two 100-base reads and a '
        '42-base barcode read. The later T7RS stLFR PE100 instructions describe '
        'a different 254-cycle accounting with two 101-cycle reads including calibration, '
        '42 barcode cycles and 10 dual-barcode cycles. The study’s 254 total cycles '
        'leave its BGISEQ-500 breakdown open.</p>',
        '</details>',
        '<details><summary>Source oligos and the PCR2 daughter strand</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
