#!/usr/bin/env python3
from html import escape
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import fs_pcrfree as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT=HERE.parent/"nebnext-ultra-ii-fs-dna-pcr-free.html"


def render() -> str:
    graph = M.protocol_graph()
    state = graph.materials["library"].state
    i7, i5_forward, i5_reverse = M.E7395_A1_INDEX_READS
    reads = (
        sp.read_spec("Read 1", "run-dependent", "Genomic insert in the forward read", "include"),
        sp.read_spec("Index 1 (i7)", "8 or 20", "8-base sample index followed by a 12-base UMI in UMI mode", "demultiplex"),
        sp.read_spec("Index 2 (i5)", "8", "Sample index", "demultiplex"),
        sp.read_spec("Read 2", "run-dependent", "Genomic insert in the opposing read", "include"),
    )
    return assemble_page(graph, [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        '<p>The selected high-input genomic route ligates full-length UDI–UMI adapters '
        'and retains their forked ends.</p>',
        '<h2>Retained molecular route</h2>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("ligated", "dna"), ("cleanup_retained", "ligated"),
            ("size_select_retained", "cleanup_retained"), ("library", "size_select_retained"),
        )),
        '<p>Separate aliquots go to qPCR and fragment sizing. The forked adapters slow migration '
        'on the Bioanalyzer, so the apparent size is larger than the actual fragment size.</p>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(state.rows(), cls="long", caption=(
            "INFERRED — recovered forked library with standard TruSeq-style P5 and P7 adapter arms. "
            "The index and UMI windows use the September 2025 companion design.")),
        sp.read_spec_table(reads, "Reference settings from the September 2025 and June 2026 companion guides. "
                           "This preparation specifies no executed run or exact primer contact."),
        '<p>NEB lists TruSeq HT sequencing-primer compatibility for these UDI–UMI adapter sets. '
        'On the drawn standard adapter arms the Read 1 and Read 2 TruSeq primers pair over their full '
        'length, ending at the ligated T/A. NEB does not print the complete adapter strands, so the arms '
        'are inferred; NEB\'s trim strings match the drawn read-through tracts. '
        'Some older single-read flow cells require Illumina’s dual-index primer box to acquire both indices. '
        f'<a href="{escape(M.NEB_STANDARD_SEQUENCING)}">NEB sequencing-primer guidance</a>.</p>',
        f'<p>For E7395 well A1, the vendor lists <code>{i7}</code> as the expected i7 sequence. '
        f'The i5 read is <code>{i5_forward}</code> in the forward workflow or '
        f'<code>{i5_reverse}</code> in the reverse-complement workflow. These are expected index '
        'read sequences for that example well; the model leaves i5 and i7 as windows because the '
        'preparation selects no well.</p>',
        '<p>The earlier E7395 Set 1 manual specifies an 11-base UMI and 19 Index 1 cycles with UMI. '
        f'NEB also depicts the 11-base UMI on its 2022 PCR-free product diagram. '
        f'<a href="{escape(M.EARLY_E7395_GUIDE)}">E7395 Set 1 manual, February 2021</a> · '
        f'<a href="{escape(M.NEB_PCR_FREE_2022)}">NEB PCR-free product diagram, 2022</a></p>',
        AnnotationSlot.SEQUENCING,
        '</section>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Vendor source revisions and later sequencing recommendations</summary>',
        info(M.SOURCE), info(M.SOURCE_LIMITATION),
        '<p>The standard TruSeq sequencing primers are Read 1 '
        f'<code>{M.TRUSEQ_READ1}</code> and Read 2 <code>{M.TRUSEQ_READ2}</code>. '
        'Both sites are complete on the drawn (inferred) standard adapter arms, which contain '
        'NEB’s published trim strings. '
        f'<a href="{escape(M.ILLUMINA_TRUSEQ_CD)}">Illumina TruSeq CD adapter sequences</a>.</p>',
        '<p>NEB’s coverage benchmark reports using 250 ng of NA19240 DNA to prepare libraries sequenced on a NovaSeq 6000 '
        'S4 v1.5 flow cell at 2 × 150 bases. The benchmark reports downstream adapter trimming and '
        'leaves the adapter lot and public run accession open. '
        f'<a href="{escape(M.NEB_PCR_FREE_BENCHMARK)}">NEB E7430 product data, Fig. 2</a>.</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
