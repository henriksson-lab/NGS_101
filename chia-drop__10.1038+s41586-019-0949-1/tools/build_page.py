#!/usr/bin/env python3
"""Build the native ChIA-Drop route and its sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "chia-drop.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    run_links = " and ".join(f'<a href="{run.source_url}">{run.accession}</a>'
                             for run in plan.deposited_reads)
    deposited_pair = " × ".join(str(length) for _, length in plan.deposited_reads[0].reads)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> starts with a 16-base GEM barcode and an eight-base '
        'random-primer UMI, followed by genomic sequence. ChIA-DropBox groups alignments by '
        'GEM barcode and merges overlaps to infer fragments. Grouped fragments support '
        'assignment to a candidate complex, with possible collisions in a droplet. '
        '<strong>Read 2</strong> contains genomic sequence and was reserved for future analysis. '
        'Sample index acquisition remains unassigned.</p>',
        panel(duplex_rows(plan.library, label="one compatible fragment library"), cls="long",
              caption="INFERRED — the Illumina arms bound one copied fragment carrying its GEM barcode and random-primer UMI."),
        f'<p>The publication reports 150-base mates on MiSeq. For HindIII ChIA-Drop Rep1, {run_links} '
        f'record {deposited_pair} deposited bases on HiSeq 4000.</p>',
        '<h2>How separate chromatin fragments acquire a shared barcode</h2>',
        '<p>The selected HindIII preparation retains chromatin complexes through sonication and partitioning. '
        'Separate genomic fragments in one GEM independently receive the same GEM barcode, '
        'without a proximity-ligation junction. The standard Genome v2 guide '
        'describes six random bases. The study Figure 1a and GEO sample support eight for this route.</p>',
        '<p>After release from the droplets, the finishing view follows a copy through A-tailing, '
        'a local inferred A:T junction, sample-index PCR and size selection around 600 bp. '
        'The paper names PN-120262 for finishing. '
        f'<a href="{M.GENOME_V2_GUIDE}">Chromium Genome v2 Rev A</a> identifies it as the i7 index kit '
        'and lists the library adapter separately. Exact commercial oligos, the distal junction '
        'and the selected index remain open.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("released", "digest_ready_nuclei"),
            ("copied", "gem_load_mix"),
            ("gem_released", "copied"),
            ("tailed", "recovered"),
            ("ligated", "tailed"),
            ("selected", "post_ligation_eluate"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Read table, run evidence and compatible Illumina primer sites</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        PrimerBindingSection("loaded_library", "Primer placement on the reference",
                             "Compatible Illumina sites", show_read_content=False),
        AnnotationSlot.INTRO,
        info(plan.limitation), '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
