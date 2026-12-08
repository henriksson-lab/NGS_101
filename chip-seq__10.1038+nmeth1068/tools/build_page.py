#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chip_seq as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "chip-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the HeLa STAT1 experiment, a single 27-base read maps one oriented '
        'end of each sequenced ChIP fragment. The authors extended uniquely mapped '
        'reads in software to estimate fragment coverage and locate STAT1-enriched regions.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        sp.diagram(plan.library, plan.primers,
                   'INFERRED — the legacy Read 1 site points into the genomic insert. '
                   'The assignment of the unindexed Illumina arms to the study stocks '
                   'remains open.'),
        info(plan.limitation),
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        '<h2>From the immunoprecipitated fragment to the original library</h2>',
        '<p>Sonication fragments the chromatin, and immunoprecipitation '
        'selects STAT1-associated material. After crosslink reversal, the study '
        'recovers the 100–300 bp DNA fraction from the preparative gel. End repair '
        'and dA-tailing prepare the fragments for adapter ligation. After PCR '
        'and MinElute recovery, a separate QC aliquot is reserved from the '
        'library used for cluster generation.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_chromatin", "fixed_chromatin"),
            ("size_selected", "recovered_dna"),
            ("end_repaired", "gel_recovery_eluate"),
            ("da_tailed", "recover_repaired_dna_retained"),
            ("adapter_ligated", "recover_tailed_dna_retained"),
            ("amplified_dna", "pcr_input_10"),
        )),
        '<details><summary>Computed Read 1 contact on the legacy Illumina reference</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   show_read_content=False),
        '</details>',
        '<details><summary>Read trimming and estimation of STAT1 fragment coverage</summary>',
        '<p>Unmapped reads were iteratively trimmed and remapped. The authors '
        'combined uniquely mapped reads across the three replicates and used '
        'their oriented starts to estimate overlap coverage with a 174-base '
        'fragment model.</p>',
        '</details>',
        '<details><summary>Historical guide, representative PCR contact and alternate cycling</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
