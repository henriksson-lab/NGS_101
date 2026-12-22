#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import telopcr as M
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "telopcr-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["submitted_library"]
    submitted = graph.materials["submitted_library"]
    if plan.library.top() != submitted.chemical_state.pass_sequence:
        raise ValueError("the displayed telomere circle differs from the sequencing circuit")
    return assemble_page(graph, (
        head("TeloPCR-seq"),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>TeloPCR-seq</h1>',
        '<p class="research-notes"><a href="01_telopcr-seq.html">Research notes</a></p>',
        info('Bennett et al. (2016), <a href="https://doi.org/10.1002/1873-3468.12444">FEBS Letters</a>.'),
        '<h2>How native telomeres become circular sequencing templates</h2>',
        '<p>A blocked anchor joins the native <i>Schizosaccharomyces pombe</i> telomere 3′ end. Amplification with '
        'the anchor and a subtelomeric primer preserves the terminal repeat tract '
        'between those two ends. Hairpins close the amplicon for circular consensus sequencing.</p>',
        '<p>The period 250-bp checklist supports a conditional A/T junction. '
        'The exact Yale kit revision remains unresolved. The article’s Methods and Figure 1A '
        'name different concentrators for primer removal.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("anchored_end", "chromosome_end"),
            ("amplicon", "anchored_pcr_aliquot_1"),
            ("polished_amplicon", "purified"),
            ("tailed_amplicon", "recover_end_repair_eluate"),
            ("library", "recover_a_tailed_eluate"),
            ("bound_library", "recovered_circle_stock"),
            ("submitted_library", "bound_library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(submitted.state,
              caption="INFERRED — circular template with a telomere amplicon between two standard SMRTbell hairpins"),
        sp.read_spec_table([
            sp.ReadContent(role, "variable", "Repeated passes around the fission yeast telomere amplicon",
                           plan.read_uses[role])
            for role in plan.acquired_roles
        ], "PacBio RS consensus combines multiple passes. The drawing carries the conditional A/T seam "
           "pairs, with both native Yale hairpins and the occupied primer site open."),
        f'<p>The day-1 wild-type Taq/primer 1 archive contains '
        f'{M.ARCHIVE_SPOTS:,} single stored records with a mean length of {M.ARCHIVE_MEAN_LENGTH:.2f} '
        'bases. The archive lists no original movie files or run settings for this preparation. '
        f'<a href="{M.ARCHIVE_SOURCE}">SRA SRR1425916 (WT01_Taq)</a></p>',
        f'<p>The authors report {M.REPORTED_TELOMERES:,} telomeres for this library after analysis. '
        'They searched the consensus sequence for both PCR-primer regions with up to two mismatches '
        'and required at least one GGTTAC repeat core. Telomere length was measured from the first '
        'base after subtelomeric primer 1, at the repeat boundary in the cloned reference. '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5561429/">Analysis methods and Table 1</a></p>',
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<details><summary>Oligo orders, filter discrepancy and conditional hairpin contacts</summary>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        panel(M.period_overhang_reference().rows(),
              caption="Published T-overhang adapter and calculated C2 contact in a period comparison"),
        '<p>The June 2013 PacBio guide links the 250 bp procedure to a T-overhang hairpin. '
        'Its Figure 5 gives the 44-base order with a 5′ phosphate. Pham et al. print the same '
        'order for a separate PacBio C2 control, which supports the calculated contact shown here. '
        'The exact Yale stock and occupied primer site remain open. '
        f'<a href="{M.PERIOD_OVERHANG_GUIDE}">PacBio 2013 guide, Figs. 5 and 7</a> · '
        f'<a href="{M.PHAM_CONTROL_SOURCE}">Pham et al., p. 1495</a></p>',
        '<seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        '</div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
