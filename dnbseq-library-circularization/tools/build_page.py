#!/usr/bin/env python3
"""Build the MGI circularization and downstream sequencing schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import dnbseq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "dnbseq.html"


def render() -> str:
    graph = M.protocol_graph()
    nanoball = graph.materials["dna_nanoball"]
    plan = graph.sequencing[nanoball.id]
    read1_contact, read2_contact = M.candidate_insert_contacts()
    # Local primer contacts are reference windows, not additional final molecules.
    entries = panel([*read1_contact.rows(), *read2_contact.rows()], cls="long",
                    caption="Candidate insert entries from the published MGI primers")
    entries = entries.replace("<svg ", '<svg data-chem-reference="true" ', 1)
    barcode_entries = panel(
        [row for scene in M.candidate_barcode_contacts() for row in scene.rows()],
        cls="long", caption="Older MGI barcode-primer contacts on the representative templates",
    ).replace("<svg ", '<svg data-chem-reference="true" ', 1)
    retained = workflow_from_protocol_graph(
        graph, nanoball.id, omit_unchanged={"stop_digestion", "allocate_circle_qc", "allocate_dnb_qc"},
    )
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2>From indexed duplex to DNA nanoball</h2>',
        '<p>The illustrated input is an indexed PCR product from the MGIEasy UDB Universal '
        'Library Prep Set. The two UDB primers supply sample identifiers on opposite '
        'ends of the insert. On the phosphorylated reference strand, Barcode 2 lies '
        'near the 5′ end and Barcode 1 lies farther away. The manufacturer prints both '
        'terminal arms of this strand, which are joined in the inferred circle.</p>',
        '<p>The purified single-stranded circle is the circularization kit endpoint. '
        'The illustrated G400RS PE100 continuation primes the circle, makes complementary tandem copies '
        'and checks DNB concentration on a separate aliquot. The result qualifies the retained '
        'DNBs for the separate loading mixture and subsequent flow-cell loading. '
        f'<a href="{M.G400RS_IFU_V10}#page=41">G400RS sequencing set v10.0, §4.4</a></p>',
        workflow_panel(retained, cls="long", caption="Circularize the indexed library and copy the purified circle"),
        '<p>The cartridge for this Paired-End 100 run carries AD153 Barcode Primer 3 in '
        'well 4 and the MDA mixture in well 15. The loaded array and cartridge enter the same run.</p>',
        '<details><summary>Full preparation, cleanup and material outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 measures the insert on the copied repeat. Read 2 measures its opposite end from the '
        'second-strand template. Two barcode reads identify the sample.</p>',
        panel(nanoball.state.rows(), cls="long",
              caption="Complementary UDB repeat with unresolved sequencing boundaries"),
        '<p>The <a href="' + M.PRIMER_SHEET + '">January 2021 MGI primer sheet</a> '
        'gives complete candidate footprints at both insert entrances. Read 1 primes '
        'the copied repeat. Read 2 primes the opposite template made during paired-end sequencing.</p>',
        entries,
        sp.read_spec_table(M.READ_SPECS, plan.limitation),
        f'<p>The cycle counts are from the <a href="{M.G400RS_GUIDE}#page=19">March 2024 G400RS '
        'quick-start example</a>. In the March 2022 configuration, the FCL PE100 set 1000016950 V3.1 '
        'contains flow cell 1000016985 and sequencing kit 1000016949. '
        'The occupied insert and barcode primer sites remain open. '
        f'<a href="{M.G400RS_STOCK_MANUAL}#page=16">2022 sequencing set</a> · '
        f'<a href="{M.G400RS_STOCK_MANUAL}#page=58">2022 dual-barcode cartridge</a></p>',
        '<p>The 2025 G400 software guide combines the Barcode 1 and Barcode 2 '
        f'file values in that order. The illustrated UDB-57 entry would be <code>{M.UDB57_COMBINED_CSV}</code>. '
        'These are decoding strings. '
        f'<a href="{M.G400_SOFTWARE_GUIDE}#page=21">G400 software guide, Fig. 12</a></p>',
        '<p>The closed product carries the printed terminal arms into each repeat. '
        'The splint contact and physical barcode register remain open. '
        'The drawing shows one traversal of the circle at a schematic origin.</p>',
        '</section>',
        '<details><summary>Older barcode-primer contacts</summary>',
        '<p>The January 2021 sheet gives candidate contacts beside the two barcode windows. '
        'The CoolMPS comparison lists AD153 Barcode Primer 3 as component 1000020833 '
        'in kit 1000020834. The order and occupied register of that stock remain open. '
        f'<a href="{M.G400RS_COOLMPS_MANUAL}#page=11">CoolMPS manual, Table 2-5</a></p>',
        barcode_entries,
        '</details>',
        '<details><summary>Splint contact and kit boundaries</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>UDB barcode file example and adapter motifs</summary>',
        f'<p>The manufacturer lists UDB-57 Barcode 1 as <code>{M.UDB57_BARCODE_FILE["Barcode 1"]}</code> '
        f'and Barcode 2 as <code>{M.UDB57_BARCODE_FILE["Barcode 2"]}</code> for '
        '<code>barcode.csv</code>. The physical strand register and orientation of these entries '
        'remain open.</p>',
        f'<p><a href="{M.UDB_PREP_URL}">UDB Universal Library Prep Set 4.0</a> · '
        f'<a href="{M.UDB_PRIMER_KIT_URL}">UDB Primers Adapter Kit 5.0</a> · {M.PLATFORM_SOURCE}</p>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
