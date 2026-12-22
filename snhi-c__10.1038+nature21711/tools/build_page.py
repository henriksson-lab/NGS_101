#!/usr/bin/env python3
from html import escape
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snhic as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "snhi-c.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "sequenced_lane_library",
        caption=("INFERRED — pronucleus library fragment carrying the GATC contact, drawn with the VBCF "
                 "default TruSeq single-index arms. The per-sample i7 bases are not reported by Flyamer et al. or GEO."),
        reads=(
            SourceRead("Read 1", 125, "Genomic DNA from one end of the amplified and sheared fragment.", "include"),
            SourceRead("Read 2", 125, "Genomic DNA from the opposite end of the same fragment.", "include"),
        ),
        after_html=(
            "<p>The HiSeq 2500 v4 recipe and matched mouse pronucleus deposit agree on "
            "125 bases per mate. Both submitted FASTQ names carry the likely sample index label "
            f"<code>{M.ARCHIVE_SAMPLE_INDEX_LABEL}</code>. A second pronucleus from the same lane has label "
            f"<code>{M.LANE_PEER_SAMPLE_INDEX_LABEL}</code>. Both labels equal six-base TruSeq LT index words "
            "(Index 19 and Index 9), consistent with the facility default TruSeq adapters drawn here. "
            "The executed index and index cycles remain open. "
            f'<a href="{escape(M.PRONUCLEUS_DEPOSIT.source_url, quote=True)}">Selected run</a> · '
            f'<a href="{escape(M.LANE_PEER_ARCHIVE_URL, quote=True)}">Same-lane run</a></p>'
            "<p>Iterative mapping and filtering use the two read positions to identify "
            "candidate restriction-fragment contacts.</p>"
        ),
    )
    return "\n".join([
        head(M.TITLE),
        f'<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(M.CITATION),
        '<h2>From the isolated pronucleus to the contact library</h2>',
        '<p>The isolated mouse pronucleus is fixed, washed out of formaldehyde and permeabilized before digestion. '
        'Ligation joins compatible DpnII ends in the nucleus and restores a single GATC site at the contact. '
        'The GenomiPhi V2 option amplifies the ligation mixture without biotin enrichment. '
        'Purified, sonicated DNA goes to the VBCF for library preparation with 300–1300 bp size selection. '
        'The facility’s individual reactions are not reported; the library ends are drawn with its default '
        'TruSeq adapters, marked inferred.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("digested", "dpnii_ready_nucleus"),
            ("contacts", "ligation_buffer_washed_nucleus"),
            ("amplified", "contacts"),
            ("fragmented", "diluted_sonication_input"),
            ("library", "fragmented"),
            ("sequenced_lane_library", "library"),
        )),
        readout.render(graph),
        '<details><summary>Historical VBCF Solexa procedure</summary>',
        '<p>The facility’s archived guide describes end repair, dA tailing, adapter ligation, '
        'gel selection and PCR enrichment. Its oligomix and primers are named by role. '
        'The GSM2110049 record gives the facility preparation name and NEB reagent vendor. '
        'The specific adapter stock and the timing of the 300–1300 bp selection remain open. '
        '<a href="https://web.archive.org/web/20170806122522id_/http://www.vbcf.ac.at/fileadmin/user_upload/NGS/Protocols/Sample_Preparation_for_Sequencing.pdf">Archived VBCF facility guide</a></p>',
        '<p>The 2014 Forskalle slides identify the facility-prepared default as “Default:TrueSeq (our adaptors)”, '
        'with 48 TruSeq barcodes, and describe a separate Request Report for individual processing. The schematic '
        'uses the standard TruSeq single-index arms as inferred vendor chemistry. The adapter lot, index member '
        'and primers the Flyamer specimen received remain open. '
        '<a href="https://web.archive.org/web/20170806143730id_/http://www.vbcf.ac.at/fileadmin/user_upload/NGS/csf.ngs.forskalle.presentation.pdf">Archived Forskalle request guide</a></p>',
        '</details>',
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
