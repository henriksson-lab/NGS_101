#!/usr/bin/env python3
"""Source-transcription boundary for VASA-seq's external supplement."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import revcomp
from checks import Check, Source, have
from storage import sources_root
from vasa import (DROP_COMMON, INDEX_LEN, P5, P7, RA3, RTP, drop_i5_primer, drop_i7_primer,
                  plate_primers, protocol_graph)

check = Check()
table = Source(
    sources_root() / HERE.parent.name / "s41587-022-01361-8_41587_2022_1361_MOESM13_ESM.xlsx.txt",
    "Defining publication Supplementary Table 12",
)
if have(check, table):
    orders = {}
    for line in table.path.read_text().splitlines():
        columns = line.split("\t")
        if len(columns) >= 2:
            orders[columns[0]] = columns[1]
    check("VASA-drop RA3 including end modifications",
          orders["RA3 oligonucleotide for VASA-drop"], f"5rApp/{RA3}/3SpC3")
    check("VASA-drop complete RTP", orders["RTP oligonucleotide for VASA-drop"], RTP)
    for label, platform, constructor in (("i5", P5, drop_i5_primer), ("i7", P7, drop_i7_primer)):
        prefix = f"VD_ILMN8_{label}_"
        printed = [order for name, order in orders.items() if name.startswith(prefix)]
        check(f"Number of published {label} primer orders", len(printed), 46)
        rebuilt = [constructor(order[len(platform):len(platform) + INDEX_LEN]).top()
                   for order in printed]
        check(f"Whole {label} primer orders match Supplementary Table 12", rebuilt, printed)
check("Complete candidate plate RP1 matches the Illumina reference order",
      plate_primers()[0].top(), "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA")
graph = protocol_graph()
check("VASA-drop first-strand synthesis uses the source enzyme before heat stop and demulsification",
      (graph.steps["drop_rt"].inputs[2].material,
       graph.steps["drop_stop_rt"].inputs[0].material,
       graph.steps["drop_demulsify_cdna"].inputs[0].material),
      ("drop_rt_enzyme", "drop_first_strand", "drop_heat_stopped_cdna"))
plate = graph.sequencing["plate_pcr_cleanup_2_library"]
check("Candidate plate library keeps both PCR-added flow-cell arms",
      [plate.library.segments[0].name, plate.library.segments[-1].name],
      ["P5", "P7 complement"])
check("The candidate plate PCR binds the actual copied RA5 arm",
      graph.steps["plate_pcr"].geometry.contacts[0].primer.top(), plate_primers()[0].top())
drop = graph.sequencing["drop_pcr_cleanup_2_library"]
founding = graph.steps["drop_founder_cycles"].geometry
contact, = founding.bindings()
check("The founding PCR uses the published i7 3′ tail on the real recovered cDNA",
      contact.template.top()[slice(*contact.site())], revcomp(DROP_COMMON))
check("The inferred i7 daughter carries P7 and the open readout displays its complement",
      (contact.product().segments[0].top, drop.library.segments[-1].top),
      (P7, revcomp(P7)))
junction, = (part for part in drop.library if part.name == "i5 junction")
check("VASA-drop i5 site is absent from the printed RTP; the printed P5 is an inferred terminus "
      "and the i5-to-insert junction remains open",
      (revcomp(drop_i5_primer("N" * INDEX_LEN).segments[-1].top) in RTP,
       drop.library.segments[0].top, drop.library.segments[0].inferred, junction.is_role_token()),
      (False, drop_i5_primer("N" * INDEX_LEN).segments[0].top, True, True))
check.report()
