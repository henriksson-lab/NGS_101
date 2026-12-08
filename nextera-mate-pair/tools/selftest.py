#!/usr/bin/env python3
"""Check the vendor sequence and its continuity across the circle and insert."""
from build_page import M, render
from checks import Check, Source, have
from storage import sources_root

check = Check()
source = Source(sources_root() / "nextera-mate-pair" /
                "illumina_technote_nextera_matepair_data_processing.pdf.txt",
                "Illumina Mate Pair data-processing technical note, Table 1")
if have(check, source):
    table = source.path.read_text().split("Table 1: Mate Pair Adapter Sequence Elements", 1)[1]
    check("duplicated mate-pair junction agrees with Table 1", M.DUPLICATE_JUNCTION in table)

graph = M.protocol_graph()
closed = graph.materials["circles"].chemical_state
insert = graph.materials["captured"].chemical_state
check("the captured adapter order follows the actual circle closure",
      tuple(insert.segments[1:3]), (closed.segments[-1], closed.segments[0]))
check("the original right and left genomic ends flank the captured junction",
      (insert.segments[0], insert.segments[-1]), (closed.segments[-2], closed.segments[1]))
plan = graph.sequencing["normalized_library"]
copied = plan.library.slice(insert.segments[0].name, insert.segments[-1].name)
check("the sequenced library retains the two ends and closure interval",
      tuple(copied), tuple(insert))
readouts = {row.read: row.content for row in
            M.sp.read_contents(plan.library, plan.primers, acquisition_unspecified=True)}
check("the calculated mate starts follow the displayed original ends",
      (readouts["Read 1"].startswith(insert.segments[0].name),
       readouts["Read 2"].startswith(insert.segments[-1].name)),
      (True, True))
render()
check.report()
