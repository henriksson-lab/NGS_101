#!/usr/bin/env python3
"""Source-transcription check for the representative classic BLISS adapter A1.

Check the source adapter and the inferred library made with the named primer family.
"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
import bliss_chem as B
import chem
from checks import Check, Source, have

check = Check()
data1 = Source(data_root() / "sources" / HERE.parent.name / "ncomms15058_supp_ncomms15058-s2.xlsx.txt",
               "published Supplementary Data 1; reacquire via tools/get_sources.py")
if have(check, data1, label="Supplementary Data 1 A1 transcription"):
    rows = [line.split("\t") for line in data1.path.read_text().splitlines()]
    a1 = next(i for i, r in enumerate(rows) if r[0] == "A1" and r[1] == "Bottom")
    check("Supplementary Data 1 classic A1 bottom oligo", B.A1_BOTTOM, rows[a1][2])
    check("Supplementary Data 1 classic A1 top oligo", B.A1_TOP, rows[a1 + 1][2])
vendor = Source(data_root() / "sources" / HERE.parent.name / "illumina_TruSeq-SmallRNA.htm.txt",
                "Illumina TruSeq Small RNA adapter and primer table")
if have(check, vendor, label="named Illumina primer family"):
    text = vendor.path.read_text()
    rp1, rpi = chem.pcr_primers()
    check("vendor RTP includes its 5′ G", chem.RTP_SEQUENCE in text)
    check("vendor RP1 sequence", rp1.top() in text)
    check("vendor RPI architecture", rpi.top().replace("NNNNNN", "[6 bases]") in text)

graph = chem.protocol_graph()
plan = graph.sequencing["retained_library"]
check("retained library has both supported termini",
      (plan.library.top()[:len(chem.P5)], plan.library.top()[-len(chem.P7):]),
      (chem.P5, chem.revcomp(chem.P7)))
check("Read 1 starts at the 8-base UMI", chem.sp.locate(plan.library, chem.READ1).reads_from, "8-nt UMI")
check("RPI index, A1 sample barcode and molecule UMI remain distinct",
      {part.feature.id: len(part) for part in plan.library if part.feature},
      {"bliss_rpi_index": 6, "sample_barcode": 8, "umi": 8})
check.report()
