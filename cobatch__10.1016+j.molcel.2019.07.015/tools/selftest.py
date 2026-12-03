#!/usr/bin/env python3
"""Check protocol-owned oligos against the final published Table S1 original."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import cobatch as M
from checks import Check, Source, have
c=Check()
bundle=data_root()/"sources"/"cobatch__10.1016+j.molcel.2019.07.015"
source=Source(bundle/"1-s2.0-S1097276519305453-mmc2.xlsx.txt",M.SOURCE)
if have(c,source,label="original published Table S1 oligos"):
    rows={r.split("\t")[0]:r.split("\t")[1] for r in source.path.read_text().splitlines() if "\t" in r}
    c("complete transferred T5-1 oligo", "".join(s.top for s in M.t5_adapter()),rows["T5-1"])
    c("complete transferred T7-2 oligo", "".join(s.top for s in M.t7_adapter()),rows["T7-2"])
    c("source-modified common ME bottom", "5Phos/"+M.TN5_ME_REV,rows["common annealing primer"])
    c("i5 PCR endpoint arms","".join(s.top for s in M.I5_PARTS),rows["i5-N501"])
    c("i7 PCR endpoint arms","".join(s.top for s in M.I7_PARTS),rows["i7-N701"])
geo=Source(bundle/"geo-GSM3705255-self-quick.txt","GEO GSM3705255 sample record (acc.cgi?acc=GSM3705255&targ=self&form=text&view=quick)")
if have(c,geo,label="author-deposited GEO split cycles"):
    text=geo.path.read_text()
    c("GEO split cycles transcribed",
      f"cut the first {M.GEO_SPLIT_CYCLES['Read 1']} bp of the read1 and the first {M.GEO_SPLIT_CYCLES['Read 2']} bp of the read2" in text)
c.report()
