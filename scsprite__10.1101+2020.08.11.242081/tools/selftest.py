#!/usr/bin/env python3
"""Source checks for read minima, parser prefix, and inherited ligation tips."""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import sources_root
import scsprite as M
from checks import Check,Source,have
c=Check()
bundle=sources_root()/"scsprite__10.1101+2020.08.11.242081"
article=Source(bundle/"PMC11588347_PMC11588347.xml.txt",M.SOURCE)
if have(c,article,label="original published read requirements"):
    source=re.search(r"at least (\d+) bp in Read 1.*?and (\d+) bp in Read 2",article.path.read_text())
    c("published read minima located",source is not None)
    if source:c("read minima follow original",tuple(M.READ_MINIMUMS.values()),tuple(map(int,source.groups())))
first=Source(bundle/"author_config_dpm6_y-stag_scSPRITE.txt","author original parser configuration")
second=Source(bundle/"author_config_dpm6_y-stag_scSPRITE2.txt","author alternate parser configuration")
if have(c,first,second,label="original alternate parser prefix"):
    def dpm(p):
        return {fields[1]:fields[2] for line in p.read_text().splitlines() if (fields:=line.split()) and fields[0]=="DPM"}
    a,b=dpm(first.path),dpm(second.path)
    c("all original alternate DPM patterns use the displayed prefix",bool(a) and a.keys()==b.keys() and all(b[k]==M.PARSER_PREFIX+a[k] for k in a))
table = Source(sources_root() / "sprite__10.1016+j.cell.2018.05.024" / "caltech_mmc5.xlsx.txt",
               "original SPRITE Supplementary Table S5")
if have(c, table, label="Table S5 representative ligating tips"):
    oligos = {}
    for line in table.path.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[-1].startswith("/5Phos/"):
            oligos[fields[1]] = fields[-1].removeprefix("/5Phos/")
    expected = ("DPM6bot1", "Odd2Top1", "Odd2Bo1", "Even2Top1", "Even2Bo1")
    c("all five representative ligating oligos located", all(name in oligos for name in expected))
    if all(name in oligos for name in expected):
        c("DPM genomic overhang follows Table S5", M._DPM_GENOMIC, oligos["DPM6bot1"][-1:])
        c("five 5′ cohesive tips follow Table S5",
          (M._DPM_OUT, M._ODD_IN, M._ODD_OUT, M._EVEN_IN, M._EVEN_OUT),
          tuple(oligos[name][:7] for name in expected))
    c("DPM contact reference preserves the original 3′ spacer",
      oligos.get("Plate6-A1"), M._DPM_TOP_A1 + "/3SpC3/")
c.report()
