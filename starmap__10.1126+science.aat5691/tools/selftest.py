#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import starmap as M
from build_page import render
from checks import Check, Source, have
import storage
from chemdraw import revcomp
from presentation_audit import sequencing_end_problems

c = Check()
c("Original Actb gene code", M.ACTB_CODE, "CACCG")
c("The 11-nt docking region includes the first invariant base and two 3′-arm bases",
  len("C" + M.DOCK + M.PADLOCK_ARM_3[:2]), 11)
c("Optical window spans both fixed G bases", M.ACTB_WINDOW, "GCACCGG")
c("Six decoded pairs span all seven bases", M.optical_cycle_pairs(),
  ["GC", "CA", "AC", "CC", "CG", "GG"])
c("Original Fig. S3H pairs agree with the code reconstruction",
  M.optical_cycle_pairs(M.WORKED_OPTICAL_EXAMPLE), ["GG", "GT", "TT", "TA", "AT", "TG"])
c("Actb window is copied from the original-oriented padlock code", revcomp(
  "".join(x.top for x in M.padlock_code_regions()[1:4])), M.ACTB_WINDOW)
c("The selected optical window survives all three illustrated repeat copies",
  M.rolony().top().count(M.ACTB_WINDOW), 3)
c("Local cycle-4 geometry matches Fig. S3A",
  [x.top for x in M.sedal_scene(M.WORKED_OPTICAL_EXAMPLE, ligated=True).strands["product"].segs[2:4]],
  ["TA", "ACC"])
c("Joined optical reporter has the published 19-base footprint",
  sum(len(x.top) for x in M.sedal_scene(ligated=True).strands["product"].segs), 19)
c("Cycle-4 reader is the Table S2 R4 pool member", "".join(
  x.top for x in M.sedal_scene(ligated=True).strands["product"].segs[3:]), "TGCATACACTA")
c("Degenerate decoder positions stay unassigned",
  M.sedal_scene(ligated=True).strands["product"].segs[0].placeholder, True)
c("Cycle-4 decoder and dye", M.cycle_decoder("CC"), ("2base_F3", "Alex488N"))
c("The drawn Actb padlock reproduces the Table S1 Actb_01 order",
  "".join(x.top for x in M.circle_template().segments), M.ACTB_PADLOCK_ORDER)
c("The rolony begins with the incorporated primer and copies the padlock once per turn",
  M.rolony().top().startswith(M.ACTB_PRIMER_ORDER + revcomp(M.ACTB_PADLOCK_ORDER[:-6])), True)
SRC = storage.sources_root() / "starmap__10.1126+science.aat5691"
S1 = Source(SRC / "aat5691_wang_sm_table-s1.xlsx.txt",
            "Science supplement aat5691_wang_sm_table-s1.xlsx via tools/get_sources.py")
S2 = Source(SRC / "aat5691_wang_sm_table-s2.xlsx.txt",
            "Science supplement aat5691_wang_sm_table-s2.xlsx via tools/get_sources.py")
if have(c, S1, label="Table S1 Actb probe transcription"):
    t1 = S1.path.read_text()
    c("Table S1 Actb_01 and Actb_11 orders", ("Actb_01\t/5Phos/" + M.ACTB_PADLOCK_ORDER in t1,
      "Actb_11\t" + M.ACTB_PRIMER_ORDER in t1), (True, True))
if have(c, S2, label="Table S2 SEDAL probe transcription"):
    t2 = S2.path.read_text()
    c("Table S2 reader and decoder orders", all(f"{k}\t{v}\n" in t2 for k, v in
      {**M.SEDAL_READERS, **M.SEDAL_DECODERS}.items()), True)
c("The published route remains chemically linked", M.protocol_graph().publishable, True)
page = render()
c("The production route precedes the in situ readout",
  page.index("From adjacent RNA-bound probes") < page.index('id="sequencing-readout"'), True)
c("The visible production repeat supports the optical readout interval",
  sequencing_end_problems(page), [])
c.report()
