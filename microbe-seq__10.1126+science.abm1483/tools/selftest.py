#!/usr/bin/env python3
from collections import Counter
from pathlib import Path
import re
import sys
H = Path(__file__).resolve().parent; sys.path[:0] = [str(H), str(H.parents[1] / "lib")]
import microbe_seq as M
import storage
from checks import Check, Source, have

c = Check()
c("two-part bead barcode feature", sum(s.feature is not None and s.feature.role == "cell_barcode"
                                       for s in M.FINAL_LIBRARY), 2)
graph = M.protocol_graph()
c("the bulk PCR product reaches the sequenced library unchanged",
  graph.materials["library"].state is graph.materials["library_raw"].state, True)
c("the final library ends in the P5PE1 5′ end and the Nextera i7 primer complement",
  (M.FINAL_LIBRARY.top().startswith(M.P5PE1_PRIMER[:-len(M.CUSTOM_READ1)] + M.CUSTOM_READ1),
   M.FINAL_LIBRARY.top().endswith(M.revcomp(M.I7_PRIMER).replace("N", "I"))), (True, True))

# Source transcription: published Table S8.
table = Source(storage.sources_root() / "microbe-seq__10.1126+science.abm1483"
               / "science.abm1483_tables_s1_to_s8.xlsx.txt",
               "published Tables S1-S8 (science.abm1483_tables_s1_to_s8.zip; see MANIFEST.tsv)")
if have(c, table):
    text = table.path.read_text(encoding="utf-8").split("## sheet Table S8", 1)[1]
    flat = re.sub(r"[ \t]+", "", text)
    bc1 = re.findall(rf"Barcode 1 oligo-\d+\t{M.BC1_OLIGO_5P} ([ACGT]+) {M.BC1_OLIGO_3P}", text)
    bc2 = re.findall(rf"Barcode 2 oligo-\d+\t{M.BC2_OLIGO_5P} ([ACGT]+) {M.BC2_OLIGO_3P}", text)
    c("Table S8 barcode-1 oligos per length", dict(sorted(Counter(map(len, bc1)).items())),
      {n: 24 for n in M.BC1_LENGTHS})
    c("Table S8 barcode-2 oligos", (len(bc2), {len(b) for b in bc2}), (384, {M.BC2_LENGTH}))
    printed = {
        "RNSprimer": M.RNS_PRIMER,
        "HydropgelDNAprimer": M.HYDROGEL_PRIMER_MOD5 + M.HYDROGEL_PRIMER,
        "P5PE1primer": M.P5PE1_PRIMER[:-M.P5PE1_PHOSPHOROTHIOATES]
                       + "*".join(M.P5PE1_PRIMER[-M.P5PE1_PHOSPHOROTHIOATES - 1:])[1:],
        "Customread1primer": M.CUSTOM_READ1,
    }
    c("Table S8 primers as printed (name and sequence)",
      [name + seq in flat for name, seq in printed.items()], [True] * len(printed))
c.report()
