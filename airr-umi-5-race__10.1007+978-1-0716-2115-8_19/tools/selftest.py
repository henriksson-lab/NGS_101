#!/usr/bin/env python3
import build_page
from seqprimers import locate
from checks import Check, Source, have
from storage import data_root

M = build_page.M
c = Check()
chapter = Source(data_root() / "sources" / build_page.H.parents[0].name / "NBK586949_ch19.pdf.txt",
                 "NCBI Bookshelf OA package spr9781071621158_NBK586966.tar.gz, ch19.pdf (DOI 10.1007/978-1-0716-2115-8_19)")
if have(c, chapter, label="published AIRR chapter text"):
    text = " ".join(chapter.path.read_text().split())
    c("chapter i7 index list transcribed (section 2.2.2)",
      all(f"Universal Forward {n}, {d}, {s}." in text for n, (d, s) in enumerate(M.I7_INDEXES, 1)), True)
    c("chapter i5 index list transcribed (section 2.2.3)",
      all(f"IgG Reverse {n}, {d}, {s}." in text for n, (d, s) in enumerate(M.I5_INDEXES, 1)), True)
    c("chapter UMI start and linker/template-switch length",
      f"--start {M.UMI_LENGTH} --len {M.SMART_LINKER_LENGTH}" in text, True)
    c("named index strings and example Read 2 interval occur in the same header",
      f"{M.I7_EXAMPLE} +{M.I5_EXAMPLE}|PRIMER={M.READ2_LINKER_EXAMPLE}|BARCODE=" in text, True)
graph = M.protocol_graph()
copied = next(part for part in graph.materials["pcr2_product"].state
              if part.name.startswith("Copied linker/template-switch"))
c("PCR2 carries the copied complementary example interval",
  (M.revcomp(copied.top), copied.inferred), (M.READ2_LINKER_EXAMPLE, True))
build_page.render(M)
for material_id in ("switched", "pcr1_product", "pcr2_product", "library"):
    c(f"{material_id} retains the copied Read 2 example interval",
      M.COPIED_INTERVAL.top in [part.top for part in graph.materials[material_id].state], True)
for primer, entry in zip(M.SEQ_PRIMERS, ("C-region primer", "D703 i7", "twelve-base molecular UMI")):
    c(f"{primer.role} enters the expected field of the compatible product",
      locate(M.FINAL_LIBRARY, primer).reads_from.startswith(entry), True)
c.report()
