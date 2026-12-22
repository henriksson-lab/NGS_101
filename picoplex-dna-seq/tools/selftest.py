#!/usr/bin/env python3
from pathlib import Path
import re
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from checks import Check, Source, have
import storage
import picoplex_dna_seq as model
from build_page import render
from presentation_audit import sequencing_end_problems

c=Check(); c("finished graph is publishable", model.protocol_graph().publishable, True)

# Source transcription: the Figure 7 index table in the manual's text twin lists the
# names in order and then the sequences in the same order (i5 block, then i7 block).
MANUAL = Source(storage.sources_root() / "picoplex-dna-seq" /
                "PicoPLEX-DNA-seq-Manual-QAM-106-002-updated_RB3381_.pdf.txt",
                "python3 tools/get_sources.py --slugs picoplex-dna-seq (catalogue/extra_sources.tsv)")
if have(c, MANUAL, label="index table transcription"):
    text = MANUAL.path.read_text(encoding="utf-8")
    for table in (model.I5_INDEXES, model.I7_INDEXES):
        names = r"\s+".join(table)
        seqs = r"\s+".join(table.values())
        c(f"manual prints {next(iter(table))}… names then sequences in order",
          bool(re.search(names + r"\s+" + seqs, text)), True)
plate_map = Source(storage.sources_root() / "picoplex-dna-seq" /
                   "Rubicon-PicoPLEX-Dual-Index-Plate-Map-QAM-113-001.pdf.txt",
                   "Original Rubicon plate map")
if have(c, plate_map):
    words = plate_map.path.read_text(encoding="utf-8").split()
    c("Rubicon plate map corroborates all 14 published index words",
      [word for word in (*model.I5_INDEXES.values(), *model.I7_INDEXES.values()) if word not in words],
      [])
graph = model.protocol_graph()
library = graph.sequencing["loaded_library"].library
c("A1 selected library ends at the inferred P5 and P7 footprint termini",
  (library.segments[0].top, library.segments[-1].top,
   library.segments[0].inferred, library.segments[-1].inferred),
  (model.KAPA_P5, model.revcomp(model.KAPA_P7), True, True))
c("Retained A1 strand carries the footprints, inferred TruSeq HT arms and published index pair",
  tuple(part.top for part in library if not part.placeholder),
  (model.KAPA_P5, model.il.P5[len(model.KAPA_P5):], model.I5_INDEXES["D501"], model.il.TRUSEQ_READ1,
   model.revcomp(model.il.TRUSEQ_READ2), model.I7_INDEXES["D701"],
   model.revcomp(model.il.P7)[:-len(model.KAPA_P7)], model.revcomp(model.KAPA_P7)))
c("Production primer species declare only their supported index intervals",
  tuple(tuple(part.top for part in graph.materials[key].chemical_state["unplaced_segments"])
        for key in ("i5_primer", "i7_primer")),
  ((model.I5_INDEXES["D501"],), (model.revcomp(model.I7_INDEXES["D701"]),)))
# Read-backed quasi-random interval: bounded sample of the GM12878.QRP deposit.
reads = Source(storage.data_root() / "read_samples" / "picoplex_SRR4012089" / "head.fastq.gz",
               "curl -r 0-8000000 http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR401/009/SRR4012089/SRR4012089.fastq.gz")
if have(c, reads, label="QRP read-through sample"):
    import gzip, zlib
    raw = zlib.decompressobj(31).decompress(reads.path.read_bytes()).decode("ascii", "replace")
    seqs = raw.split("\n")[1::4]
    pre = [s[i - 11:i] for s in seqs for i in [s.find("AGATCGGAAG")] if i >= 11]
    restricted = all(sum(p[k] in "AC" for p in pre) >= 0.9 * len(pre) for k in range(10))
    mixed_last = sum(p[10] in "AC" for p in pre) < 0.8 * len(pre)
    tails = [s[s.find("AGATCGGAAG"):] for s in seqs if "AGATCGGAAG" in s]
    arm = model.revcomp(model.il.TRUSEQ_READ2)
    c("QRP read-through: 10 A/C (complement of K) then one mixed base before the adapter",
      (len(pre) >= 100, restricted, mixed_last), (True, True, True))
    c("QRP read-through continues as the TruSeq Read 2-side adapter",
      sum(arm.startswith(t[:16]) for t in tails if len(t) >= 16)
      > 0.5 * sum(len(t) >= 16 for t in tails) and any(t.startswith(arm[:18]) for t in tails), True)
c("Library draws the read-backed quasi-random interval on both ends",
  (library.get("Read 1-side quasi-random bases (N + 10 K, inferred)").top,
   library.get("Read 2-side quasi-random bases (copied as 10 M + N, read-backed)").top),
  ("N" + "K" * 10, "M" * 10 + "N"))
c("KAPA PCR uses two primers with validated contacts on the sampled pool",
  tuple(binding.anneal_nt for binding in graph.steps["quantify_pool"].geometry.bindings()),
  (len(model.KAPA_P5), len(model.KAPA_P7)))
c("KAPA PCR receives the diluted analytical aliquot",
  graph.steps["quantify_pool"].inputs[0].material, "diluted_qpcr_aliquot")
c("The separate qPCR sample comes from the cleared TE eluate",
  (tuple(port.material for port in graph.steps["recover_pool_eluate"].inputs),
   graph.steps["allocate_pool_qpcr"].inputs[0].material),
  (("ampure_pool_pellet", "ampure_pool_elution_buffer"), "purified_pool"))
c("Analytical sample and retained pool preserve the same recovered molecular state",
  graph.materials["qpcr_aliquot"].state is graph.materials["miseq_loading_mix"].state, True)
c("The recommended MiSeq mixture receives the quantified pool and separate PhiX",
  tuple(port.material for port in graph.steps["prepare_miseq_load"].inputs),
  ("quantified_library", "phix_balance", "miseq_v3_example"))
c("The representative cluster receives the mixture and preserves the A1 sequence window",
  (graph.steps["amplify_flow_cell_clusters"].inputs[0].material,
   tuple(graph.materials["loaded_library"].state.strands["A1 cluster strand"].segs)),
  ("miseq_loading_mix", tuple(library)))
c("The generic kit library does not claim both mates were acquired",
  graph.sequencing["loaded_library"].acquisition_unspecified, True)
page = render()
public = page.split('id="sequencing-readout"', 1)[1].split('</section>', 1)[0]
c("The open readout states the source-specific QRP dark cycles and omits a mate",
  ("15 dark cycles" in public, "Read 2</td>" in public, "Separate GM12878.QRP benchmark" in public),
  (True, False, True))
c("The inferred P5/P7 termini satisfy the sequencing-end gate", sequencing_end_problems(page), [])
c.report()
