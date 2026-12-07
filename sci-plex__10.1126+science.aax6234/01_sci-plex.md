# sci-Plex — source notes

Defining paper: Srivatsan SR, McFaline-Figueroa JL, Ramani V, et al. "Massively
multiplex chemical transcriptomics at single-cell resolution." *Science* 367:45–51
(2020), [doi:10.1126/science.aax6234](https://doi.org/10.1126/science.aax6234);
author manuscript PMC7289078.

> **Evidence marking.** 🟢 read in an original source · 🟡 derived or inferred ·
> 🔴 not read (source unavailable to this review; not a claim of publication absence).

## Sources read

| Original | Where | Used for |
|---|---|---|
| Author manuscript JATS (`science.aax6234_PMC7289078.xml.txt`) | Introduction line 77, Results lines 83–89, data statement line 159, Fig. 1 legend line 432, Fig. 3 legend line 444 | workflow, sci-RNA-seq versions, transposase provenance |
| Author IDT order forms (`gh_plate1…12_for_ordering.xlsx.txt`, github.com/cole-trapnell-lab/sci-plex `reagents/IDT_hash_oligo_order_forms`) | all 1,152 rows (plate 1 well A1 transcribed) | hash oligo sequence |

🔴 The Science Supplementary Materials (Materials and Methods, Tables S1–S8;
PMC NIHMS1595611 supplements and `science.sciencemag.org/content/367/6473/45/suppl/DC1`)
remain gated (PMC download gate; see `MANIFEST.tsv`). They hold the RT, ligation and
PCR oligos, enzymes, conditions and sequencing run. The cached GSE139944 family record gives both the recovered-nucleus handoff and the cited sci-RNA-seq workflows.

## What the inspected sources establish

- 🟢 Cells are lysed in the presence of well-specific polyadenylated ssDNA "hash
  oligos" (unmodified ssDNA) and the nuclear suspensions are fixed with
  paraformaldehyde; the hashed nuclei are then pooled (Results line 85; Fig. 1B). The sample extraction record reports flash-freezing the pooled nucleus pellet before library preparation.
- 🟢 The barnyard pilot used a **two-level sci-RNA-seq** experiment; the 188-compound
  screen used **sci-RNA-seq3** (Results line 85; Fig. 3A legend). Because the hashes
  are polyadenylated they are combinatorially indexed like endogenous mRNA.
- 🟢 Transposase complexes are as described in Cao et al. (ref. 25), supplied by
  Illumina on request (data statement).
- 🟢 Every one of the 1,152 order-form rows has the form
  `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG` + 10-base hash + literal `B` + 32 A
  (checked with a pattern match across all twelve plates). Plate 1, well A1:

```
sciPlex_0  5′-GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTTCTCGCATGBAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA-3′   (IDT, no modifications printed)
```

  The column header calls the arm "Nextera Read2". `B` is kept as printed; its
  IUPAC reading (C/G/T) is not stated by the form.

## Derived relationships

- 🟡 *(computed)* The hash arm equals `nextera.READ2_PRIMER` (s7 + mosaic end); the
  module raises if the transcription drifts. The oligo-dT-primed copy of a hash
  therefore ends in the reverse complement of that arm, so the hash-derived molecule
  carries the Nextera Read 2 site without tagmentation, and Read 2 reads the hash
  barcode as printed.
- 🟡 Transcript-derived molecules are sequenced in the same pool; their
  version-specific ends are not drawn here.

## Model scope and correction (2026-10-17)

The earlier model drew a canonical TruSeq dual-index library with a dA junction and
TruSeq Read 2 arm, plus an unconditional ligation-index step and a physical discard
of free hash. None is supported by the inspected sources: the hash carries the
Nextera Read 2 handle, ligation applies to sci-RNA-seq3 only, and the main text does
not describe removing free hash. The page now draws the hash oligo and the
hash-derived molecule with the version-specific sci-RNA-seq parts as bracketed role
tokens, one warned boundary for the sci-RNA-seq indexing steps, and unresolved fates
for free hash and transcript-derived molecules. Only the Read 2 site is computed.

## Open questions

- RT primer, sci-RNA-seq3 ligation hairpin, P5/P7 PCR primers, enzymes, cycle
  numbers and sequencing run for each experiment (Science supplement, unread).
- Whether free hash oligo is washed away before pooling (supplement, unread).
- GEO GSE139944 sample protocols (not fetched in this bounded pass).
- Whether the large screen used one or several hashes per treatment population
  (an earlier note said pairs; not found in the inspected main text).
- Meaning of the printed `B` (IDT mixed-base convention presumed, not stated).

### Two-level pilot transcriptome handoff

The sci-Plex pilot pools fixed nuclei from multiple wells. The deposited GSM4150376 record describes recovering nucleus pellets before RNA library preparation and points to Cao et al. for two-level indexing. That original places the first barcode and UMI in the poly(dT)-primed cDNA and repools the indexed nuclei for distribution into second-round wells.

The graph depicts endogenous transcript copies and hash copies in the same nuclear preparation. Both classes enter the same sequenced pool. Exact pilot oligo orders, selected barcode members, and the second-index molecular geometry remain unassembled because the defining supplement is still gated.

[Published sci-Plex pilot](https://doi.org/10.1126/science.aax6234) · [GSM4150376](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150376) · [Cao et al., two-level workflow](https://doi.org/10.1126/science.aam8940)

### Second-round indexing in the two-level pilot

The defining pilot uses two-level sci-RNA-seq, and its deposited sample
points to the original Cao workflow. The original overview and Figure 1A
place second-strand synthesis after redistribution, followed by Tn5
tagmentation, lysis and PCR. That PCR targets the RT-derived handle and
the inserted adapter, adding the second well index. The schematic now
follows these operations into the pooled transcript and hash library.
The Cao et al.’s two-level workflow 2017 preprint prints an S7-terminated P7
primer. Its 3′ arm pairs to the reverse-complemented handle of the
representative sci-Plex hash copy in a conditional view. Exact pilot
primer orders, index assignments and occupied contacts remain open.
[Defining pilot](https://pmc.ncbi.nlm.nih.gov/articles/PMC7289078/) · [Cao et al., two-level overview](https://pmc.ncbi.nlm.nih.gov/articles/PMC5894354/) · [Cao et al., original preprint comparator](https://doi.org/10.1101/104844)

### Two-level pilot read processing

The authors' two-level workflow takes FASTQ Read 1 bases 1–8 as
the UMI and bases 9–18 as the RT well barcode. It copies those values
into the corresponding Read 2 record and parses the PCR well combination
from the demultiplexed file name. The hash parser takes Read 2 bases 1–10
as a candidate hash and checks for AAAA at bases 12–15. These processing
positions apply to the released two-level workflow. The total Read 1
length, physical Read 1 primer and acquired index cycles remain open.
[Read 1 parser](https://github.com/cole-trapnell-lab/sci-plex/blob/079639c50811dd43a206a779ab2f0199a147c98f/process_from_raw/sci-RNA-seq-pipeline-scripts/put-read1-info-in-read2.awk#L46-L72) · [Hash parser](https://github.com/cole-trapnell-lab/sci-plex/blob/079639c50811dd43a206a779ab2f0199a147c98f/process_from_raw/sci-RNA-seq-pipeline-scripts/parseHash.awk#L48-L56)
