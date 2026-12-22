# REAP-seq — bounded source notes

Peterson et al. (2017), *Multiplexed quantification of proteins and transcripts in single cells*, [published DOI](https://doi.org/10.1038/nbt.3973).

## Sources and scope

This pass uses the **published** supplementary discussion, figures and tables:
`nbt.3973_41587_2017_BFnbt3973_MOESM5_ESM.pdf` in the external source store.
Discussion lines 1–34; Figure 2 caption 194–203; Figure 3 caption 233–248;
Tables 6–7 at 3528–3678 were inspected. The rendered original Table 7 (PDF
page 35) was also read to resolve column assignment and read directions. Tables
and figures remain source originals, not inferred from scraper output.
The full-bundle oligo scraper was run and its relevant hits checked against these
locations. The main article institutional mirror returned HTTP 403 according to
the retrieval manifest. On 2026-12-20 the version of record was downloaded from
nature.com through institutional access (`nbt.3973_published.pdf`, 21 pages) and
its main text and Online Methods were read (see "Version-of-record review" below).
Supplementary Table 8 was also read. Table 1 was used only as the barcode dictionary.
This is not an exhaustive missing-information audit.

## Version-of-record review (2026-12-20)

Sources: nature.com PDF of Peterson et al. 2017 (main text lines 30–60; Online
Methods "Antibody DNA barcode conjugations" 1043–1062, "REAP-seq assay" 1181–1234,
blocking-buffer experiment 1340–1355); MOESM5 Supplementary Discussion 1–34,
Figs. 2–3, Tables 6–8; 10x CG00026 Rev B Steps 2, 4 and 5.

- 🟢 Online Methods: the label is a 5′-aminated 65–66 nt oligo, Nextera Read 1
  (33 bp) + 8 bp antibody barcode + 24–25 bp poly(dA) "that binds to the poly(dT)
  primer on the bead". The main text says the same. **Correction:** an earlier pass
  recorded a published poly(dT)-label discrepancy from the UCSF mirror. The version of
  record does not print it, and the mirror can no longer be checked (HTTP 403). The
  discrepancy has been withdrawn from the page.
- 🟢 Supplementary Discussion: bead oligo = 14 bp cell barcode, 10 bp UMI, 30 bp
  oligo-dT and PCR/sequencing primers. Poly(dT) primes both mRNA and the label. Reverse
  transcriptase extends the primed label, giving a ~155 bp dsDNA product that carries the
  antibody barcode, cell barcode, UMI and two primer sequences.
- 🟢 Online Methods: Exonuclease I removes unbound single-stranded cell-barcode
  oligos (~114 bp) and free labels (~65–66 bp).
- 🟢 Supplementary Table 7 fixes the library order: P5–sample index–Nextera Read 1–Ab
  barcode–oligo dA (25)–UMI–TruSeq Read 2 (34)–10x barcode (14)–P7 (24). 🟢 Supplementary
  Table 8, a bead-mimic RT primer for bulk tests, prints
  `5′-CAAGCAGAAGACGGCATACGAGAT-N70X-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT-N10-T22VN-3′`.
  🟡 The model therefore draws the v1 bead primer as P7–cell barcode–TruSeq Read 2–UMI–oligo-dT.
  CG00026 Rev B lists the same components. Their bases are standard Illumina sequences
  and are inferred.
- 🟡 GEM copying in the graph: bead oligo-dT anneals to the label poly(dA) and is
  extended through the antibody barcode and Nextera arm. The label 3′ end is drawn
  unextended because the source does not state whether it is extended.
- 🟢 Protein PCR: KAPA HiFi HotStart, three primers (P7, P5 and P5–sample index–part of
  Nextera Read 1), each at 0.3 µM, 18 cycles; ~185 bp product. 🟡 The indexed P5 primer anneals with
  its 20 Nextera bases to the copied arm on the bead strand.
- **Published discrepancy (P7 orientation).** Table 6 prints P7 as
  `ATCTCGTATGCCGTCTTCTGCTTG`. That sequence is identical to the 3′ end of the indexed
  copy and cannot prime either strand. Table 8 prints `CAAGCAGAAGACGGCATACGAGAT`
  (labelled "P7 (rev comp)"). The model uses the CAAG… orientation and marks it inferred.
- **Published discrepancy (oligo-dT length).** The Supplementary Discussion gives a
  30 bp bead oligo-dT, while Table 7 shows a 25 bp oligo dA. The Methods give a ~185 bp
  library, which matches 25. The model draws 25; the true length is unresolved.
- 🟡 RNA library: Online Methods run the v1 kit "according to manufacturer's protocol";
  Supplementary Fig. 3 states that all downstream RNA steps are standard v1. Under the
  2026-12-20 standard-vendor-chemistry rule the v1 guide (CG00026 Rev B) supplies the
  library order (Step 5: P5, sample index and Read 1 added in library construction; P7,
  Read 2 and barcode from the bead). It also supplies standard Illumina primers and the
  required cycles (Read 1 98, i7 14, i5 8, Read 2 10). The matched archive SRR5758365
  stores 98 bases. The v1 kit's adaptor, cDNA primer mix and SI-PCR oligos are not printed,
  so those geometries stay unavailable. The study's sample index is not reported and
  stays a placeholder.

## Published chemistry

1. 🟢 Cells are labeled with antibody-conjugated DNA. The antibody tag is a
   Nextera Read 1 sequence, an eight-base antibody identifier and a poly(dA)
   tail. Excess unbound tags are washed away before droplet processing.
2. 🟢 The source uses **10x Genomics scRNA-seq v1**, not an unspecified current
   Chromium kit. Its bead oligo contains a 14-base cell barcode, ten-base UMI
   and 30-base oligo(dT), with amplification/sequencing sequences.
3. 🟢 After lysis, poly(dT) primes both antibody DNA and cellular mRNA. The
   reverse transcriptase extends the DNA reporter through its DNA polymerase
   activity while generating mRNA-derived cDNA. The source describes a
   noncovalent antibody–dsDNA complex that persists until PCR.
4. 🟢 After breaking droplets and silane cleanup, 0.6× SPRI separates longer
   mRNA-derived cDNA (>~500 bp, bead fraction) from shorter antibody-derived
   dsDNA (~155 bp, supernatant). **The supernatant is retained** for the protein
   branch. It must not be globally discarded as ordinary scRNA-seq waste.
5. 🟢 Exonuclease I degrades free ssDNA in the protein fraction to reduce
   antibody/cell-barcode crosstalk. Protein dsDNA is amplified with P5/P7 and
   the source's sample-index primer. The RNA branch follows the cited 10x v1
   protocol; its complete chemistry is not reconstructed here.

## Oligos and manufacturing detail

🟢 Figure 2 prints the antibody tag's 5′ modification as `/5AmMC6/`.
Its Nextera sequence is `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`, imported from
`nextera.READ1_PRIMER` in the model. A concrete eight-base antibody barcode is
followed by 25 dA **except** that a barcode ending in A receives 24 dA to keep
consecutive A insertions below 26. The local `antibody_tag()` constructor enforces
that source-specific rule. The unknown barcode in the drawn example is not a
source-verified antibody identity.

🟢 Table 6 prints P5 as `AATGATACGGCGACCACCGAGATCTACAC` and P7 as
`ATCTCGTATGCCGTCTTCTGCTTG`. These are imported from `illumina.P5` and
`illumina.P7_RC`, respectively. The indexed P5 oligo is P5 + eight-base sample
index + `TCGTCGGCAGCGTCAGATGT` (20 bases of Nextera Read 1). The model uses the
published S517 value `GCGTAAGA` as a concrete index example, not a universal index.

The Table 6 P7 value is the reverse complement of the canonical forward P7 PCR
primer. Its intended strand use and amplification stages need reconciliation
against the main Methods. This pass preserves the source-written value and leaves
PCR geometry unresolved; it makes **no claim of a publication error**.

## Sequencing: antibody identity is acquired in i7

🟢 Table 7 defines the protein run:

| Run read | Cycles | Content / primer |
|---|---|---|
| Read 1 | 26 | Custom `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`: cell barcode 14 bases, then 12 bases of P7; adapter sequence trimmed |
| i7 | 8 | Custom Nextera Read 1 primer reads the antibody barcode |
| i5 | 8 | Standard primer reads the sample index |
| Read 2 | 10 | Standard Read 2 reads the UMI |

🟢 A TruSeq Read 1 primer is also supplied in the custom Read 1 and i7 mixes to
sequence PhiX for diversity. It is not a second primer binding site on the protein
reporter and must not be forced to land on that construct.

🟡 The displayed 5′→3′ strand is reconstructed from Table 7's segment order and
read arrows: P5 → sample index → Nextera Read 1 → antibody barcode → poly(dA) →
UMI → reverse-complement TruSeq Read 2 → cell barcode → reverse-complement P7.
Every segment defaults to inferred in this partial model. The three represented
sequencing primers land computationally; the source-declared i5 read remains
unplaced because this pass has not resolved the instrument-specific standard
primer/orientation. This does not establish that an i5 sequence is undisclosed.

## Representation and deferred obligations

The partial graph starts with the protein-containing SPRI supernatant, not a cell.
It models Exonuclease I treatment and a PCR operation with explicit unavailable
geometry. An uncovered source item deliberately prevents publication-complete
validation: cell labeling/capture, dual DNA/RNA synthesis, fractionation and the
full RNA library branch remain obligations. The local preview draws only the
inferred protein strand and read layout; registration remains **notes**.

Deferred: main published article Methods; remaining supplement sections including
Table 1 antibody dictionary and bulk-assay Table 8; published MOESM6 identity and
relevance; cited Zheng et al. 10x v1 original and its specific kit documents;
source-written antibody conjugation and release chemistry; PCR stage/polarity
reconciliation; full RNA branch; platform-specific i5 orientation; independent
source reading. No sequence or reaction is declared confirmed absent.

## Lineage

🟢 Supplementary Discussion and Figure 3 explicitly identify 10x Genomics v1 as
the inherited RNA-processing and bead-primer platform and cite Zheng et al.,
*Massively parallel digital transcriptional profiling of single cells*,
10.1038/ncomms14049. This is component-scoped inheritance of the v1 capture/RNA
branch, not evidence for a current kit revision or CITE-seq ancestry. Similarity
to CITE-seq is a modality/architecture comparison only.

## 2026-10-30 bounded publication preflight

The current model remains a post-SPRI protein-branch reference. The normal publication gate still rejects its unaccounted `cell_to_libraries` source item: upstream antibody/cell labelling, droplet synthesis, the physical size split and full RNA branch are not represented. Eleven existing partial-reference checks passing do not satisfy that required coverage.

This bounded pass reinspected published MOESM5 Discussion/Tables 6–7 (original Table 7 PDF p35) and identified MOESM6 as the 23 August 2017 reporting summary, not a bench protocol. The main institutional PDF remains HTTP403 at `https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/nbt.3973_0.pdf`; no retrieval retry or modern 10x recipe substitution was attempted. Main Methods, applicable predecessor/vendor originals and exact P7/priming orientation remain deferred. The source item stays required, the existing model is unchanged and unpublished, and no information is claimed absent from publication.

## Protein-reporter PCR input

Supplementary Figure 3 shows a short duplex before PCR. The model carries a representative pre-index reporter through exonuclease treatment. The indexed P5 primer from Table 6 has a 20-base terminal match to the inferred Nextera Read 1 arm. The opposite primer region remains symbolic. The main Methods are still needed to reconcile the printed P7 oligo orientation and amplification stages.

The private graph starts with the DNA recovered from silane cleanup and
represents both products of the 0.6× SPRI selection in Supplementary
Figure 3. The supernatant contains the short protein reporter and excess
single-stranded oligos. The retained longer cDNA is the input to the
downstream RNA branch. Exonuclease I acts on the supernatant.

Zheng et al., “Sequencing library construction using the GemCode
platform,” names the historical kit numbers 120230, 120231 and 120232.
That source establishes the platform and kit identity. The dedicated kit
procedure and the REAP-seq main Methods comparison remain open for
assigning molecular states after the RNA-branch handoff.
[Cited Zheng et al. original](https://pmc.ncbi.nlm.nih.gov/articles/PMC5241818/)

The retained RNA-derived cDNA proceeds into amplification and SPRI cleanup
before shearing in published Supplementary Figure 3. The 10x guide
CG000026 Rev B, sections 3.3–3.4, identifies the cDNA Primer Mix,
Amplification Master Mix and cDNA Additive. The kit identifiers match the
cited Zheng v1 procedure. The graph shows the two priming roles of the
one mix. The individual oligo orders and occupied contacts remain open.
[10x Genomics guide, Rev B](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG00026_Chromium_Single_Cell_3__Reagent_Kits_User_Guide_RevB.PDF)

### RNA cDNA shearing and size selection

Supplementary Figure 3 places shearing and SPRI size selection after the
amplified cDNA cleanup in the standard 10x v1 RNA branch. CG000026 Rev B,
sections 4.1–4.2 (printed pp. 31–32), specifies Covaris shearing and a
two-sided selection. Transfer the first SPRI supernatant away from its beads,
add a second SPRI aliquot and retain the second bead fraction. Wash and elute
that fraction to obtain the size-selected cDNA for end repair. The guide's
200 bp setting refers to a standard DNA sample. The study's fragment ends
and achieved size distribution remain open.

### Protein-library QC and publication boundary

The full published Online Methods give the short reporter recovery and
protein-library sequencing recipe. For final QC they use a Bioanalyzer
High Sensitivity DNA chip to check the protein-library product and a
Qubit dsDNA HS assay to determine its concentration. The graph shows
separate QC aliquots in the route that needs no BluePippin cleanup. The
Methods recommend optional BluePippin selection if impurities are
detected. The exact protein PCR primer polarity, 10x v1 RNA-library
steps and complete library history remain open.
[Published PDF, Online Methods p. 6](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/nbt.3973_0.pdf#page=6)

The historical CG000026 Rev B §4.3 places two successive incubations on the same cDNA preparation: end repair followed by A-tailing, with polymerase stock supplied once. The graph shows these as inferred v1 operations following the retained post-shearing fraction. The v1 adaptor and SI-PCR oligos are not printed, so those contacts stay unavailable; the final library order is modelled from CG00026 Rev B Step 5.

## Source follow-up

Published Supplementary File 6 is a Reporting Summary. The Methodological details section lists sample categories and flow cytometry instruments, and directs the reader to the main Methods for sample preparation. This source is now accounted for as reporting metadata. The cited Zheng et al. GemCode procedure (PMC5241818 Fig. 1 and “Sequencing library construction using the GemCode platform”) corroborates the predecessor’s molecular operation order. The exact stock, timing, sequencing cycles and geometry of the modified REAP RNA library remain open.

GEO identifies GSM2685243 as the PBMC protein sample. Its run SRR5758370 is deposited as a single 8-base HiSeq 2500 archive read. GEO processing describes switching the instrument R1 and R2 file labels for Cell Ranger. The schematic retains the instrument architecture from Supplementary Table 7. In a subset of the first 2,000 ENA FASTQ records, 47 distinct sequences matched the printed Table 1 antibody barcodes and none matched only in reverse-complement orientation. This identifies the archived interval as the antibody-barcode read assigned to i7 by Supplementary Table 7. The file leaves the other cycles and physical contacts unresolved. [GSM2685243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2685243) · [SRR5758370](https://www.ncbi.nlm.nih.gov/sra/SRR5758370)

## Native cell-to-SPRI handoff

The published REAP-seq assay washes DNA-barcoded antibody-labeled cells before Chromium 3′ v1 processing. The first 0.6× SPRI step retains longer RNA-derived cDNA on beads and saves the short reporter-containing supernatant for a separate recovery. The 2026-12-20 version-of-record review (above) now models the GEM copying step and the standard v1 RNA library. [Published REAP-seq article and Online Methods, pp. 1 and 5–6](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/nbt.3973_0.pdf)

The version-of-record Online Methods ("Antibody DNA barcode conjugations") describe a
24–25 bp poly(dA) label tail that binds the bead poly(dT) primer, in agreement with the
supplement. The poly(dT)-label discrepancy recorded earlier has been withdrawn (see above).

## Matched PBMC protein and mRNA archives

The GEO series matches untreated PBMC sample 2 across the mRNA library
(GSM2685238, SRX2958327, SRR5758365) and the protein library (GSM2685243,
SRR5758370). SRA reports one fixed 98-base block for the mRNA run and
one fixed 8-base block for the protein run. The latter is the antibody
index identified above. The archive reports these deposited intervals.
[GSE100501](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100501)
[mRNA run SRR5758365](https://www.ncbi.nlm.nih.gov/sra/SRR5758365)

The historical Chromium v1 guide (CG00026 Rev B §5.1–5.2) assigns 98
cycles of transcript to Read 1, 14 cycles of cell barcode to i7, eight
cycles of sample index to i5, and ten cycles of UMI to Read 2. This
reference explains the expected mRNA read roles. The exact kit revision,
complete instrument cycle program and native RNA primer contacts for
these PBMCs are open. Published Supplementary Table 7 gives the separate
protein-library assignment, including the antibody barcode in i7.
[Chromium v1 guide](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG00026_Chromium_Single_Cell_3__Reagent_Kits_User_Guide_RevB.PDF)
