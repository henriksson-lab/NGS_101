# SureCell WTA 3′ (Illumina / Bio-Rad ddSEQ): droplet 3′ RNA-seq with split-pool bead barcodes

> **Evidence marking.** 🟢 Primary-source assignment. 🟡 Inferred structure
> or empirical support. The selected NextSeq PBMC preparation uses the
> original demonstrated workflow and a matched public read file. Complete
> TPP1, custom Read 1 SP and bead-side oligo orders remain open.

**Illumina Bio-Rad SureCell WTA 3′ Library Prep Kit for the ddSEQ System** — a vendor
kit (Illumina cat. 20014279 / 20014280), run on the Bio-Rad **ddSEQ Single-Cell
Isolator**. There is **no defining publication**; the reference is the kit
documentation: *SureCell WTA 3′ Library Prep Reference Guide*, Illumina document
#1000000021452 v01 (June 2017; v00 February 2017). Analysis was the BaseSpace
"SureCell RNA Single-Cell" app. The kit is **discontinued**; Bio-Rad's successor is the
*ddSEQ Single-Cell 3′ RNA-Seq Kit*, which is a different chemistry and is not covered
here.

Sources read (`/husky/henriksson/NGS101_papers/sources/surecell-3-wta-for-ddseq/`, never committed). Only the
first was fetched by `tools/get_sources.py`; the others were fetched by hand from the
Illumina support page and the `vals/umis` GitHub repository and added to `MANIFEST.tsv`:

| File | What | Used for |
|---|---|---|
| `upstream_SureCell.html.txt`, `scg_adapters_SureCell.fa` | scg_lib_structs method page, and that repository's own derived adapter FASTA (`chemistries/adapters/SureCell.fa` — not a mirrored vendor file) | **inspiration only, not sources** — nothing is cited from or verified against them |
| `scg_10000167449.pdf.txt`, `scg_Bio-Rad_ddSEQ_3p_scRNA_bead_structures.xlsx.txt` | original Bio-Rad ddSEQ 3′ scRNA kit guide and a separate scg-hosted bead-structure workbook of uncertain authorship | the **successor** kit has a different dual-index/deconvolution workflow. Its guide is source context; the workbook is not established as a vendor original and neither proves SureCell bases |
| `umis_SureCell_K562_R1.fastq` | 10 real SureCell Read 1s | **empirical** evidence for the read-1 anatomy and the two 15-nt spacers (§2) |
| `surecell-wta3-library-prep-reference-guide-1000000021452-01.pdf.txt` | Illumina Reference Guide v01 | **all steps and conditions**, kit contents, index set, sequencing primer |
| `surecell-wta3-library-prep-checklist-1000000021454-00.pdf.txt` | Illumina checklist | same steps, condensed (agrees with the guide) |
| `surecell-wta-3-pbmc-demonstrated-protocol_1000000044179-00.pdf.txt` | PBMC demonstrated protocol | variant: PBMC input, half tagmentation mix |
| `surecell-wta3-nuclei-demonstrated-protocol-1000000044178-00.pdf.txt` | nuclei demonstrated protocol | variant: nuclei instead of cells |
| `scg_illumina-adapter-sequences-1000000002694-14.pdf.txt` | Illumina *Adapter Sequences* v14, Nextera DNA Indexes table | exact N7xx index bases in adapter and sample-sheet orientation; does not disclose SureCell bead oligos |
| `umis_SureCell_transform.json` | `umis` read-1 parsing regex | independent check of the bead-oligo layout |
| `umis_SureCell_barcodes.txt` | 96 six-mers | the bead barcode whitelist |
| `umis_SureCell_K562_R1.fastq` | 10 real SureCell read 1s (K562) | read-1 length, the variable 5′ offset (§5) |

Official MiSeq Custom Primers Guide 15041638 v01 (pp. 2–5) and NextSeq 500/550 Guide
15057456 v03 (pp. 2–5) were read online: both describe loading custom primers, without
printing the SureCell SP bases. Their local PDF fetches failed DNS. Not yet checked 🔴:
NovaSeq, HiSeq and MiniSeq guides; the Bio-Rad *ddSEQ Single-Cell Isolator Instruction Manual*
(#10000069430); Illumina's ddSEQ technical / application notes. No vendor document
seen gives the proprietary SureCell bead, TPP1 or SP sequence.

---

## 1. What it is

A **droplet** single-cell 3′ RNA-seq kit. The ddSEQ cartridge co-encapsulates cells and
**barcode beads** in sub-nanolitre droplets (4 chambers per cartridge, ~300 cells per
chamber, 1200 per cartridge) 🟢 (Reference Guide, Introduction). Lysis and
**reverse transcription happen inside the droplet** from a bead-borne oligo-dT primer
carrying a cell barcode and a UMI; the emulsion is then broken and everything after
that is bulk: a single-reaction RNA removal/second strand (enzymes not named), **tagmentation** of the
double-stranded cDNA, and a PCR that keeps only the fragments carrying the bead end
🟢 ("How does the SureCell WTA 3′ Assay Work?", Appendix A).

| | New thing here | Where else it turns up |
|---|---|---|
| 1 | Cell barcode built **split-pool on beads**: three 6-nt blocks separated by two fixed 15-nt spacers, 96 × 96 × 96 = 884,736 combinations 🟡 | inDrop (two blocks, one spacer), SPLiT-seq / sci-RNA-seq (split-pool in cells, not on beads) |
| 2 | **No template switching**: the 5′ end of the cDNA is never needed, because the library is cut by Tn5 and only the bead (3′) end is amplified | inDrop and CEL-seq use IVT instead; 10x and Drop-seq use a TSO |
| 3 | **One-sided Tn5**: a P5 primer that reads into the bead handle plus an s7-only Nextera i7 primer — so no s5 is needed, and the read-1 primer is custom | Drop-seq / Nextera XT 3′ libraries (custom read 1 on the bead handle) |

Concept pages: [reverse transcription](../ref/concepts/reverse-transcription.md),
[Tn5 tagmentation](../ref/concepts/tn5-tagmentation.md). Template switching is
deliberately **not** used (see [template switching](../ref/concepts/template-switching.md)
for what it would have provided).

## 2. Oligos and evidence

The PBMC guide specifies the **3′ Barcode Mix**, the **Nextera SureCell
transposome**, **TPP1**, one **DNA Adapter (N7xx)** per library and a custom
**Sequencing Primer SP** for Read 1. Its NextSeq preparation uses the
supplied custom primer. The graph shows a source-supported candidate bead-side
terminus and SP register. The complete bead, TPP1 and SP orders remain open.

- The sampled barcode read and ddSeeker Figure 1 support phase · 6-base
  barcode 1 · `TAGCCATCGCATTGC` · 6-base barcode 2 · `TACCTCTGAGCTGAA` ·
  6-base barcode 3 · `ACG` · 8-base UMI · `GAC` · poly(dT) window. The
  captured barcode/UMI arrangement is shown throughout the production route.
  The phase composition and full poly(dT) tract length are unassigned.
  [ddSeeker Figure 1 and Implementation](https://doi.org/10.1186/s12864-018-5249-x)
- Illumina *Adapter Sequences* v14 prints compatible Nextera Read 2 transfer
  strand `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`, Index 1 PCR family
  `CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGG`, and N712 as
  `TCCTCTAC` in the adapter and `GTAGAGGA` in sample-sheet orientation.
  The original kit’s 24-sample inventory lists N712. The matching read-through
  supports assigning the compatible fixed ordered interval to the selected
  library class. Exact stock modifications and the other Tn5 monomer’s load
  remain unassigned.
  [Illumina Adapter Sequences v14, pp. 4 and 16](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/illumina-adapter-sequences-1000000002694-14.pdf)

## 3. Step by step

Volumes and conditions 🟢 from the Reference Guide (agreeing with the checklist); the
molecular interpretation of each step 🟡 *(computed from the guide's reagent roles)*.

1. **Cells**: single-cell suspension in 1× PBS + 0.1 % BSA at **2500 cells/µL**
   (2250–2750), >95 % viable; 11,250 cells per sample, 4 samples per cartridge.
2. **Mixes** (on ice). *Cell Enzyme Mix* (red caps): Cell Suspend Buffer 60, DTT 8, RNA
   Stabilizer 6, RT Enzyme 13.2, Enhancer Enzyme 12 µL per cartridge. *Cell Suspension
   Mix*: 21.5 µL Cell Enzyme Mix + 4.5 µL cells per sample. *Barcode Suspension Mix*
   (blue caps): Barcode Buffer 60 + **3′ Barcode Mix** 60 µL per cartridge (the barcode
   beads). The RT enzyme is therefore already with the cells; lysis happens in the
   droplet. The identity of the "Enhancer Enzyme" is not given 🔴.
3. **Droplets** on the ddSEQ Single-Cell Isolator (Encapsulation Oil, Priming Solution);
   each sample's emulsion (35–40 µL) is split over two wells of a ddPCR plate.
4. **Lysis and RT in droplets**: 37 °C 30 min, 50 °C 60 min, 85 °C 5 min, 4 °C (lid
   105 °C, 50 µL). The bead oligo-dTV primes on the poly(A) tail and the first strand
   is `bead handle · bc1 · spacer1 · bc2 · spacer2 · bc3 · ACG · UMI · GAC · dT · cDNA`.
   The guide leaves the 37 °C substep's specific effect unassigned.
5. **Break emulsion**: 20 µL Droplet Disruptor, then 100 µL water, without mixing.
6. **First clean-up**: 90 µL Purification Beads (SPB) mixed into the aqueous layer only;
   two 80 % ethanol washes; elute in 35 µL RSB; the two wells of a sample are pooled
   (2 × 34 µL = 68 µL). The guide says this step removes **"unbound barcodes"** 🟢 —
   i.e. free barcode oligos, which implies they are in solution, not on beads, by this
   point 🟡.
7. **Second strand**: + 12 µL master mix (SSB 36 + SSE 18 µL per cartridge), **16 °C
   2 h**, lid off. The guide says it "removes the RNA template and synthesizes a
   replacement strand" 🟢 — consistent with a Gubler–Hoffman-type replacement reaction 🟡 (inferred), but
   Illumina names neither enzyme 🔴. Safe stopping point.
8. **cDNA clean-up**: 44 µL SPB (0.55× on 80 µL) 🟡 *(ratio computed)*, elute 11 µL,
   keep 10 µL. QC: Bioanalyzer HS, **>2 ng** cDNA needed (less over-tagments); typical
   cDNA 400–8000 bp.
9. **Tagment**: 30 µL Tagmentation Mix (TCB 88 + TCE 44 µL per cartridge) on the 10 µL
   cDNA, **55 °C 5 min** → 4 °C (remove within 6 min); stop with 10 µL Tagment Stop
   Buffer, 5 min room temperature. Transposome is the **"Nextera SureCell
   transposome"** 🟢. The represented barcode-bearing fragment retains the bead
   end on one side and a compatible ME+s7 arm on the other
   ([Tn5 tagmentation](../ref/concepts/tn5-tagmentation.md)).
10. **Library PCR**: + 30 µL Tagmentation PCR Mix (TPM), **10 µL TPP1**, **10 µL one
    DNA Adapter (N7xx) per sample** (100 µL). 95 °C 30 s; **15 cycles** of 95 °C 10 s,
    60 °C 45 s, 72 °C 60 s; 72 °C 5 min. TPP1 primes on the bead handle (copied into
    the second strand), N7xx on s7, so only **bead-end ↔ s7** fragments are amplified
    exponentially; internal s7–s7 fragments carry no P5 site 🟡. There is **no 72 °C
    gap-fill step** before denaturation. In the compatible model, a strand can carry
    the transferred s7–ME arm at its 5′ end and the bead-handle complement at its
    opposite end. Extension from that template can supply the N7xx binding site.
    The study leaves the first-cycle intermediates and the fate of the recessed strand open.
11. **Library clean-up, two sequential bead clean-ups**: 58 µL SPB (0.58×) → bind, discard
    supernatant, elute 51 µL, keep 50 µL; then a "Second Bind" with 30 µL SPB (0.6× on
    50 µL) → discard supernatant, elute 22 µL, keep 20 µL 🟢 volumes (Reference Guide,
    Clean Up Libraries); ratios 🟡 *(computed)*. Both binds keep the bead-bound DNA, so
    this is not a double-sided (supernatant-retaining) size selection; an earlier
    wording here was a note error. Expected 2–10 nM, typical size ~300–1000 bp; normalise to 2 nM.

### Variants (demonstrated protocols) 🟢

- **PBMC** (#1000000044179): 3000 cells/µL, >80 % viable; all four chambers loaded,
  up to **two** samples per cartridge, ~500 cells per sample; cDNA yields as low as
  0.5 ng (mean 1.85 ng), and the tagmentation mix is scaled to the two samples (TCB 44 +
  TCE 22 µL per cartridge). Chemistry otherwise unchanged.
- **Nuclei** (#1000000044178): nuclei from cell lines, lysed on ice 10 min in 10 mM
  Tris-HCl pH 7.4, 10 mM NaCl, 3 mM MgCl₂, 0.1 % IGEPAL CA-630, SUPERase-In 0.2 U/µL,
  BSA 10 mg/mL; washed in PBS + 1 % DEPC and in storage buffer (same without IGEPAL);
  loaded at 2500 nuclei/µL. Chemistry otherwise unchanged.

### 2026-10-17 bounded pass (round 2026-10-17-breadth-first-20)

Re-read Reference Guide 1000000021452 v01 text: Introduction (lines 163–195), Before
you begin/custom primer (290–375), RT program (1389–1396), Break Emulsion and Clean Up
First Strand Synthesis (1409–1660), Synthesize Second Strand cDNA (1750–1862), Clean Up
cDNA (1865–2000), Tagment cDNA (2088–2222), Amplify Tagmented cDNA (2223–2330), Clean Up
Libraries incl. Second Bind (2330–2600), Prepare for Sequencing (2650–2730). Graph
corrections: the separate "RNA removal" step and invented second-strand primer were
replaced by the guide's single SSB/SSE reaction; the cDNA clean-up, Tagment Stop Buffer,
both library clean-ups and the Droplet Disruptor were added; "not amplified" and
"empty droplet" outcomes are no longer drawn as physical discards (unresolved fate). The
guide still gives no run lengths and no SP/TPP1/bead bases.

## 4. Final library and selected NextSeq evidence

The sampled human PBMC preparation is GSM5065451 / SRX10024678, which credits
the SureCell WTA 3′ PBMC protocol and NextSeq 550. The matching graph shows
the selected N712 class. The variant volume and NextSeq settings in the
original PBMC guide take precedence over general kit instructions.

A bounded 1 MiB HTTP range from ENA’s SRR13632311 FASTQ produced 33,723
complete 68-base barcode records. The exact two spacers and flanking
trinucleotides occur in the expected full order in 24,070 records, with
observed phase prefixes of zero to six bases. A search for the template
orientation of the Nextera mosaic-end plus s7 interval gives 1,098 matches.
Twelve short read-through records show the exact copied ME+s7, `GTAGAGGA`
and complete P7 complement in that order. Two have the arm beginning at
base 1 and ten at base 3. These short records establish the distal indexed
interval present in the deposit. Their span leaves the upstream
bead end unassigned.

The graph infers the Nextera s7 arm in the barcode-bearing library using
the joint evidence from the named transposome, N7xx amplification, physical
read-through and Illumina’s printed Nextera substrate and primer family.
One retained strand receives s7–ME on its 5′ end during tagmentation. The
opposite 3′ end is recessed across the compatible nine-base stagger. The
opposite arm, sample index and P7 are represented in the indexed daughter.
The actual first-cycle intermediates and the fate of alternate tagmented
fragments remain open.

Read 1 copies the bead-derived side into the identifiers. The guide
recommends 68 Read 1 and 75 Read 2 cycles. The representative readout depicts
compatible Nextera Read 2 and i7 entry on the s7/ME arm. The eight-base
sample-index sequence is supported by read-through and the printed N712
member. The run lists one FASTQ path despite paired metadata. The bounded
range held 68-base reads only, and the deposited aggregate 71.5 bases per
read does not itself assign a second mate register. No index file is
listed. The compatible docking architecture leaves the executed mate and
index cycle masks and full parent transposome stock unassigned.
[GEO GSM5065451](https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5065451) · [ENA SRR13632311](https://www.ebi.ac.uk/ena/browser/view/SRR13632311) · [Illumina kit specifications](https://emea.illumina.com/library-prep-array-kit-selector/kits-and-arrays/surecell-wta-3-library-prep-kit.html)

## 5. Bead-side boundary and custom Read 1 contact

Bio-Rad’s 2017 patent visibly prints the same fixed interval in SEQ ID 11
and 16. The illustrated oligos contain
`CTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTACG` in the sequence listing
on printed pp. 34–35 (PDF pp. 35–36). The candidate 37-base contact is
`GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC`, the portion immediately before
the variable phase in the inferred library. The printed patent example
has a one-base difference in the second spacer from the selected PBMC
reads. The patent supports the fixed interval in an example oligo.
[Bio-Rad WO2017123770A1 original](https://patentimages.storage.googleapis.com/56/87/5e/65422f0f06c299/WO2017123770A1.pdf#page=35)

The independent original-kit benchmark GSM4987493/SRX9725814 used a
supplied custom Read 1 primer and a 150-cycle Read 2. The paper’s ddSEQ
Methods p. 14 names NextSeq 500. The deposited SureCell sample and run
identify NextSeq 550. The same paper prints a matching 37-base sequence
in its separate Drop-seq method, whose primer order is outside this scope.
[Yamawaki et al. published Methods](https://bmcgenomics.biomedcentral.com/track/pdf/10.1186/s12864-020-07358-4) · [GEO GSM4987493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4987493) · [ENA SRR13296895](https://www.ebi.ac.uk/ena/browser/view/SRR13296895)

Two bounded `fastq-dump --split-spot` windows from SRR13296895 yielded
4,000 × 68-base reads in spots 1–4,000 and 4,000 × 150-base reads in
spots 36,530,114–36,534,113. An exact literal search for the full P5 and
37-base arm in reverse orientation gave 16 matches in the long window
and zero in the short window. Five long reads showed both native-like
spacers in reverse order with six intervening barcode bases, six more
barcode bases, zero to six phase bases, and the 37-base arm. Four of
those reads continued through exact P5. One differed at a P5 base.
These observations support the physical P5 plus 37-base terminus phased
to the barcodes in the same-kit benchmark. The graph uses the supported
compatible terminus and placement immediately before phase for the
selected PBMC library. Its complete stock oligo orders, exact occupied
primer length and executed Read 2 and index contacts remain open.

The 2017 PBMC guide names NextSeq document 15057456 without assigning a
revision. The archived October 2015 v01 guide describes the custom Read 1
loading position. Its scope is instrument loading. The later March 2020
v03 guide is retained separately in the source review.
[Archived NextSeq 15057456 v01](https://web.archive.org/web/20160803214717id_/http://support.illumina.com:80/content/dam/illumina-support/documents/documentation/system_documentation/nextseq/nextseq-custom-primers-guide-15057456-01.pdf)

## Earlier source and tool review

`tools/get_sources.py` found the drawn page and the scg mirrors (the catalogue row has no
DOI: a vendor kit). The four Illumina PDFs were found on the kit's support "documentation"
page and the three `umis` files on GitHub, all fetched by hand into the source directory;
`tools/doctext.py` made the text twins. `tools/scrape_primers.py` found no proprietary
SureCell bead, TPP1 or SP sequence in the kit PDF; the separate Illumina Adapter
Sequences guide does print N7xx index bases. The scraper does not scan `.json` /
`.fastq` files, so the umis and real-read evidence was parsed by hand.

## PCR precursor

The kit guide describes replacement-strand synthesis before tagmentation. The
workflow draws that duplex and follows a representative retained bead-end
fragment through stopping the tagmentation reaction. That is the substrate
entering TPP1/N7xx amplification. A compatible bead-side PCR primer can
copy through the stagger and transferred tract. The N712 primer can use
the copied s7 contact to add the sample index and distal P7. The graph
shows how this pair can account for the two physical ends. The exact
commercial primer footprints and native first-cycle pathway remain open.
