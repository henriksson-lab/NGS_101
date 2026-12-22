# HiRES — research notes

## Sources read

- 🔴 Liu et al. 2023, DOI `10.1126/science.adg3797`. The Science full text and supplementary-methods PDF are not in the source bundle; its Tables S1–S2 were recovered on 2026-12-20 (see the section below) (manifest `(manual)` row, https://doi.org/10.1126/science.adg3797); nothing on this page is taken from them.
- 🟢 Chen et al. 2023, DOI `10.21769/BioProtoc.4886`, [author detailed protocol](https://bio-protocol.org/pdf/bio-protocol4886.pdf), Materials p. 4 and procedure pp. 6–10 (extracted text lines 392–700: fixation C, RT D, digestion/ligation E, sort F, lysis/preamplification G, library H). Its abstract explicitly identifies the Science paper as the assay it implements.
- 🟢 Authors' GEO deposit GSE223917 (linked from PubMed 37289875): series record and sample GSM6998595 (`GEO_GSM6998595_self_brief.txt` lines 15–23, fetched by hand 2026-10-17). Not the Science methods, but author-written extract-protocol and data-processing text for the same study.

## Selected endogenous embryo library and termini

The selected route follows the study's endogenous mouse embryonic contact DNA and RNA-derived DNA through one physical indexed-well library. The authors’ Bio-protocol names Illumina 20091654, 20091656, 20091658 and 20091660 for the staged PCR. Illumina identifies each SKU as a 10-base DNA/RNA UD Tagmentation index set and separately prints their P5/i5/s5 and P7/i7/s7 orders. The vendor’s older TruePrep V2 shell supports the inner s5 and s7 footprints of the selected contact fragment. Its own eight-base index scheme belongs to the standalone TruePrep finishing recipe. [Illumina product listing](https://www.illumina.com/products/by-type/accessory-products/dna-rna-ud-indexes.html) · [Illumina UD sequence table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Illumina-UDIndexes.htm)

The dual-arm contact fragment keeps a representative MboI junction. In the first PCR, i5 supplies P5 to that contact fragment. RNA-P7 anneals with a 23-base footprint to the complementary GAT5-RT region of the selected cDNA. Its 5′ tail supplies s7 and the mosaic end, while a TruePrep-compatible s5 side allows i5 copying. In the second PCR, added i7 recognizes retained s7 in both classes and supplies P7. The graph computes reciprocal primer contacts and shows these representative duplexes through well pooling and bead selection. Their 10-base index intervals remain variable because the exact well members and native run cycles are open.

At readout, both classes use paired 150-base reads. Standard Nextera mate-entry sites follow from the inferred fixed arms. The contact pair maps both genomic sides. RNA Read 2 starts with the GAT5-RT classifier and the eight-base UMI, and Read 1 supplies the transcript alignment. The original RNA read-class pipeline provides an independent bound on the orientation. [Study sample GSM6998595](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6998595)

The Science landing page, exact version-of-record PDF and exact supplementary PDF all returned HTTP 403 (request 208). The underlying TTE oligo orders, cut registers, selected original index members and on-run index acquisition remain open. No public sequencing reads were sampled.

## Construct path and oligos

🟢 Step order and conditions (Bio-protocol procedure C–H, text lines 392–700): fix with 1.75% formaldehyde 10 min RT, BSA quench, Igepal lysis, 0.5% SDS 65 °C 10 min and Triton quench; in-situ RT with GAT5-RT and SuperScript IV (10 U/µl, 55 °C 15 min, betaine); MboI 37 °C overnight, 65 °C 20 min; T4 DNA ligase 16 °C 4 h in ~1 ml; FACS one nucleus per well of a dry 96-well plate; lyse in SC lysis buffer with Qiagen protease **and GAT5** (50 °C 3 h, 70 °C 1 h); preamplify with GAT5-7N + GAT5 and Deep Vent (exo-) (9 stepped 4→65 °C random-priming cycles, then 14 cycles at 58 °C annealing); tagment 2 µl with TTBL/TTE Mix V50 55 °C 10 min, stop with 0.2% SDS; initial 72 °C extension and repeated cycles with RNA-P7 plus i5 UD; add i7 UD for a second cycling stage; pool and select with 0.6× and 0.15× AMPure XP. The graph now declares the fixation, sort, protease lysis, the two-stage indexing PCR and the pooled size selection, which it previously omitted or merged.

🟢 The author protocol reverse-transcribes RNA **in situ before** MboI digestion and DNA proximity ligation. It then sorts individual nuclei into wells and jointly preamplifies contact DNA and transcript cDNA using GAT5-family primers. A Vazyme TruePrep V2 transposome fragments the mixed amplicons. RNA-P7 slightly enriches transcript reads before well-specific i5 and i7 dual indexes complete a **single joint library**. Contact and RNA reads are separated during analysis; they are not separate products of three cell-index ligation rounds. The previous page's three-round scheme was unsupported by this detailed source and has been replaced.

🟢 The four PAGE-purified primers printed in the Bio-protocol Materials section, with source line wraps rejoined, are:

- GAT5-RT: `5′-GTAGGTGTGAGTGATGGTTGAGGTAGTATTGCGCAATGNNNNNNNNTTTTTTTTTTTTTTTVN-3′`.
- GAT5-7N: `5′-GTAGGTGTGAGTGATGGTTGAGGTAGTNNNNNNN-3′`.
- GAT5: `5′-GTAGGTGTGAGTGATGGTTGAGGTAGT-3′`.
- RNA-P7: `5′-GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGGTTGAGGTAGTATTGCGCAATG-3′`.

🟢 GAT5-RT contains an eight-base random tract and anchored poly(T); GAT5-7N has a seven-base random 3′ tract. The protocol reports paired-end 150-base NovaSeq reads. The authors' [analysis repository](https://github.com/skelviper/HiRES) at commit `498941193bdb879c68ebb5d11f1157270ffcaf66`, `HiRES_preprocess_pipeline/rules/HiRES_split.rules` lines 1–37, classifies paired reads using the RNA-arm motif `XGGTTGAGGTAGTATTGCGCAATG` and then filters RNA pairs for the random-eight/poly(T) motif. This supports the two computational read classes from one joint library.

🟡 By computation, RNA-P7's 5′ portion is the reverse complement of the i7-side arm `CTGTCTCTTATACACATCTCCGAGCCCACGAGAC` in the TruePrep printed library structure, followed by the GAT5-RT arm `GGTTGAGGTAGTATTGCGCAATG`; it therefore primes on RNA-derived ends and supplies the arm an i7 primer can extend. Whether this matches the loaded Adapter 2 bases is not established.

🟢 The Vazyme TD501–503 manual (extracted PDF lines 145–178 and 295–311) says its tagmentation mix holds two adapter species at equal molar ratio and prints a standard finished TruePrep library with P5, i5, Read 1 arm, insert, Read 2 arm, i7 and P7. The [Illumina UD index reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Illumina-UDIndexes.htm) prints index adapter arms and plate-member sequences. 🟡 The schematic still marks the HiRES-specific shell inferred because the loaded transposome oligos, their exact terminal geometry, the RNA-P7 junction and chosen per-well i5/i7 members are not established by these sources. 🔴 The defining Science article and supplement remain unavailable in the source manifest.

## GEO sample-record text (round 2026-10-17-deferred-followup-02)

🟢 GSM6998595 extract protocol (lines 15–18): embryos dissociated in TrypLE Express, ~100 k cells in 200 µl PBS; cortex nuclei Dounce-homogenized in sucrose/KCl/MgCl2/HEPES/Igepal buffer with RNase and protease inhibitors, ~250 k nuclei in 500 µl Nuclei Storage Buffer. The library-stage paragraph (line 18) repeats the Bio-protocol: 15-fold dilution of preamplification product, 2 µl + 3 µl TTBL/TTE Mix V50 at 55 °C 10 min, 0.2% SDS stop; 72 °C 3 min and repeated cycles with i5 UD index plus RNA-P7; add i7 UD index and cycle again; pooled 0.6×/0.15× AMPure XP; paired-end 150-bp NovaSeq 6000. It prints RNA-P7 as `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGGTTGAGGTAGTATTGCGCAATG`, identical to the Bio-protocol value (scraper hit, line 18).

🟢 Data processing (lines 19–21): RNA reads are those containing `GGTTGAGGTAGTATTGCGCAATG` "within the GAT5-RT primer from the 5-prime end of Read 2" (Cutadapt 3.5); reads with no poly-A after the GAT5-RT sequence are removed; Read 1 is aligned with STAR; duplicates are removed "based on UMIs with UMI-tools". 🟡 This supports, but does not by itself define base-for-base, the 8-nt GAT5-RT random tract as the UMI.

Routes tried for the Science article and supplement, all unsuccessful: OpenAlex/Unpaywall (closed, no repository copy); Science supplement URL `https://www.science.org/doi/suppl/10.1126/science.adg3797/suppl_file/science.adg3797_sm.pdf` HTTP 403 (not circumvented); Europe PMC search (no PMC copy, no preprint record). Manual URL remains https://doi.org/10.1126/science.adg3797. Still deferred: Science methods/supplement, TruePrep loaded adapter bases, selected UD index members and index cycles.


## Native graph migration — 2026-10-18 batch10

Sources read (three originals, capped pass): Author Bio-protocol4886 PDF (2023-11-20), materials135–147/procedureC–H392–700, including amplification540–605 and library preparation610–700; accession-specific GEO GSM6998595 source record extraction/sequencing/processing10–24; TruePrep TD501/TD502/TD503 manual Version6.2 printedtitle/introduction only.

Native joint graph replaces generic two-library finishing. Genomic DNA remains original through in-nucleus RT; MboI5′GATC ends ligate without fill-in. GAT5-RT N8 is the UMI; GAT5-7N N7 is random priming. Actual mixed inputs feed joint preamplification and both source PCR stages; RNA-P7 carries into the second reaction. SDS stop, initial72°C extension, physical pool and source double selection are explicit. DNA/RNA endpoint views are computational classes of one physical library; no modality purification or default Illumina shell/indexwidth is inferred.

Remaining scope: Defining Science main and supplement not inspected this capped pass; author protocol supplies active chemistry scope. Native TruePrep loaded adapter strands, exact RNA-P7 junction/full first-cycle geometry, selected UD members/widths and index acquisition remain unassigned. TruePrep Version6.2 manual title/scope only; historical detailed shell is not promoted as new evidence.

Verification: 2 source transcription checks;14graphsteps;18unresolved/0contradictory; page/pairing/schema pass. No missing-information acceptance follows from this pass.

## RNA-P7 enrichment follow-up

Bio-protocol Materials item 43 and Procedure H9–H14 specify the oligos and the two library PCR stages. GSM6998595 repeats RNA-P7 and identifies the GAT5-RT motif `GGTTGAGGTAGTATTGCGCAATG`. It is the shared 23-base 3′ end of the RNA-P7 order and the fixed portion of GAT5-RT. The schematic uses its reverse complement on a representative transcript-derived template and draws extension toward the UMI and transcript. It retains the original mixed-stage input and marks the selected RNA-P7 product as inferred. [Author protocol](https://doi.org/10.21769/BioProtoc.4886) · [Study sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6998595)

The TruePrep V6.2 manual documents the shared inner contact window. The kit’s exact loaded adapter oligos and the study’s index members remain open. See the current selected library reconstruction above.

### Indexed well libraries in the physical pool

After index PCR, the displayed RNA-P7-derived interval is carried from the
represented well’s enrichment reaction into the well library. The physical
pool includes that indexed well and separate independently indexed well
contributions. Double-sided AMPure selection acts on the assembled pool.
Exact well index assignments and byproduct recovery remain open.
[Author protocol, Procedure H, step 15](https://doi.org/10.21769/BioProtoc.4886)

## (2026-12-20) recovered source: Science Tables S1–S2

Read `science.adg3797_table_s1.xlsx.txt` and `science.adg3797_table_s2.xlsx.txt` (both from the publisher archive `science.adg3797_tables_s1_and_s2.zip`; MANIFEST rows). `tools/scrape_primers.py` finds 0 sequences in either file, and the full text of both tables was inspected: each is a single sheet of per-cell metadata, with no oligo, adapter, index member or run setting.

- 🟢 Table S1, sheet `hires_brain_metadata (1)`: 399 mouse-cortex cells (`ValaB8…` 232, `ValbB8…` 167). Columns: `Cellname Rawreads DNAreads RNAreads ChrY/ChrX Raw contacts Dedup contacts Clean contacts Clean inter-contacts Gene number UMI counts Cell type RMSD 20k`. Not the selected embryo preparation.
- 🟢 Table S2, sheet `hires_emb_metadata (1)`: 7,469 embryo cells with the same columns plus `near% mitotic% farAvg repli score G1S.Score G2M.Score Stage Celltype … Cellcycle phase`. Stage counts: `E70` 557, `E75` 1,870, `E80` 559, `E85` 1,125, `E95` 1,108, `EX05` 1,128, `EX15` 1,122.
- 🟢 The GEO sample used for the represented preparation, GSM6998595 (`cell-GasaE751001`), is Table S2 row 3: `Stage E75`, `Celltype ExE ectoderm`, `Cellcycle phase M`, `Rawreads 0.789`, `DNAreads 0.704`, `RNAreads 0.0732`, 135,083 clean contacts, 11,695 UMI counts.
- 🟡 `Rawreads` is presumably in millions of reads (no unit is printed). `EX05`/`EX15` presumably denote E10.5/E11.5, matching the GEO extract protocol's E9.5–E11.5 range; the table does not define them.
- 🟡 Every cell lists both `DNAreads` and `RNAreads`, consistent with the modelled single per-cell library whose read classes are separated computationally (GEO data-processing text). The tables do not show how that split was done.

Model change: the page caveat now says the supplementary-methods PDF stays blocked and the tables hold no library chemistry. The self-test checks that the GSM6998595 cell is an E7.5 embryo row with DNA and RNA reads. Nothing drawn changes.

Still open: the Science methods and supplementary PDF (HTTP 403), loaded TruePrep TTE oligo orders and cut registers, the UD index members used in each well, and native index and read cycles. The Bio-protocol and GEO record already support PE150. The tables give no run-level settings beyond per-cell read totals.
