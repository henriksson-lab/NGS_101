# Stereo-seq — research notes

## 1. What it is

Stereo-seq combines a patterned array of clonally amplified DNA nanoballs with in-situ poly(A) RNA capture. Each DNB's coordinate identifier is decoded before tissue placement; captured cDNA retains that identifier and a molecular identifier.

## 2. Sources read

- 🟢 Chen et al., *Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays*, Cell 185, 1777–1792.e21 (2022), DOI [10.1016/j.cell.2022.04.003](https://doi.org/10.1016/j.cell.2022.04.003), [published PDF at Cambridge](https://www.repository.cam.ac.uk/bitstreams/1d4e7717-3e50-4448-8bda-a35871dfbfef/download).
- 🟢 The published STAR Methods reagent table (local text lines 1365–1472) prints DNB precursor, fixed oligo, splint, CID sequencing primer, DNB F/R, capture oligo, modified TSO, cDNA PCR primer, Stereo-seq library F/R and splint, read1/read2 and MDA primer. Methods lines 1676–1725 give the chip, reverse transcription, Tn5 and library amplification order; lines 1748–1755 assign CID/MID/read roles.
- 🟢 The 2021 author preprint v3, Methods lines 3900–3997, independently prints the chip and capture oligos. Its library section names later primers without printing their bases.
- 🟢 The paper-linked [MOSTA detailed protocol](https://db.cngb.org/stomics/assets/html/stereo.seq.html) includes a chip/library procedure and oligo table. Its full post-ligation capture-probe construct is distinct from the short phosphorylated capture oligo printed by Cell.

## 3. Construct-changing steps

1. Generate coordinate-identifier circles, rolling-circle amplify them and pattern the resulting DNBs on the chip.
2. Decode CID-to-position correspondence by sequencing.
3. Ligate molecular-identifier/oligo-dT capture sequence to the decoded DNB oligo.
4. Capture tissue RNA and perform on-chip reverse transcription with template switching.
5. Release and amplify CID–MID-bearing cDNA, construct a DNBSEQ library, circularize and form sequencing DNBs.

## 4. Evidence boundary

🟢 The published Cell table prints the TSO, cDNA-PCR primer, library F/R and splint, and read primers. The in-house Tn5 transposome loading adapter and exact terminal library junction are not specified in the inspected article. The historical MGI sequencer manual revision remains open. Publisher Table S1 is now reviewed. Published Supplemental Figures S1–S7 are recovered in the author PDF (see below). The physical final library remains unconstructed, with an explicit validation warning.

🟢 There is a published-source discrepancy in the CID precursor: Cell STAR Methods reagent table (local lines 1365–1369) prints `...TTGAACT...`; bioRxiv v3 Methods precursor line 3900 and the linked MOSTA detailed protocol oligo table print `...TTGNAACT...`, adding one degenerate N before the fixed handle. The published route follows the Cell order `...TTGAACT...`. The alternative stays in the source comparison. The Cell Methods (local line 1684) call the capture tail “22 nt poly-T,” while its reagent table (lines 1412–1414) prints 21 T bases followed by a V anchor. The model follows the printed oligo.

## 5. Fresh original-source reconciliation

🟢 The recovered Cambridge published PDF has 38 pages, including **Supplemental Figures S1–S7 on pp. 25–38**. Its original figure captions (extracted text 1888 onward) describe chip dimensions, performance, expression/spatial comparisons, cell types and developmental results. These figures were visually surveyed and their full captions read. The former claim that the entire published supplement was inaccessible was incorrect. The Methods refer to the separate publisher Table S1 workbook. All 56 rows with a read length report 35 bases in Read 1 and 100 in Read 2.

🟢 A further tail-length difference is visible in the actual MOSTA HTML: the short phosphorylated capture oligo in its procedure (local text 56) and the published Cell reagent table both contain **21 T bases followed by V**, while the MOSTA full capture-probe table (1276–1279) contains **23 T bases followed by V**. Both procedural descriptions call the tail 22-nt poly-T. The short ligation input and full CID-bearing capture construct are different molecular states; their literal tail lengths also differ. The model uses the published short ligation oligo, retains its 21T–V tail and records the unresolved full-probe difference on the public page. Neither source is silently normalized.

🟢 The selected RNA-library workflow follows the final Cell Methods: SuperScript II and the source-modified TSO; tissue removal; Exonuclease I; KAPA cDNA PCR; in-house Tn5 fragmentation; SDS stop; KAPA library F/R PCR; AMPure cleanup; reported DNB generation. The MOSTA procedure calls its RT reagent “RT Enzyme Mix”; the SuperScript II attribution comes from Cell. Its TSO tail is preserved literally as `/rG//rG//iXNA_G/`; the notation does not establish additional chemical identity for `iXNA_G`.

🟡 The page now removes the generic 18-position primer placeholder, unsupported final-circle construction and assigned RCA enzyme. DNB generation has an explicit validation warning explaining the unconstructed molecular states. Known library/splint/MDA/read oligos are retained separately from that model gap. The initial chip DNB preparation and the final RNA-library DNB generation are distinct stages.

The article actually names an **MGI DNBSEQ-Tx sequencer manual** for initial array RCA/loading and base calling; the historical revision has not been identified. This is distinct from the old hypothetical “adapter/component guide” checklist row. An unassigned Tn5 loading adapter or physical final junction remains a model question. No missing-information claim has passed the two-reader source gate.

## 6. Bounded pass 2026-10-17 (round breadth-first-19)

🟢 Re-read the published Cell PDF (Cambridge `download.pdf.txt`) Key Resources oligos lines 1365–1472 and STAR Methods lines 1673–1755. The chip-generation chain is now drawn from the graph instead of starting at a pre-decoded array: DNB library oligo1 (25-nt CID) and `/5phos/` oligo2 are ligated on splint oligo1 with T4 DNA ligase (37 °C, 2 h; lines 1676–1678), AMPure-purified, PCR-amplified for 12 cycles and purified again (lines 1678–1680). 🟡 Pairing of the splint halves with the oligo1 3′ end and oligo2 5′ end, and of DNB library F (`/5phos/TGTGAGCCAAGGAGT`) and R (`GAACGACATGGCTA`) with the oligo1 5′ end and oligo2 3′ end, is computed by the model; the Methods do not name the PCR polymerase. RCA, circularization and chip loading follow the MGI DNBSEQ-Tx manual (line 1680) and remain a warned boundary. The CID sequencing primer (`CTGCTGACGTACTGAGAGGCATGGCGACCTTATCAG`) ends where the 25-nt CID begins in oligo1, consistent with SE25 decoding (lines 1680–1681).

🟢 Tissue sections are methanol-fixed (−20 °C, 40 min) and permeabilized with 0.1% pepsin in 0.01 M HCl at 37 °C for 12 min before capture (lines 1692–1699); the capture step now carries that condition. The final AMPure purification uses 0.6× and 0.15× bead ratios (line 1724). The MGI manual revision, in-house Tn5 junction and actual final DNB template remain open.


## Sequencing-library splint and MDA geometry

The Cell Key Resources Table (local text lines 1440–1467) prints the
phosphorylated Library F primer, Library R primer, library splint and
MDA primer. The STAR Methods (lines 1719–1725) take the bead-purified
library into DNB generation. The sequence check pairs the splint with
the 5′ terminal 12 bases of Library F and the 3′ terminal 11 bases
derived from Library R. The F-strand circle shown is an inference from
these ends and the 5′ phosphate. The insert and co-carried library
classes remain symbolic.

The MDA primer is same-sense with the R-derived terminal sequence of
this inferred circle. That observation leaves the native pairing
partner and initiation order open. The separate chip CID DNB preparation
continues to cite the MGI DNBSEQ-Tx manual without a specified revision.

## cDNA amplification primer

The published STAR Methods list a single cDNA PCR primer, with its sequence
in the Key Resources Table and the linked MOSTA oligo table. The cDNA PCR
now lists that reagent once and shows the Exonuclease-I-treated chip cDNA
as its input. The first-copy path and occupied sites remain unresolved.
The later library PCR uses the separately listed Library F and Library R
primers.

The published Cell STAR Methods (“Generation of Stereo-seq chips,” lines
1675–1685) places hybridization of the short phosphorylated capture oligo
before ligation. The published article’s linked MOSTA full capture-probe table
(lines 1276–1279) places the capture handle immediately after the 25-nt CID.
The selected product view marks this inferred junction and carries the MID
and 21T–V tail from the Cell short oligo. The pre-ligation surface strand and
occupied nick register remain unassigned, and the reported tail-length
difference remains visible.

The graph gives the 5× SSC hybridization its own reaction and routes
the resulting surface-associated capture oligo into the T4 ligation.
Cell STAR Methods lines 1681–1685 and MOSTA chip-preparation lines 53–61
show that order. The short oligo and its 5′ phosphate are visible at the
ligase handoff. The MGI manual governing preparation of the decoded
surface has no identified cited revision, so the exact annealed register
remains open.
[Author-linked MOSTA protocol](https://db.cngb.org/stomics/assets/html/stereo.seq.html)

## CID nanoball preparation for the capture chip

The published STAR Methods distinguish AMPure cleanup of the initial
ligation product from cleanup of the CID PCR product. The chip graph
now shows the second cleanup, the inferred circular precursor for the
reported rolling-circle amplification, and separate loading of CID
nanoballs onto the patterned chip before SE25 decoding. The MGI manual
revision, chip circularizing oligos, occupied junction and RCA
initiation remain unassigned.
[Published Stereo-seq article](https://doi.org/10.1016/j.cell.2022.04.003)

## The chip CID circle and its read-primer contact

The published chip methods use rolling-circle amplification after
purification of the CID PCR products. The DNB library F primer is
5′ phosphorylated, so its PCR strand supplies a candidate circle.
The schematic derives that circle and the order of its complementary
repeats. On the displayed repeat the published CID sequencing primer
pairs immediately beside the 25-base CID with its 3′ end facing the
identifier. The repeat view leaves the RCA start, repeat count, actual
strand-selection process and historical DNBSEQ-Tx reagent geometry open.
This reference concerns chip CID decoding. The later sequencing-library
MDA primer is a separate reaction with unresolved native initiation.
[Published chip preparation](https://doi.org/10.1016/j.cell.2022.04.003) · [Author-linked MOSTA procedure](https://db.cngb.org/stomics/assets/html/stereo.seq.html) · [MGI platform topology](https://us.global-mgitech.com/technologies/dnbseq-technology/)

## Post-Exonuclease wash and tagmentation allocation

The published STAR Methods place one SSC wash after Exonuclease I
treatment. The chip, separated from the wash liquid, supplies the cDNA
PCR. The amplified cDNA then supplies a separate Qubit aliquot and a
retained stock. The measurement determines the volume needed for the
reported 20 ng input to Tn5. The graph leaves the analytical aliquot
outside the library and the amount and fate of any leftover stock
unassigned. The author-linked MOSTA protocol corroborates measurement of
the PCR product, with its own aliquot and downstream cleanup details.


The STAR Methods distinguish transcript-library DNB generation from sequencing on the MGI DNBSEQ-Tx. Initial rolling-circle amplification has an unassigned primer. The printed MDA primer has a candidate contact on the resulting complementary repeat, as detailed below.


The chip-cDNA view carries the selected CID and MID through tissue
removal, exonuclease treatment and the pre-PCR wash. The Cell key
resources table prints the TSO DNA handle and the cDNA PCR primer.
The local binding view checks the primer on the copied handle of
the inferred representative strand. The occupied chip register and
opposite amplification contact remain open.


## Reported expression reads and the DNA nanoball template

The [publisher Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867422003993-mmc1.xlsx)
reports 35 bases in Read 1 and 100 in Read 2. This expression acquisition
follows the independent SE25 capture-chip decoding run. STAR Methods
assign Read 1 positions 1–25 to the CID and 26–35 to the MID. The
capture reagent places a 15-base handle immediately before MID, so
the retained physical order is CID25, handle15, MID10. The BGI
patent EP4455306A1, with December 2021 priority, shows the same
probe order and explicitly reports 25 imaged cycles, 15 dark
cycles and 10 imaged cycles for the first read in its MGISEQ 2000
example. The October 2024 STOmics FF library handbook shows
the same separator and cycles 26–40 as dark, with a 100-base
Read 2. Together these sources support a 50-cycle traverse with
35 reported bases as the inferred interpretation for the 2022
DNBSEQ-Tx study. The original run settings and named historical
Tx manual revision remain open.
[BGI patent EP4455306A1, Example 2, Table 2-1 and paragraph 0444](https://data.epo.org/publication-server/rest/v1.2/publication-dates/2024-10-30/patents/EP4455306NWA1/document.pdf) ·
[STOmics October 2024 FF handbook, Figure 2](https://enfile.stomics.tech/STUM-LP002%20Stereo-seq%20Fresh%20Frozen%20Library%20Preparation%20Ver%20A%20Oct.2024.pdf)

The original paper links the SAW analysis repository. Its article-period
multi-lane v2.1 and v4.0.0 scripts pass distinct Read 1 and Read 2 FASTQs
to the mapper and set its platform field to T10. Both extract CID from
offset 0 for 25 bases and MID from offset 25 for 10 bases of Read 1.
These are adjacent offsets in the analysis input. The E2S1 archive and
the scripts leave the executed acquisition mask and any trimming before
this input open. The software setting gives no instrument submodel.
[SAW v2.1 mapper input](https://github.com/BGIResearch/SAW/blob/860fe73cbdb05fd160c2e4d3e83a1a9e82e02b57/bin/stereoRun_multiLane_v2.1.sh#L137-L149) ·
[SAW v4.0.0 mapper input](https://github.com/BGIResearch/SAW/blob/860fe73cbdb05fd160c2e4d3e83a1a9e82e02b57/bin/stereoRun_multiLane_v4.0.0.sh#L145-L157)

The published Library F sequence equals the first 21 bases of the
published expression Read 1 primer. In the retained identifier-bearing
fragment, the following 15 bases come from the original capture probe.
Together they reconstruct the full 36-base site on the F-initiated circle.
The candidate complementary DNB repeat carries that site, then presents
the CID, capture handle and MID in Read 1 order. The figure places the
primer's 3′ end adjacent to the first CID base. The exact native repeat
class, Read 2 entry and actual cycle mask remain open.

🟡 The readout figure now declares the Read 1 span as a primer-relative read on the
complementary repeat (`Scene.mark_repeat_read`): 50 cycles from the primer's 3′ end,
of which positions 26–40 across the capture handle are dark and not reported. This
is the inferred register described above (Table S1 reports 35 Read 1 bases). It is a
candidate, not a measured cycle mask; the 15 dark cycles come from the BGI patent
example, not from the article.
[Published STAR Methods, Key Resources Table and expression read processing](https://doi.org/10.1016/j.cell.2022.04.003)

The production view shows the F-initiated PCR strand before and after the
size selection and the candidate circularization seam matched by the
printed splint. The actual sequenced molecule is the expression-library
DNB. The R-derived region on the candidate F circle has the same polarity as the printed MDA primer. The initial rolling-circle primer remains unassigned.

EP4455306A1 Example 2 lists a candidate Tn5 duplex for this library
family. SEQ ID 19 is the native Cell library R primer order followed
by the 19-base mosaic end. SEQ ID 20 is the phosphorylated complementary
mosaic strand. The example uses the same library R primer and cleavage
order but different sample handling and instrument. The schematic shows
this as a compatible loading-duplex reference. The executed native
adapter stock and subsequent copying remain open.
[BGI patent EP4455306A1, Table 2-1 and paragraph 0442](https://data.epo.org/publication-server/rest/v1.2/publication-dates/2024-10-30/patents/EP4455306NWA1/document.pdf)

The Cell and MOSTA tables both label a 28-base oligo as the Read 2 primer.
Its first 12 bases exactly match the end of the fixed chip oligo2 and
its last 16 match the beginning of chip oligo1. Thus the printed order
matches the chip circle seam in the forward orientation. The known
expression-library F/R intervals do not establish that landing site
in either orientation. The original transcript read still measures
cDNA and the physical Read 2 entry remains unresolved.
[Published Cell Key Resources](https://doi.org/10.1016/j.cell.2022.04.003) ·
[MOSTA oligo table](https://db.cngb.org/stomics/assets/html/stereo.seq.html)


### Historical DNBSEQ-Tx instrument evidence

The article’s CNSA project CNP0001543 supplies an experiment table. Joining
its sample names to the Cell Table S1 section names after normalizing case,
spaces and underscores yields 237 paired runs across 50 named sections.
All 237 matched records give **DNBSEQ-T10**. Section E10.5 E2S1
(CNS0520767) has four such runs, CNR0505689–CNR0505692, while Cell Table S1
reports 35 and 100 bases for the section’s expression reads. The file names
for CNR0505692 contain `read_trim`. The table leaves the preprocessing
program and trim intervals open. These records establish the instrument
family of the matched expression runs. The submodel, sequencing reagent
revision, actual acquisition cycles and occupied RCA and Read 2 sites
remain open.
[Cell Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867422003993-mmc1.xlsx) ·
[CNSA experiment table](https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0001543/metadata_CNP0001543_experiment.tsv)

The original records for CNX0422058 and its run CNR0505692 date the archive
release to May 13, 2024. The experiment identifies `E10.5_E2S1_library4`
as paired RNA-seq on DNBSEQ-T10 and leaves the design description empty.
The run summary supplies no trim coordinates or instrument recipe. The
archive release date leaves the original sequencing date open.
[CNSA experiment record](https://db.genomics.cn/cnsa/ajax/experiment/public_view/?q=CNX0422058)
· [CNSA run record](https://db.genomics.cn/cnsa/ajax/run/public_view/?q=CNR0505692)

The later BGI patent WO2024138523 A1 identifies primer-kit part
940-000037-00 as the source of the DNB preparation reagents in Example 2.
This example uses MGISEQ-2000RS in an FFPE tissue quality workflow. It
does not identify the kit revision or occupied sequencing-primer site for
the 2022 DNBSEQ-T10 expression run. The separate manufacturer manual for
940-000037-00 remains unlocated.
[BGI patent WO2024138523 A1, printed p. 9, Example 2 step 6](https://patentimages.storage.googleapis.com/b1/01/5e/8cd0ad29bc2c6e/WO2024138523A1.pdf#page=10)

MOSTA STDS0000058 also lists DNBSEQ-T1 at dataset level. The broader
CNP0001543 archive has separate T1 and G400 records. MGI’s March 2021
filing lists T1×5, T5×4 and T10×4 among historical units sold, with no
run-specific link to the matched sections.

The original March 2020 launch notice describes the Tx family as an
open, immersion-based platform with configurable read lengths and a
T10 imaging subsystem. Its subsystem does not identify a study
sequencer submodel. The archived T7RS guide H-020-000155-00 v4.0 names
T7RS on its cover and applies to that distinct instrument. The
study-linked historical Tx manual remains unlocated.
[Chinese Academy of Sciences DNBSEQ-Tx launch notice](https://ciomp.cas.cn/xwdt/zhxw/202003/t20200303_5507649.html) ·
[MGI T7RS manual cover](https://mgi-tech.com/uploads/files/20240328/78882f387957e6424224dacdf4f3494d.pdf)
[MOSTA dataset record](https://db.cngb.org/stomics/datasets/STDS0000058/summary) ·
[MGI Shanghai Stock Exchange filing, p. 8-2-153](https://static.sse.com.cn/stock/disclosure/announcement/c/202103/000792_20210320_ELN3.pdf#page=153)

### Expression-library RCA and candidate second-strand site

The tracked F-initiated circle gives a complementary expression DNB
repeat carrying the known library arms. The printed 20-base MDA
primer has a full complementary contact starting at base 3 of the
R-derived arm on that repeat. The corresponding arm on the F circle
has the same sense as the primer. The model shows this as a possible
second-strand contact and leaves the original RCA primer open.

MGI’s 2021 patent demonstrates MDA on a pre-existing, loaded
concatemer for second-strand synthesis after the first read.
The later DNBSEQ-T10×4RS High-throughput Sequencing Set manual,
H-020-000494-00 v2.0 (March 2023) for kit V1.0, also separates DNB making from
Read 2 synthesis and supplies distinct reagents for each. The T10×4RS manual lists its initial release as May 31, 2022,
after the Cell paper was published on May 4. These platform comparisons
leave the execution and reagent choice of the original DNBSEQ-Tx
experiment open.
[MGI US20210189483A1, Figure 2](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/20210189483#page=3) ·
[DNBSEQ-T10×4RS guide, Table 2 and §4.4](https://en.mgi-tech.com/Uploads/Temp/file/20240111/659f901ba7c43.pdf)

The 28-base oligo listed as Read 2 still has no full match on either
of the known expression-repeat orientations. It matches the separate
chip circle seam. The native expression Read 2 template entry and
length of its copied second strand remain open. The August 2023
STOmics Version C manual shows Read 2 entering across the transcript
insert and refers to a separate High-throughput Sequencing Primer
Kit (STOmics), 940-000037-00. Its original manual is unlocated and
its use in the 2022 experiment is unassigned.
[STOmics Version C, Figure 4](https://enfile.stomics.tech/STOmics%20Stereo-seq%20Transcriptomics%20Set%20User%20Manual_C%20August%202023.pdf.pdf#page=57)

The manufacturer’s carrier-format kit 201ST114 V1.2 guide A0, first
released in February 2023, shows Read 2 entering from the insert side
of its commercial transcript library and delegates DNB preparation to
940-000037-00. Its drawing does not identify a nucleotide footprint or
establish that this kit was used in the original 2022 DNBSEQ-Tx runs.
[Carrier-format guide A0, Figure 4 and §§5.1–5.3](https://cdn-newfile.stomics.tech/Stereo-seq%20%E8%BD%AC%E5%BD%95%E7%BB%84%E8%AF%95%E5%89%82%E5%A5%97%E8%A3%85%EF%BC%88%E8%BD%BD%E4%BD%93%E7%89%88%EF%BC%89%E4%BD%BF%E7%94%A8%E8%AF%B4%E6%98%8E%E4%B9%A6.pdf#page=42)

The selected cDNA view follows one first PCR copy from the published primer
contact on the washed chip cDNA. That representative product survives the
analytical aliquot split and the 20 ng selection for tagmentation. The native
Tn5-loaded ends remain open. After library PCR, the displayed workflow now
shows bead recovery, the candidate circle and repeat, and transfer into the
DNBSEQ-Tx sequencing context. [Chen et al., STAR Methods, pp. e4–e5](https://doi.org/10.1016/j.cell.2022.04.003)

## 2026-12-20 unresolved-primer pass

Re-read Cell STAR Methods 'Library construction and sequencing' (download.pdf text lines 1708–1725) and the MOSTA primer table (stereo.seq.html). The Cell Methods name only "in-house Tn5 transposase"; neither source prints the loading oligos. 🟡 The loaded adapter is now the BGI patent EP4455306 SEQ ID 19/20 duplex (Library R interval + mosaic end with a phosphorylated mosaic-end complement), marked inferred: published Stereo-seq Library R `GAGACGTTCTCGACTCAGCAGA` can only prime from a transferred strand that carries it, and the patent pairs exactly this arm with the mosaic end. The linear PCR product now carries the copied mosaic end between insert and copied Library R. The library PCR checks the Library F contact on the capture-bearing fragment's complementary strand (single contact); the Library R contact forms on the Library F copy. The splint-closure ligase is not named by the Cell Methods or the MOSTA protocol. Tagmentation input amount and PCR aliquot volume moved into CONDITION inputs.
