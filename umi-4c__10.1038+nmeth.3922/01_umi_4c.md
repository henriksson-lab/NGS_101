# UMI-4C — research notes

## Citation

Schwartzman O et al. *UMI-4C for quantitative and targeted chromosomal contact profiling.* Nature Methods 13, 685–691 (2016). [doi:10.1038/nmeth.3922](https://doi.org/10.1038/nmeth.3922)

## Sources read

- 🟢 The defining paper's publisher record and abstract. The full article and Online Methods are not openly available (Europe PMC: PMID 27376768, no PMC copy; `tools/get_sources.py` leaves it as a manual row). They remain unread.
- 🟢 Supplementary Information PDF (publisher MOESM330). Identity: every page footer reads `Nature Methods: doi:10.1038/nmeth.3922`. Read: Supplementary Figure 1 legend (`.txt` lines 79–85), Supplementary Table 1 legend (2193–2195), Supplementary Figure 10 legend (1529–1530) and the complete Supplementary Table 4 (2529–2641). The oligo scraper was run on the bundle and its hits were checked against Table 4.
- 🟢 The author package usage document from the publisher ZIP (MOESM331, `umi4c-usage.html`). Read: Background (lines 74–83) and the baits-table description (190–209).
- 🟢 [GEO GSM2037356](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2037356), GSE76763. Checked sample identity, viewpoint, the two Extraction protocol fields and instrument metadata. The published G1p1 sequence example and this G1_165kb sample have different viewpoints.
- 🟡 GEO [GSM2054403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2054403) belongs to series GSE77553. That series is the C-walks study (Olivares-Chauvet et al., Nature 2016, PMID 27919068), not the UMI-4C paper, and this sample is a C-walk library. Its "3way 4C" extraction protocol applies UMI-4C library construction within that study. Earlier notes called it the authors' deposited UMI-4C description, which was a repository attribution error. It provides historical context. The current model sources shared preparation operations from the defining study’s own sample record.

## 1. What it is

🟢 UMI-4C makes quantitative, viewpoint-targeted profiles from sonicated 3C material. The random sonication endpoint counts molecules (usage Background; Supplementary Figure 1a shows the DNA before and after sonication). The "UMI" is a physical genomic coordinate, not a synthesized N-base barcode.

## 2. Construct-changing steps

1. 🟡 Crosslinking, DpnII digestion, proximity ligation and crosslink reversal. DpnII comes from the usage document's split on the restriction site and the pad sequences ending in `gatc` in Supplementary Table 4. The defining conditions are in the unread Online Methods.
2. 🟢 Sonication of 3C DNA is shown in Supplementary Figure 1a. The model shows a representative contact fragment with a viewpoint-side break and a reporter-side break. The latter supplies the genomic coordinate used as the molecular identifier. The phosphate state after end repair remains unassigned in the drawing.
3. 🟢 The defining study’s [GSM2037356 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2037356) (GSE76763, G1_165kb DND41 sample, Extraction protocol) reports end repair, A tailing, phosphatase treatment, indexed adapter ligation and heat release of the unligated adapter strand. The record establishes these operations in that preparation. The representative model draws blunt repaired ends, a single 3′ dA complementary to the printed adapter 3′ dT, and loss of the substrate 5′ phosphates. Individual fragment conversion and bait-specific differences remain open.
4. 🟡 The second Extraction protocol field in GSM2037356 lists both PCR rounds before the text describing tailing, ligation and strand release. The drawing places both PCR rounds after adapter ligation because Universal Primer 2 requires the ligated adapter site. Supplementary Table 4 identifies that primer for both rounds. The G1p1 nested-primer drawing uses the published strings for that example, while the deposited sample has the G1_165kb viewpoint.
5. 🟢 Two rounds of PCR (Supplementary Figure 1c: "two rounds of PCR amplifications"). Universal Primer 2 is the reverse primer in every reaction (Table 4). Every downstream (DS) bait primer carries the printed Illumina prefix, and reads begin with the DS primer followed by the pad (Supplementary Table 1 legend). 🟡 The upstream (US) primer is therefore taken to belong to the first round and DS to the second. That assignment is inferred from the nested design.
6. 🟢 Supplementary Figure 1c quantifies linear products from PCR with only the reverse universal primer. The legend says that linear products are not compatible with Illumina sequencing. The graph shows them as a candidate off-product with an unresolved fate, because no physical separation is described.

## 3. Oligos (Supplementary Table 4, verbatim)

- Forked adapter strand 1: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` (no modification printed). This is identical to the DS Illumina prefix.
- Forked adapter strand 2: `(PO4)-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC(NNNNNN)ATCTCGTATGCCGTCTTCTGCTTG`.
- Universal Primer 2: `CAAGCAGAAGACGGCATACGA`.
- G1p1 example bait: US `CATCCCCTCAACTCCACCTTAC`; DS `CTCAACTCCACCTTACCCACCAT` after the Illumina prefix; pad `gatc`. Twelve further baits plus separate 4C-seq primers are listed in the table.

🟡 Computed in `tools/chem.py`, which raises an error if the transcription drifts: strand 1 is P5 (less its last four bases) followed by TruSeq Read 1. Strand 2 is the TruSeq Index 1 primer, a six-base window and the P7 reverse complement. Universal Primer 2 is a prefix of P7. The 5′ end of strand 2 pairs with the 3′ end of strand 1, which leaves the final T of strand 1 unpaired as a single-base cohesive end. The page shows the paired core and its length.

## 4. Final library and reads

🟡 P5/Read 1 (from the DS primer) – DS bait – pad – GATC – reporter – sonication endpoint – A – Index 1/Read 2 arm – six-base window – P7. The page computes the primer landing sites.

🟢 Reads are paired-end: the usage document requires R1 and R2 FASTQs. Read 1 starts with the DS primer and the pad (Supplementary Table 1). 🟡 On the modeled library, the inferred dA junction lies within the Read 2 primer footprint. The first sequenced position is the variable genomic sonication endpoint. Read lengths are not given in the inspected sources. Nor do they say whether the six-base window was read as a sample index. The model declares the Index 1 site but does not list it as acquired.

## 5. Open questions (bounded pass 2026-10-17)

- The defining Online Methods remain unread (gated). Verify the order and scope of preparation across the study and acquired read lengths.
- Whether the six-base adapter window was used as a sample index in the defining runs.

## G1p1 nested PCR geometry

🟡 The published G1p1 US primer ends with 16 bases that also begin the DS
targeting sequence. The representative first-round duplex places that overlap
once and extends through the rest of the DS site. The second PCR checks the
23-base DS and 21-base Universal Primer 2 footprints on this duplex. The
published P5/Read 1 prefix is a 5′ tail of the DS primer. The first PCR
precursor is modeled from the strand release reported in GSM2037356.
The defining Online Methods were not retrieved; the primer orientations fix where the US primer binds, but its first-round cycle conditions are not shown. [Defining article and supplements](https://doi.org/10.1038/nmeth.3922)

Published Supplementary Table 4 gives Universal Primer 2 and the complete fixed terminal arm of adapter strand 2. The diagram checks their 21-base contact on the selected released strand. 🟡 The G1p1 US primer has the same sense as the viewpoint DNA on that strand (it overlaps the DS primer, which reads into the pad and GATC; Supplementary Table 1). It therefore cannot anneal to the released strand itself and first binds the copy made by Universal Primer 2 extension. The first-round amplicon places its site; the defining Online Methods (not retrieved) would only add cycle conditions. [Defining article, Supplementary Table 4](https://doi.org/10.1038/nmeth.3922)
