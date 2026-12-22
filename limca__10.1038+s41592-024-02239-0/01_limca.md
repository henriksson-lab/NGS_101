# LiMCA

**Defining source:** Wu, Zhang, … Xie, “Simultaneous single-cell three-dimensional genome and
gene expression profiling uncovers dynamic enhancer connectivity underlying olfactory receptor
choice”, *Nature Methods* (2024), doi:10.1038/s41592-024-02239-0; open full text PMC11166570
(PMC Cloud JATS/PDF, CC BY). The Research Square preprint (rs.3.rs-3210240/v1) is superseded and
was not used.

## Sources read (bounded pass 2026-10-17)

- PMC11166570 JATS text, Methods: “LiMCA protocol”, “Single-cell nucleus–cytoplasm
  separation”, “Cytoplasm Smart-seq2 procedure”, “Single-nucleus chromosome conformation
  capture”, “Single-cell WGA”, “Library construction”, “Sequencing” (xml.txt lines 179–203).
- Supplementary files: MOESM1 (Reporting Summary, no chemistry), MOESM2 (Peer Review File;
  only NlaIII vs MboI resolution remark, line 720), MOESM3 (cell/OR tables; no oligos).
- Oligo scraper on the bundle: only `dT30VN` shorthand and the Nextera mosaic-end trimming
  strings used in cutadapt (analysis, not library oligos).

## Sequencing-library boundaries and productive route

For the cytoplasmic library, the cited author protocol uses TD502 to tagment amplified cDNA, then Q5 and UDP i5/i7 primers to finish the library. The Vazyme TD502 guide prints the same s5/ME and s7/ME arms used in the diagram. A representative cDNA fragment acquires the two transfer arms at opposite 5′ ends. Q5 fills the two recessed ends before the nine-cycle UDP PCR. The published UDP0001 pair matches these sites and installs P5 and P7, including the intervening ten-base index regions. Its exact sample assignment and the acquired index cycles remain open. The guide’s bundled PCR and eight-base index scheme belongs to the vendor workflow. The diagram uses the study’s Q5 and UDP stocks. [Cited LiMCA v1 protocol, Part 1 steps 3–4](https://assets-eu.researchsquare.com/files/pex-2423/v1/c1b23e3d-e9d1-476a-a387-b5dc9b018a55.pdf) · [Original LiMCA oligo workbook](https://assets-eu.researchsquare.com/files/pex-2423/v1/3b3ac9309196696067b340eb.xlsx) · [TD502 original, Fig. and Library Structure pp. 2–3](https://www.cellagentech.com/content/product_files/Vazyme/TD501_TD502_TD503_TruePrep_DNA_Library_Prep_Kit_V2.pdf)

The cytoplasmic library’s PE150 mates start at the transferred Nextera arms. The independently prepared nuclear library’s PE150 mates report opposite ends of genomic contact fragments. A representative nuclear technical META tag remains visible through the META20, META40 and DM stages. META40 contributes both primer roles from one forty-member mix. The native nuclear transfer geometry, selected DM5xx/DM7xx primer orders, and both nuclear physical termini remain open. The diagrams follow the cytoplasm and nuclear fractions of endogenous cells. Tube labels pair the libraries from the same cell. [Published LiMCA Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166570/)

## Molecular boundary

🟢 One picked cell is lysed in 7 µl soft lysis buffer (0.45% IGEPAL-CA630, SUPERaseIn), 30 min
on ice, vortexed and spun at 500g; 5 µl supernatant (cytoplasm) goes to a new tube, the
nucleus stays in the remaining pellet. The design follows Trio-seq physical separation.

🟢 Cytoplasm, Smart-seq2: 1 µM oligo-dT30VN + dNTP, 72 °C 5 min; RT with SuperScript II,
betaine, 6 mM MgCl2, 1 mM GTP and 1 µM template-switch oligo, 42 °C 90 min then 10 cycles of
50 °C/42 °C; KAPA HiFi HotStart with ISPCR primer, 21 cycles; 0.7× AMPure XP. 1–5 ng cDNA is
tagmented with Nextera-type Tn5 (Vazyme TD502) for library preparation; cells are pooled and
purified with 0.6× and then 0.2× SPRI.

🟢 Nucleus, single-nucleus 3C: 2.5% PFA 10 min RT, glycine quench (with magnetic beads as a
pellet carrier), Hi-C lysis, 0.3% SDS 62 °C then Triton X-100, NlaIII digestion (4 U/µl,
rCutSmart, 37 °C 2 h; the article prints “NIAIII”), T4 ligase 10 U/µl RT 2.5 h, then a
Qiagen-protease lysis buffer at 50 °C 1 h, 65 °C 1 h, 70 °C 15 min; stored at −80 °C. No biotin
fill-in or junction pull-down is described.

🟢 The lysate is amplified by META (Tn5 transposase Vazyme S111-01) “as previously described”
(refs 18, 26) with **20 META tags**.

🔴 The article prints no oligo bases: not the full oligo-dT30VN, TSO or ISPCR sequences, not
the twenty META tags, and not the library index primers. META amplification conditions and how
the META amplicons become a sequencing library are deferred to the cited earlier papers.

## Final libraries and reads

🟢 Both the gDNA (3C) and cDNA libraries were sequenced paired-end 2 × 150 bp on HiSeq X10 or
NovaSeq (3–6 Gb gDNA and 0.2–0.6 Gb cDNA per cell).

🟡 Because cells are pooled after library preparation, each cell's library must carry a
distinguishing index; the page draws it as an inferred `per-cell library index` role. gDNA
and RNA data are joined by experimental labels, not by a shared molecular barcode.

## Open questions

- Author protocol Wu, Zhang & Xie, Research Square doi:10.21203/rs.3.pex-2423/v1 (article ref.
  44; step-by-step protocol and oligos): behind Cloudflare, not retrieved (manifest `(manual)`).
- META tag sequences, amplification and gDNA library construction: Tan et al. 2018/2021
  (refs 18, 26), not inspected in this pass.
- Exact Smart-seq2 oligo sequences/modifications used here (ref. 24 Picelli 2014 not
  inspected); Vazyme TD502 kit adapters and index primers.
- Which fraction is kept in the 0.6× then 0.2× SPRI steps is not stated.

This is a capped bounded pass, not a confirmation that any of this information is absent.


## Native graph migration — 2026-10-18 batch10

Sources read (three originals, capped pass): Published PMC11166570 Methods181–213; directly cited author protocol10.21203/rs.3.pex-2423/v1 originalPDF120–246; original attached LiMCAOligos workbook3b3ac9309196696067b340eb.xlsx, META20/META40/MErows1–64, UDPexamples65onward and Smartseq2 oligos. Attachment manifest identity checked; workbookMD5 31b5de54798ff75a5f17f0c022b4bd86.

Native source-owned compartment graphs replace endpoint/branch recipes. Physical5µl cytoplasmic supernatant and2µl pellet are explicit without assigning purity. RNA firstSS and switchedSS are actual ISPCR substrates; native TD502 input and initial extension feed source9-cycle UDP PCR. Nuclear NlaIII3′CATG/contact DNA feeds actual META20/native tagging, protease,13-cycle PCR,ExoI,META40 two cycles,ExoI,DM two cycles and source recoveries. META technical family is not promoted to UMI/cell barcode. Printed META20/ME pair has13bp overlap and6nt companion overhang; no missing bases silently added. Primary72°C preheat/0.6×+0.2× selection versus v1 70°C/0.55×+0.25× are displayed as version differences.

Remaining scope: Complete native META20 loaded-transposase insertion/first-cycle geometry and DM5xx/DM7xx fullstrands/member/width remain unassigned. RNA UDP example physical10nt does not assign nuclear DMwidth or acquired cycles. Primary/article versus directly cited protocol ordinary version differences remain explicit; no complete revision equivalence claimed.

Verification: 7 original-workbook transcription checks;34graphsteps;43unresolved/0contradictory; page/pairing/schema pass. No missing-information acceptance follows from this pass.


## Cytoplasmic ISPCR handoff

The 2024 Methods report cytoplasmic cDNA preamplification using KAPA HiFi and ISPCR. The cited v1 oligo workbook gives the oligo-dT, TSO-LNA and exact ISPCR primer orders. The graph computes first extension on the single switched strand at its copied TSO end, then passes the resulting paired intermediate to symmetric PCR. Both contributions use a single ISPCR stock within the reported 21-cycle program. The exact transcript, switched junction and residual mixture remain open. Nuclear META and post-tagmentation indexing are separate source obligations.

## META20 preamplification primer pool

The cited v1 protocol's preamplification section adds each META20 primer in one amplification mix. Its workbook prints 20 distinct tag-bearing oligos that share a terminal arm. The nuclear PCR graph now accounts for two opposing primer roles from that one addition. The examples identify the pool and leave the occupied member at either end, native strand paths and first-copy geometry unresolved.


The published “Single-nucleus chromosome conformation capture”
Methods distinguish paraformaldehyde fixation, a glycine quench
containing magnetic beads, recovery of the pellet, and a second pellet
recovery after washing with Hi-C lysis buffer (PMC11166570). The retained
3 µL preparation feeds SDS permeabilization. The schematic does not
assign a nucleus–bead bond or recovery yield.

## Nuclear indexing evidence

The detailed LiMCA protocol cites METATAC for transposome assembly. METATAC uses 16 tags and six-base cell barcodes on its own META16-ADP1 and META16-ADP2 primers, followed by a separate NEBNext index PCR. LiMCA uses the 20-member META set printed in its workbook and adds DM5xx and DM7xx in a separate PCR after copying the outer arms with META40. In the METATAC companion coassay, Fig. S7c places those cell barcodes between the META tags and read-primer sites, inside the outer i5 and i7 indexes. The primer Table S1 named by the article is separate from the figures PDF. [LiMCA Protocol Exchange v1](https://doi.org/10.21203/rs.3.pex-2423/v1) · [METATAC, Methods pp. 9–10](https://sunneyxielab.org/data/publications/2022/wuhonggui2022.pdf) · [METATAC supporting figures](https://www.ebi.ac.uk/biostudies/files/S-EPMC9546615/pnas.2206450119.sapp.pdf)

The cited LiMCA protocol names DM5xx and DM7xx. Vazyme identifies those commercial i5 and i7 primer families in its N321 and N322 catalogue entry. The 22.1 N321 guide prints eight-base indexes and distinguishes the i5 sample-sheet orientation by instrument. Distributor Topgen prints the fixed parts of both orders, with `-s-` marking the terminal phosphorothioate bond. LiMCA leaves the kit number, individual index members and acquired index cycles open. [Vazyme catalogue](https://bio.vazyme.com/product/173.html) · [Vazyme N321 version 22.1, pp. 1–2](https://www.biorbyt.com/images/pub/media/additional_documents/New_site/Manual/vazyme/N321-00.pdf?timestamp=20260128) · [Topgen DM-family order record](https://www.topgen.com.tw/product_d.php?id=1629&lang=tw&tb=1)

| Reference family | Generic 5′ to 3′ order |
|---|---|
| DM5xx | `AATGATACGGCGACCACCGAGATCTACAC[i5]ACACTCTTTCCCTACACGACGCTCTTCCGATC-s-T` |
| DM7xx | `CAAGCAGAAGACGGCATACGAGAT[i7]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-s-T` |

The DM5xx 3′ suffix matches all 33 bases of the first workbook META40 arm. The DM7xx suffix matches all 32 bases of the opposite META40 arm. The final PCR model preserves both technical META tags and their shared 13-base mosaic intervals while adding the inferred P5 and P7 ends. DM7xx contributes two bases immediately outside the 32-base contact, completing a compatible 34-base Read 2 footprint. The native tag pair, exact mosaic-to-insert junctions and occupied sequencing primers remain open. The protocol specifies a fresh Q5 mix for META40 incorporation and a separate fresh mix for DM indexing. [LiMCA detailed protocol and oligo workbook](https://doi.org/10.21203/rs.3.pex-2423/v1)

The study's paired-read analysis invokes `pre-meta` before alignment. Its public implementation tests mate-specific Illumina adapter motifs and searches both mates for the canonical mosaic interval and its reverse complement. It captures the removed initial prefix as a tag. Those rules describe expected inputs for a general META trimmer. The study's exact executable revision, original trimming before deposition and native oligo orders remain unassigned. [LiMCA analysis, lines 88–94](https://github.com/zhang-jiankun/LiMCA/blob/9633ae518ab250dccadda286ffe5c9ec99a116be/LiMCA_for_diploid.sh#L88-L94) · [Public `pre-meta.c`, lines 318–332](https://github.com/lh3/pre-pe/blob/1c54605ff078e7ed11708a271827a14b0ce2b3ff/pre-meta.c#L318-L332)

The original METATAC Table S1 oligo sheets were recovered on 2026-12-20 as Dataset S1 (see the dated section below). The author repository supplies 16 motif strings and the decoder’s ordered barcode search for its own libraries. The table remains relevant to transposome assembly. LiMCA’s final DM amplification is specified separately in its protocol. [PNAS supplement listing](https://www.pnas.org/lookup/suppl/doi:10.1073/pnas.2206450119/-/DCSupplemental) · [METATAC author motif file](https://github.com/sunneyxielab/METATAC_pipeline/blob/38da0bbd510f6b1ecab3a01f373fc5b3e154cde4/META16_Sequence.sh)

## (2026-12-20) recovered source: METATAC Datasets S1–S3

**Source.** Wu et al., *PNAS* 119, e2206450119 (2022), supplement files
`pnas.2206450119.sd01.xlsx` (Dataset S1, sheets “METATAC Oligos” and “MALBAC-DT
Oligos”), `sd02.xlsx` (consumables, liquid-transfer volumes, labour) and `sd03.xlsx`
(QC statistics); user browser downloads 2026-12-20. The METATAC Methods attribute
“all primer sequences” to “SI Appendix, Table S1”; Dataset S1 is the file carrying
those oligo sheets (identity by content). `tools/scrape_primers.py` was run on all three
text twins; only sd01 has oligos. Read: sd01 “METATAC Oligos” in full, the MALBAC-DT
sheet header and RT3 rows (scope only), sd02/sd03 sheet headings and rows.

**Orders printed in Dataset S1** 🟢 (verbatim)

| Name | 5′→3′ as printed |
|---|---|
| META transposon | `5'-[META sequence]-AGATGTGTATAAGAGACAG-3'` |
| 19bp-ME | `5'-/phos/-CTGTCTCTTATACACATCT-3'` |
| First PCR primers | `5'-[META sequence]-AGATGTGTATAAG-3'` |
| META16-ADP1 | `5'-CTTTCCCTACACGACGCTCTTCCGATCT-[cell barcode]-[META sequence]-AGATGTGTATAAG-3'` |
| META16-ADP2 | `5'-GAGTTCAGACGTGTGCTCTTCCGATCT-[cell barcode]-[META sequence]-AGATGTGTATAAG-3'` |
| META16-1 … META16-16 | e.g. `GGCACCG AAAA`, `CTCGGCGA TAAA`, … `CTGAGCTCG TTTT` (11–13 nt as printed) |
| ADP1 / ADP2 cell barcodes | 1-1 … 1-12 and 2-1 … 2-8, 4–7 nt (e.g. `GATATG`, `ACTCTA`) |

**Interlocks** 🟡 *(computed)*

- The 19bp-ME is the reverse complement of the transposon’s mosaic end:
  `revcomp(ME19) == chem.METATAC_ME_TRANSFER` = {{= revcomp(chem.ME19) == chem.METATAC_ME_TRANSFER }}.
  It is letter-identical to LiMCA’s workbook ME19.
- The METATAC first-PCR primers stop after {{= len(chem.METATAC_PCR_ME) }} mosaic bases.
  Both LiMCA workbook “META 20 transposon” examples end with exactly that interval
  ({{= chem.META20_1.endswith(chem.METATAC_PCR_ME) and chem.META20_2.endswith(chem.METATAC_PCR_ME) }}),
  i.e. they have the METATAC *PCR-primer* length, not its transposon length.
- METATAC’s ADP1 arm is TruSeq Read 1 without its first five bases
  ({{= illumina.TRUSEQ_READ1.endswith(chem.METATAC_ADP1_ARM) }}); its ADP2 arm is TruSeq Read 2
  without its first seven ({{= illumina.TRUSEQ_READ2.endswith(chem.METATAC_ADP2_ARM) }}). LiMCA’s META40
  arms are longer (33 and 32 bases) and carry no cell barcode.

**What applies to LiMCA**

- LiMCA Part 2 step 1 cites METATAC (ref. 28) and Dip-C (ref. 17) for assembly and
  anneals its own “META 20 Adaptors (Supplementary Table 1)” with “19 bp ME” at 5 µM. 🟢
  METATAC anneals each tag’s two strands at 5 µM, pools equal volumes and mixes with Tn5
  in equal amounts for 30 min at room temperature (Methods, “META transposome”). 🟢
- Both cited predecessors (Dip-C Supplementary Note 3 and METATAC Dataset S1) load a
  transfer strand with the full 19-base mosaic end. LiMCA’s workbook entries print
  only 13 mosaic bases yet are labelled transposons. This is a scope disagreement
  between the study workbook and its cited assembly sources, not a confirmed
  publication error. The production diagram keeps the printed LiMCA entry with its
  13-base pairing and 6-nt companion overhang; the METATAC convention is shown as a
  closed reference duplex next to the Dip-C one.
- Does not apply: METATAC’s 16 tags, cell barcodes, META16-ADP primers, NEBNext index
  PCR and MALBAC-DT oligos. LiMCA uses its 20-member META set, META40 arm copying
  and DM5xx/DM7xx indexing. Nuclear library ends are unchanged.
- Still open 🔴: the physically loaded LiMCA transfer strand (13- or 19-base mosaic
  end), exact insertion junctions, selected DM members and index acquisition.

## The short META20 entries and the full Dip-C transfer arm

The cited 2018 and 2019 Dip-C methods distinguish the full transposon transfer arm from the shorter PCR primer. All 20 LiMCA workbook entries are the same length as the Dip-C PCR primers and match the corresponding Dip-C transfer arm up to its last six bases. The workbook labels its entries as transposons. The figure keeps that printed scope and shows the full predecessor duplex separately. Native Tn5 loading geometry remains open. LiMCA explicitly uses DM primers in its final PCR. [Tan 2019, Methods](https://sunneyxielab.org/data/publications/2019/2019_Tan_NSMB.pdf) · [Tan 2019, Supplementary Note 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41594-019-0205-2/MediaObjects/41594_2019_205_MOESM1_ESM.pdf)

The WO2018217912 A1 application cited in the METATAC paper lists the same 20-base tag domains in the same order as the LiMCA workbook (Example VII, SEQ ID NOs. 1–20). That match documents the relationship between the tag sets. Example XII describes early GM12878 chromatin profiling. Figure 8 depicts a separate strand-analysis workflow with sequential Adp1 and Adp2 priming. The 2022 METATAC Table S1 and the native LiMCA transfer register remain open. [Published WIPO application facsimile, Examples VII, X and XII and Fig. 8](https://patentimages.storage.googleapis.com/69/22/d0/7e0f47c26911f5/WO2018217912A1.pdf)

## Cytoplasmic Smart-seq2 inheritance

The cited Smart-seq2 article uses anchored oligo-dT, SuperScript II and template switching before KAPA preamplification. The 2013 oligo table labels its LNA-ending TSO with the same modification shorthand as LiMCA, but its DNA portion lacks the two bases immediately before the modified guanosines in the LiMCA order. The 2014 Smart-seq2 protocol prints the same complete oligo-dT, LNA TSO and ISPCR orders as the LiMCA workbook. Use the study workbook for the oligos and the defining LiMCA paper for the preheat, amplification and library finish. [Picelli et al. 2013](https://link.springer.com/content/pdf/10.1038/nmeth.2639.pdf) · [2013 oligo table](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.2639/MediaObjects/41592_2013_BFnmeth2639_MOESM301_ESM.xlsx) · [2014 Reagent Setup and steps 7–28](https://link.springer.com/content/pdf/10.1038/nprot.2014.006.pdf)
