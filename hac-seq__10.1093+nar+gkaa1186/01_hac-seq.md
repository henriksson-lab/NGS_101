# HAC-seq: m3C-selective cleavage with ordered demethylation controls

Cui et al. (2021), **Nucleotide resolution profiling of m3C RNA modification by HAC-seq**, [published defining article](https://doi.org/10.1093/nar/gkaa1186), [published PMC original](https://pmc.ncbi.nlm.nih.gov/articles/PMC7969016/).

Three originals inspected: published main Methods65/77/81/85 and Results95/103/Fig2caption107, including the rendered original Fig2 on PDFpage6; published supplementary workbook opening/header and selected cleavage-ratio rows; published supplementary DOCX caption text. The latter has a false-positive/validation figure caption, not a full supplementary protocol; its embedded plots were not adopted as inspected molecular evidence. The workbook is a results table, not an oligo table. All three count toward the cap. No source-era manufacturer original or cited predecessor was opened. Mandatory primer scraper hits and modifications were reviewed: tRNA isolation/Northern probes are separate assays, not the operational sequencing adapters. Their existence is not evidence that kit primers are missing or absent.

The preparation boundary differs from existing RNA chemical-cleavage methods in its high-salt m3C-selective treatment, pre/post-cleavage AlkB controls and adapter-compatible end selection. Source main95 describes hydrazine reactivity at m3C and U but m3C preference under3MNaCl. This is not a new protocol merely for a different tRNA target or computational cutoff. It is not modeled by importing HydraPsiSeq's end identities or AlkAniline-Seq's substrate chemistry.

🟢 The three groups in original Fig2 are important:

| Group | AlkB before fragmentation/HAC | Chemical HAC | AlkB after HAC |
| --- | --- | --- | --- |
| Ctrl | Yes | No | No second treatment shown |
| HAC | No | Yes | Yes |
| DM-HAC | Yes | Yes | No second treatment shown |

The named HAC group receives post-cleavage demethylation; Fig2 resolves the otherwise broad Methods phrase “HAC samples.” Each group is an independently prepared biological replicate, not three names for one physical RNA pool. AlkB-WT and AlkB-D135S are external reagents; their production is outside this library graph. Demethylation is variable, not assumed complete for every modification/site.

🟢 Upstream main65 describes TRIzol total RNA extraction and RiboMinus depletion using10µg totalRNA. The private graph starts from the independently prepared RiboMinus RNA stock, with its recovery and upstream kit chemistry unassembled. Main77 gives the total-RNA pre-demethylation scale as5µg in100µl, whereas each fragmentation allocation uses2µg. The graph preserves the remaining post-treatment stock without assuming perfect recovery or that one depletion produces all group aliquots.

🟢 Selected source preparation:

1. For Ctrl/DM-HAC, treat the RNA stock before cleavage with AlkB-WT160pmol, AlkB-D135S200pmol, RNasin and the source demethylation mix at room temperature in the dark for2hours. Quench with5mMEDTA and purify with acid phenol/chloroform. The2x buffer stock, not its final reaction concentration, is0.6MKCl/4mMMgCl2/0.1mM(NH4)2Fe(SO4)2·6H2O/0.6mM2-ketoglutarate/4mM ascorbate/0.1mgmlBSA/0.1MMESpH5.0. The HAC group omits this pre-treatment.
2. Allocate2µg RNA, fragment in10µlAM8740 reagents at70C10minutes and stop with20mMEDTApH8.0. Ethanol precipitate. Source nominal fragments are about200nt, not a perfect length distribution.
3. Apply Antarctic phosphatase, then T4PNK following manufacturer protocols, and purify with ZymoRNA-Clean&Concentrator5. Main103/Fig2 reports5′phosphate/3′OH ends before HAC. Exact starting fragment ends and enzyme-specific substrate transitions are unassembled. This is **before** chemical cleavage; no extra end repair is silently inserted afterward.
4. HAC/DM-HAC receive25µl ice-cold10percent hydrazine/3MNaCl on ice4hours, followed by ethanol precipitation. Resuspend the pellet in100µlH2O:glacialacid:aniline7:3:1 and incubate2hours at room temperature in the dark. Ethanol precipitate again and redissolve in water. Ctrl omits both chemical stages.
5. Only the named HAC group then receives post-cleavage AlkB treatment, using160pmolWT+200pmolD135S in100µl for2hours at room temperature in the dark, with source quench/purification. This preserves the control order in Fig2. No guarantee of perfect modification removal is asserted.
6. Allocate100ng of the recovered fragments from each group to historical NEBNextSmallRNA library preparation. The source specifies adapter ligation, RT and PCR and a local RT change to60C1hour. Exact kit revision, oligo modifications, base-resolved junction geometry, cycle program and physical off-product recoveries are unassembled.
7. Sequence on IlluminaNextSeq500. Actual read lengths, sample indexes/index-cycle mask and complete primer-binding geometry are not established in this pass.

🟢 Source Fig2 states that chemical cleavage yields an adapter-compatible3′fragment with5′phosphate/3′OH, while the5′fragment has a damaged3′end. The exact damaged terminal group is not assigned from another protocol. Uncleaved RNA and blocked/compatible fragments coexist. Lack of adapter ligation is not physical destruction or an actual size selection of every blocked fragment: those populations remain until a source workup, and their detailed kit fates remain unassembled.

Source-demethylation resistance and false-positive validation limit interpretation; the graph predicts neither quantitative cleavage nor absolute m3C occupancy. Cleavage-ratio/site calling, reference alignment and significance thresholds are computational steps. The analysis follows m7G-TRAC-seq in the source; that does not authorize inheriting its wet chemistry or treating this as a generic kit-only variant.

This is a source-qualified private partial model with three explicit group constructors. Main and published supplements are available. Remaining source-era kit/reagent-production and exact molecular/readout questions are ordinary unfinished review, not actual unavailable documents or confirmed missing disclosure. No full source/absence audit or public schematic is claimed.


## Regional small-RNA library transitions

This pass checked the defining Methods and Results (PMC7969016, text
lines 85 and 103) and the [NEB Small RNA Library Prep Set family
manual, §§1–5](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf).
The graph infers the sequence of 3′ adapter ligation, RT-primer
hybridization and 5′ adapter ligation from the kit-family manual, then
shows the study's stated RT step and PCR on the resulting cDNA. It
marks representative adapter bonds on the compatible RNA class and
keeps the damaged-end class separate in the two cleavage groups. The
vendor's example RT program does not define the study's RT conditions.

The exact historical kit edition, adapter activation chemistry, primer
landings and physical recovery of blocked fragments remain open. The
bundle primer scraper was rerun for this pass.

### Conditional first PCR copies

The historical E7300 v5.0 manual puts PCR directly after RT and prints the 5′ SR adapter, SR PCR primer, SR RT primer and example Index Primer 1. In a reference cDNA that reaches the 5′ RNA adapter, the SR PCR primer binds to the copied 5′ adapter and extends through the insert and RT-primer-derived region. The reverse primer then pairs with the complement of the RT-primer-derived segment in that first PCR copy. The ordered panels compute both contacts. [NEB E7300 v5.0, pp. 8 and 18](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)

This is a reference for the kit family. The actual study kit revision, primer index, extent of first-strand synthesis and native PCR template contacts remain open. The bound and free-adapter reference populations stay separate. No sequencing files were sampled.

### End-repair RNA cleanup and publication status

The defining HAC-seq Methods (PMC7969016, JATS line 85) name Zymo
RNA Clean & Concentrator-5 after end repair. The later manufacturer
guide v3.1.3, p. 5, describes loading RNA in binding buffer and
ethanol, washing the membrane and recovering the eluate. The
maintenance graph follows those reference fractions in all three
groups while retaining the source-supported 5′ phosphate/3′ hydroxyl
end class. The exact study kit revision and cleanup procedure remain
open. The audit still needs a complete source inventory and evidence
for the study library oligos and acquired run geometry before
publication.
[Zymo RNA Clean & Concentrator-5 guide v3.1.3](https://files.zymoresearch.com/protocols/_r1013_r1014_r1015_r1016_rna_clean_concentrator-5.pdf#page=7)

GEO GSE157682 identifies the two MCF7 replicates in each of the CTRL,
HAC and DM-HAC groups. NCBI RunInfo lists SRR12611934–SRR12611939 as
single-read NextSeq 500 runs. In replicate order, the reported mean
deposit lengths are 43 and 44 bases for CTRL, 29 and 30 for HAC, and
40 and 41 for DM-HAC. GEO describes adapter trimming and quality
filtering before alignment to mature tRNAs. These are deposited read
lengths. The instrument cycle mask, physical index acquisition and
primer contacts remain open. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157682)
[NCBI project RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX9095272%2CSRX9095273%2CSRX9095274%2CSRX9095275%2CSRX9095276%2CSRX9095277)

## Sequenced fragment readout

Read 1 maps recovered MCF7 RNA fragments to mature tRNAs. Cleavage-site
analysis compares fragment ends in the independently prepared HAC,
DM-HAC and control groups. Rechecking the six matched RunInfo records
confirms the NextSeq 500 single-end layout and differing mean deposited
lengths. The means do not assign cycles or identify the run index. The
open view begins with recovered RNA assigned to library preparation.
The production steps remain conditional on the cited kit family.
No reads were sampled.

[Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157682)

## Retained kit-family RNA and cDNA

The NEB E7300 May 2018 v5.0 oligo table reports the 5′ SR adapter as
RNA and gives a common reverse primer arm across its listed six-base
indexes. The conditional library view now copies the 5′ adapter from
the ligated RNA and starts the cDNA with the primer retained from the
earlier annealing step. The PCR daughter keeps an unassigned index
window. Index Primer 1 remains a named illustration in the reference
stock disclosure. The study's specific kit revision and index remain
unassigned. [NEB E7300 v5.0, pp. 6–8 and 18](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)

The HAC paper cites Lin et al. 2018 and 2019 for data analysis. Lin et al.
2018's quantification section supports using mapped read starts and
coverage for cleavage analysis. Its mouse preparation and E7330S
assignment do not establish the reagent SKU of the human HAC-seq
libraries. The 2019 protocol's analysis section is a follow-up source.
No reads were sampled. [HAC-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7969016/) ·
[Lin et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6086580/)
