# Ribo-seq — original 2009 poly(A)-tail workflow

## Sources and version boundary

- 🟢 Ingolia et al., *Science* (2009), [doi:10.1126/science.1168978](https://doi.org/10.1126/science.1168978), Results and Figure 1: ribosome-protected RNA footprints are converted into a sequencing library by a strategy selected to avoid RNA-ligase bias.
- 🟢 Ingolia et al., *Nature Protocols* (2012), [doi:10.1038/nprot.2012.086](https://doi.org/10.1038/nprot.2012.086), “Linker ligation” (local JATS lines 98–104): the authors explicitly say their earlier method added a poly(A) tail to each RNA, then describe replacing that step with optimized ligation of a preadenylated linker. They also changed RT and PCR primer sequences so the later library could use standard Illumina primers and an optional six-nucleotide index.
- 🟢 The 2012 protocol prints `/5rApp/CTGTAGGCACCATCAAT/3ddC/`, a modified long RT primer, and indexed PCR primers (local JATS lines 188–208). These are **2012-version oligos**, not verified 2009 oligos.
- 🟢 [Original 2009 Science Supporting Online Material, mirrored by the Brigham and Women's Hospital Genetics course archive](https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/Ingolia_2009_supp.pdf). See pp. 2–5, “Ribosome Footprinting,” “RNA Size Selection,” “cDNA Synthesis,” “Sequencing,” and “Alignment of Sequences.”

## Original molecular path

1. Recover monosomes after RNase I digestion and isolate the footprint fraction. Phosphatase treatment precedes the 28-nt gel cut. The footprints vary in length.
2. Add 3′ poly(A) with poly(A) polymerase. Reverse-transcribe with oNTI223. Its 5′ phosphate enables subsequent circularization, and its internal abasic dSpacer marks the reopening site. The drawing shows a local dT window and preserves VN.
3. Hydrolyze the RNA and gel-purify the extended first-strand ssDNA. Join its own ends with CircLigase. Reopen with APE1 at the abasic spacer and gel-purify the reopened ssDNA. This relocates the primer-derived arm to the other side of the footprint.
4. Amplify with oNT1201 and oNT1200. oNT1201 can bind the reopened ssDNA in the first cycle. oNT1200 binds its copied complement. The original methods describe selecting the 115-bp band in the linear yield range.
5. The supplement analyzes 36-base Genome Analyzer 2 reads that start with the captured RNA fragment and continue into poly(A). It prints custom sequencing primer oNT1202 as 5′-CGACAGGTTCAGAGTTCTACAGATCCGACGATC-3′. 🟡 The PCR-product calculation instead gives 5′-CGACAGGTTCAGAGTTCTACAGTCCGACGATC-3′ at that site. The printed primer has one extra A. The model uses the stated PCR and RT oligos for the product and leaves the exact physical oNT1202 placement unresolved.

The 2012 successor uses a preadenylated linker and different primers. Its index scheme applies to that later route.

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC2746483 JATS24–44.

Original main article supports nuclease footprinting and avoidance of RNA ligase. Digested RNA is now an unresolved molecular product rather than presumed physical waste; tail length labelled unassigned. Preserved explicit 2009/2012 version boundary.

Deferred: Original 2009 SOM remains deferred/inaccessible; exact oligos, route details and run; no later linker route substituted. This is a capped check, not a full source audit or confirmation of missing information.
