# fCLIP-seq — defining-source retrieval scope

## Defining Methods read — 2026-12-20 (supersedes the retrieval-hold statements below)

The Molecular Cell 66, 258-269 version of record was recovered by institutional browser download (`PIIS1097276517302034.pdf`, MANIFEST.tsv) and its STAR Methods were read: "DROSHA fCLIP-seq - Crosslinking, Immunoprecipitation, and RNA Purification", "Library Preparation and High-Throughput Sequencing" and "Sequence processing and alignment of fCLIP-seq libraries" (text lines 1985-2042). Statements in the older sections below that the Methods were inaccessible are historical.

- 🟢 Cells crosslinked with 0.1% formaldehyde (10 min, quenched with glycine), lysed in CLIP Wash buffer, sonicated, DNase I; anti-DROSHA IP on protein A Sepharose; elution in PK-7M urea buffer, Proteinase K (65 C, 12 h), phenol extraction. The model begins at this IP RNA (crosslinking and IP are upstream of the drawn route).
- 🟢 DNase I, alkaline phosphatase, T4 PNK with phenol after each; 10% urea-PAGE, 25-160 nt; 3' adapter with T4 Rnl2tr KQ; second urea-PAGE; 5' adapter with T4 RNA ligase 1; SuperScript III RT with the RT primer; Phusion PCR with 5' and 3' PCR primers; 6% acrylamide gel; HiSeq 2500. Matches GSM2459873.
- 🟢 Oligos: Table S5 (unchanged, rows 3-7): 3' adapter 5'-rApp NNNNT GGAATTCTCGGGTGCCAAGG /3ddC/; RNA 5' adapter GUUCAGAGUUCUACAGUCCGACGAUC NNNN; RT primer GCCTTGGCACCCGAGAATTCCA; 5' PCR primer (P5 + 21-nt adapter tract); two 3' PCR primers differing in the index (TGGTCA, AAGCTA).
- 🟢 Processing: `cutadapt -O 5 -g TACAGTCCGACGATC -A TGGAATTCTCGGGTGCCAAGG`, paired reads joined with `pear -n 50`, PCR duplicates collapsed on the same 5' and 3' 4-nt random sequences, STAR to hg38 (`--outFilterMultimapNmax 5 --outFilterMismatchNmax 4`). The model now types both N4 windows as UMI features (duplicate collapse), resolving the earlier "identifier use unassigned".
- 🔴 Still not stated: sequencing read cycles, loaded sequencing primers, which index primer was used for which library, and the 2019 Methods 152 protocol (unread). No published discrepancy found.


[Defining2017publication](https://doi.org/10.1016/j.molcel.2017.03.013), *Genome-wide Mapping of DROSHA Cleavage Sites on Primary MicroRNAs and Noncanonical Substrates*.

The standard source tool found no open defining body. A root-declared official publishedPDF locator, `https://www.cell.com/article/S1097276517302034/pdf`, was attempted through the same tool and returnedHTTP403. Direct primaryScienceDirectpage access also returned403. No challenge bypass or replacement recipe was attempted.

Only OpenAlexW2607127956 administrative metadata/OAURL was read in this capped pass. Authorpublication/CV/otherpaper identities were incidental search fanout, not opened or adopted. The actual defining2017Methods/chemistry supplement/oligo originals remain unread; no supplementary URL is invented. Mandatory whole-bundle scraper returned0sequences in0files. This is not evidence of missing disclosure.

The saved discovery lead describes formaldehyde-crosslink/IP/sequencing. It does not establish the actual2017 preparation, physical end chemistry, adapter sequence, stock/aliquot fates or read layout. The detailed2019Methods article DOI10.1016/j.ymeth.2018.06.004 was not opened in this pass and is not assumed equivalent to2017. No inherited CLIP chemistry or protocol graph is constructed from the method name or discovery abstract. Registration does not establish collection.

This remains an uncollected defining-source retrieval hold, with no source-absence or complete review claim. The actual official2017mainPDF URL is the needed source target; genuine linked supplements can be identified after a defining original is obtained.

## Bounded library handoff — 2026-12-03

The original study’s GEO family SOFT export links GSE93651 to PubMed 28431232. The extraction protocol under **GSM2459873** identifies the HEK293T fCLIP-seq sample. It describes recovery of the 3′-adapter ligation products from urea–PAGE before 5′ adapter ligation, then reverse transcription of the doubly adapted RNA. The cDNA enters Phusion PCR. The source separately reports recovery of the amplified material from acrylamide and sequencing with an Illumina HiSeq 2500. [Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

The private graph covers recovery of the selected gel fraction, the known polarity of the 5′ adapter handoff, and the cDNA precursor. The read-trimming sequences in the sample metadata are evidence of read processing. Complete reagent orderings, end modifications and exact primer landing remain open. The journal PDF returned HTTP 403, while the GEO sample webpage presented a challenge. The official series metadata export was retrieved and verified by its exact accession.

The private graph also follows the first-strand cDNA through Phusion HF library PCR and
recovery from the 6% acrylamide gel, as reported in the GSM2459873 extraction protocol
in the family SOFT export, line 65. The sample record identifies the PCR primers by
role. Their ordered sequences, occupied sites and the full physical library remain open.

## Bounded follow-up

GSE93651 family SOFT lines 50–69 identify GSM2459873, report the HiSeq 2500
platform and describe joining paired-end reads. The sample links to SRA
experiment SRX2495288 (line 86). The PEAR minimum joined length is a processing
parameter and leaves the sequencing cycle counts open. The bundle scraper
recovered the two cutadapt motifs at line 68. These identify trimmed sequence
intervals without establishing the full ordered adapter molecules, end
modifications or PCR primers.

The published ScienceDirect article listing identifies the defining paper,
but direct inspection through the web reader could not retrieve its body or
supplement links. The journal PDF has a recorded HTTP 403. The authors'
Mendeley Data version 3 landing page describes autoradiography and refers
back to the paper's methods. The defining full methods and chemistry
supplement therefore remain open, and no public read sequences were sampled.

[ScienceDirect publication](https://www.sciencedirect.com/science/article/pii/S1097276517302034) · [Mendeley Data v3](https://data.mendeley.com/datasets/74kw2kwjz6/3)

## 3′ adapter ligation and sequencing handoff — 2026-12-04

GSM2459873 reports 3′ adapter ligation with the NEB double-mutant truncated
KQ ligase on the end-treated 25–160 nt RNA fraction. The manufacturer's
M0373 product information specifies a compatible RNA 3′ hydroxyl and a
preadenylated adapter 5′ end. The diagram shows those inferred end classes
with their sequences unspecified. Free adapter is a separate component
before reported gel recovery. The gel-purified PCR library now feeds the
reported paired-end HiSeq 2500 endpoint, with read lengths and primer
positions unassigned.

The later fCLIP-seq methods article identifies the same general order but
does not by itself establish which oligos or conditions were used in 2017.
The defining full methods and the exact modified oligo orders remain open.
[Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)
[NEB M0373](https://www.neb.com/en/products/m0373-t4-rna-ligase-2-truncated-kq)
[Later fCLIP-seq methods article](https://doi.org/10.1016/j.ymeth.2018.06.004)

## Published fCLIP library oligo orders, 2026-12-04

The journal-hosted Molecular Cell Volume 66 supplement identifies Table S5 as the study oligo list. Table S5 has a dedicated fCLIP library-preparation section. Its ordered 3′ adapter carries 5′ rApp, an N4 ligation-proximal window and a terminal ddC. The RNA 5′ adapter carries a separate N4 window beside its ligation junction. The model preserves those random windows without assigning an identifier role and retains ddC through denaturing gel recovery and the second ligation. Study-wide Methods access remains open. [Published Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S1097276517302034-mmc1.pdf) · [Published Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S1097276517302034-mmc6.xlsx)

The selected RNA uses its 3′ adapter as the RT primer contact. If copying reaches through the 5′ adapter, it creates the 21-base terminal contact for the printed 5′ PCR primer. A full opposite copy then supplies the shared indexed-primer footprint. Table S5 prints TGGTCA and AAGCTA as the two index sequences. The graph preserves that family without assigning either member to the selected library. The preparation order and gel steps remain those documented for GSM2459873. Native occupancy, complete PCR products, read cycles and the full primary Methods remain open. No reads were sampled. [Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

## RNA end preparation before 3′ ligation

The GSM2459873 extraction protocol places DNase I, alkaline
phosphatase and T4 PNK in successive reactions, each followed by
phenol extraction. The selected RNA then enters the 25–160 nt
urea-PAGE fraction before 3′ adapter ligation. The private workflow
now carries the compatible 5′ phosphate and 3′ hydroxyl end class into
that ligation and preserves the 5′ phosphate through its gel recovery.
The end class is inferred for joining molecules. Native end occupancy
and the exact stock formulations remain unresolved.
[Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

## Conditional indexed library duplex

The selected fully copied first strand can seed two consecutive copies with
the published Table S5 PCR primers. Their computed descendant gives a
representative P5/P7 duplex with the six-base sample-index window marked.
The HEK293T sample record places the amplified material in a 6% acrylamide
gel before HiSeq 2500 sequencing, so the representative duplex follows
that physical recovery. Actual index assignment, whole library population
and sequencing-primer placement remain open.
[Published Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S1097276517302034-mmc6.xlsx)
[Original HEK293T sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

## Recovery from the final acrylamide gel

The authors' HEK293T replicate 1 extraction record describes purification of amplified cDNA from 6% acrylamide. The diagram distinguishes the selected band from the recovered sequencing stock, while leaving its exact size window and extraction conditions open. The record's PEAR minimum joined length is a processing threshold. The experiment-linked run-information routes did not establish actual read cycles in this pass. [GEO GSM2459873](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873).

## Candidate Small RNA sequencing-primer contact

The historical Illumina Small RNA sequencing primer has a 3′ tract matching the published Table S5 5′ adapter. On the computed selected indexed descendant, that tract pairs to the copied adapter and points toward the adapter's random prefix and the insert. The vendor primer's 5′ segment lies outside this local contact. The study's loaded primer, read cycles and native sequence register remain open. [Illumina Adapter Sequences v16, p. 74](https://www.aphl.org/programs/global_health/Documents/illumina-adapter-sequences.pdf#page=75).

## Trimming intervals from the matching deposit

The archive record for the HEK293T replicate links SRX2495288 and prints the two Cutadapt strings. The 5′ motif in Read 1 is a suffix of the published 5′ adapter. The Read 2 3′ string matches the 3′ adapter body. The detail shows the two processing intervals separately. Neither motif establishes read cycles or the actual loaded sequencing primers.
[GSM2459873, data processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

## HEK293T replicate 1 archive read lengths

[GSM2459873](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)
links SRX2495288. The official RunInfo and run XML for
[SRR5179103](https://www.ncbi.nlm.nih.gov/sra/SRR5179103)
identify the same sample and HiSeq 2500, with 151 archived bases per
mate (zero length standard deviation). The lengths describe archived mates
before the reported Cutadapt and downstream merge. Physical run mask and
sequencing primer contacts remain open. No reads were sampled.

## Molecular state follow-up

The matched HEK293T GEO GSM2459873 extraction protocol states that
the 25–160 nt RNA band is excised and then purified before the 3′ adapter
ligation. The private trace now separates these physical operations
and carries only the recovered fraction forward. The defining article
Methods and native indexed-library geometry remain source obligations.

The recovered gel eluate now reaches an explicit HiSeq 2500 submission
step sourced to the matched HEK293T run. The two archived mate lengths
do not establish the acquisition mask or primer occupancy. The exact
2017 STAR Methods remained inaccessible via the publisher route.
[Matched author sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)


## Reading the selected HEK293T library

The authors’ GSM2459873 processing entry reports a Read 1 5′ motif and a Read 2 3′ motif for Cutadapt. The processed mates are merged and aligned for DROSHA cleavage-site analysis. The two computational motifs are drawn separately from the inferred physical library. The visible preparation shows the possible first PCR daughter before the indexed duplex. The folded workflow preserves RNA recovery and end treatment. The physical positions of the reported trims, the loaded primers and the acquisition mask remain open.

[Published Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S1097276517302034-mmc6.xlsx) · [Study sample GSM2459873](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

## The terminal dideoxy-C pairs with the RT primer

The ordered 3′ adapter in Table S5 ends with `/3ddC/` after its
ordinary adapter bases. The terminal C is a physical nucleotide with
a blocked 3′ end. It pairs with the first G of the 22-base RT primer.
The regional drawing keeps the original dual-adapter RNA paired with
its selected cDNA copy. The separately ordered indexed PCR primer
matches the 21-base 3′ adapter body on the founder copy. Its adjacent
base differs from the RT primer’s 5′ G and remains outside the checked
PCR footprint. Actual RT completion and primer occupancy, the 2017
STAR Methods, and sample-specific index and cycle settings remain open.
No reads were sampled. [Published Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S1097276517302034-mmc6.xlsx)
[Original HEK293T GSM2459873 Methods record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2459873)

## 2026-12-20 page status

The graph's only source item (`defining_methods`, STAR Methods and Table S5) was already
covered. The page now carries the graph-complete marker, with the sequencing readout placed
after the molecular workflow. No new sources were read in this pass; the open items above
(sample-specific index and cycle settings, native primer placement) are stated on the page
as readout limits.
