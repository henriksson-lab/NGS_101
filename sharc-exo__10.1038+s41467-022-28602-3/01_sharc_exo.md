# SHARC-exo

Van Damme et al. (2022), *Chemical reversible crosslinking enables measurement of RNA 3D distances and alternative conformations in cells*, DOI https://doi.org/10.1038/s41467-022-28602-3 . SHARC and SHARC-exo/no-exonuclease controls are branches of this original.

## Sources

🟢 Published main PMC8854666 Methods175–223, overview/Fig2, published SI opening reagent characterization/Fig1 synthesis, and reporting-summary identity/date were inspected. The reporting summary is not a new chemistry recipe, and unchecked OCR numbers/plots are not source facts. Mandatory scraper inspected original modification pointers; two large source-data files were skipped by default and remain unreviewed. Published authority supersedes the automatically retrieved preprint pointer; no preprint chemistry is imported.

## RNA crosslinks, trimming and contact readout

CDI-activated dipicolinic acid (DPI) forms reversible ribose2′OH crosslinks, with monoadducts/unmodified molecules and reaction remnants coexisting. In-cell source concentrations0/5/12.5/25mM30minRT are distinct source experiments, not deterministic site/distance assignments. A selected two-chain constructor receives actual RNA sequences, anchor positions, and explicit5′/3′ end chemistry. It accepts caller-selected exonuclease-retention bounds only when they retain the supplied anchors; it does not predict where RNaseR stops. Removed suffix strings identify residue origins, not a claim of actual eliminated product formulas.

Proximity ligation selects explicitly supplied3′OH/5′phosphate partners and creates a new RNA phosphodiester junction while retaining the crosslink. Source reversal removes the chemical bridge while retaining this new RNA sequence/junction. Reagent-hydrolysis products remain explicitly unassembled. A complementary-insert reference is not an operational full firstDNA product: RT-primer-derived bases and exact copying geometry stay unassembled. No fixed five-nucleotide offset, guaranteed trimming resistance, universal intramolecular origin, perfect ligation or complete crosslink reversal is assumed.

## Source operation order

In vivo: DPI labeling precedes source solution removal/PBS washes, GuSCN/needle TNA lysis, PK1mg/ml37°C1h, phenol/isopropanol TNA recovery, TURBODNase37°C20min and RNA recovery. Protein/DNA digestion products persist until those physical recovery steps. RNaseIII/5mMMn2+37°C5min fragmentation is stopped with phenol, followed by ethanol recovery and8%/16%denaturing MOPS DD2D gels; the above-diagonal crosslinked fraction is physically excised/extracted.

RNaseR/ATP5mM45°C2/12/24h conditions and no-RNaseR controls remain separate. The P4P6 in-vitro branch explicitly splits DD2D RNA into two physical fractions and uses37°C2h trimming for one; its paired untrimmed companion is preserved. Trimming products remain until source ethanol recovery. Rnl1 proximity ligation overnightRT precedes boil2min, precipitate removal/ethanol recovery, then1xboratepH11/45°C2h reversal. Do not replace this with the separate model-oligo boratepH10/37°C experiment. Ethanol recovery follows.

Main209 adapter is `/5rApp/AGATCGGAAGAGCGGTTCAG/3ddC/`. Terminal3ddC contributes an actual C nucleotide plus3′ block, preserved in the local adapter; it is not erased as a bare annotation. Rnl1 room-temperature3h ligation precedes RecJf/5′Deadenylase37°C1h and ZymoRNAclean. Digestion is not immediate physical removal of free adapters.

SSIV uses a **barcoded RT primer**, original body/identifier arrangement still unassembled, with Mn2+25°C15min/42°C10h/80°C10min. RNA and reaction remnants persist until RNaseH/A/T1 digestion37°C30min and ZymoDNA cleanup. CircLigaseII60°C100min/80°C10min precedes source-cited libraryPCR, then6%nativeTBE175bp-and-above purification. Source-known late steps reach the sequencing endpoint even though exact primer/end/backbone/PCR geometry remains unreviewed. No spacer-free circle or modern kit is invented. Main221 explicitly reports MiSeq for P4P6; this platform is not silently assigned to the in-vivo branch. Acquired cycles/read/index layout remain open.

## Ancestry and limits

SourceMethods181/201/217 explicitly adapts or cites actual TNA extraction, ligation and PCR predecessors1/2/3. Their exact versions/components remain unreviewed; no PARIS/CLIP recipe is imported by endpoint resemblance. PARIS/CLIP integration in7SK validation is not imposed on every SHARC library. No full-publication promotion, two-reader absence audit or accepted missing-information claim.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Published main175–217 supplies actual DPI, RNaseIII/Mn/buffer, RNaseR/ATP/buffer, proximity-ligation ATP/SuperaseIn/buffer, adapter-ligation DMSO/PEG/DTT/SuperaseIn/buffer, free-adapter-digest buffer/inhibitor and RT/circularization co-components. The model now separates these physical molecular, catalyst and buffer classes rather than hiding co-present nucleotides inside enzyme labels. Aggregate reagent inventories are bookkeeping with unassigned packaging/stock count, not undocumented premixes or duplicate fresh doses.

RNA,1pmol barcoded primer and1ul10mM dNTPs enter the source65C5min/ice preparation before SSIV, Mn buffer, DTT and SuperaseIn. RT consumes this mixture without a new primer/dNTP addition. CircLigaseII, actual1ul50mM MnCl2 and buffer are separate supplies. Source-delegated PCR now has generic positive primer, catalyst, nucleotide and buffer functional classes; no exact reference3 recipe, primer body, nucleotide composition or cycle count is borrowed. Known selected PCR-DNA library kind survives native-gel recovery.

Actual source rApp/physical terminal ddC, chemical-bridge-versus-RNA-junction distinction and P4P6 paired fractions remain intact. In-vivo0/5/12.5/25mM concentrations are distinct source experiments; the generic trace does not assign one actual dose or represent them as a mixture. Full concentration/control producers and quantitative stock/QA allocations remain unresolved scope. MiSeq remains qualified to P4P6; no cycles or in-vivo platform are invented.

The original pending predecessor/barcoded-RT/circle/PCR-source item remains required and uncovered. No graph-generated source coverage, complete library geometry, absence claim or endpoint-only promotion is used. No PAGE_FILE/page builder exists, and none is introduced for this incomplete model.

## Circular PCR substrate

The defining Methods put circularized cDNA directly into PCR. The model now carries that closed topology into PCR, with primer-derived and variable regions shown symbolically. The inspected PCR procedures in cited reference 3 describe targeted cDNA amplicons and do not resolve the circular substrate’s primer orders or binding sites.
## Circularization-to-PCR handoff

The defining Methods subsection “cDNA circularization and library
generation” specifies a heat stop at 80 °C for 10 minutes after
CircLigase II treatment. The private graph carries the circular cDNA
and its reaction companions through that stop and into PCR. The
reported handoff gives no intervening physical purification. The
cited Byeon et al. PCR is target-specific and leaves the SHARC-exo
library primer pair and occupied sites unresolved.
[Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/)
[Cited PCR original](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825242/)

## Sequence-bearing RNA–adapter junction

The published 3′ adapter-ligation Methods (PMC8854666 JATS line 209)
specify the ordered preadenylated ddC adapter and subsequent free-adapter
digestion. The private page now shows the selected joined RNA with
the adapter sequence, marked phosphodiester junction and terminal ddC
block. The joined class carries through free-adapter digestion and
column recovery. Native insert sequence and occupancy, complete
barcoded RT and PCR geometry, and the dependent source review remain open.

The published in vitro Methods print the T7 promoter of the P4–P6
transcription template. The private control panel shows the promoter
on the purified duplex and follows transcription and denaturing PAGE
recovery. The archive identifies the untreated and RNase R-treated
control runs as single-end MiSeq, averaging 70 and 55 deposited bases
per spot respectively. Exact library PCR and run cycles remain open.
Run metadata was checked without sampling reads.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/) ·
[Study series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167812)

## Gel-selected library recovery

The published cDNA circularization and library generation Methods use native 6% TBE gel, cut the region from 175 bp upward, and recover DNA by crushing the selected gel. The schematic now separates the excised slice from the recovered stock entering readout. The recovery formulation, actual occupied primer sites and run-specific geometry remain open. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/).

### Free-adapter digest to column handoff

The defining Adapter ligation Methods add water after free-adapter digestion to bring the sample to 50 µL before RNA Clean & Concentrator-5 recovery. The graph now carries the ligated RNA and digest products into that distinct dilution before separating the retained RNA. Exact RT primer stock and occupancy remain open. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/).

### Checkpoint 3760 source follow-up

The defining Reverse transcription Methods add RNase H and a distinct RNase A/T1 mix to the completed reverse-transcription reaction. The graph distinguishes these two catalyst inputs and carries the digest mixture into the subsequent DNA Clean & Concentrator-5 recovery. The barcoded RT and circular-library PCR orders remain open. [Published Reverse transcription Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/)

### Checkpoint 3780 source follow-up

The Zymo DNA Clean & Concentrator-5 v1.2.1 manual describes column binding, washing and elution and explicitly includes post-RT cDNA recovery. The graph shows these as conditional product-family operations across the selected cDNA recovery boundary. The study’s exact lot, revision and cleanup conditions remain open. [Zymo instruction manual](https://files.zymoresearch.com/protocols/_D4003T_D4003_D4004_D4013_D4014_DNA_Clean_Concentrator_-5_ver_1_2_1_LKN-SW__1.pdf)

### Checkpoint 3800 source follow-up

The Reverse crosslinking Methods add concentrated borate and nuclease-free water to the ligated RNA before incubation. The graph separates preparation of the working mixture from the subsequent chemical reaction. Native RT and circular PCR oligo orders remain open. [Published Reverse crosslinking Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/)

## Reference barcoded RT primer contact

The later methods chapter prints the same dideoxy-blocked adapter body as the original and a barcoded RT oligo ending TACTGAACCGC. The reference detail verifies its 3′ nine-base contact to the adapter DNA and leaves the terminal dideoxycytidine outside the footprint. The original study’s ordered barcode, full RT primer and circular-library PCR geometry remain open.
[Later methods chapter, library oligonucleotide table](https://pmc.ncbi.nlm.nih.gov/articles/PMC10994722/)

## First cDNA copy from the later RT reference

The later methods chapter's oligo table supplies the primer ending TACTGAACCGC and the same adapter body as the original. The private RT detail now shows the continuation from the nine-base primer footprint into the complement of the upstream adapter sequence and a symbolic RNA-derived interval. It does not assign that product to the original study populations, or resolve native barcode and PCR contacts.
[Later methods chapter, library oligonucleotide table](https://pmc.ncbi.nlm.nih.gov/articles/PMC10994722/)

### Checkpoint 3960 source follow-up

The final SHARC-exo Methods require physical crushing of the retained native TBE gel slice before extraction. The selected band now passes through a crushed gel intermediate and then yields the recovered DNA preparation. The extraction recipe and native PCR or sequencing contacts remain open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/)

### Citation scope for the library PCR

The published cDNA circularization section links reference 3 to Byeon et al.
(2021), DOI 10.1038/s41588-021-00830-1. The defining Methods explicitly
start library PCR from the heat-stopped circularized cDNA. The citation
does not by itself identify a circular-library primer order. The relevant
assay and its applicability to this PCR remain open.
[Published SHARC-exo Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/)

### Single-end readout for the matched HeLa library

The matched RNase R-trimmed HeLa preparation is GEO GSM5112821, SRA
experiment SRX10181459 and run SRR13797235. The run record identifies
NovaSeq 6000 single-end acquisition. It reports 11,513,789 populated
reads, a mean deposited length of 54.46 bases and a standard deviation
of 25.27 bases. The stored lengths do not establish the instrument
cycle setting. The article detects RNA contacts from split alignments
after removing the 3′ adapter and 5′ header. Circular-library PCR
reagents and the occupied RT, PCR and sequencing contacts remain open.
[Published data analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/) ·
[HeLa GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5112821) ·
[SRA run statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX10181459&rettype=full&retmode=xml)

### Trimmed HeLa read and comparison scope

The visible single-end assignment applies to the matched RNase R-trimmed
HeLa example. The comparison without RNase R has a separate graph branch
and no assigned run here. In the published analysis, continuous alignments
cover one RNA interval and filtered split alignments identify candidate
contacts between RNA intervals. The analysis removes adapter and header
sequence before mapping.

The recovered Byeon et al. associated manuscript identifies the targeted
linear multiplex setting in its in-cell DMS and mutational profiling
Methods. SHARC-exo instead passes a CircLigase-treated preparation directly
to PCR. The two inputs support no transfer of native primer contacts. The
full published predecessor and the study-specific closed-cDNA PCR geometry
remain open. The drawn PCR product is an inferred duplex with unassigned
sequence intervals and arm lengths.
[Published SHARC-exo Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8854666/) ·
[Cited Byeon et al. associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825242/)

### Library PCR source, 2026-12-21

The bioRxiv preprint rows are superseded by the published article. The only
source cited for the library PCR is Byeon et al. 2021 (DOI
10.1038/s41588-021-00830-1), and its published version is paywalled from this
host. The barcoded RT primer is not printed in the published Methods. The
protocol stays disabled.

### Published Byeon et al. 2021 read, 2026-12-22

The user supplied the published Nature Genetics article (`user_sharc_s41588-021-00830-1.pdf.txt`)
and its Supplementary Information (`user_41588_2021_830_MOESM1_ESM.pdf.txt`). Sections read:
Methods "In-cell DMS probing following ATP depletion and multiplexed mutational profiling",
"In-cell mutate-and-map" and the RT/PCR paragraphs; SI table titles (Supplementary
Table 9, Oligonucleotides, is listed but its contents are a separate file) and Supplementary
Notes headings. Scraper: 0 oligo hits in both files.

🟢 Every Byeon library is a targeted linear amplicon: gene-specific RT (TGIRT), multiplex or
tiling Q5 PCR, then end preparation, Illumina adapter ligation, SPRIselect selection and
three-cycle barcoding PCR with NEB E7645S, sequenced 2×150 on HiSeq 4000. Nothing in it
amplifies a circularized cDNA or uses a barcoded RT primer, so it cannot supply the SHARC-exo
library PCR.

🔴 Published citation error (registered in `catalogue/published_discrepancies_extra.tsv`):
the SHARC-exo Methods cite ref. 1 for the TNA extraction, ref. 2 for proximity ligation,
ref. 3 for library PCR and ref. 4 for STAR, but the reference list entries 1–4 are the
Introduction citations (Cech & Steitz review; Lu & Chang review; Byeon et al.; Wu & Bartel).
Wu & Bartel is not the STAR paper. The Methods evidently lost their own reference list,
so the intended library-PCR source is unidentified.

Remaining blocker: the barcoded RT primer and the library PCR primer pair are printed
neither in the published article nor in its supplements, and the delegated source cannot be
identified. Candidate routes to resolve it (not done this round): the 5′ header of the
archived reads (SRR13797235; read analysis not allowed in this round), or a scoped inference
from the same laboratory's later methods chapter (PMC10994722), which prints the adapter and
an RT primer but is a later protocol whose applicability needs a decision. The protocol stays
disabled.

## Read check of the 5′ header and 3′ read-through (2026-12-23)

Bounded sample: the first 20,000 spots of SRR13797235 (matched RNase R-trimmed HeLa library, GSM5112821 / SRX10181459), single-end. The download script, reads and manifest are in `/husky/temp/sharc-exo_reads/`, outside the repository. The cited library-PCR source (Byeon et al. 2021) was reviewed before sampling. The intended source is unidentified because of the registered citation error. The deposit is processed: lengths vary from 20 to 94 bases, with a mean of 54.1, and 17,944 of 20,000 reads are shorter than 94.

- 🟢 (read observation) 546 reads contain `AGATCGGAAGAGC`. Where the read continues far enough, the continuation is the ligated adapter body, then `CAGGAATGCCGAGACCGATCTCGTATGCCGT`. That second stretch occurs in 441 reads. 74 of the 144 adapter-containing reads with at least 30 nt of tail match the full reverse complement of Illumina PE PCR Primer 2.0 (`illumina.PE_PCR_PRIMER_2`) within 3 mismatches. Many of the rest carry single-base deletions in the adapter region. No read contains the TruSeq Read 2 adapter (`AGATCGGAAGAGCACACGTC`).
- 🟢 (read observation) The first three positions are T-rich and G-depleted (G 0.06, 0.06, 0.17). Insert sequence, mostly rRNA, follows directly. No barcode, UMI or other constant 5′ header is present. The PMC10994722 RT primer end `TACTGAACCGC` occurs in only 46 reads, mostly at read starts next to insert or adapter, which looks like primer artefacts.
- 🟡 Inference: the library PCR primer on the adapter side is PE PCR Primer 2.0, or an oligo identical to it from the adapter body to at least the first 14 bases of P7. Its 3′ part `CTGAACCGCTCTTCCGATCT` pairs with the ligated adapter body. This assignment is read-supported but not printed in the source. Because the read is in RNA sense with the adapter at its 3′ end, it was primed from the RT-primer side.
- 🔴 What stays open: the 5′ header appears to have been removed before deposit. Only a G-depleted three-base remnant is left, which fits an H tract complementary to a D tract like the PARIS RT primer's. So the barcoded RT primer, its barcode and UMI, and the P5-side PCR primer cannot be read from this deposit. The later chapter (PMC10994722) remains scoped corroboration for the RT primer's 3′ contact only. The page stays held.
