# catch nanopore — illustrative neutral example

Defining [published original](https://doi.org/10.1093/nar/gky411).

## Sources inspected

🟢 Published JATS Methods54–70, Figure1 caption42 and native target Results78–80. External `nar_gky411_PMC6101500.xml.txt`. The published supplement’s Figures S1–S5 and Tables S1–S4 were checked for their scope. Figures S2 and S5 and Table S2 distinguish the human nanopore preparations by size selection. Table S1 identifies the primers as separate Sanger-validation reagents. Primer scraping was run; source genomic targets and guides were not adopted.

## Mechanism and scope

🟢 The paper assigns the native-DNA branch to its bacterial sample. That branch uses PFGE band isolation and recovery without amplification, low input expansion pack plus SQK-MAP007 R9 and R9.4 flow cells. Human MDA/T7-endonuclease/SQK-LSK308 R9.5 and companion Illumina branches are excluded. Historical kit chemistry stays unassigned.

🟡 All displayed DNA is an invented short neutral reference window, not a whole source chromosome. Flank intervals account for reference bases without predicting detached chromosome topology. This is reference DNA, not a published construct, functioning vector, guide design or validated experimental instance. Inferred constructors and step captions identify it. A reference partition checks base accounting only; physical nuclease offsets, terminal groups and recognition remain unassigned. The protocol owns its graph in `tools/catch_nanopore.py`.

Byproducts and unknown physical fates remain explicit. Exact strings do not establish reaction success, yield or purity. Examples are excluded from annotation and sample-sheet references. No confirmed missing-information claim is made; this is a bounded positive-source pass.

## Deferred questions

Applicable historical MAP007/low input expansion protocol revision, adapter polymers/end geometry, acquired-strand geometry, rendered figures and full linked-source inventory. These are unassigned model questions or named reading obligations, not assertions of publication absence.

## Human locus library boundary

The defining Methods (“Nanopore sequencing,” XML line 64) uses multiple
displacement amplification on gel-recovered human DNA, followed by
linearization of branched products and cleanup. The material entering
the human SQK-LSK308 1D² library preparation is amplified human DNA.
The study skips the kit’s fragmentation and repair steps and reports
sequencing on R9.5. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6101500/)

The Oxford Nanopore SQK-LSK308 guide, LSD_9032_v11_revM_23Mar2017
(pp. 2–5, document update printed as 07/03/2018), distinguishes upstream
DNA repair from the separate end-repair/dA-tailing step. Its standard
preparation then ligates the 1D² adapter followed by a second adapter mix.
The study’s wording leaves the applicability of the separate end-prep
step and the actual human-library ligation termini open.
[Historical Oxford Nanopore guide, mirrored vendor original](https://nanopore.yilimart.com/static/images/media/1D%5E2%20sequencing%20of%20genomic%20DNA%20%28with%20SQK-LSK308%29.pdf)

The published human Methods distinguish two preparations after debranching
and bead cleanup. One proceeds directly to the nanopore kit. The other
undergoes low-melting agarose separation, upper-band recovery by agarase,
and another bead cleanup before library construction. Figure S5 and Table
S2 of the published supplement document the corresponding size-selection
comparison. Table S1 applies to PCR followed by Sanger validation of
selected variants, outside the human nanopore library preparation and the
native branch depicted in the schematic.
[Published supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC6101500.1/gky411_supplemental_files.pdf)

## Recovery into the historical kit

The published “Separation by PFGE” Methods separates digestion of the dissolved agarose matrix from precipitation of the recovered DNA. The example now carries the agarase digest into precipitation and tracks the resuspended pellet separately from the discarded supernatant and ethanol wash. DNA recovery and purity remain open. The article delegates the next step to the low input expansion pack and SQK-MAP007 R9 instructions. The applicable historical instructions were not located in the cached originals or the bounded search by kit names, so the precise kit preparation and adapter geometry remain unresolved. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6101500/)


The native, unamplified K-12 preparation includes an explicit transfer onto the R9.4 flow cell before acquisition (PMC6101500, Nanopore sequencing, JATS line 64). The SQK-MAP007 and low-input kit preparation remains a separate unresolved boundary.
