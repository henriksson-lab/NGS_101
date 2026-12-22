# ACE-seq — APOBEC-coupled epigenetic sequencing

## Source read

- 🟢 Schutsky *et al.*, “Nondestructive, base-resolution sequencing of 5-hydroxymethylcytosine using a DNA deaminase,” *Nature Biotechnology* (2018), DOI `10.1038/nbt.4204` (defining paper and open author manuscript, PMCID: PMC6453757).

## Molecular interpretation

- 🟢 DNA and methylated-lambda/5hmC-containing T4-phage controls are sheared to about 300 bp; Supplementary Protocol 2 recommends adding controls before shearing.
- 🟢 T4 β-glucosyltransferase converts 5hmC to glucosyl-5hmC. After heat denaturation and snap cooling, APOBEC3A deaminates C and 5mC while protected 5hmC resists conversion.
- 🟢 PCR and sequencing therefore read original C and 5mC as T, while original 5hmC remains C. No bisulfite treatment is used.
- 🟢 The defining whole-genome experiment prepared converted DNA with the Swift Accel Methyl-NGS kit and used single-end NextSeq sequencing.
- 🟢 Publisher Supplementary Protocol 2, “Quality control on phage spike-ins,” prints four PCR primers for the methylated-lambda and 5hmC-containing T4 controls. These assay conversion controls; they do not construct or sequence the library.
- 🟡 The vendor guide supplies an exact Set A P5 arm. The modeled amplification product uses it as a representative kit-family sequence. Native first-cycle binding, selected index and actual acquisition mask remain open.

## Final readout

ACE-seq has the same base-call polarity as TAB-seq but achieves it by selective enzymatic deamination after glucosylation, avoiding destructive bisulfite chemistry.

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC6453757 JATS56–64,110,118,130.

Corrected deamination intermediate to U at original C/5mC positions and retained T as PCR readout. Recorded single-end NextSeq500 and 150-cycle kit without inventing acquisition mask. Withdrew unverified proprietary adapter-end claims.

Deferred: Original supplementary protocols/QC table and vendor Accel manual; exact adapter installation and acquisition mask. This is a capped check, not a full source audit or confirmation of missing information.

## Native-graph migration (2026-10-18, historical)

Read PMC6453757 JATS Methods 110–118 and publisher MOESM6 Supplementary
Protocol 2 Materials, sample preparation, conversion, library construction and
spike-in QC (lines 1298–1534). The previously read manuscript supplement-1
library/QC passage (1290–1505) was checked against the publisher original;
the publisher supplement governs this migration. Three originals inspected.
The bundle scraper returned zero general hits; targeted `--find` located the
lambda primer in both supplements, and all four primers were read directly in
the publisher table. No absence follows from the zero-hit result.

The protocol now owns its base-state views, role-level library and page fields.
The graph includes controls before shearing, separate heat/snap-freezing and
A3A steps, and source-stated Zymo recovery before the delegated kit procedure.
Kit library construction, qPCR-selected amplification and final purification
remain one explicit unresolved boundary: no adapter-end geometry or actual PCR
precursor is assigned without the vendor original. The former shared helper's
18-base adapters and 26-base insert were schematic defaults, not source values;
role tokens now preserve unknown lengths. Deamination produces U; T is the
amplified readout.

The main Methods (JATS 118) specify **0.5% total by mass** for spike-ins, while
publisher Supplementary Protocol 2 Materials specify **0.5% of each** control.
The public page reports both values. The graph declares their presence without
choosing a quantity; the per-experiment amount remains unresolved.

Deferred: the applicable Swift Accel-NGS Methyl-Seq 30024 and indexing-kit 36024
vendor originals, exact intermediate/adapter/primer assignments, and actual
sequencing acquisition mask. Existing blocked missing-information status is
unchanged; this is a bounded migration, not a complete chemistry review.


## Delegated Accel source follow-up

MOESM6 Supplementary Protocol 2 delegates construction after conversion
to Swift Biosciences. The original Swift Accel-NGS Methyl-Seq v2.0 guide
names both catalog numbers used by the paper (30024 and Set A 36024).
Its workflow on p. 2 shows Adaptase tailing and attachment of truncated
adapter 1, extension, ligation of truncated adapter 2 on the newly copied
strand, and indexing PCR. Appendix D, pp. 18–19, gives the fixed P5
sequence and multiple Set A P7 index variants. Appendix E distinguishes
the Adaptase tail from the input fragment. The guide supports the
representative P5 and shared P7 regions shown in the indexing PCR product.
The two Appendix D P7 families differ next to the index. The model
leaves this region and the study index unassigned. The first-cycle primer
contacts on the truncated-adapter precursor remain open.
The exact revision used by the study, its chosen index, the occupied
intermediate ends and its instrument acquisition mask remain open.
[Swift v2.0 guide](https://www.genetargetsolutions.com.au/wp-content/uploads/2019/07/Accel-NGS-Methyl-Seq-DNA-Library-Kit-Manual.pdf)

The Swift v2.0 workflow (p. 2) places truncated Adapter 2 on the newly
copied strand. The model now retains separate original and copied
strands through this reaction and carries the resulting duplex through
the guide’s post-ligation bead cleanup (step 17) into indexing PCR. The
source establishes the receiving strand and the physical cleanup. The
adapter order, occupied end and sealed junction remain unassigned.
[Swift Accel-NGS Methyl-Seq v2.0 guide](https://www.genetargetsolutions.com.au/wp-content/uploads/2019/07/Accel-NGS-Methyl-Seq-DNA-Library-Kit-Manual.pdf)

### A deaminated base during library construction

In the selected inferred class, the retained ACE-treated strand carries a
physical U into the Swift Adaptase and extension steps. The new strand
pairs A to that U. The original and its complementary copy persist
through the modeled second-adapter stage; thymine is an amplified readout,
rather than the physical deamination product. The example assigns no
particular genomic molecule or precise modified adapter contact.
[Defining article and Supplementary Protocol 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6453757/)

### Matched cortical neuron replicate 1 read layout

The original GSE116016 series metadata links GSM3207185, the WT cortical
neuron replicate 1 sample, to SRX4241794. Its two matched single-end
NextSeq 500 runs report a 150-base mean and zero standard deviation on
their one populated deposited read. That fixes these archived spans.
Instrument cycle allocation, index acquisition and the exact native
library oligos remain independently unassigned. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116016)
· [SRR7368848](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7368848&rettype=full&retmode=xml)
· [SRR7368849](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7368849&rettype=full&retmode=xml)

### Truncated adapter arms (2026-12-20)

🟡 The Swift v2.0 guide prints the full-length adapters in Appendix D
(p. 18) but not the truncated Adapter 1 and Adapter 2 bodies. The P7
adapter begins 5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC before its index, and
the P5 adapter ends with the TruSeq Read 1 arm. The Appendix E tail note
puts the Adaptase tail at the start of Read 2, so Adapter 1 is on the P7
side. The model therefore draws truncated Adapter 1 as the printed
Read 2 arm (`{{= chem.SWIFT_ADAPTER1_ARM }}`) and truncated Adapter 2 as
the complement of the P5 adapter end (`{{= chem.SWIFT_ADAPTER2_ARM }}`),
both inferred. These arms are the minimum the indexing primers need in
the first cycles. The extension primer is drawn as the full complement of
the Adapter 1 arm. Truncation boundaries, any Adapter 2 partner strand,
the native ligation ends and the tail composition are not printed. The
qPCR cycle test names no primers and is recorded as a PCR primer exception.
