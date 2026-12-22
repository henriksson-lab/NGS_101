# circTAIL-seq — capped source-qualified notes

Gazestani et al. (2016), circTAIL-seq, a targeted method for deep analysis of RNA3′tails, reveals transcript-specific differences by multiple metrics. DOI10.1261/rna.054494.115.

🟢 Published main Results60–78/Methods150–160 and the published supplementary optimization Method/TableS1 were read. The original TableS1 on supplement p2 was rendered and checked for bold sample tags and degenerate-window widths. Mandatory bundle primer scraper completed; two originals inspected, no predecessor original followed.

This adapts circularRT-PCR to direct NGS amplicon preparation, without the cloning step of traditional individual-tail analysis. It circularizes RNA, not cDNA as in SEnd-seq, and uses gene-specific terminal-junction primers rather than genome-wide terminal capture. No chemistry is inherited merely from the similar circular topology.

🟢 One independent DNase-treated5µg totalRNA sample is circularized in200µl with T4RNA ligase/RNase inhibitor/25µMATP overnight at room temperature →phenol/chloroform pH5.2/overnight precipitation/wash/20µl →1µg recoveredRNA for20µl Episcript RT with gene-specific primers →separate diagnostic optimization and production allocations. Recovery yield is unquantified: the model does not infer that1µg equals4µl of the recovered sample or declare unused RNA chemically removed.

🟢 Published oligos, 5′→3′:

- CO1 cDNA primer: `GTAATGAGTACGTTGTAAAACTG`.
- CO3p cDNA primer: `AAACCCTCCTCCTCTGGCGGT`.
- Reverse Illumina primer: the source P5/read1 arm followed by `NNNNN` and `ACTTAAGCACACAAGACATAG` for CO1, or `GCCTTTTTATTCAATTTTAAACAATCC` for CO3p. A visual space inside the printed CO3p sequence is formatting, not a nucleotide.
- Forward primer: source P7, a six-base sample barcode, source read2 arm, diversity offset, and gene-specific3′end sequence. CO1 A/B barcodes are `CGATGT`/`TGACCA`, CO3p A/B `ACAGTG`/`CAGATC`. A uses `NNNN`, B `NNNNNN`. Target arms are `TTTTATATTTTTTTTTGACAAG` for CO1 and `AGGGTTTAGTTGGAATGAA` for CO3p.

Code imports canonical P5/P7/read arms, checks the whole source-written indexed oligos and attaches structured sample-index meaning to the6nt barcode. N4/N5/N6 are **diversity offsets**, as the original table states, not molecule UMIs or additional sample identifiers. A/B identify the source primer versions; the model does not infer which independently recovered biological specimen received each oligo.

🟢 Production uses KAPA2G Robust with weighted dNTP mixture; CO1 has33cycles and CO3p32cycles at95/62/72°C15s. The source says0.25µl cDNA per stated reaction but the scaling relation between optimization and100µl production is not resolved. The supplementary Method explicitly divides100µl into20µl aliquots and recombines after PCR; these are five parallel physical reactions in the graph, not five consecutive amplification rounds. The detailed diagnostic optimization uses independent aliquots and remains outside this selected production branch.

🟢 Products are selected by6%nativePAGE over the expected zero-tail to150nt-tail window, eluted using the cited Riley2014 method with400µl/two columns, ethanol precipitated and resuspended15µl. Riley §3.4 steps 5–7 supplies the gel dispersion, DNA elution and filter separation. Separate Bioanalyzer and KapaQC fractions precede an approximately equal-quantity six-library pool. An independent PhiX library is then added for the underclustered MiSeqV2 paired-end150 run. The paper describes12barcoded samples/sixRNAs overall, while TableS1 supplies the two selected targets; other run-member identities remain unassigned.

🟡 Full nativeRNA sequences, intermolecular ligation alternatives, circularization/primer junction geometry, diagnostic allocation and run-member selection remain unassembled. Physical RNA/PCR remnants remain until an actual separation. Downstream trimming of diversity offsets, read merging and tail filtering never removes physical library molecules. Private incomplete graph only; no public promotion or accepted absence claim.

Deferred source scope:

- Source-cited conventional circularRT-PCR predecessor originals, including Slomovic/Schuster; no original read within cap.
- Exact diagnostic optimization/production sample allocation, remaining run members and full transcript/junction geometries remain open questions.


🟡 The model records intramolecular RNA closure for the representative circular product and follows the RT preparation into each of the five PCR tubes. Native RNA ends, the actual circle junction sequence, and occupied PCR sites remain open.

## Private library preview

The gel excision, release of DNA from gel debris, spin-column separation
and pellet recovery are distinct graph operations. The adopted source is
[Riley et al. (2014), §3.4 steps 5–7](https://pmc.ncbi.nlm.nih.gov/articles/PMC4265583/),
read in the archival author manuscript (JATS text lines 263–267). It applies
to post-electrophoresis DNA recovery only. The circTAIL-seq paper's
local changes define the elution volume, column count and final
resuspension. The original chapter's SELEX selection and sequencing-library
reactions do not carry over. The private preview traces one PCR aliquot
to the recombined preparation and records the two acquired 150-base reads.
Native circle-junction sequence, occupied PCR sites and exact index-read
coordinates remain open. No public reads were analyzed.

## Production PCR mixing and source coverage

The amplicon-library Methods and Supplementary Method step 12
describe assembling a production PCR mix, distributing it across
five tubes, and combining their products after amplification.
The graph now treats assembly and distribution as physical handling
and attributes those operations and the five PCRs to the primary
procedure. The relationship between the reported cDNA volume per
reaction and the scaled production mix remains open, as do
the native junction and occupied primer sites.

### Read starts on the retained amplicon

The published Methods specify MiSeq v2 paired-end sequencing. On the
representative amplicon assembled from Supplementary Table 1, the
standard Read 1 and Read 2 primers pair to opposite strands and each
starts before its diversity offset. This computed view uses the selected
CO1 primer pair A. Actual index acquisition and native circle junctions
remain open.
[Published article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4748824/)

### Sequencing read roles

The published Sequencing and Read processing sections specify 150-base paired-end reads. Both mates contain a short diversity offset from the PCR primer that is trimmed during processing. Sample barcodes sort reads into libraries. The sequencing plan records these roles while leaving the exact index acquisition and native sequencing-primer coordinates open.

🟢 The Bioanalyzer quantity guides the six-library pool. The Bioanalyzer and KAPA analytical materials remain separate from the representative amplicon that continues into the library and PhiX mixture.

### Checkpoint 3740 source follow-up

The three duplicate PMC Cloud manifest entries share the same source URLs and checksums as the already reviewed article PDF, article XML and published supplementary PDF. The checklist now points those aliases to the inspected canonical files. [PMC4748824 source record](https://pmc.ncbi.nlm.nih.gov/articles/PMC4748824/)

## Publication repair — 2026-12-21

The Perrin et al. 2004a/b citations were rechecked: the defining article cites them
once, as a parallel to conventional circular RT-PCR tail analysis. The circTAIL Methods
and Supplementary Method steps 1–12 specify every drawn reaction and delegate none to
Perrin et al., so these are outside the procedural scope (no longer a blocker).

- 🟢 The open route now follows the co1 replicate-a library: RNA circularization, the
  gene-specific RT primer across the junction, and PCR with the printed Table S1 primers.
  The full graph with workups, five PCR aliquots and pooling is in a closed disclosure.
- 🟡 TruSeq Read 1 and Read 2 land on the P5/Read 1 and Read 2 tails of the printed
  primers (computed); each mate reads its 4–6-nt diversity offset first. The index-read
  settings are not reported; the sample barcode is printed in the indexed forward primer.
- Reaction conditions (ligation volume/time/ATP; 33 or 32 PCR cycles) moved from step
  labels into condition inputs.
- The junction and tail remain placeholders: they are the measured variable.
