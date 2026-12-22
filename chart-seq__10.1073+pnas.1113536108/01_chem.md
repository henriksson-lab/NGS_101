# CHART-seq

Simon et al. (2011), *The genomic binding sites of a noncoding RNA*. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3251105/)

## roX2 capture and release

The published Results and Materials and Methods distinguish two sequenced roX2 preparations. The earlier preparation uses desthiobiotinylated C-oligos and competitive biotin elution. The later preparation uses biotinylated DNA C-oligos, omits the heated hybridization step and elutes with RNase H. The private model follows the latter preparation. RNA cleavage releases associated chromatin into the eluate while the DNA capture probes remain associated with the resin. Directly probe-bound DNA is expected to remain with the resin. The model does not assign quantitative selectivity.

## Source limits

The older standard fetch attempts failed for both defining full text and Supporting Information. This pass inspected the published Results and Materials and Methods as exposed by the web index. The original Supporting Information remains inaccessible through the tested publisher and PMC routes. The recovery workup after elution, exact oligo ordering forms and the DNA library preparation therefore remain open. No reads were analyzed. Mandatory oligo scraping of the local source bundle remained limited by the failed downloads. [Supporting Information link](https://www.pnas.org/lookup/suppl/doi:10.1073/pnas.1113536108/-/DCSupplemental)

## RNase H buffer handoff

The published Materials and Methods specifies a final rinse of the
retained material in RNase H rinse buffer, followed by resuspension in
the same buffer formulation and addition of RNase H. The private
model separates the final rinse fraction from the resin and carries
the rinsed complex into enzymatic cleavage and later eluate recovery.
The probe sequences and DNA library preparation still require the
original Supporting Information. [Published Materials and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3251105/)

The later CHART methods article treats the enriched eluate with nucleic acid cross-link reversal buffer and partitions the preparation to recover the aqueous nucleic acid phase. The schematic labels this workup as a conditional reference for the 2011 roX2 route. The selected 2011 experiment still requires its Supporting Information for its exact probe orders and downstream DNA library. [Simon et al. 2013, Basic Protocol 4, steps 1–3a](https://www.med.upenn.edu/robertsonlab/assets/user-content/documents/chart.pdf#page=10)

### December 2011 study companion

The Kingston Lab companion identifies separate sections for the roX2 capture
oligos, recovery of enriched DNA, and library construction. This is a more
direct candidate than the later general CHART methods article. The declared
mirror returned HTTP 403 to the source fetcher. A search index identifies the
document and sections but leaves the ordering forms and full reaction
boundaries unverified. GSM833475 independently identifies the modified Illumina
PE ChIP-seq preparation and Genome Analyzer IIx used for the selected replicate.
[Companion mirror](https://paperzz.com/doc/7896279/rox2-chart-protocol_complete_111128) ·
[GSM833475](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM833475)

The authors' patent Example 2, Sequence Analysis, explicitly describes
additional shearing after DNA isolation. The private preview follows that
conditional handoff into library preparation. Example 2 distinguishes the
RNase H probe modification from the earlier desthiobiotin probe design,
while the specific R2.1b–R2.3b orders and library ligation remain open.
[Simon et al., US10273529B2, Example 2](https://patents.google.com/patent/US10273529B2/en)

## Archived sequencing acquisition

The original RNase H-eluted roX2 replicate GSM833475 links to SRX106072.
The SRR364999 run XML confirms two fixed 40-base mates on the Illumina
Genome Analyzer IIx. The instrument cycle mask remains open. The defining
supplement and full cited library procedure still need review before any
read sampling. [GEO replicate](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM833475)
[NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR364999)

### Representative roX2 capture contact

The study’s RNase H alternative replaces desthiobiotin with biotin, and the sample names R2.1b–R2.3b. The authors’ patent Table 1 prints the R2.1 targeting body. Its exact complementary RNA window occurs once at positions 75–98 of the roX2 reference transcript NR_002105.3. Together these sources support the inferred local R2.1b contact in the shared capture route. The complete native probe and spacer order and the full DNA library assembly remain open. RNase H cleaves the paired RNA, and the associated genomic DNA continues separately. [Simon et al., RNase H Elution](https://pmc.ncbi.nlm.nih.gov/articles/PMC3251105/) · [US20150056615A1, Table 1](https://patents.google.com/patent/US20150056615A1/en) · [RefSeq roX2 RNA](https://www.ncbi.nlm.nih.gov/nuccore/NR_002105.3)

## Published Supporting Information read, 22 December 2026

The user supplied the published PNAS SI (`user_chart_seq_pnas.1113536108_si.pdf`, 6 pp.). It supersedes the source limits above, which describe the earlier inaccessible state. I read SI Materials and Methods (cross-linked nuclei, RNase-H mapping, Capture Oligonucleotides, Preparation of Chromatin Extract for CHART, Nucleic Acid Analysis, qPCR, Protein Analysis, Sequence Analysis), Figs. S1–S5 captions and Tables S1–S3. I also ran the oligo scraper.

🟢 Table S2 prints the C-oligos 5′→3′ with C18 spacers (L) and desthiobiotin-TEG (DSB). The roX2 set is R2.1 `TAACACCAATTTACCCTTTCGATG`-LLLL-DSB, R2.2 `TCTCACTGTCCGTAAGACAATTCAA`-LLLL-DSB and R2.3 `CTCTTGCTTGATTTTGCTTCGGAGA`-LLLL-DSB. The SI states that C-oligos for RNase-H–eluted CHART were instead 3′-modified with a single spacer and biotin-TEG. 🟡 The model uses the R2.1 body for R2.1b with that modification. The SI implies the same bodies but does not reprint them for the b set.

🟢 Nucleic Acid Analysis: enriched samples are deproteinized and cross-links reversed with proteinase K, SDS and Tris (55 °C, then 65 °C). The model now takes this step from the SI rather than the later CHART methods article. The SI says only that "DNA fragments were isolated". The aqueous-phase isolation remains a labelled reference step from Simon et al. 2013.

🟢 Sequence Analysis: DNA fragments were isolated, further sheared (ref. S4, Lieberman-Aiden et al. 2009) and sequenced on an Illumina GAIIx or HiSeq. The SI prints no library oligos.

🟡 Library. The cited Hi-C Supporting Online Material (ref. S4, on disk under `hi-c-original__10.1126+science.1181369`) shears to 300–500 bp. It then end-repairs, adds a 3′ dA, ligates Illumina Paired End adapters and amplifies with PE1.0/PE2.0. GEO GSM833475 calls the CHART library a modified Illumina PE ChIP-seq preparation. The schematic draws the standard PE adapter, PE1.0/PE2.0 PCR primers and PE read primers as inferred, under the 2026-12-20 standard-chemistry rule. **Caveat:** GEO does not say what was modified. The study's cleanup handling, PCR cycle choice and any non-standard step are unknown. The archived run (SRR364999) stores two 40-base mates.

The December 2011 Kingston Lab companion (paperzz mirror, HTTP 403) is cited by neither the article nor the SI. The user decided on 22 December 2026 that it is not needed, because the drawn route's gaps are filled from the SI, the cited Hi-C original and standard Illumina inference. It could still clarify what "modified" means in the GEO description.
