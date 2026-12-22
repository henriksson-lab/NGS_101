# time-ChIP — pulsed histone-cohort capture

Deaton et al. *Enhancer regions show high histone H3.3 turnover that changes during differentiation*. eLife 5:e15316 (2016). [Published article](https://doi.org/10.7554/eLife.15316).

## Sources and boundary

The source review covers the published v2 preparation and sequencing Methods, Supplementary file 5 and the cited Bowman method with its two original attachments. The published eLife PDF p. 18 establishes the printed wash-buffer units. The source review also distinguishes Supplementary file 6, which supplies a separate expression assay. The private preparation remains incomplete.

A pre-existing cohort of SNAP-tagged histones is covalently labeled, then its associated chromatin DNA is physically captured. It differs from metabolic labeling of newly synthesized proteins. H3.3/H3.1, ESC/NSC and time points remain branches of one method. The modeled representative arm is H3.3 ESC at0hr; the three later harvests remain a physical unresolved cohort, not invented extra protocols. Genetic integration, cell-line establishment and alternative ChIP/RNA-seq/MNase-accessibility assays are outside this selected library arm.

## Source preparation

🟢 Main351: SNAP-histone expression is induced using500ng/ml doxycycline for four cell doubling times (ESC48hr; NSC72hr). Cells are labeled with10µM CP-biotin,40min37°C, then washed twice with10ml medium, incubated20min37°C in10ml complete medium, and washed again. One-fifth is harvested as0hr; the remainder is plated for3/6/12hr harvest. The literal source cell/volume statement is0.5–2×10^8cells in50µl; it is preserved without asserting a corrected volume.

🟢 Main353: nuclei are extracted/counted and equal cell numbers used; source500µl suspension contains20mM Hepes pH7.7,20mM KCl,0.5mM EDTA,300mM NaCl,1mM DTT and protease inhibitors. Digest with120–140U MNase and3mM CaCl2,20min25°C; EDTA/EGTA quench,0.05% NP40 solubilization,12,000g5min spin. Take400µl actual supernatant into15µl streptavidin magnetic beads, preblocked with literal50mg BSA and200µg/ml yeast tRNA. Incubate1hr4°C. The untransferred supernatant is explicit; no perfect500µl recovery or inferred100µl remainder is asserted.

🟢 Wash beads3×5min, then elute DNA in250µl10mM Tris pH8,100mM NaCl,10mM EDTA,0.5% SDS,10min30°C with DNase-free RNaseA. Phenol/chloroform, then chloroform extraction and Qiagen PCR-purification column precede PicoGreen quantification. No proteinaseK, formaldehyde crosslinking, anti-HA antibody or TruSeq RNA first/second-strand synthesis is imported from the separate comparator assays.

🟡 The graph keeps RNase A in the elution incubation. The DNA-bearing eluate enters phenol/chloroform extraction, while the spent bead fraction follows a separate path. The extent of RNA digestion, DNA release and protein carryover remains open.

## Apparent published unit problem

Main353 and the actual published PDFp18 both print wash-buffer **500 M NaCl**, beside20mM Hepes/20mM KCl/3mM CaCl2/5mM EGTA/0.5% NP40/1mM DTT/protease inhibitors. This is an apparent unit error; its intended value is unresolved. The model retains the literal source with a warning and does not silently replace it with500mM. The original PDF also prints50mg BSA for bead preblocking; this literal value is retained without a proposed correction. Ordinary PDF text extraction changes someµ symbols to m; the rendered original, not that extraction artifact, establishes200µg/ml yeast tRNA and250µl elution volume. These distinctions prevent a repository extraction problem from being mislabeled as a publication error.

## DNA controls and library boundary

🟢 Main385 and actual S5: synthetic150bp DNA controls with source GC labels30–70 are mixed equimolarly. Fixed absolute control mass is added to each time-point library, equal to one ten-thousandth of the0hr recovered DNA mass; do not make the amount proportional to each later time point. The five literal specified strands are local model constants and independently checked against original XLSX cells. Their partner strands and physical end chemistry remain unassigned; a listed strand is not a claimed single-stranded or double-stranded complete molecule. An actual control-stock aliquot and unused remainder are explicit, with `SPIKE_IN` molecular provenance into the library boundary.

Main385 delegates DNA-library preparation to Bowman et al. The study reports paired 50-base reads on HiSeq 2500 and four barcoded samples per lane. The inherited reagent and primer evidence is below. The stage at which controls join, the exact study index and its acquired cycles remain open. [Cited Bowman method](https://doi.org/10.1186/1471-2164-14-466)

## Deferred work

The exact sample index, occupied native sites, synthetic control end chemistry and timing of control addition remain open. The native nuclei extraction and other temporal arms remain outside the selected library view. Supplementary files 1–4 are result tables whose complete contents remain outside this source review.

The cited Bowman Methods specify end polishing, dA-tailing, universal
adapter ligation and amplification with a universal and a barcoded
primer. The private preparation now shows these inherited phases and
the SPRI recoveries between them. The placement of spike addition within
the phases remains unassigned.
[Bowman et al., library methods](https://doi.org/10.1186/1471-2164-14-466)

## Monitoring the delegated library PCR

The cited Bowman et al. “Library amplification by qPCR” Methods
name the Phusion HF master mix, SYBR Green I and ROX. The private
time-ChIP schematic carries the polymerase, nucleotides and buffer
from one master-mix contribution and records separate monitoring
dyes from the cited recipe. The exact study cycle count, selected index
and spike-in timing remain open.
[Bowman et al. Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3711846/)

The defining Methods report PicoGreen quantification after column purification and use the recovered 0 h DNA amount to set the spike-in quantity. The graph links that measurement to control allocation. The stage at which the synthetic controls join the library preparation remains unassigned.

Bowman et al. Figure 1 places an SPRI cleanup after the indexed amplification
and before library QC and acquisition. The private library route now follows
that physical recovery. The point at which time-ChIP adds its spike-ins
remains unassigned. [Cited Bowman original](https://dash.harvard.edu/bitstreams/7312037c-f2f5-6bd4-e053-0100007fdf3b/download)

Bowman's original Additional file 1 is accessible from PMC Cloud. It
lists the universal adapter strands and the fixed regions of PCR.U and
six indexed primer orders. The delegated Figure 2 supports conditional
ligation and PCR contacts from these strands. The resulting library model
carries a six-base sample index whose selected member and acquired cycles
remain open. The matched 0 h ESC H3.3 run stores two fixed 50-base reads
on HiSeq 2500. The spike-in addition stage remains open. [Bowman oligonucleotide orders](https://pmc-oa-opendata.s3.amazonaws.com/PMC3711846.1/1471-2164-14-466-S1.pdf) · [Matched archive run](https://www.ncbi.nlm.nih.gov/sra/SRR3203856)

Bowman Additional file 2 specifies T4 DNA polymerase, Klenow and T4
polynucleotide kinase in the end-repair mix. The inferred selected blunt
duplex therefore carries one 5′ phosphate per strand before Klenow
exo-minus A-tailing. The reference workup uses 1.8× SPRI recovery after
end repair and after A-tailing, 1.6× after ligation, and 1.0× after
amplification. The eLife study leaves the use of Bowman's optional no-insert
control, native spike timing and exact sample index open. [Bowman Additional file 2, library steps 1–4](https://pmc-oa-opendata.s3.amazonaws.com/PMC3711846.1/1471-2164-14-466-S2.pdf)

## Spike-in timing, index and wash-buffer value (2026-12-21)

The earlier hold covered the native control transfer and the selected
sample index. This pass reread the published Methods (lines 349–355 and
383–395), Supplementary file 5 and the Bowman et al. (2013) oligo table
and workup (Additional files 1–2).

- 🟡 Line 385 adds the same spike-in amount to every library, at 1/10,000
  of the DNA recovered at 0 h. The synthetic 150 bp controls are
  sequenced and mapped, so they must enter before adapter ligation. The
  graph draws them pooled with the ChIP DNA before Bowman end polishing.
  This is an inference; the polishing step makes the controls' original
  end chemistry irrelevant.
- 🟢 The Bowman PCR.1–6 family is printed. The six-base index member used
  for this sample remains a read limitation, not a missing reaction.
- 🔴 Published discrepancy, now declared on the page: the bead wash buffer
  prints "500 M NaCl" (eLife v2 Methods and PDF p. 18). This value is
  physically impossible, and the same paragraph prints its other salts in
  mM. The model keeps the printed value unresolved.
