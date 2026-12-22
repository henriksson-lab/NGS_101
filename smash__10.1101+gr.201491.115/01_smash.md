# SMASH

Wang et al., [SMASH, a fragmentation and sequencing method for genomic copy number analysis](https://doi.org/10.1101/gr.201491.115), Genome Research (2016).

Inspected one published defining originalPMC4889966: Results36–50/Methods112–120; actualFig1PDFp2 and originalMethodsPDFp7. Bundle scraper10hits/1file is not an absence finding. The generic source archive contains main-figure images, not an inspected chemistry supplement. The earlier standard fetcher could not resolve the JATS-linked supplement landing. The published supplement was recovered from the publisher’s direct PDF link for the follow-up below, and the full DC1 file set was recovered by browser download on 2026-12-20 (see the recovered-supplement section).

🟢 Selected initial SSC-family preparation uses1µg genomic DNA in75µl, CovarisE210 shearing toabout100bp, thenCviKI-1/NlaIII in90µlCutSmart37°C1h andSpeedVac concentration toabout30µl. The2.5xAMPure size-rejection step **retains the supernatant**; QIAquick nucleotide removal yields30µl short40–50bp fragments. Bioanalyzer measurement is an analytical allocation.

🟢 T4DNApolymerase/largeKlenow/T4PNK end polishing precedesQIAquick purification and random intermolecular ligation with QuickLigationKitRT15min. These are physical concatenated molecules from unrelated genomic intervals, not chromatin contacts or a computational concatenation. After1.6xAMPure and another polish, Klenow-mediated A addition and1.6x cleanup precede barcoded-adapter ligation andanother1.6x cleanup/elution50µl.

🟢 Final double-sided selection adds30µlAMPure(0.6x) to50µl DNA and **retains supernatant**, then adds8µlAMPure(0.16x the original50µl), capturing the retained bead-bound fraction. Two180µl80%EtOH washes and30µl elution follow. The second addition is not0.16x of the enlarged supernatant volume. Eight-cyclePhusionHF-mastermix PCR follows; Bioanalyzer quantification/dilution10nM and selected pooled-library loading lead to the SSC2x101HiSeq2000 run. SKBR3/NextSeq2x150 and fragmentase-basedSMASH2 are alternative contexts, not additional counted protocols.

MainFig1caption says250–700bp enrichment, whereas the Results/Methods describe300–700bp. The graph follows the explicit bead-fraction operations rather than claiming perfect cutoffs. OriginalMethodsPDFp7 literally names Klenow fragment(3′→5′exo) for A addition without a minus sign. That wording is preserved and enzyme-form identity remains unassigned; no generic exo− recipe or confirmed publication-error conclusion is substituted.

The adapter source is explicitly delegated to Iossifov2012(10.1016/j.neuron.2012.04.009); its original was not read in this capped pass. A source-positive intended3′A substrate fragment class is represented locally with an inferred/unassembled genomic body and typed substrate-owned end. Whole adapter/index bodies and occupied ligation junctions remain unassembled; the unavailable adapter interface does not assert that an unread predecessor failed to report them. PCR exposes functional forward/reverse primer classes from aggregate supplies with species counts/packaging/whole bodies unassigned. No extra free primer dose or canonical sequence is invented. Exact chimeric junctions and complete library/read landing remain unassembled. Source barcode labels imply sample identifiers, not UMIs. No canonical Illumina construct is imported by endpoint similarity. No accepted absence claim or complete source review is asserted.

## Physical handling and predecessor review

The Methods support separate mechanical shearing, end repair, dA tailing and
indexed library pooling. The model now types these operations and preserves
the unknown end distribution after repair. The published Klenow notation
still leaves the exact enzyme variant open.

The cited [Iossifov 2012 original](https://pmc.ncbi.nlm.nih.gov/articles/PMC3619976/)
was checked at Experimental Procedures, Exome Capture and Sequencing and
Validation. It establishes 8-base barcodes for its exome library and a
separate validation branch. The exact SMASH barcode assignment and
polymer architecture need the supplementary original and study evidence.
The predecessor's exome capture and post-capture amplification are outside
the SMASH workflow. No public reads were sampled.

## Initial restriction geometry and revised-route supplement

The published initial procedure names NlaIII alongside CviKI-1 following
Covaris shearing. The manufacturer's NlaIII product note specifies a
3′ CATG overhang. The private graph shows a selected site before
digestion and derives the staggered products from the cleavage
geometry. Other loci, CviKI-1 cuts, and the actual fragment ensemble
remain open. The Bioanalyzer analytical allocations are typed as QC
outputs. The corresponding production stocks continue separately.
[NEB NlaIII Product Notes](https://www.neb.com/en/products/r0125-nlaiii)

The published supplement's “SMASH2 Protocol” describes changing the
initial fragmentation to a fragmentase digest and moving end repair
ahead of the first size selection. Those steps apply to SMASH2. The
private graph continues to show the original SSC preparation. The
Iossifov adapter supplement and native adapter, PCR and read geometry
remain open. No reads were sampled.
[Published supplemental material](https://genome.cshlp.org/content/suppl/2016/05/11/gr.201491.115.DC1/Supp_Material.pdf)

### SSC acquisition and delegated adapter evidence

The original SSC libraries used paired 101-base reads on HiSeq 2000.
The 150-base paired reads were assigned to the separate SKBR3 preparation.
The cited 2012 Iossifov Methods confirm adapter ligation to 3′-adenylated
DNA before exome capture in that study. Its main text leaves the
orderings open, and the linked supplemental procedures could not be opened
in this pass. No reads were sampled.
[Iossifov et al., Experimental Procedures](https://wigweb.cshl.edu/lib/exe/fetch.php?media=iossifov_et_al_neuron_2012.pdf#page=12)

### Checkpoint 3900 source follow-up

The original SRP069815 series distinguishes the eight human SSC HiSeq 2000 SMASH runs from the WGS controls and other runs. All eight SMASH entries are paired and report a mean of 93 deposited bases per spot. The published Methods report paired 101-base acquisition. The graph records the two source statements and leaves the deposition or processing difference unresolved. [Published SMASH Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4889966/) [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP069815)

### Checkpoint 4000 source follow-up

The defining workup incubates the second bead mixture, removes the supernatant, and washes the retained beads twice before elution. The graph now carries that selected bead fraction through a separate wash and elution before library PCR. The precursor adapter orders and native junctions remain open. [Published SMASH Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4889966/)

### Retained concatemer and first reading

Both acquired mates can contain signatures of unrelated genomic fragments
joined in the molecule. The copy-number analysis counts mapped segment
signatures across genomic intervals. The private page now opens with this
readout and follows the selected native DNA through digestion and end
polishing, joining, another end preparation, barcoded adapter attachment
and size-selected amplification. Concentration preserves the displayed
digest fragments. The nominal size discrepancy, exact native junctions
and matching archive length limitation remain visible. No reads were
sampled.
[Published SMASH Methods and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC4889966/)

### Recovered DC1 supplement (first pass, 2026-12-20)

Read from `$CHEM_DATA/sources/smash__10.1101+gr.201491.115/` (MANIFEST rows
with md5): `Supp_Material.pdf` (Tables S1–S4 and S6, SMASH2 Protocol, code/bins
paragraph), `Supplemental_Figure_S1–S4.pdf`, `SuppTableS5.xlsx`
and `Supplemental_Material_code.zip`. The DC1 landing HTML itself is still a
manual row, which does not matter now that its files are present.

- 🟢 **No oligo is disclosed.** No adapter, barcode, index or PCR primer
  sequence, no adapter amount and no ligation stoichiometry appear in any
  supplement file. The scraper hits in the bundle are all genomic segments in
  the main-article read example. The code package (mapping, binning, CBS) has
  no library oligo; it only expects paired FASTQ.
- 🟢 Figure S2: Bioanalyzer profiles after fragmentation, after random
  ligation (wide range of chimeric molecules) and for final libraries
  (250–700 bp; failed libraries show mainly adapter dimers).
- 🟢 Figure S3 is a schematic of the SMASH2 route only: fragmentase to about
  35 bp, partial end repair and random joining into molecules of 50 bp–7 kb,
  ligation of adaptors with sample barcodes, 250–700 bp selection, PCR. It
  agrees with the Figure 1 caption range and does not decide the
  250–700 versus 300–700 bp wording for the original SSC route.
- 🟢 Table S5 (segmentation means) and Tables S1–S4/S6 (read clipping,
  mapping mode, bin sensitivity, cost) are analysis results. Table S1/S2
  mention 101 bp paired-end reads clipped to shorter run types; this is
  analysis clipping, not an acquired layout for the sequencing readout.
- Disposition: the graph and page for the original SSC preparation are
  unchanged. The adapter, PCR primer and read-contact gap is still open
  because the delegated source is the Iossifov 2012 Supplemental Experimental
  Procedures, which are not in the source directory. Next check: retrieve and
  read that supplement and any matching SRP069815 reads.
