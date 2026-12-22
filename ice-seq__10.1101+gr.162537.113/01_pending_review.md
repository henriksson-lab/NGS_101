# ICE-seq

Sakurai et al., *A biochemical landscape of A-to-I RNA editing in the human brain transcriptome*. [Defining article](https://doi.org/10.1101/gr.162537.113)

## Human-brain library workup

The private preview follows the untreated reference library after adapter ligation. The published ICE-seq Methods and Figure 1B specify two separate size selections. The first 300-bp gel fraction supplies PCR with the paired-end primers. The second gel receives the amplified product and supplies the isolated library band for quality assessment and sequencing. The original reports 75 nucleotides from each end on the Illumina Genome Analyzer II.

The study’s Supplementary Methods identifies PCR primers 1.0 and 2.0 and Phu polymerase in this preparation. It reports 20 cycles, compared with 15 in the cited Illumina RNA-Seq PE Sample Prep v3.6. The private model follows the study's value. The exact primer sequences, precursor strand geometry and full read placement remain open. The study also applied the downstream workup separately to its two treated libraries. [Study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3941116/) · [Cited Illumina protocol](https://www.illumina.com/content/dam/illumina-marketing/documents/products/RNASeq_v3.6_PE%282%29.pdf)

## Source scope

The published article and its actual supplementary Methods were retrieved through PMC Cloud. The target-specific validation primers in the paper’s supplementary tables belong to a separate targeted assay. No sequence from those validation reactions was assigned to the transcriptome sequencing library.

Illumina's legacy PE ordering table supplies bases for the primers named
in the study. The private preview now checks Primer 2.0 on a representative
dA-ligated PE strand and Primer 1.0 on its copy. Those contacts apply to
the displayed legacy adapter orders. The native stock and final read
geometry remain unresolved.
[Illumina legacy PE oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

## Paired-end acquisition and reference primer sites

The human-brain study reports 75 nt from each end on the Genome Analyzer II.
The private graph connects the second gel recovery to that acquisition.
The legacy Illumina PE ordering table supplies the primer pair used to
check opposite-end contacts on the calculated reference amplicon. The
reference leaves actual study-library sequence, stock identity and
instrument primer placement open.
[Study Methods and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC3941116/) · [Illumina legacy PE oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

The untreated branch now starts before RNA fragmentation and follows
ethanol recovery, both cDNA syntheses, end preparation and adapter
ligation into the first gel cut. The cited Illumina v3.6 guide supplies
the reference column workups and dA tailing. The study's own methods
control where they differ from the guide, including reverse transcription
and PCR conditions. Native adapter stock and sequencing primer geometry
remain open.
[Illumina RNA-Seq PE Sample Prep v3.6](https://www.illumina.com/content/dam/illumina-marketing/documents/products/RNASeq_v3.6_PE%282%29.pdf)

The published ICE-seq Methods place the Agilent Bioanalyzer DNA 1000 size
and quality check after the amplified 300-bp band was extracted. The private
graph allocates material to that analytical check and follows the retained
library into Genome Analyzer II sequencing. The analytical aliquot volume
and recovery are unspecified.

The study-cited RNA-Seq PE Sample Prep v3.6 guide (§7) uses the PE
adapter mix on dA-tailed cDNA. The Illumina legacy PE DNA ordering table
lists a phosphorylated adapter strand and its partner. Pairing those
orders gives a 13-base stem and a one-base 3′ dT on the other strand.
The workflow now shows the two conditional ligation-ready ends.
The v3.6 guide does not establish the study's exact stock or sealed
junction, so native ligation geometry remains open.

[Illumina v3.6 guide](https://www.illumina.com/content/dam/illumina-marketing/documents/products/RNASeq_v3.6_PE%282%29.pdf) · [Legacy PE adapter and primer orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

Both 300-bp preparations now pass from an excised gel slice through
a separate QIAquick recovery. The defining Supplementary Methods describe
QIAquick before PCR and repeat the same recovery after PCR. The first
eluate feeds PCR. The second feeds library QC and acquisition.

### Checkpoint 4300 source follow-up

The published Methods, “Illumina sequencing,” identify paired acquisition on Genome Analyzer II. The untreated preview now shows the production library separately from the Bioanalyzer aliquot and carries its conditional duplex through the instrument handoff. The exact study adapter and primer assignments remain open.

The published supplementary workup elutes the first gel band with
QIAquick and dries and resuspends it before PCR. After PCR it recovers
and concentrates the amplified cDNA before the second gel, then
refers back to its first gel recovery. The private page follows those
two physical paths and draws the conditional primer contacts from the
band submitted for sequencing.

Published Supplemental Methods, “Preparation of cDNA for RNA-seq,” specifies the Cloned Phu buffer, separately added dNTPs and the 20-cycle PE PCR program. These contribute to the reaction that receives the first 300-bp gel extract. The exact native primer contacts and sample-to-run assignment remain open.

## Archived untreated acquisition

The article and Supplementary Methods describe paired 75-base mates on
Genome Analyzer II and shortening of some lanes after acquisition. The
article names DRA000478. Its original SRA XML identifies the untreated
DRR001622 submission under that accession and labels the sequencing
instrument Genome Analyzer IIx. Both mates contain 76 bases with zero
length variance across 14,461,709 spots. The difference from the paper's
reported 75 bases leaves the programmed cycle mask and precise
run-to-lane crosswalk open. The reported 300-bp library selection and
short mates limit the ability of these deposits to show distal adapter
contacts on the selected library. The historical loading procedure and
native contacts remain open. No reads were sampled.

[Original archive](https://www.ebi.ac.uk/ena/browser/view/DRR001622) ·
[SRA run statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=DRR001622&rettype=full&retmode=xml)

## Standard PE chemistry and the archived runs (2026-12-20)

The two remaining holds concerned the native adapter and PCR primer
orders and the Genome Analyzer II read template. The study names the
standard Illumina PE adapter mix and PCR Primers 1.0 and 2.0 and changes
only the cycle number. Under the 2026-12-20 rule for standard vendor
chemistry, the page draws those components and the PE Read 1 and Read 2
sequencing primers from Illumina's legacy PE oligo table, marked
inferred, with the kit named. The ENA run report for DRA000478 lists 21
paired Genome Analyzer IIx runs (6 CE−, 7 CE+, 8 CE++), each with two
76-base mates. The published 75-nt read length and the 76-base archive
are shown as a source discrepancy. The cycle program and the crosswalk
between six CE− runs and eleven reported lanes remain open. No reads
were sampled.
[ENA DRA000478 run report](https://www.ebi.ac.uk/ena/browser/view/DRA000478)
