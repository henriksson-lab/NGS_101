# DREAM

Jelinek et al. (2012), *Conserved DNA methylation patterns in healthy blood cells and extensive changes in leukemia measured by a new quantitative technique*. [Defining article](https://doi.org/10.4161/epi.22552)

## Representative restriction-end chemistry

The publisher’s Figure 1A and DREAM Methods establish sequential digestion in one preparation. SmaI cuts the selected unmethylated `CCCGGG` sites to leave blunt `GGG`-starting ends. XmaI then cuts remaining susceptible sites, including methylated sites, to leave 5′ `CCGG` overhangs. The private preview draws both selected cut-end classes together. Uncut material, random breaks and incomplete conversion are outside the representative drawings.

Following column cleanup, Klenow exo− fills XmaI recesses and adds a 3′ dA tail to both fragment classes. The preview places the dA on the opposite strand at the displayed left-facing fragment end. The `GGG` and `CCGGG` read signatures arise from the different cleavage positions.

## Library handoff

The Methods describe Illumina paired-end or barcoded TruSeq adapters, gel separation into two size fractions, separate PCR and AMPure cleanup. They report paired-end 36-nt sequencing on Genome Analyzer II or HiSeq 2000. The private model carries both dA-tailed classes into a conditional paired-end adapter ligation.

Quail et al. 2008 is the specified source for the Illumina paired-end oligos. Its main text was checked for the PCR context. Figure 1 and Supplementary Protocols 2 and 4 establish the dA/dT cohesive-end class. The supplement does not print the complete paired-end ordering strands, and the study-specific adapter choice remains open. [Published supplementary protocols](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/sanger_improvements_suppl.pdf) A local copy of the published PMC article (epi.22552_PMC3528692.html) was added on 2026-12-21. The published supplementary PDF epi-7-1368-s02 remains behind the PMC download gate; the main text cites it for read counts (Table S1), cloning QC (Table S2), the methylation-standard PCR products (Table S3) and coverage figures, not for adapters or primers. [Cited Quail paper](https://doi.org/10.1038/nmeth.1270)

Recovered gel eluates now enter separate source-described amplification and AMPure recovery steps. The two sequencing endpoints retain the published paired 36-base readout, while exact adapter assignment, PCR occupancy, and the platform used for each specific eluate remain open. [Jelinek et al. Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3528692/)

The [version-of-record Methods, p. 1376](https://www.tandfonline.com/doi/pdf/10.4161/epi.22552?needAccess=true#page=10) identify NEB buffer #2 for fill-in and dA tailing and Rapid T4 DNA ligase (Enzymatics) for adapter ligation. The paper permits either the cited Illumina paired-end adapters or barcoded TruSeq adapters. The historical paired-end adapter view represents the cited option. The study's selected adapter stock and exact occupied PCR contacts remain open.

## Reported read settings and matched healthy-donor deposit

The article Methods give paired 36-base sequencing. GSM979024 identifies
healthy adult white blood cells, replicate NWBC1r1, on Genome Analyzer II.
Its experiment SRX172501 declares a single forward application read. The
four matching runs SRR530710–SRR530713 each archive one fixed 50-base read
per spot. The sample protocol repeats both allowed adapter choices and
the two gel sizes without assigning a particular adapter or size
fraction to the archived runs. The preview retains that distinction.
The discrepancy leaves the physical run mask and library primer
geometry open. No reads were sampled.
[Published DREAM Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3528692/) · [Selected GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM979024) · [Matched experiment SRX172501](https://www.ncbi.nlm.nih.gov/sra/SRX172501)

## Adapter contact and archive layout

The private end geometry checks the conditional adapter's terminal dT
against the actual dA in each prepared restriction-fragment class.
The SmaI- and XmaI-derived molecules stay separate. The cited paired-end
guide states that its library design supports single- or paired-end
acquisition. Thus the archived single reads alone leave the original
adapter stock and assignment to a gel fraction open.
[Original DREAM Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3528692/)
[Quail et al., Supplementary Protocols 2 and 4](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/sanger_improvements_suppl.pdf#page=4)

## Library oligos drawn from the cited paired-end design (2026-12-21)

🟡 The DREAM Methods ligate "Illumina paired end" adapters (reference 41,
Quail et al. 2008) or barcoded TruSeq adapters and amplify each gel
eluate with "Illumina paired end PCR primers" (reference 41). The study
does not modify these kit oligos. Under the 2026-12-20
standard-vendor-chemistry rule, the schematic draws the cited paired-end
option, marked inferred, from Illumina Adapter Sequences (obsolete Paired
End DNA oligos): the PE adapter duplex with its 3′ dT, PE PCR Primers 1.0
and 2.0, and PE Read 1 and Read 2 sequencing primers.

Computed from the model: Read 1 begins at the restriction end, with
{{= chem.SMAI.right_top.removesuffix('N') }} after a SmaI cut and
{{= chem.XMAI.right_top.removesuffix('N') }} after XmaI cutting and
fill-in. The barcoded TruSeq alternative has the same dA/dT ligation and
the same Read 1 entry, so the read signatures do not depend on the choice.
The adapter stock used for each sample remains unrecorded, and the
healthy-donor archive (single 50-base reads) differs from the published
paired 36-base acquisition, as noted above.
