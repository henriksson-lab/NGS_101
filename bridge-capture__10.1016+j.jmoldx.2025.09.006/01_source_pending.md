# Bridge Capture — downstream human DNA library handoff

Adamusová et al., *Bridge Capture Permits Cost-Efficient, Rapid, and Sensitive Molecular Precision Diagnostics*, [J Mol Diagn 28, 53–63 (2026)](https://doi.org/10.1016/j.jmoldx.2025.09.006).

## Library handoff

In the human colorectal biospecimen benchmark, [published Figure 1B and the Results](https://www.jmdjournal.org/article/S1525-1578%2825%2900249-1/pdf) identify the restriction-released monomers as the input to dual-indexing PCR. Rolling-circle amplification first produces a single-stranded concatemer. Restriction cleavage releases the individual copies. Limited-cycle PCR adds platform-compatible adapters and sample indexes to those copies. The indexed libraries are purified and pooled for sequencing. The Methods identify a 0.9× AMPure XP purification for the study libraries and report separate NextSeq 550 and MiSeq run layouts for the interlaboratory comparison.

## Cited patent scope

The paper delegates details to [US11486003B2](https://patents.google.com/patent/US11486003B2/en). Its worked example describes annealing a restriction-site oligonucleotide to the single-stranded concatemer before EcoRI digestion. The example then describes purifying and sequencing the released molecules. The article explicitly places its own limited-cycle adapter/index PCR after digestion. The exact restriction oligo, enzyme and terminal structure in the colorectal study remain unverified, so the example does not supply their study-specific identities.

The published supplements and kit-specific primer sequences remain open. No reads were sampled.
