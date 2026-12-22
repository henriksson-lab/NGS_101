# Bridge Capture — downstream human DNA library handoff

Adamusová et al., *Bridge Capture Permits Cost-Efficient, Rapid, and Sensitive Molecular Precision Diagnostics*, [J Mol Diagn 28, 53–63 (2026)](https://doi.org/10.1016/j.jmoldx.2025.09.006).

## Library handoff

In the human colorectal biospecimen benchmark, [published Figure 1B and the Results](https://www.jmdjournal.org/article/S1525-1578%2825%2900249-1/pdf) identify the restriction-released monomers as the input to dual-indexing PCR. Rolling-circle amplification first produces a single-stranded concatemer. Restriction cleavage releases the individual copies. Limited-cycle PCR adds platform-compatible adapters and sample indexes to those copies. The indexed libraries are purified and pooled for sequencing. The Methods identify a 0.9× AMPure XP purification for the study libraries and report separate NextSeq 550 and MiSeq run layouts for the interlaboratory comparison.

## Cited patent scope

The paper delegates details to [US11486003B2](https://patents.google.com/patent/US11486003B2/en). Its worked example describes annealing a restriction-site oligonucleotide to the single-stranded concatemer before EcoRI digestion. The example then describes purifying and sequencing the released molecules. The article explicitly places its own limited-cycle adapter/index PCR after digestion. The exact restriction oligo, enzyme and terminal structure in the colorectal study remain unverified, so the example does not supply their study-specific identities.

The published supplements and kit-specific primer sequences remain open. No reads were sampled.

## Probe assembly and circularization

🟢 The published Methods, “Preparation of Bridge Capture Probe Panels,” pre-anneal a left and right target probe to the common bridge before pooling the assembled complexes into the panel. Figure 1A assigns the target-binding, UMI and indexing-primer contact regions to the probes and the restriction-recognition region to the bridge. Figure 1B orders target hybridization, gap filling, ligation and selective digestion of unsuccessful constructs before rolling-circle amplification. The bridge acts as the RCA primer.

🟡 The cited patent’s Figure 2B identifies the two templates for gap filling. The bridge provides the sequence copied at one join, and the endogenous human DNA supplies the intervening target sequence copied at the other. The private workflow shows both copying steps within one gap-fill operation, then seals the joins to create a circle. The study Figure 1 supports this topology. The checked Figure 2B embodiment does not establish exact probe, bridge or gap sequences for the colorectal panel.

The partial workflow uses symbolic sequence roles and leaves PCR geometry unresolved. The article points to Supplemental Table S1 for the 282-probe panel, Table S2 for the expanded panel, and Table S3 for the colorectal sample design. The publisher’s “Supplemental Data” section points back to the defining DOI. The original supplements, matching kit documentation, named oligo identities and complete library/read geometry remain to be checked.

For the human colorectal DNA technology comparison, the published Methods
identify Qubit dsDNA HS quantification after AMPure cleanup and a NextSeq 550
paired-end run with 151 bases per read. The model routes an analytical aliquot
to Qubit and carries the production stock to the selected run. The separate
interlaboratory preparations used MiSeq 2 × 300 bp. Index cycles and primer
contacts remain open.
[Published Methods, Library Preparation and Technology Comparison](https://www.jmdjournal.org/article/S1525-1578%2825%2900249-1/pdf#page=4)

## Components retained in a released monomer

Published Figure 1A distinguishes each probe's indexing-primer
contact region, UMI and target-binding arm. Figure 1B and the
cited patent place the restriction site between repeated copies
of the capture unit. The preview now carries those regions and
both UMI identities through the circle to the inferred
complementary monomer that enters indexing PCR. The bridge-derived
terminal intervals remain symbolic because the kit's cut register,
adapter sequences and occupied primer contacts are unresolved.
The patent's example does not identify the study kit's reagents
or replace the published order of indexing after cleavage.
No reads were sampled.
[Published article, institutional copy](https://www.utupub.fi/server/api/core/bitstreams/6bbeffb8-e775-4846-aad2-c31f903b86d0/content#page=3)
[Cited patent, enzymatic digestion and Figure 2A](https://patents.google.com/patent/US11486003B2/en)

### Panel preparation and archive availability

The published probe-panel Methods describe annealing left and right
probes with the bridge in separate wells, followed by robotic pooling.
The graph now represents the selected probe pair and the other
annealed complexes entering the 282-probe stock before genomic capture.
The Data Availability statement excludes human-specimen raw sequence
from public release. The selected oligo orders and native read layout
remain unresolved. No reads were sampled.
[Published article, Preparation of Bridge Capture Probe Panels and Data Availability](https://www.utupub.fi/server/api/core/bitstreams/6bbeffb8-e775-4846-aad2-c31f903b86d0/content)

### Representative captured codon and readout

Figure 2 reports KRAS p.Gly13Asp in the specimen 1 comparison. Human
RefSeq NM_004985.5 places codon 13 at c.37–39, and ClinVar maps the reported
substitution to c.38G>A. The schematic chooses the coding-oriented GAC
interval for the selected capture strand. Its complementary GTC interval
and the two source probe UMI intervals persist through copying, restriction
release and indexing. This is a representative orientation for the
reported target. The study probe positions and cut register remain open.
[Published article](https://www.jmdjournal.org/article/S1525-1578%2825%2900249-1/pdf) ·
[Human KRAS RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NM_004985.5) ·
[ClinVar 12580](https://www.ncbi.nlm.nih.gov/clinvar/variation/12580/)

The article reports two 151-base NextSeq 550 reads for this technology
comparison. The processing section describes merging the mates before
UMI-based error correction. The exact UMI coverage by each mate and the
index cycle mask are unresolved. The original paper restricts public
sharing of the human-specimen reads. No raw reads were sampled.
[Published technology comparison, bioinformatics and data availability](https://www.jmdjournal.org/article/S1525-1578%2825%2900249-1/pdf)

## Published supplements (2026-12-21)

The version-of-record supplementary files are now cached from the publisher
CDN (`1-s2.0-S1525157825002491-mmc1.pdf`, `-mmc2.docx` to `-mmc4.docx`).
Table S1 and Table S2 list genes and probe counts for the 282- and 887-probe
panels; Table S3 gives the contrived colorectal sample design; mmc1 is a
coverage bar chart. None contains probe, bridge, primer or index sequences,
so the kit oligo orders remain undisclosed proprietary components. The
library ends still depend on the main article's indexing-PCR description.
That article is not cached and its hosts now serve a browser challenge, so
the page stays disabled until the PDF is saved into the source directory.
