# snHi-C

## 1. What it is

Flyamer et al.'s single-nucleus Hi-C workflow, designed around whole-genome amplification rather than biotin-junction capture.

## 2. Sources and evidence

- 🟢 Flyamer et al., *Nature* 2017, DOI [10.1038/nature21711](https://doi.org/10.1038/nature21711); author manuscript is available as [PMC5639698](https://pmc.ncbi.nlm.nih.gov/articles/PMC5639698/).
- 🟢 The method isolates nuclei before fixation, digests with DpnII, performs proximity ligation without biotin enrichment, and uses phi29 multiple-displacement amplification.
- 🟡 The outer Illumina library shell marks the unresolved VBCF adapter and primer positions.
- 🟢 The Supplementary Information (`nature21711_supp_NIHMS852755-supplement-supp_info.pdf.txt`)
  says the embryonic/zygote branch sends sonicated MDA DNA to a sequencing service
  for library preparation without naming its adapter or PCR oligos. Its separate
  MEL branch describes an indexed Illumina adapter, end repair, dA attachment and
  an Illumina 2007 protocol. The single-nucleus K562 branch refers back to the
  mouse sequencing preparation.

## 3. Distinguishing chemistry

There is no biotin fill or streptavidin bottleneck. All purified ligation products enter MDA, so the schematic keeps contact formation and the later sequencing-library conversion as separate transformations.

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC5639698 JATS title/abstract; original NIHMS852755 supp_info PDF text18–68.

Selected isolated-pronucleus branch; separated whole-zygote branch. Added decrosslinking condition within MDA workflow without inventing internal order, post-MDA cleanup, sonication, second cleanup and paired 125-base reads. Library boundary names VBCF preparation and 300–1300 bp selection; withdrew unverified absence claims.

Deferred: Cited GenomiPhi method31, manufacturer manual and VBCF detailed preparation; exact adapter assignment. This is a capped check, not a full source audit or confirmation of missing information.

## GenomiPhi and the sequencing-service input

The published mouse workflow lists GenomiPhi V2 and Single Cell GenomiPhi as alternatives. The selected view follows the V2 option, whose product guide establishes random-hexamer priming and strand-displacement copying. A contact-bearing daughter represents one class within the amplified mixture. After cleanup and NanoDrop measurement, the source sends 1 µg of DNA, or the whole yield if lower, to sonication. The subsequent cleanup supplies fragmented MDA DNA to VBCF. Exact amplified topologies, fragment ends and the provider’s adapter and PCR molecules remain unresolved. [Flyamer et al.](https://doi.org/10.1038/nature21711), [cited GenomiPhi V2 method](https://doi.org/10.2144/000112755), [GenomiPhi V2 manual](https://cdn.cytivalifesciences.com/api/public/content/digi-14718-original)

The cited Kumar paper’s *Single-cell WGA* section specifies amplification at 30°C for 4 h and enzyme inactivation at 65°C for 10 min. The Flyamer supplement adds 65°C overnight decrosslinking for 14–16 h and leaves its placement within that workflow unresolved. The Kumar procedure starts with intact HUVECs in sample buffer. Its cell lysis and neutralization details do not define the treatment of preprocessed mouse nuclei. [Cited GenomiPhi V2 method, p. 880](https://www.tandfonline.com/doi/pdf/10.2144/000112755#page=2)

## Sequencing-library source follow-up

The known DpnII cut and junction contribute a four-base GATC sequence. The unresolved step is the mouse VBCF preparation after sonication and cleanup. Supplementary Methods identifies the 300–1300 bp selection and paired 125-base HiSeq 2500 v4 sequencing. It gives no applicable manual identifier for the service preparation. The VBCF March 2019 service guide lists multiple DNA preparation offerings and does not identify the earlier Flyamer project’s kit or oligos. The project’s historical work order, preparation protocol or kit identifier remains an open source target. Reads from the published GSE80006 deposit were not sampled while this source dependency remains open. [Published supplementary methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5639698/#SD1) · [VBCF March 2019 DNA service guide](https://www.viennabiocenter.org/fileadmin/user_upload/VBCF/NGS/Downloads/LibPreps2019.pdf#page=1)

The published supplement identifies a distinct VBCF submission after post-sonication cleanup. The graph exposes that physical handoff and names the 300–1300 bp selection as a condition of the submitted preparation. The VBCF molecular conversion and timing of selection within it remain unresolved. [Published Supplementary Methods, mouse oocytes and zygotes](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fnature21711/MediaObjects/41586_2017_BFnature21711_MOESM109_ESM.pdf)

The original GEO record for mouse zygote pronucleus GSM2110049
identifies the sequencing facility's preparation as its standard Solexa DNA
workflow using NEB reagents. The GSE80006 SOFT metadata archive supplies
the original extraction description. The exact kit, physical adapter and
PCR stocks, and timing of size selection remain open. No reads were sampled.

[Flyamer et al. sample GSM2110049](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2110049)

### Matched archived pronucleus read layout

The original GSE80006 family metadata links mouse pronucleus GSM2110049
to experiment SRX1685392. ENA identifies SRR3344116 as its paired
HiSeq 2500 run. The SRA record gives the same count of 11,648,948 for
both application reads with mean 125 bases and standard deviation zero
for each. This corroborates the matched sample’s two deposited mate
lengths separately from the reported run recipe. Native index
acquisition and sequencing-primer placement remain open.
No read sequences were sampled. [SRR3344116](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR3344116&rettype=full&retmode=xml)
