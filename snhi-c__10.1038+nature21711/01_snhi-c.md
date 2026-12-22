# snHi-C

## 1. What it is

Flyamer et al.'s single-nucleus Hi-C workflow, designed around whole-genome amplification rather than biotin-junction capture.

## 2. Sources and evidence

- 🟢 Flyamer et al., *Nature* 544, 110–114 (6 April 2017). [Final publisher PDF](https://link.springer.com/content/pdf/10.1038/nature21711.pdf) · [PMC author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5639698/).
- 🟢 The method isolates nuclei before fixation, digests with DpnII, performs proximity ligation without biotin enrichment, and uses phi29 multiple-displacement amplification.
- 🟡 The outer Illumina library shell marks the unresolved VBCF adapter and primer positions.
- 🟢 The Supplementary Information (`nature21711_supp_NIHMS852755-supplement-supp_info.pdf.txt`)
  says the embryonic/zygote branch sends sonicated MDA DNA to a sequencing service
  for library preparation without naming its adapter or PCR oligos. Its separate
  MEL branch describes an indexed Illumina adapter, end repair, dA attachment and
  an Illumina 2007 protocol. The single-nucleus K562 branch refers back to the
  mouse sequencing preparation.

## 3. Distinguishing chemistry

There is no biotin fill or streptavidin bottleneck. The whole single-nucleus ligation mixture enters MDA, with purification after amplification. The schematic keeps contact formation and the later sequencing-library conversion as separate transformations.

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC5639698 JATS title/abstract; original NIHMS852755 supp_info PDF text18–68.

Selected isolated-pronucleus branch; separated whole-zygote branch. Added decrosslinking condition within MDA workflow without inventing internal order, post-MDA cleanup, sonication, second cleanup and paired 125-base reads. Library boundary names VBCF preparation and 300–1300 bp selection; withdrew unverified absence claims.

Deferred: Cited GenomiPhi method31, manufacturer manual and VBCF detailed preparation; exact adapter assignment. This is a capped check, not a full source audit or confirmation of missing information.

## GenomiPhi and the sequencing-service input

The published mouse workflow lists GenomiPhi V2 and Single Cell GenomiPhi as alternatives. The selected view follows the V2 option, whose product guide establishes random-hexamer priming and strand-displacement copying. A contact-bearing daughter represents one class within the amplified mixture. After cleanup and NanoDrop measurement, the source sends 1 µg of DNA, or the whole yield if lower, to sonication. The subsequent cleanup supplies fragmented MDA DNA to VBCF. Exact amplified topologies, fragment ends and the provider’s adapter and PCR molecules remain unresolved. [Flyamer et al.](https://doi.org/10.1038/nature21711), [cited GenomiPhi V2 method](https://doi.org/10.2144/000112755), [GenomiPhi V2 manual](https://cdn.cytivalifesciences.com/api/public/content/digi-14718-original)

The cited Kumar paper’s *Single-cell WGA* section specifies amplification at 30°C for 4 h and enzyme inactivation at 65°C for 10 min. The Flyamer supplement adds 65°C overnight decrosslinking for 14–16 h. The oocyte/zygote Methods do not state at which point of the kit workflow it is inserted; the separate MEL-cell branch incubates sorted nuclei in GenomiPhi sample buffer at 65°C overnight before amplification (Supplementary Information, MEL single-cell Hi-C). The model therefore attaches the decrosslinking to the MDA step without ordering it internally. The Kumar procedure starts with intact HUVECs in sample buffer. Its cell lysis and neutralization details do not define the treatment of preprocessed mouse nuclei. [Cited GenomiPhi V2 method, p. 880](https://www.tandfonline.com/doi/pdf/10.2144/000112755#page=2)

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

For a facility lookup, use the accession and original mate-file stem
together. The GEO title starts with `178`, while the processed contact
files attached to the same accession start with `154` after the accession.
Neither number is a verified Forskalle work-order identifier.
[GEO sample GSM2110049](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2110049)

ENA independently links the nominal 250-base spot to this run and
records the two application read starts at bases 1 and 126. The layout
documents the deposited paired record. Index cycles and any processing
before deposition remain open.
[ENA run record](https://www.ebi.ac.uk/ena/browser/api/xml/SRR3344116)

The two `Original` file entries have the shared stem
`34957_GTGAAA_C89J6ANXX_7_20160105B_20160105.bam`, followed by
`.side1.fastq.gz` and `.side2.fastq.gz`. VBCF’s February 2016 workflow
describes storing index information in BAM and splitting multiplexed
lanes by sample index. This supports `GTGAAA` as the likely sample index
label. The filenames leave its biochemical origin, strand orientation
and instrument cycles open. Illumina 15023092 Rev. B lists `GTGAAA` for
AR019. NEB’s later combined multiplex-oligo manual also lists it for
Index 19 in Set 2. Neither establishes the actual VBCF oligo stock.
[Original SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR3344116&rettype=full&retmode=xml)
· [VBCF sequencing and data management](https://web.archive.org/web/20160210222104id_/http://www.vbcf.ac.at:80/facilities/next-generation-sequencing/)
· [Illumina AR019 comparator](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqchip/truseq-chip-sample-prep-guide-15023092-b.pdf#page=39)
· [NEB Set 2 comparator](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7500.pdf?hash=DA80FEE9917B41B5601425B44E60250F&rev=85c8e2b347844ca58281c17372fdcec4)

The original FASTQ names for another untreated mouse pronucleus,
GSM2110050/SRR3344117, carry the stem
`34955_GATCAG_C89J6ANXX_7_20160105B_20160105.bam`. The common flow-cell,
lane and date fields and the distinct six-base labels corroborate the
demultiplexing interpretation. The records still leave the stock, the
physical index register and the read cycles open. No FASTQ was sampled.
[Same-lane NCBI SRA package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=2415776&retmode=xml)

### Pronucleus production and the VBCF boundary

The mouse methods stop fixation by washing the isolated pronucleus
through complete M2 before the first lysis-buffer transfer. The diagram
passes that washed pronucleus into permeabilization.

The final Figure 1a shows isolated pronuclei entering fixation before lysis, digestion, proximity ligation and whole-genome amplification. FACS is shown on the cell-culture branch. The detailed published mouse supplement adds the SDS treatment, DpnII wash, PBS and ligation-buffer transfers, and cleanup and shearing of the MDA products. Two reactive DpnII overhangs form one GATC sequence at a compatible contact. A representative sonicated duplex retains that copied junction and carries unknown shearing boundaries. The GenomiPhi V2 option shown applies to the published branch. Both GenomiPhi kits are listed in the matched sample metadata and its individual kit assignment remains open. [Final Figure 1a, p. 111](https://link.springer.com/content/pdf/10.1038/nature21711.pdf#page=2) · [Published Supplementary Methods, pp. 1–2](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fnature21711/MediaObjects/41586_2017_BFnature21711_MOESM109_ESM.pdf)

The published supplement reports the 300–1300 bp interval within library preparation and 10–24 nuclei per sequencing lane. The graph treats the interval as part of the VBCF workup. The facility’s named NEB reagent supplier and HiSeq instrument leave exact molecular ends, primer contacts, the library’s index geometry, and the medium and timing of selection open. Figure 1a compresses this handoff into a transition from whole-genome amplification to sequencing. The native historical work order or procedure remains unresolved. [Published Supplementary Methods, p. 2](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fnature21711/MediaObjects/41586_2017_BFnature21711_MOESM109_ESM.pdf) · [Matched pronucleus preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2110049)

The pool goes to the HiSeq 2500 v4 with the representative contact fragment
intact. The Read processing section describes iterative mapping and a
position-based duplicate filter for independently amplified products that
can share a contact junction but begin at different positions. These are
downstream processing steps. The assigned acquisition is 125 bases per mate.
[Published Supplementary Methods, Read processing](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fnature21711/MediaObjects/41586_2017_BFnature21711_MOESM109_ESM.pdf)

### Archived VBCF Solexa preparation

In February 2016, VBCF’s own protocols page linked Czepe’s nine-page
*Sample Preparation for Sequencing* under “Sample Preparation for
Solexa Sequencing”. The 2012 guide specifies end repair, dA-tailing,
adapter oligomix ligation, gel selection after ligation, and PCR enrichment.
This provides a facility-specific comparison for the “standard DNA sample
preparation protocol for Solexa platforms” named by GSM2110049. It leaves
the specimen’s work order, kit or oligo orders and the
applicability of its gel-selection sequence to the reported 300–1300 bp
Flyamer workup unassigned. The 2016 facility page identifies Forskalle as
the service request system. A recovered 2014 introduction shows that
facility-prepared samples defaulted to `Default:TrueSeq (our adaptors)`,
with barcodes assigned by the facility. The slides distinguish that label
from an Illumina TruSeq option shown for user-prepared libraries. The
default leaves the Flyamer specimen’s selected order and oligo sequences
open. Forskalle separately generates a specimen-linked Request Report PDF.
The useful target is the report or barcode-set record matched to
GSM2110049 / SRR3344116 and its original numbered filename stem. The
current portal does not identify a public specimen-specific document.
[VBCF February 2016 NGS protocols page](https://web.archive.org/web/20160210222104id_/http://www.vbcf.ac.at:80/facilities/next-generation-sequencing/) ·
[Czepe, CSF 2012, pp. 1–7](https://web.archive.org/web/20170806122522id_/http://www.vbcf.ac.at/fileadmin/user_upload/NGS/Protocols/Sample_Preparation_for_Sequencing.pdf) ·
[Ekker, Forskalle Request Management, 11 September 2014, pp. 6–7 and 9–11](https://web.archive.org/web/20170806143730id_/http://www.vbcf.ac.at/fileadmin/user_upload/NGS/csf.ngs.forskalle.presentation.pdf)

## Inferred TruSeq library ends — 2026-12-20

Under the project decision that standard Illumina adapters and primers need no exact
study revision, the pronucleus library is drawn with 🟡 inferred standard TruSeq
single-index arms:

- 🟢 Flyamer et al. Supplementary Methods submit purified sonicated MDA DNA to the VBCF
  NGS Unit for library preparation with 300–1300 bp selection. GSM2110049 names a VBCF
  Solexa preparation with NEB reagents. The archived Forskalle request guide (2014) gives
  the facility default as “Default:TrueSeq (our adaptors)” with 48 TruSeq barcodes; the
  archived VBCF guide lists end repair, dA tailing, adapter ligation, gel selection and
  PCR enrichment by role.
- 🟡 The selected run's filename label `{{= snhic.ARCHIVE_SAMPLE_INDEX_LABEL }}` equals the
  six-base index word of TruSeq LT Adapter Index 19, and the same-lane label
  `{{= snhic.LANE_PEER_SAMPLE_INDEX_LABEL }}` equals TruSeq Index 9 (Illumina Adapter
  Sequences 1000000002694 v00). This supports the facility default TruSeq adapters but
  is a filename observation, so the i7 stays a
  {{= snhic.INDEX_PLACEHOLDER_NT }}-position placeholder with an `unknown` feature.
- 🟡 Final library: `{{= illumina.TRUSEQ_P5_FULL }}` + contact + dA +
  `{{= illumina.CANONICAL_ARM_READ2 }}` + i7 + `{{= illumina.P7_RC }}`. TruSeq Read 1,
  Index 1 and Read 2 contacts land on it; index acquisition is declared unassigned.

The facility reactions remain one source-limited step (no study-specific end repair,
ligation or PCR record), so no PCR geometry is modelled. No published discrepancy
surfaced. Still open: the VBCF Request Report or Barcode Sets record for this specimen,
the adapter lot, the full index interval (TruSeq LT Index 19 carries two further bases
before P7) and the executed index cycles.
