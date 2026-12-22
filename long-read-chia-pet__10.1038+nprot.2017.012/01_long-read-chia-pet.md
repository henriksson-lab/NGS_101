# Long-read ChIA-PET

## 1. What it is

Long-read ChIA-PET enriches chromatin contacts associated with a chosen protein, joins paired genomic fragments through a bridge linker, and converts the products into longer paired-end tags.

## 2. Authoritative source

🟢 Li et al., *Long-read ChIA-PET for base-pair-resolution mapping of haplotype-specific chromatin interactions*, Nature Protocols (2017), DOI `10.1038/nprot.2017.012`.

The PMC full text, including the oligo list and stepwise procedure, was read.

## 3. Construct-changing operations

1. 🟢 Dual-cross-linked, sonicated chromatin is immunoprecipitated for the target protein.
2. 🟢 Fragment ends are repaired and dA-tailed.
3. 🟢 Bridge linker-F is `/5Phos/CGCGATATC/iBIOdT/TATCTGACT`; bridge linker-R is
   `/5Phos/GTCAGATAAGATATCGCGT`. Their 18-bp core leaves a 3′ T at each end.
4. 🟢 One linker bridges two dA-tailed chromatin fragments in a single ligation reaction.
5. 🟢 Nextera Tn5 tagmentation runs for 5 min at 55 °C.
6. 🟢 Streptavidin captures tagmented fragments retaining the internal biotin linker;
   on-bead indexed PCR uses no more than 13 cycles.

🟢 The amplification table names Nextera NPM, PPC and separate i7 and i5 index primers, but does not identify the index wells used for each library or print those ordered primer oligos. The canonical Nextera end structure in the schematic is supported by the named kit; a particular sample's index bases remain unspecified. 🟡 The i7 and i5 primers are drawn from the Nextera Index Kit formulas in Illumina Adapter Sequences (1000000002694 v00): `CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGG` and `AATGATACGGCGACCACCGAGATCTACAC[i5]TCGTCGGCAGCGTC`, with 8-base N7xx/N5xx indexes (inferred from the named FC-121-1031 kit under the 2026-12-20 standard-chemistry rule). Li et al. do not report which index pair each library used. Illumina names PPC but does not publish its oligo sequences.

Step 67 calls both the i7 and i5 entries “Index 1 primer.” The Illumina guide assigns Index 1 to i7 and Index 2 to i5, with the two primer stocks separate from NPM and PPC. The diagram uses the i7 and i5 roles printed in the protocol. The actual index kit and selected members remain open. [Illumina Nextera DNA 15027987 v01, pp. 13–14 and 25](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nexteradna/nextera-dna-library-prep-reference-guide-15027987-01.pdf)

## 4. Final library and reads

The final library has canonical Nextera sequencing ends around `genomic tag — bridge —
genomic tag`. Paired 150- or 250-base reads approach the bridge from the outer Tn5 ends.
The paper accepts either bridge orientation in a read, trims it, and maps the two flanking
genomic tags as the contact pair.

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC5537732 JATS88–92,120,222,714.

Added crosslink reversal/DNA release before tagmentation. Exact bridge bases and internal biotin position agree with original. Candidate Tn5 products now unresolved rather than presumed discarded. Qualified contact inference and recorded alternative paired 150/250-base reads.

Deferred: Detailed source steps outside inspected passages; exact selected sequencing/index mask; fuller library states and tagmentation products. This is a capped check, not a full source audit or confirmation of missing information.

## Batch02 native-graph migration (2026-10-18)

The generic Nextera constructor is removed. A locally declared conditional reference uses canonical sequence constants only for the source-named FC-121-1031 Nextera DNA kit; the index primers use the Illumina Adapter Sequences formulas with 8-base indexes; the per-library index pair is not reported and PPC sequences are not published by Illumina. These inferred segments, the final caption and the page caveat distinguish that reference from a reconstructed historical kit lot. Biological2×150/2×250 source alternatives remain separate from unassigned index acquisition.

Independent chromatin loci now occupy separate rows until true bridge ligation. Actual source dA-prepared fragment ends accompany the known double-ended bridge geometry. Crosslink reversal remains before tagmentation. Actual tagged/captured contact precursors, with unresolved gap/strand geometry, feed PCR; the expected final indexed duplex is not used as template. Source PPC cocktail, initial72°C3min fill/copy phase and the generally≤13cycle ceiling are explicit. Native source Zymo post-Tn5 recovery, Ampure post-PCR cleanup and300–600bp BluePippin selection are now explicit. Capture washes physically separate supernatants of unassigned composition. Tn5 product classes remain unresolved.

One original was read: published PMC5537732 JATS identity/overview92, source kit/linker reagents190/222, and procedural49–72 (55°C5min Tn5, Zymo recovery, M280 blocking/capture, PPC/i5/i7 PCR setup, initial extension, cleanups and sequencing). Mandatory bundle scraper hits were followed into the published source; no predecessor or newer kit revision was substituted. Full first-cycle copying/gap geometry, kit/index member/width and exact index acquisition remain deferred. This capped pass does not accept source absence or full molecular validation.

### Initial on-bead fill-in and native PCR template

🟡 The published steps 67–68 and the [Nextera DNA reference guide 15027987-01](https://assets.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nexteradna/nextera-dna-library-prep-reference-guide-15027987-01.pdf)
establish the initial 72 °C hold in the assembled PCR. The schematic
illustrates one eligible bridge-containing fragment with the two
[Illumina Nextera transferred-arm sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm).
The opposed 3′ ends are recessed after tagmentation. The fill-in view copies
across the exposed genomic ends and the opposite transferred adapters to
provide both shared S5 and S7 primer-binding sites. The paired inward
geometry is checked on this precursor before the sample-index tails are
added. The drawing omits nontransferred strand partners and shows a standard
Nextera-compatible product class. Illumina does not publish the PPC oligo
sequences, and Li et al. do not report the index pair used per library.

### Bridge capture washes and PCR allocation

Published steps 64–67 separate the initial capture supernatant, five
SSC/SDS washes, and two Binding & Washing buffer washes before the
beads are resuspended in water. The schematic now carries the selected
bead fraction through both wash stages into a representative 10 µL
aliquot for PCR. The source distributes the suspension across three
PCR reactions. The other two aliquots remain visible outside the
one-reaction view. The compositions of the separated fractions remain
unassigned.
[Published protocol, steps 64–67](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/)

### Final library checks

Procedure step 71 of the [cited original long-read ChIA-PET protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/) places high-sensitivity Bioanalyzer and Qubit checks after BluePippin selection. Step 72 then uses paired-end MiSeq sequencing for a library check and gives alternatives for deeper sequencing. The schematic separates the analytical allocations from the retained production material. [ChIA-Drop Supplementary Methods, p. 6](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-019-0949-1/MediaObjects/41586_2019_949_MOESM1_ESM.pdf) cites this protocol for the RNAPII ChIA-PET comparator and separately reports its MiSeq read layout.

## Tagmentation size check before bridge capture

Step 56 of the cited published procedure (PMC5537732, JATS line 633)
takes 1 µl from the tagmented DNA column eluate for a High Sensitivity
Bioanalyzer size check. The graph now routes that analytical aliquot
to QC and continues with the remaining DNA for capture of the
biotinylated bridge. This is separate from the final library checks
after size selection.
[Cited long-read ChIA-PET protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/)

### Two ChIP eluates before crosslink reversal

Steps 39–42 recover two supernatants from the same proximity-ligation
beads. The first is collected after incubation in ChIP Elution Buffer.
The second is collected after washing those beads in Buffer EB. Both
eluates are combined before Proteinase K treatment and crosslink reversal.
The schematic tracks the initial discarded ligation liquid separately
and leaves the final bead residue outside the transferred eluate.
[Defining protocol, Steps 39–42](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/)

The three parallel PCR products are pooled before AMPure XP cleanup, as specified by Box 3. The displayed S5/S7 PCR contact represents one reaction before that pool. [Procedure steps 67–69 and Box 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/)

## Parallel library PCRs

Steps 66–69 divide the recovered bead suspension among three PCR tubes.
Each tube follows the same inferred fill-in and indexing model. Box 3,
step 2 combines all three products before bead cleanup. The pool in the
schematic takes the products of those reactions directly.
[Defining procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/)

### Bridge-junction seals

The repaired DNA is drawn as two separate blunt duplexes. Procedure
steps 31–38 support end repair, addition of 3′ dA, and joining through
the dT-tipped bridge. The dA stays with the genomic strand that supplied
it, and the dT stays with its bridge strand. Each strand's drawing marks
the covalent seal where the genomic and bridge backbones meet.
