# Original SCOPE-Seq (2018)

[Published defining article](https://doi.org/10.1186/s13059-018-1607-x).

🟢 Three originals: published PMC6305572 main39–61; AdditionalFile1 DOCX SupplementaryMethods bead-production/bead-free libraries/cellular libraries/optical decoding; AdditionalFile4 XLSX TableS2 whole modified oligos. Mandatory scraper25candidates/one extracted representation. No additional original may be opened in this cap. Original SCOPE2018 is kept separate from SCOPE2: it requires distinct optical/sequence barcodes and a separately sequenced bead-free lookup library, which the main explicitly discusses changing in future work. No complete source/absence audit.

## Source-positive preparation boundary

Approximately700,000 commercial ChemGenes“Drop-Seq”beads are distributed across64wells. Before each of two optical-ligation rounds, sonicate5min and incubate4°C12h; collect the detached bead-free DNA supernatant to a separate plate and wash beads. Ligate a selected combination from six5′-phosphorylated optical barcode oligos in each round using Rnl1/ATP/PEG24h. SDS/EDTA stop, pool/wash and repeat with the other six optical oligos. Bead-associated capture sites and detached DNA are physical stocks; lookup data are a later computational association, not a new biological analyte.

For each of128 bead-free samples, select5µl with10µl1µM NexterapolyA primer/NEBuffer2,95°C2min/cool; add2µl10mMdNTP andKlenow, room temperature15min/37°C1h/75°C20min. Select4µl into indexedP7/universalP5/KAPA PCR14cycles; select5µl per reaction for pooling. Preserve untransferred DNA/reaction stocks. SPRI2:1,10%PAGE~180bp, BioanalyzerQC;40%PhiX is a physical DNA-library contribution before NextSeq500R1:26/I1:8 custom-read1 sequencing. It is not merely a loading-buffer condition.

Single-cell branch: live image trapped U87/3T3 cells in microwells before loading prepared dual-barcoded beads. Oil-isolatedTCL/mercaptoethanol lysis50°C20min/25°C90min RNA capture, then wash/unseal. MaximaH-minus RT/dNTP/TSO25°C30min/42°C90min. Add twelve unlabeled OBO-complement oligos, then ExoI37°C45min and TE/NaOH washes. Twelve reversibleCy5-probe hybridization/NaOH-stripping cycles decode optical identities on-chip. This does not physically discard computationally unlinked cells.

Cut device into10regions and extract beads by ethanol/vortex/sonication/centrifugation, keeping regions separate. Wash beads, split each region into two50µlPCRs with SMRTpcr/KAPA; source12cycle programme. Pool each region's products/SPRI0.6:1; select0.6ng per NexteraFC-131-1024 tagmentation, use region-specifici7 and source universalP5 instead ofi5 primer. Two SPRI rounds0.6:1 then1:1; physical qualified-library pooling plus20%PhiX. NextSeq500R1:21/R2:66/I1:8 with customRead1. Do not import a modern Nextera/Drop-seq/SCOPE2 recipe, hidden barcode placement or TSO body from names alone.

## Modified oligo inventory and limits

All12OBOs have source prefix `/5Phos/TTTTTTUTTTT/iSp18/`, an18nt optical code, then `/3ddC/`. Retain literalU, the internal non-nucleotideSp18 spacer, and the additional terminal modified C; do not concatenate the spacer as DNA letters or drop ddC to satisfy a parser. Cy5 decoding probes are optical reagents, distinct from unlabeled protection oligos and sequencer primers.

The actual TableS2 also supplies128 lookupP7 primers, NexterapolyA, universalP5 with terminal `T*A*C`, customRead1, andSMRTpcr. Whole source inventories can be checked without pretending all protected/ligated/captured products are assembled. Exact historical bead-bound capture sequence, TSO chemistry, region-index choices, full junctions and read primer landing remain unassembled. The article gives a12nt bead-identifying sequence barcode; other identifier lengths must not be inferred solely from read counts. Label these as model limits, not confirmed publication absence.

## Private implementation scope

The private graph represents the64-well factory as a batch of separate compartments, not a single ligation mixture. One lookup well and one RNA region are detailed; the other127lookup and9region preparations remain explicitly source-qualified compound branches derived from their actual physical inputs. Detached DNA is pooled only after indexedPCR. Unlabeled protection oligo wholebodies remain unassigned; the exact Cy5 probe18mers are not silently substituted.

The model keeps Sp18 as a non-nucleotide part between DNA components and retains the additional terminal ddC. Whole OBO ordering1: {{= chem.OpticalOligo(chem.CODES[0]).ordering }}; nucleotide count excludingSp18: {{= chem.OpticalOligo(chem.CODES[0]).nucleotide_count }}. This inventory does not claim the complete backbone/ligated-product structure.

Selected source primers: universalP5 {{= chem.UNIVERSAL_RAW }}; NexterapolyA {{= chem.NEXTERAPOLYA }}; lookupP7primer1 {{= chem.LOOKUP_P7 }}; SMRTpcr {{= chem.SMRT }}; customRead1 {{= chem.READ1 }}. Exact read landing remains unassembled.

## Split-pool review

The Supplementary Methods describe collecting bead-free DNA before each round
of optical tagging and pooling the bead fractions after each round. The graph
now uses a physical pool for those bead fractions, separate from the lookup
DNA that stays in individual wells through indexed PCR. This change leaves
the bead-bound junction, the cDNA primer sites and the historical tagmentation
and index primer geometry open.

## Regional tagmentation and indexing handoff

The original Supplementary Methods, “Cellular RNA-seq library preparation,”
names Nextera XT FC-131-1024, a selected 0.6 ng cDNA aliquot, a region-specific
i7 primer and a universal P5 primer in place of i5. Table S2 supplies the
universal P5 order, with the terminal phosphorothioate bonds.

The period Nextera XT reference guide identifies the loaded Amplicon
Tagment Mix, the neutralization before PCR, and the PCR master mix
as distinct reagent roles. The private model now follows those phases
for the selected region, using the original SCOPE-Seq primer
substitution and post-PCR workup. The guide supports an inferred
handoff. Its stock volumes, cycling parameters and default i5 primer do
not determine the study-specific recipe. Exact occupied contacts, the i7
member and whole library geometry remain open. No reads were sampled.
[Illumina Nextera XT Reference Guide, 15031942 v03, pp. 5–8 and 23](https://genome.med.harvard.edu/documents/libraryPrep/IlluminaNexteraXTProtocol.pdf)

## Primer orientation in the bead-free lookup

Fig. 1b shows the PCR handle, cell barcode, UMI and oligo(dT) in that order. The model preserves that arrangement and uses the same cell-barcode and UMI feature identities in the lookup and bead-bound cDNA views. The lookup well's PCR index and the bead's fluorescence-decoded optical tags have separate roles. The UMI width remains unassigned.

Additional file 1 describes the NexterapolyA-primed Klenow extension before indexing. Table S2's P7 primer 1 ends in the same 15-base sequence that starts the installed NexterapolyA primer. P7 therefore pairs to a complementary copy of that interval. The private page shows this conditional contact alongside a representative Klenow product. In that product, the poly(A) primer pairs to a compatible oligo(dT) window, and the copied strand retains the same cell-barcode and UMI feature annotations. The selected bead's P5 site, the extent of copying, and whole PCR geometry remain unresolved. The commercial bead order and cited Drop-seq original remain follow-up targets. No reads were sampled. [Defining Fig. 1 and Supplementary Methods](https://doi.org/10.1186/s13059-018-1607-x)

## Universal P5 contact in the regional RNA library

The SCOPE-Seq Methods name commercial Drop-seq beads and replace
Nextera's i5 primer with the universal P5 order in Table S2.
Macosko et al., Supplementary Table S6, lists two bead oligo
orderings with the same region complementary to the 3′ end of
the universal P5 primer. The preview checks this contact
on a reference copy retaining that bead-derived interval.
The contact does not assign the full commercial bead order or
establish which fragments actually retained the interval.
The regional i7 member, actual paired primer contacts and
full library geometry remain open. No reads were sampled.
[Original Drop-seq methods and supplement](https://doi.org/10.1016/j.cell.2015.05.002)
## Native sequencing and optical readouts

Additional file 1 reports two separate acquisition recipes. The
regional RNA library uses a 21-cycle barcode and UMI read, a 66-cycle
transcript read and an eight-cycle region index. The bead-free DNA
library uses a 26-cycle Read 1 from which the 12-base bead barcode is
extracted, plus an eight-cycle lookup-well index. The lookup links
the sequenced bead barcode with the optical code observed over the
fluorescence cycles. The compact library diagrams show regional RNA
preparation and the Klenow copying used by the independent lookup.
[Published article and Additional file 1](https://doi.org/10.1186/s13059-018-1607-x)

## From bead capture to cellular Read 1

The cellular route starts with a representative contact between
polyadenylated RNA and the bead-linked capture primer. The displayed
A/T window illustrates the contact. Its full occupied span stays
open. First-strand cDNA retains the same bead barcode and UMI as the
capture primer. The optical lookup continues as a separate DNA
library from the released bead material.

Table S2's custom Read 1 primer matches the end of the printed
universal P5 order. On the inferred regional library retaining that
primer-derived region, the custom primer pairs to the complementary
strand and points toward the bead barcode and UMI. The exact native
landing, UMI width and opposite read geometry remain open.
[Published article and Additional files 1 and 4](https://doi.org/10.1186/s13059-018-1607-x)

## Bead junction, TSO handle and library ends (2026-12-21)

The study's Table S2 primers fix the bead-side junction. The universal P5 is P5
plus `GCCTGTCCGCGG`, the SMRTpcr sequence `AAGCAGTGGTATCAACGCAGAGT` and `AC`. The
custom Read 1 is the same sequence without P5. Both must pair with the bead
oligo immediately before the 12-base cell barcode. The schematic therefore draws
a 🟡 inferred SMART handle plus `AC` on the commercial bead oligo, taken from the
study's own primers rather than imported from Drop-seq. The regional cDNA is
amplified with SMRTpcr alone, so the TSO must carry the same SMART handle. That
handle is drawn as inferred. The rest of the TSO is unprinted and stays a
placeholder. The Nextera XT (FC-131-1024) end is drawn with the standard
mosaic-end and s7 sequences. The regional i7 primer is drawn as a Nextera N7xx
primer whose member is not reported. The final regional RNA library therefore
runs from P5 to P7, with the custom Read 1, the Nextera Index 1 and the Nextera
Read 2 primers. The lookup PCR product is likewise drawn to the P5 end. The UMI
width remains unassigned.
