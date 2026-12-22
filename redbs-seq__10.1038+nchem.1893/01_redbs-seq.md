# redBS-seq:5fC reduction changes a bisulfite readout

Booth et al. (2014), [Quantitative sequencing of5-formylcytosine in DNA at single-base resolution](https://doi.org/10.1038/nchem.1893).

## Capped sources and study branch

The selected genomic preparation is documented in the corrected publisher version of record, Supplementary Experimental Methods pp. 5–6, and the GSE56572 study-author method summary linked by the published addendum. The article describes the reduction and EpiTect bisulfite sequence. The supplement supplies the independently prepared library design and the genomic readout. [Corrected publisher article](https://link.springer.com/content/pdf/10.1038/nchem.1893.pdf) · [Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchem.1893/MediaObjects/41557_2014_BFnchem1893_MOESM165_ESM.pdf) · [GSE56572 study summary](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56572/soft/GSE56572_family.soft.gz)

The graph selects the actual **reduced-representation genomic redBS arm and untreated BS comparator**. The study also has an oxBS arm, synthetic-control sequencing and Sanger experiments; their chemistry is not merged into this route.

## Genomic library preparation

1. Extract mouse ES-cell DNA with proteinaseK/RNaseA, phenol/chloroform and ethanol. Digest twelve1µg preparations with MspI overnight37°C, quenchEDTA, GeneJET purify. Add the source synthetic control mixture. MspI reduced representation is an experimental front end, not a compulsory property of every possible redBS application.
2. Perform Illumina TruSeq library preparation with1:10adapters. Following finalAMPure purification, dry30min and elute in water. The model carries the comparator's adapter-terminal dT and insert-terminal dA through reduction, conversion and the representative PCR copy. These local bases follow the historical [TruSeq guide, Rev. C, p. 67](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf). The compatible TruSeq single-index geometry below shows the inferred adapter arms. The supplement does not report the adapter modification pattern, the kit edition or the primer-mix sequences. The Supplementary Table 3 control primers serve the separate control assay.
3. Four libraries are reduced, four oxidized and four untreated. For redBS, add5µL fresh1MNaBH4 to15µL DNA:250mM final,1h at room temperature in the dark. Quench slowly with10µL750mMsodium acetate,pH5; wait at least10min/until gas release ends. The quench does not physically purify DNA or imply complete chemical conversion.
4. redBS and untreatedBS arms undergo EpiTect bisulfite:30µLDNA,80µLbisulfitemix,30µLprotectbuffer; twoFFPEthermal cycles and kit workup. Source oxidation arm is not modeled here.
5. KAPA HiFiUracil+ and TruSeq primer mix amplify12cycles (98°C45s;12×98°C15s/60°C30s/72°C30s;72°C60s). AMPure purification, Qubit/TapeStation, HiSeq2000 **single-end100bases**.

## Chemical product is not the reported letter

| Starting base | redBS reduction | After redBS bisulfite | Expected reported base |
|---|---|---|---|
| C | C | U | T |
|5mC |5mC |5mC | C |
|5hmC |5hmC |CMS | C |
|5fC |5hmC |CMS | C |

UntreatedBS instead converts5fC toU, reportingT. The source explicitly identifies **cytosine-5-methylenesulfonate(CMS)** as the5hmC-bisulfite product; the graph does not label CMS as chemically unchanged cytosine. Difference inC readout between redBS andBS estimates5fC; it is not a single-read unambiguous base identity. Source controls show incomplete conversion/background, including residual5fC readingC in ordinaryBS; idealized classes do not establish quantitative yield or a perfect per-molecule transformation. Source says5caC readout is unchanged between arms; its exact chemical path is not assigned in this model.

## Scope and ancestry

The source explicitly selects RRBS/MspI enrichment and compares with its published oxBS method. Supplementary Table 3 gives the Illumina primers for the synthetic-control assay. The corrected publisher Methods direct the reader to the supplement for genomic library preparation. The supplement does not report the kit edition or print the PCR primer-mix or sequencing-primer sequences.

## Publication preparation review

The two displayed paths each start from a distinct genomic DNA preparation and pass independently through MspI digestion, control spike-in, TruSeq preparation and cleanup. Each path stands for one of four independently processed libraries in its arm. Four further independently prepared libraries entered the study's oxidation arm. The published Methods do not establish pooling of the eight libraries shown here.

The MspI step displays a representative `CCGG` site and resulting 5′ `CG` overhangs. The end-repair example follows a fragment bounded by two MspI cuts, with inferred `CGG` and `CCG` intervals after fill-in. The intervening genomic sequence is unassigned. [NEB MspI specificity](https://www.neb.com/en/products/r0106-mspi) · [TruSeq guide, Rev. C](https://support.illumina.com/downloads/truseq_dna_sample_preparation_guide_15026486.html)

The reduction and quench receive explicit chemical contributors. The PCR allocates 10 µL of worked-up DNA and uses the named KAPA master mix and TruSeq primer mix. Qubit and TapeStation aliquots have separate physical destinations from the library carried forward for sequencing. 🟡 The primers are drawn as the standard TruSeq PCR Primer Cocktail P5 (`AATGATACGGCGACCACCGA`) and P7 (`CAAGCAGAAGACGGCATACGA`) amplification primers, inferred vendor chemistry under the 2026-12-20 rule; the study names only “Illumina Primer Mix”.

The published Supplementary Methods p. 5 add the six-member internal DNA
control stock after digest cleanup and before TruSeq preparation. The spike-in
step shows a local sequence on the printed DNA-1 strand from Supplementary
Table 3 p. 15. The remaining control sequences, modification positions and
their adapter junctions are outside the displayed window.

The genomic PCR recipe in the published supplement lists the KAPA HiFi Uracil+
master mix and Illumina Primer Mix as two separate additions. Each arm's graph
now traces catalyst, nucleotides and buffer to its KAPA stock, and both
structural primers to its Illumina stock. The two primers are the inferred TruSeq
PPC P5/P7 pair; the bisulfite eluate is drawn as a base-class view, so their
footprints are not placed on it.

### Historical TruSeq contact

Supplementary Experimental Methods p. 5 identifies the TruSeq kit, 1:10 adapter dilution, and final AMPure XP purification after processing the separately prepared, spike-in-containing MspI digests. Illumina's July 2012 guide 15026486 Rev. C (LS pp. 63–70, HS pp. 99–106) supplies a conditional kit-family description for both displayed preparations. It shows end repair to blunt DNA, AMPure recovery, one 3′ dA per end, and ligation to complementary adapter 3′ dT. The study does not identify a kit edition, LS/HS branch, exact adapter member, or complete junction. The schematic uses the study's downstream workflow after ligation and retains its separate controls and post-bisulfite amplification scope. [Illumina guide](https://support.illumina.com/downloads/truseq_dna_sample_preparation_guide_15026486.html)


The named TruSeq protocol ligates adapters before reduction or bisulfite exposure. The displayed TruSeq structure uses the compatible single-index family in the [Illumina TruSeq Single Indexes table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm). The vendor's Index Adapters 1–12 share the illustrated arms around a six-base i7 interval. This reference does not assign that subset to the study. The vendor also supplies TruSeq dual-index preparations. The study does not report which index adapters it used or how adapter cytosines were protected from conversion.

| Region of the compatible model | Sequence on the top strand |
|---|---|
| P5 and Read 1 arm, including the ligated adapter dT | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| P7 side after the right-side insert dA | `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC–NNNNNN–ATCTCGTATGCCGTCTTCTGCTTG` |

The left dT belongs to the adapter; the dA immediately before the right-side sequence belongs to the tailed insert. Successful post-bisulfite amplification with the named TruSeq primer mix supports retaining compatible adapter sequence in the productive fraction. The schematic uses that compatible class and leaves the exact adapter methylation or protection pattern unassigned.

Both the redBS and untreated BS models carry the inferred arms through conversion, library PCR and final cleanup. The study reports single-end 100-base Read 1 on HiSeq 2000. It used Trim Galore for adapter trimming, quality filtering and removal of two bases introduced during preparation of the MspI libraries, then aligned the filtered reads with Bismark to compare the C fractions at corresponding genomic positions. GSE56572 records Trim Galore v0.2.6 and Bismark v0.10.0. The study does not report index-read acquisition; the PCR primers are the inferred PPC pair above. [Supplementary Methods, pp. 5–6](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchem.1893/MediaObjects/41557_2014_BFnchem1893_MOESM165_ESM.pdf) · [GSE56572 study summary](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56572/soft/GSE56572_family.soft.gz)
