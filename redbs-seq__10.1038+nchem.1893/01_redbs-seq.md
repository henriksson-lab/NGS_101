# redBS-seq:5fC reduction changes a bisulfite readout

Booth et al. (2014), [Quantitative sequencing of5-formylcytosine in DNA at single-base resolution](https://doi.org/10.1038/nchem.1893).

## Capped sources and study branch

One reader,28October2026; associated accepted manuscript PMC4188980, complete chemical rationale/Methods; publisher Supplementary Information MOESM165, experimental methods pp2–5 and control/primer Table3. Mandatory scraper run; Table3 control-template/primer hits were distinguished from the genomic TruSeq primer mix. The publisher supplement supplies the positive genomic preparation; no later vendor recipe is imported. Complete version-of-record Methods and linked originals remain deferred.

The graph selects the actual **reduced-representation genomic redBS arm and untreated BS comparator**. The study also has an oxBS arm, synthetic-control sequencing and Sanger experiments; their chemistry is not merged into this route.

## Genomic library preparation

1. Extract mouse ES-cell DNA with proteinaseK/RNaseA, phenol/chloroform and ethanol. Digest twelve1µg preparations with MspI overnight37°C, quenchEDTA, GeneJET purify. Add the source synthetic control mixture. MspI reduced representation is an experimental front end, not a compulsory property of every possible redBS application.
2. Perform Illumina TruSeq library preparation with1:10adapters. Following finalAMPure purification, dry30min and elute in water. The model carries the comparator's adapter-terminal dT and insert-terminal dA through reduction, conversion and the representative PCR copy. These local bases follow the historical [TruSeq guide, Rev. C, p. 67](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf). The study's exact adapter/primer members and kit revision remain unassigned here. The Supplementary Table 3 control primers apply to the separately assayed controls.
3. Four libraries are reduced, four oxidized and four untreated. For redBS, add5µL fresh1MNaBH4 to15µL DNA:250mM final,1h at room temperature in the dark. Quench slowly with10µL750mMsodium acetate,pH5; wait at least10min/until gas release ends. The quench does not physically purify DNA or imply complete chemical conversion.
4. redBS and untreatedBS arms undergo EpiTect bisulfite:30µLDNA,80µLbisulfitemix,30µLprotectbuffer; twoFFPEthermal cycles and kit workup. Source oxidation arm is not modeled here.
5. KAPA HiFiUracil+ and TruSeq primer mix amplify12cycles (98°C45s;12×98°C15s/60°C30s/72°C30s;72°C60s). AMPурe purification, Qubit/TapeStation, HiSeq2000 **single-end100bases**.

## Chemical product is not the reported letter

| Starting base | redBS reduction | After redBS bisulfite | Expected reported base |
|---|---|---|---|
| C | C | U | T |
|5mC |5mC |5mC | C |
|5hmC |5hmC |CMS | C |
|5fC |5hmC |CMS | C |

UntreatedBS instead converts5fC toU, reportingT. The source explicitly identifies **cytosine-5-methylenesulfonate(CMS)** as the5hmC-bisulfite product; the graph does not label CMS as chemically unchanged cytosine. Difference inC readout between redBS andBS estimates5fC; it is not a single-read unambiguous base identity. Source controls show incomplete conversion/background, including residual5fC readingC in ordinaryBS; idealized classes do not establish quantitative yield or a perfect per-molecule transformation. Source says5caC readout is unchanged between arms; its exact chemical path is not assigned in this model.

## Scope and ancestry

The source explicitly selects RRBS/MspI enrichment and compares with its published oxBS method. These are source-qualified study design/component relations; similarity does not authorize adopting another protocol's library adapters or precise kit revision. Synthetic-control “Illumina” primers in Table3 do not automatically establish genomic TruSeq primer members. Deferred: historical kit originals, complete VOR, control/oxidation branches, exact final library/run primers, full linked-source checklist and independent second reader. No absence claim accepted.

## Publication preparation review

The two displayed paths each start from a distinct genomic DNA preparation and pass independently through MspI digestion, control spike-in, TruSeq preparation and cleanup. Each path stands for one of four independently processed libraries in its arm. Four further independently prepared libraries entered the study's oxidation arm. The published Methods do not establish pooling of the eight libraries shown here.

The MspI step displays a representative `CCGG` site and resulting 5′ `CG` overhangs. The unknown flanks stand for genomic DNA outside the displayed interval. The cleavage specification supports these shapes without assigning the later TruSeq end processing. [NEB MspI specificity](https://www.neb.com/en/products/r0106-mspi)

The reduction and quench receive explicit chemical contributors. The PCR allocates 10 µL of worked-up DNA and uses the named KAPA master mix and TruSeq primer mix. Qubit and TapeStation aliquots have separate physical destinations from the library carried forward for sequencing. Exact lot-specific kit and primer identity, original kit end processing, and final binding geometry remain open.

The published Supplementary Methods p. 5 add the six-member internal DNA
control stock after digest cleanup and before TruSeq preparation. The spike-in
step shows a local sequence on the printed DNA-1 strand from Supplementary
Table 3 p. 15. The remaining control sequences, modification positions and
their adapter junctions are outside the displayed window.

The genomic PCR recipe in the published supplement lists the KAPA HiFi Uracil+
master mix and Illumina Primer Mix as two separate additions. Each arm's graph
now traces catalyst, nucleotides and buffer to its KAPA stock, and both
structural primers to its Illumina stock. The exact primer members and the
sites occupied on the bisulfite-treated genomic library remain open.

### Historical TruSeq contact

Supplementary Experimental Methods p. 5 identifies the TruSeq kit, 1:10 adapter dilution, and final AMPure XP purification after processing the separately prepared, spike-in-containing MspI digests. Illumina's July 2012 guide 15026486 Rev. C (LS pp. 63–70, HS pp. 99–106) supplies a conditional kit-family description for both displayed preparations. It shows end repair to blunt DNA, AMPure recovery, one 3′ dA per end, and ligation to complementary adapter 3′ dT. The study does not identify a kit edition, LS/HS branch, exact adapter member, or complete junction. The schematic uses the study's downstream workflow after ligation and retains its separate controls and post-bisulfite amplification scope. [Illumina guide](https://support.illumina.com/downloads/truseq_dna_sample_preparation_guide_15026486.html)


The reduction and bisulfite states retain symbolic adapter-bearing ends around the selected genomic base classes. Precise historical adapter sequences and their response to treatment remain unassigned.
