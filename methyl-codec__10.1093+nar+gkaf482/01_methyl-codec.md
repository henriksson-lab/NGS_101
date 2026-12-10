# Methyl-CODEC

The model carries each bridge UMI through the two linked Phi29 products, strand separation, conversion, amplification and final cleanup. The UMIs support deduplication with paired alignment endpoints. The selected NA12878 run has no index cycles, and the precise UMI cycle placement remains unassigned.

Methyl-CODEC enables simultaneous methylation and duplex sequencing. Nucleic Acids Research (2025), [doi:10.1093/nar/gkaf482](https://doi.org/10.1093/nar/gkaf482).

🟢 Sources read: published PMC12135180 main75–99/111/141; publishedSI first-pageMethods and originalTableS1p9; originalp8FigS7 was also viewed while locating the table, without adopting chemistry from it. TWO originals, counted before opening. Table text extraction is garbled; the rendered original was inspected, not treated as absent because the scraper missed it. Mandatory scraper reviewed5candidates/1file. Exact12full modified adapter orderings/folding remain unassembled in this bounded model. Published sources take precedence over superseded2024preprint, which was not read.

🟢 Main141 explicitly adapts CODEC(10.1038/s41588-023-01376-0) strand-displacing linkage using conversion-resistant dCTPs, followed by EM-seq conversion. This is a documented component-adaptation relation, not permission to import all CODEC reaction assumptions. Each input duplex can give two reciprocal products: converted original strand linked to a protected reverse-complement copy of the other original strand. Sampling may recover only one product; no perfect duplex yield or both-product recovery is assumed. Hemi-methylation requires both relevant products. Chemical DNA uracil and T reported after PCR remain distinct.

🟢 Genomic DNA is Covaris-fragmented to mean150bp and AMPure-cleaned. Mainuses20ng; SIpermits10–20ng. The selected graph follows NA12878/5hydroxymethyl-dCTP copying; methyl/carboxyl/propargylamino dCTP comparison arms and HCT116 controls remain independent. The quadruplex is prepared from eacholigo5µM in40µllowTE/100mMNaCl,85°C3min→20°C→RT12h. TableS1 lists three index sets with5mC notation `/mC/`, a `/5Me-dC/` adapter end, `/5Phos/` bridger ends and terminal phosphorothioate `*` bonds. `DDD` represents A/G/T, supporting non-C UMIs; it must not become unconstrained NNN. Those source facts are known, not claims of missing disclosure; complete chemical inventories and USER cleavage sites are unassembled.

🟢 Endprep50µlDNA+7µlbuffer+3µlenzyme20°C30min/65°C30min;1.8×AMPure/elute60µl. Ligate30µlMasterMix+1µlEnhancer+3µl5′deadenylase+2.5µl500nMquadruplex20°C1h;0.9×AMPure/elute40µl. USER1.5µl37°C30min follows. AddPhi29 to the41.5µlUSER mixture:10µlbuffer+1µlenzyme+47µlwater+2µl10mMcustomdNTPs,30°C20min. The selected nucleotide mixture uses dATP/dTTP/dGTP/5hydroxymethyl-dCTP equally.0.75×AMPure/elute28µl. This is source linking extension, not an automatically imported unbounded RCA recipe.

🟢 TET2/BGT oxidation adds10µlbuffer,1µloxidationsupplement,1µlenhancer(BGT), printed `1 DTT`,4µlTET2 and5µldiluted1:1250FeIIsulfate;37°C1h. The DTT unit is unassigned; do not silently supply µl. StopReagent1µl37°C30min;0.75×AMPure/elute16µl. Add4µlformamide,85°C10min/ice, then68µlwater+10µlAPOBECbuffer+1µlAPOBEC+1µlBSA37°C3h.0.75×AMPure/elute16µl. Original and protected-copy conversion classes coexist; no quantitative perfect protection/conversion is imposed.

🟢 MainPCRuses20µlconvertedlibrary+25µlQ5UHotStart+5µlKAPAKK2623primer mix, whereas SIpostconversionelutes16µl. This apparent volume bridge remains unresolved; no extra4µl is silently added. Initialdenaturation30s has no stated temperature in selected SI;8–10cycles98°C20s/60°C30s/65°C2min;65°C5minfinal. Consecutive0.65×AMPure twice gives20µleluate. Qubit/AgilentHighSensitivityDNA are separate analyticalQC. NA12878 usesNovaSeqS4PE169 with noindexcycles; HCT116 usesNovaSeqXPE161 with8indexcycles. These acquisition routes are not merged.

Open scope: full modified ordering/quadruplex/ligation/USER/PCR/read geometry, DTTunit/16-to20µlvolume bridge, historicalkit and precursor originals. No accepted missing-information or complete molecular-validation claim.

The private preview now shows the local dA/dT ligation boundary in Supplementary
Figure S1A. Supplementary Table S1 supplies the representative adap5-1 terminal
arm, including the phosphorothioate bond immediately before the final dT. The
full quadruplex fold, USER cleavage and product assembly remain unresolved.

The study specifies one addition of KAPA Library Amplification Primer Mix
KK2623. Roche identifies P5 and P7 as its target regions. The model represents
both primer components as part of the same stock. Exact primer sequences and
occupied contacts on the converted DNA remain unresolved.
[Vendor technical data sheet](https://rochesequencingstore.com/wp-content/uploads/2017/10/KR0408_KAPA-Library-Amplification-Kit-V.-8.17_KK2610-11-12-20-21-23.pdf)

## PCR-template ends, 2026-12-04

Published Supplementary Figure S1A (PDF p. 2) gives the opposed strand orientations and shows two converted single-strand products before PCR. Supplementary Table S1 (PDF p. 9) prints the methylated adapter stock orders, including P5 in adap5 and P7 in adap7. The private preparation now shows the corresponding base-letter intervals before PCR. In each selected product the original adapter arm lies 5′ of the converted native segment. The protected copied segment is followed by the reverse complement of the opposing arm. The display tracks these defined intervals and leaves the complete adapter assembly and native versus copied cytosine chemistry beyond the pictured representative site open. [Published Supplementary Information](https://pmc-oa-opendata.s3.amazonaws.com/PMC12135180.1/gkaf482_supplemental_file.pdf)

The Roche data sheet for the exact KK2623 stock identifies P5 and P7 targeting. The complete oligo orders and occupied contacts remain open, so the two-site PCR geometry remains unresolved on the two incoming single strands. The separate KAPA quantitative primer kit does not establish the KK2623 sequences. This pass did not sample public reads. [Roche technical data sheet](https://elabdoc-prod.roche.com/eLD/api/downloads/13ad78d2-bc2e-f011-2f91-005056a71a5d?countryIsoCode=XG)

Figure S1A places the bridge UMI between the native and protected intervals on the opposed converted templates. Table S1 prints three degenerate D bases in each of the two bridge-oligo families, with D defined as A, G or T. The two private reference panels now check canonical full-arm P7 and P5 oligos against the depicted terminal regions on the respective physical single strands. The panels establish pairing for the reference oligos. KK2623 composition, actual primer contacts and the two-site PCR relation remain open.

The original [CODEC paper](https://doi.org/10.1038/s41588-023-01376-0), Methods “CODEC,” supplies the four-oligo architecture and documents a different amplification stock, IDT xGen Library Amplification Primer Mix 1077677. Its PCR chemistry does not establish KK2623 sequences or contacts in Methyl-CODEC. The exact Methyl-CODEC adapter/index assignment, linked kit details and final amplicon remain open. No reads were sampled.

### Purification after library PCR

The [published supplementary methods, Library amplification](https://pmc.ncbi.nlm.nih.gov/articles/PMC12135180/#sup1) specify two consecutive 0.65× AMPure XP purifications and put the 20 µL elution after the second. The private preparation graph represents each cleanup and its excluded fractions separately. The first elution volume and recovery of individual DNA classes remain unassigned.


## Linked strands entering APOBEC treatment

Supplementary Figure S1A shows the selected Phi29 product as an
annealed molecule. Each strand links an original genomic interval to
a copy of the opposite original. The schematic preserves those paired
intervals through oxidation and bead purification. The Supplementary
Methods add 4 µL formamide to the 16 µL oxidation eluate before heating
and cooling. This separates the strands while preserving the covalent
links. The central adapter fold and USER cleavage sites remain unresolved.

### Paired terminal tracts in the adapter bridge

Supplementary Figure S1A shows the central adapter bridge as a duplex.
The private schematic checks 30 complementary bases from the printed
brid5-1 and brid7-1 terminal tracts in Supplementary Table S1. It shows
the adjacent brid7-1 GTT outside the checked contact. The intervening
fold and USER cleavage geometry remain open.
[Published article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12135180/)

### USER cleavage before Phi29 extension

Published Supplementary Methods identify NEB USER M5505 after adapter ligation. The vendor identifies uracil DNA glycosylase and Endonuclease VIII as components of the same dose. The graph follows the treated material to Phi29 and leaves the occupied cleavage register and complete fragment distribution open. [Published supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12135180/) · [NEB M5505](https://www.neb.com/en/products/m5505-user-enzyme)

The Methyl-CODEC article specifies 25 µL for NEB M0515. The [NEB M0515 instructions](https://www.neb.com/en/protocols/pcr-using-q5u-hot-start-high-fidelity-dna-polymerase-neb-m0515) identify a standalone enzyme with a separate reaction buffer and a separately added nucleotide mix. The source leaves the formulation delivering that volume unresolved. A separate [NEB M0597 EM-seq example](https://www.neb.com/protocols/reaction-setup-nebnext-q5u-master-mix-m0597) lists both volumes reported in the article. Its reagent is a different product, and the example leaves the study stock and the transfer from the reported conversion eluate unassigned. [Roche KR0408 v8.17](https://rochesequencingstore.com/wp-content/uploads/2017/10/KR0408_KAPA-Library-Amplification-Kit-V.-8.17_KK2610-11-12-20-21-23.pdf) identifies the separately reported KK2623 primer premix as targeting the P5 and P7 arms. The tested first-copy panels remain conditional canonical-arm references.

## Native NA12878 archive status

For the selected hydroxy-dCTP preparation, SRR32914310 metadata identify
a paired NovaSeq 6000 record. The current [exact SRA record](https://www.ncbi.nlm.nih.gov/sra/SRR32914310)
reports zero spots and bases at its run-set level, and the individual run
has no stored counts or per-read statistics. The
separate 5mC preparation SRR32914307 reports 166,089,466 paired spots and
56,138,239,508 bases, a mean of 338 bases per spot. This is compatible
with the Methods’ two 169-base mates across the NA12878 group. The
existing bounded 5mC motif observation therefore remains specific to that
preparation. The default molecular view starts with the linked copies and
follows protection, strand separation, conversion and PCR. The full method
and independent QC are folded.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12135180/)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1243995)

## What the two mates report

The published Methods and Supplementary Figure S1C call cytosine methylation
from the aligned overlap. Product 1 has protected Read 1 and converted Read 2.
A protected C is called unmethylated when the aligned converted base is T and
methylated when it is C. Product 2 swaps mate roles. In the aligned comparison,
the complementary G/A and G/G pairs report the same two outcomes for the
other original strand. The Methods require the supporting base calls to meet
Q30 and omit the terminal 12 bases. A T/T pair in product 1 preserves an
original thymine call. The Discussion states that 5mC and 5hmC share the
same methylated call.

The pre-conversion view follows one unmodified native C in each orientation.
It preserves the adapter and the linked protected copy as the native C becomes
U. The same-polarity amplified descendant carries T at the selected site.
The drawings represent conditional strand classes from Figure S1A. Exact
commercial primer boundaries and the full adapter fold remain open.
[Published article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12135180/)
