# BL-Hi-C: source-qualified standard HaeIII / S2 route

Liang et al., *BL-Hi-C is an efficient and sensitive approach for capturing structural and regulatory chromatin interactions*, Nature Communications (2017), DOI [10.1038/s41467-017-01754-3](https://doi.org/10.1038/s41467-017-01754-3).

Private incomplete graph: `tools/chem.py`. This bounded source pass is not a full source review or an accepted missing-information claim. The selected published route uses HaeIII and the two-step S2 bridge; the S1 one-step and overhang-enzyme alternatives are not merged into it.

## Sources inspected

🟢 Published PMC5696378 article, Methods90–106 and Fig1; published MOESM1 chemistry supplement, lines734–957. Original SI pages10–11 oligos and page12 fixation were rendered and inspected. Mandatory primer scrape returned30candidates/3files; relevant hits were checked in the original. The peer-review file was not read as chemistry authority.

## Exact oligos and modifications

🟢 S2-F `5′-/5P/CGCGATATC/iBIOdT/TATCTGACT-3′`; S2-R `5′-/5P/GTCAGATAAGATATCGCGT-3′`. The internal biotin-dT is an actual thymidine, not a zero-length modifier: each strand has19nucleotides. 🟡 The first18 bases pair and each strand retains one terminal3′T overhang; the duplex spans20columns. The local typed bridge retains the actual biotin-T position and both5′phosphates. This fixed bridge has no cell-barcode or UMI feature.

🟢 Y-adapter-F `5′-/5P/GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3′`; Y-adapter-R `5′-TACACTCTTTCCCTACACGACGCTCTTCCGATCT-3′`. A phosphate on Y-R is not asserted. The source annealing operation is retained; the complete genomic/Y junction is unassembled.

🟢 Universal1.0 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGAC`; index1.0 `CAAGCAGAAGACGGCATACGAGAT/CGTGATGT/GACTGGAGTTCAGACGTGT`; NTR-F `AATGATACGGCGACCACCGA`; NTR-R `CAAGCAGAAGACGGCATACGA`. Original p11 explicitly brackets the eight-base `CGTGATGT` window with `/index/`. The literal window has a structured sample-index feature. It is not silently replaced by the familiar six-base index interpretation, and validated index-read/sample-sheet geometry is not claimed.

## Source order and fractions

🟢 Fixation/PBS washes → sequential SDS lysis/pellets → HaeIII → direct Klenow-exo−/dATP A-tailing → S2/T4 ligation16°C4h → pellet → lambda exonuclease/ExoI → PK/SDS and NaCl heating → PCI/MaXtract aqueous recovery and isopropanol precipitation → Covaris400bp target. The one continuous ligation reaction can form two genomic joins; no second independent reaction is invented. Exonuclease debris remains physical until extraction.

🟡 The S2 ligation-ready scene checks one representative dA-tailed genomic end against each printed S2 dT tip on the same duplex. The scene preserves both S2 5′ phosphates and the internal biotin-dT. The ligated preparation still contains the possible one-sided, unreacted, and fully joined classes. Exact genomic partners and sealed boundaries remain open.

🟢 M280 beads are washed/I-Block treated and washed, then blocked with1µg Salmon Sperm DNA and washed before contact-DNA capture. Blocking DNA is an independent physical input and possible carryover through all later work; proteolysis cannot erase DNA. Source capture and actual washes precede bead-bound end repair, A-tailing, Y-adapter ligation and further washes. No perfect capture specificity or wash partition is assumed.

🟢 The60µl bead suspension is divided into20µl aliquots stored at−20°C; one aliquot feeds four-primer Q5 PCR9–12cycles and the independent40µl remainder is stored. PCR product is transferred without Dynabeads. The first0.6xAMPure stage retains the **supernatant**; adding7.5µl beads to cumulative0.75x retains the **beads**. Following80%EtOH washes, DNA is eluted in20µl water. Qubit/Bioanalyzer consume separate analytical aliquots, while the production remainder feeds HiSeq X Ten PE150 acquisition.

## Explicit source boundary

🟢 Original SI p12 prints1ml medium, then278µl37%formaldehyde “final1%,” and894µl2.5M glycine “final0.2M.” These numerical formulation statements are incompatible as written. The graph retains the known timing and source wording but leaves numeric fixation composition unassembled; it does not change1ml to10ml or assert an erratum.

Full genomic contact, end/junction/PCR and sequencing-primer geometry remain unassembled. Native contact-DNA/biotin and PCR copies are physical molecules; contact calls are downstream computation. No source completeness or missing-sequence claim follows from this pass. Source-known alternatives and exact historical component originals remain deferred, rather than filled from Hi-C family recipes.
## Sequencing Y-adapter end

The published Y-F/Y-R orders assemble a 12-base paired stem with
a single Y-R 3′ dT overhang. The private model shows the annealed
forked stock and checks the dT against a representative dA end
from the second A-tailing step. It preserves the Y-F 5′ phosphate
and leaves the complete sealed junction, four primer contacts and
study index-read geometry open.
[Published Supplementary Information, oligo list and §9](https://pmc-oa-opendata.s3.amazonaws.com/PMC5696378.1/41467_2017_1754_MOESM1_ESM.pdf)

### DNA recovery after crosslink reversal

[Published Supplementary Methods, section 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC5696378/) specify aqueous-phase separation in a MaXtract tube, then cold isopropanol precipitation, then centrifugal pellet collection and washes before resuspension. The private model follows the retained aqueous fraction through these separate boundaries. Species-specific retention and carryover remain unresolved.

The selected Supplementary Methods describe two final-library assays, Qubit for concentration and Agilent 2100 Bioanalyzer for size. The private workflow shows both analytical samples and the retained sequencing stock. [Published Supplementary Methods, section 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC5696378/).

## Printed fixation amounts and primer contacts

Supplementary Table 1 lists five million K562 cells for BL01. At the
supplement’s stated density, that count implies 10 ml of medium. With
additive volumes, the printed stocks added to 10 ml yield approximately
1.00% formaldehyde before the quench and 0.200 M glycine after it. This
supports a 10 ml interpretation of the contradictory §2 wording. The
actual BL01 fixation volume remains unconfirmed.

The ordered Index Primer 1.0 makes a 21-base local contact on Y-F.
That footprint extends into the final two bases of the source’s eight-base
bracketed index window. The physical contact leaves the actual index-read
register and cycle count open. A separate conditional reference shows how
Universal Primer 1.0 can bind after an index-initiated copy has reached the
opposite Y-R arm. The native second seal and NTR contacts remain open.
The current NEB M0493 instructions support the named Q5 enzyme family and
give general thermocycling guidance. They do not establish the historical
four-primer cycling program. No raw reads were sampled.
[Published Supplementary Methods, Table 1 and §§2 and 9–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC5696378.1/41467_2017_1754_MOESM1_ESM.pdf) ·
[NEB M0493 protocol](https://www.neb.com/en/protocols/pcr-using-q5-hot-start-high-fidelity-dna-polymerase-m0493?pdf=true)

## Intact S2-spanning fragments and the matched BL01 deposit

The two-step HaeIII preparation uses the S2-F/S2-R duplex. The
representative library traces an intact S2 bridge between two dA-tailed
genomic intervals through sonication and biotin capture, then through
on-bead end preparation and a compatible Y-adapter end. PCR copies the
bridge bases as part of the genomic contact insert. The 5′ phosphorylation
of both ordered bridge strands and the internal biotin-dT on S2-F support
this selected class. Exact genomic breakpoints, the full two-ended
product, and occupation of the amplification and read sites remain open.
[Published protocol, Supplementary Methods §§1, 4–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC5696378.1/41467_2017_1754_MOESM1_ESM.pdf)

The published HiSeq X Ten recipe reports two 150-base reads. SRA
experiment SRX2510774 identifies the BL01 HaeIII/two-step K562
preparation as HiSeq 2500. Its three runs have fixed paired deposited
lengths of 100 bases in SRR5195149 and 125 bases in SRR5195150 and
SRR5195151. These stored lengths leave the programmed cycles,
trimming, and index mask open.
[BL01 SRA experiment statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX2510774&rettype=full&retmode=xml)

## Both Y-adapter end contacts

The published Y-F/Y-R order creates a 3′ dT overhang. The private
geometry now checks that overhang against each of the two opposed
3′ dA ends already present in the selected on-bead end-preparation
product. Each check uses an independent copy of the adapter and the
corresponding tail on the same fragment. Native seal occupancy and the
opposite copied arm in the sequenced library remain open.
[Published Supplementary Methods §9 and oligo table](https://doi.org/10.1038/s41467-017-01754-3)

## Publication review, 2026-12-21

🟡 The final library is now assembled from the printed oligos alone. One
Y-adapter copy is sealed at each dA-tailed end of the selected contact
fragment. Index Primer 1.0 pairs with the 3′ end of Y-F, and its copy
carries the complement of the Y-R arm. Universal Primer 1.0 then pairs with
that copy. The amplicon reads P5 – TruSeq Read 1 site – genomic interval –
dA – S2 – genomic interval – dA – Y-F – CGTGATGT – P7. The genomic bases,
the seal at each end and how often both ends ligate are inferred.

🟡 The printed Y-F, Y-R, Universal and Index primers reproduce the standard
TruSeq Read 1, Read 2 and Index 1 primer sites. The page draws the standard
TruSeq sequencing primers as an inference under the standard-chemistry rule.
The study names no sequencing kit. It gives the 2 × 150 genomic read length
but no index cycles.

🔴 Published discrepancy: Supplementary Methods §2b prints 278 µl of 37%
formaldehyde "to obtain a final concentration of 1% v/v in 1 ml of medium".
§2c prints 894 µl of 2.5 M glycine "to obtain a final concentration of
0.2 M". In 1 ml these volumes give about 8% formaldehyde and about 1 M
glycine. Both fit a 10 ml starting volume, which §2a also allows. The page
states the two concentrations and shows the conflict. This is declared as a
SourceDiscrepancy.
