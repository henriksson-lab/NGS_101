# Term-seq

Dar et al., DOI https://doi.org/10.1126/science.aad9822. Private capped source-positive notes; no public promotion or accepted absence claim.

🟢 Associated accepted manuscript PMC5756622 contains explicit RNA isolation, Term-seq library preparation and acquisition Methods(text124–146). Its selected recipe is version-qualified until final-publication applicability is checked. RNA3′DNA-adapter ligation precedes fragmentation; after source rRNA depletion, adapter-primed RT and RNaseH template digestion precede a second3′DNA ligation onto cDNA, PCR and SPRI cleanup. This is not inherited from the adjacent standard RNA-seq/5′end sequencing recipe. The final Methods cite Table S9 for the analytical oligo orders.

The subsequently retrieved first-party final Science PDF has printed title, DOI and8April2016 issue/date checked on originalp1. Published Methods1531–1668 now control the selected library workflow; the accepted manuscript is retained as earlier limited comparison, not full-version equivalence. The mandatory final-bundle scraper was rerun; its pointers do not establish source completeness.

After RNA extraction/QC and TURBODNase,3′DNA-adapter ligation occurs before RNA fragmentation. SPRI workups, historical Ribo-Zero or MICROBExpress depletion, AffinityScript RT, RNaseH template hydrolysis, SPRI, second cDNA3′adapter ligation, PCR and final SPRI follow in source order. Historical depletion-kit internals stay opaque with remnant fates unassembled, rather than guessed affinity removal. Original RNA/DNA adapter templates persist until actual workup.5µl of5.5µl cDNA and22µl of23µl ligated cDNA are explicit aliquots; unallocated remainders remain unresolved, not invented storage. Analytical QC is a separate material.


### Recovered Table S9 and the selected RNA-end library

The BioStudies mirror supplies the original associated-manuscript Table S9. The final publication cites Table S9 for these same analytical operations. The exact ordered strings below apply to the selected laboratory *B. subtilis* 168 preparation.

| Oligo | Source order, 5′ to 3′ |
| --- | --- |
| RNA 3′ ligation adapter | `NN-12mer_index-NNNN-AGATCGGAAGAGCGTCGTGT` |
| Reverse transcription primer | `TCTACACTCTTTCCCTACACGACGCTCTTC` |
| cDNA 3′ ligation adapter | `NNAGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` |
| PCR forward primer | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCT` |
| PCR reverse primer | `CAAGCAGAAGACGGCATACGAGAT-8mer_index-GTGACTGGAGTTCAGAC` |

Both DNA ligation adapters carry a 5′ phosphate and 3′ amino block. The random bases and index windows shown in the table have no assigned members in the selected schematic. [Associated Table S9 and modification footnote](https://www.ebi.ac.uk/biostudies/files/S-EPMC5756622/NIHMS75525-supplement-SOM.docx) [Published methods](https://doi.org/10.1126/science.aad9822)

The inferred RT primer register pairs its 14-base 3′ suffix with the first DNA adapter. Extension copies the upstream adapter interval and the native RNA fragment. RNase H treatment and cleanup recover the cDNA, which receives the second DNA adapter at 3′. The reverse PCR primer has a compatible 17-base 3′ tract on the second adapter; the forward primer has a compatible 28-base tract on a complementary RT-derived copy. The diagram shows these contacts separately. The complete native PCR footprint, final distal library ends and sequencing primer assignments remain open. [Associated Table S9](https://www.ebi.ac.uk/biostudies/files/S-EPMC5756622/NIHMS75525-supplement-SOM.docx)

### Acquisition

Table S10 lists `Dar_lib1`, `Dar_lib2` and `Dar_lib3` as three LB Term-seq validation replicates. The original worksheet has an ENA accession header and blank ENA cells for all three rows. The final Methods list MiSeq, HiSeq 1500 and NextSeq 500 across multiple library methods and define the original RNA end as the first mapped nucleotide. The matched run, read cycles and acquired index roles remain open. [Associated Table S10](https://www.ebi.ac.uk/biostudies/files/S-EPMC5756622/NIHMS75525-supplement-Table_S10.xlsx) [Published Methods](https://doi.org/10.1126/science.aad9822)
