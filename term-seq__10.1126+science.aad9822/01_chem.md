# Term-seq

Dar et al., DOI https://doi.org/10.1126/science.aad9822. Source-positive notes for the selected laboratory *B. subtilis* 168 LB libraries; no accepted absence claim.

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

The inferred RT primer register pairs its 14-base 3′ suffix with the first DNA adapter. Extension copies the upstream adapter interval and the native RNA fragment. RNase H treatment and cleanup recover the cDNA, which receives the second DNA adapter at 3′.

### Library PCR and read contacts (reviewed 2026-12-20)

🟡 The full PCR library is assembled computationally from the Table S9 orders: the reverse primer's 17-base 3′ tract pairs with the second adapter at the cDNA 3′ end, the forward primer's 28-base 3′ tract pairs with the copied RT-primer arm, and a reciprocal copy from the reverse primer completes the duplex. The product is a standard TruSeq-architecture library, P5 – TruSeq Read 1 site – 18-base inline adapter tract (2 random, 12-base ligation index, 4 random, written 3′→5′ on the read strand) – copied RNA 3′ end – 2 random bases – TruSeq Read 2/adapter arm – 8-base i7 index – P7. The orders contain the full standard TruSeq Read 1 and Index 1 primer sites, so the standard Illumina primers are drawn as inferred contacts under the 2026-12-20 vendor-chemistry rule (no exact historical manual needed). Ribo-Zero MRZB12424 / MICROBExpress AM1905, AffinityScript and KAPA KK2601 are named commercial reagents that add no sequence to the retained molecule; the depletion step stays an opaque source-named operation.

### Acquisition

Table S10 lists `Dar_lib1`, `Dar_lib2` and `Dar_lib3` as three LB Term-seq validation replicates, with blank ENA cells. The published article prints the study accession ENA PRJEB12568. 🟢 Its read_run report (retrieved 2026-12-20) lists ERR1232477, ERR1248362 and ERR1248363 with submitted files `Dar2016_lib1.fastq.gz`, `Dar2016_lib2.fastq.gz`, `Dar2016_lib3.fastq.gz` and sample titles `BS_termseq_LB1`–`LB3`; 🟡 these are matched to Dar_lib1–3 by name and condition. All three are single-end with fixed 60-base stored reads. The final Methods define the original RNA end as the first mapped nucleotide.

Bounded read check (first 4,000 reads of submitted `Dar2016_lib1.fastq.gz`, kept outside the repository): every read is 60 bases; reads begin directly with RNA-derived sequence (the most frequent 5′ starts are `TGG…`, consistent with the reverse complement of tRNA CCA 3′ ends), and 160 adapter-dimer reads start with `AGATCGGAAGAGCACAC`. The 18-base inline adapter tract that physically precedes the RNA end in Read 1 is therefore absent from the stored reads; how it was removed is not described. Read-through reads show the cDNA adapter `AGATCGGAAGAGCACACGTCTGAACTCCAGTC…` after the insert, confirming that Read 1 enters from the RT-primer (Read 1) arm. FASTQ headers carry an 8-base index field (dominant `CTACTCTC`/`CAACTCTC`) consistent with Index 1 and a second, highly diverse 6-base field whose origin is unassigned. Instrument cycle counts remain open.

**Published discrepancy.** The Methods list MiSeq, HiSeq 1500 or NextSeq 500 for the study's libraries; the ENA run records give Illumina HiSeq 2000 for all three Term-seq LB runs. The model does not depend on which instrument was used; it is declared on the page and in the central register.
