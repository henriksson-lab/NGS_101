# RNP-MaP

Weidmann et al., *Analysis of RNA–protein networks with RNP-MaP defines functional hubs on RNA*. [Defining article](https://doi.org/10.1038/s41587-020-0709-7)

## Mammalian cytoplasmic library handoff

The defining Methods subsection “Second-strand synthesis, fragmentation and amplification of long RNA MaP libraries” gives a direct material path for the randomly primed total-cytoplasmic-RNA workflow. Buffer-exchanged MaP first-strand cDNA enters the named NEBNext second-strand reaction. The resulting duplex DNA undergoes SPRI cleanup, which favors longer products. The recovered eluate supplies the substrate for Nextera XT tagmentation. The measured target remains cellular RNA. Nucleotide-level readout comes from the resulting DNA library.

The private preview follows the buffer-exchanged cDNA through the second-strand reaction and the recovered duplex fraction. Exact end and prep geometry remain open, as do the study-era NEBNext and Nextera XT kit originals. The same paper describes a separate two-PCR amplicon protocol for short RNAs and different Nextera conditions for Xist/XIST capture libraries. These are outside this preview. The selected cytoplasmic library is reported as MiSeq 2 × 300 paired-end.

## Source scope

The laboratory-hosted typeset article matches the publisher DOI and title. Selected Methods and sequencing readout were checked against this copy. No missing-information claim has been accepted. [Typeset Methods, PDF p. 12](https://static1.squarespace.com/static/5b2e67e1f8370ad861b92ad4/t/61fb64bd04914e63f7d30751/1643865278741/weidmann-NatBiotech-2021.pdf#page=12)

The defining Methods also specify the selected cytoplasmic aliquot,
Amplicon Tagment Mix, subsequent neutralization, and addition of PCR
Master Mix and two index primers to the entire neutralized reaction.
The private model follows the recovered indexed library into the
reported paired 300-base MiSeq run. Actual index and adapter orders
and exact occupied sites remain unresolved.

The final Methods, “Sequencing of MaP libraries,” specify Agilent 2100 Bioanalyzer size and purity verification of the randomly primed libraries. The graph allocates analytical material separately from the retained cytoplasmic library sent to MiSeq. The same Methods establish the preceding selected aliquot, neutralization, PCR, and final SPRI handoffs.

The published Data Availability section cites GSE152483. Its SRX8549579 experiment package links GSM4616432 and SRR12016856 to randomly primed human HEK293 cytoplasmic RNA. It identifies paired MiSeq sequencing and the upload includes R1 and R2 files. The archive averages are 244.07 and 245.39 bases with nonzero standard deviations, so the deposited mates have variable lengths. The reported paired 300-base acquisition and the exact trimming history remain separate. [SRR12016856 record](https://www.ncbi.nlm.nih.gov/sra/SRR12016856)

## Initial hold in the selected Nextera XT PCR

The published mammalian cytoplasmic RNA route uses the whole neutralized
reaction in a PCR that opens with a 72 °C hold. The October 2012 Rev. C
manufacturer guide corroborates the recorded stock names and the position
of that hold in the same PCR program. The graph preserves a duplex cDNA
precursor with unassigned sequence and uses the same master mix and index
stocks for the initial hold and later cycles. The study's selected kit
revision and physical primer contacts remain open.
[Illumina Nextera XT guide, Rev. C](https://hahana.soest.hawaii.edu/cmoreserver/summercourse/2015/documents/Metagenomics_06-22/nextera_xt_sample_preparation_guide_15031942_c.pdf)

The February 2018 15031942 v03 guide confirms the name Neutralize
Tagment Buffer and distinguishes several indexing sets. The study's
Methods supply the post-cooling neutralization hold. The guide leaves
the authors' exact index members, primer occupancy, and kit version open.
[Illumina Nextera XT guide, v03](https://genome.med.harvard.edu/documents/libraryPrep/IlluminaNexteraXTProtocol.pdf)

The directly named Nextera XT Amplicon Tagment Mix supports a regional view of its common mosaic-end interval. The Illumina table prints this interval on both Nextera XT adapter families. The private model retains it through the thermal hold and maps it into the regional indexed duplex. The actual index members, opposite end and complete primer footprints remain open. [Illumina Adapter Sequences, Nextera XT](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm).

The cytoplasmic library preview derives its local indexed duplex from
the same transferred mosaic-end segment retained through neutralization
and the opening extension hold. The complete strand and index-primer
contacts remain open.

## Local mosaic-end copy and sequencing

The selected total cytoplasmic library goes from double-stranded cDNA to
one inferred transferred Nextera XT mosaic end. The initial extension
shows a complementary copy of that local interval before indexed PCR.
The same interval is retained in the final display. The complete gap-fill
geometry, other molecular ends and selected primer orders remain open.
The selected HEK293 deposit SRR12016856 has mean stored mate lengths of
244.07 and 245.39 bases. The published paired 300-base MiSeq run setting
has a separate scope. [Matched sequencing archive](https://www.ncbi.nlm.nih.gov/sra/SRR12016856)

## Standard-chemistry review (2026-12-20)

The two remaining holds were the NEBNext second-strand reagents and the
Nextera XT tagmentation and indexing geometry. Both are standard vendor
chemistry with no study-specific modification in the Methods (lines
2559–2579), so under the 2026-12-20 rule they need no exact study-era
manual revision. The page now draws one tagged cDNA fragment with an S5
and an S7 transferred adapter, the nine-base gap fill, and the N5xx/N7xx
index PCR that adds P5/i5 and i7/P7. All of these sequences come from
`lib/nextera.py` and are marked inferred. The index members are not
reported and appear as 8-base placeholders. The Methods report only the
paired 300-base reads; the index-read settings remain open. The final
cleanup is 0.65× SPRI.
