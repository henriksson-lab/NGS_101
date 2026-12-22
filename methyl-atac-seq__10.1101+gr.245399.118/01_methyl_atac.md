# methyl-ATAC-seq

Spektor et al. (2019), DOI https://doi.org/10.1101/gr.245399.118 . Research note for the methyl-ATAC-seq schematic. No accepted missing-information claim.

Published PMC6581052 main Methods102–116 and published Supplemental Tables S1–S3 / Figures S1–S6 inspected in the current pass. Table S3 rendered original page1 confirms individual internal methyl-dC tokens, including a line-wrapped token; ordinary source text extraction is not treated as a chemical discrepancy. Main112 specifies methylated Tn5 adapters, methyl-dCTP end repair, a saved ten-percent QC aliquot before bisulfite and a separate post-conversion PCR. Full source pointers, limits and local model will follow without claiming complete source review.

## Positive chemistry and local scope

🟢 The active library uses250000 source cells and methylated A/B adapters; lambda is an unmethylated conversion-control spike. Source lysis is explicitly the local modified-Omni procedure; inactivation is SDS/proteinase K followed by isopropanol/GlycoBlue recovery, then0.5x large-fragment bead removal/1.8x final recovery. This explicit local inheritance does not establish the original Omni paper's whole recipe. ATAC comparator Q5 PCR is separate from the methyl-ATAC library.

🟢 End repair uses Klenow exo-minus plus5-methyl-dCTP. After1.8x cleanup, ten percent is saved for QC PCR; the rest proceeds to historical EZ DNA Methylation-Lightning D5030T conversion, immediate PfuTurbo Cx13-cycle PCR and1.8x cleanup. Qubit is analytical; its assayed material is separated from production provenance. Source NextSeq500 acquisition is single-end75bp. Computational methylation extraction excludes terminal9nt at both ends; it does not chemically remove those nucleotides.

🟢 Table S3 source oligos (verbatim modifications; wrapped internal token rejoined only after rendered-original inspection):

```
Tn5MErev /5Phos/CTGTCTCTTATACACATCT
ME-A_mC T/iMe-dC/GT/iMe-dC/GG/iMe-dC/AG/iMe-dC/GT/iMe-dC/AGATGTGTATAAGAGA/iMe-dC/AG
ME-B_mC GT/iMe-dC/T/iMe-dC/GTGGG/iMe-dC/T/iMe-dC/GGAGATGTGTATAAGAGA/iMe-dC/AG
i7 CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGG
i5 AATGATACGGCGACCACCGAGATCTACAC[i5]TCGTCGGCAGCGTC
```

The exact study index members and lengths remain unassigned; the model attaches sample-index meaning to each placeholder. Known nucleotide bodies are imported from canonical Nextera/Illumina constants and source-token identity is checked. Synthetic protective adapter/repair methylation is distinct from biological methylation. The selected physical5mC-only relation produces uracil at unprotected C, and a complementary DNA descendant separately; it is not a universal statement about every bisulfite-resistant modification or conversion efficiency.

## Limits and reproducibility

The local graph covers source-known operations through acquisition with source-specific choices. Whole-fragment conversion, strand-specific tagmentation gaps, kit-internal recovery and all read cycles remain open. `tools/chem.py` provides selected chemical classes and `tools/selftest.py` tests copying, mark constraints, saved-QC provenance and source transcription. No private preview or finished page is claimed. The source guard checks the drawn sequence states, not all source coverage.

Directly named Picelli2014 Tn5 production, Adey/Shendure2012 assembly, Corces2017 Omni, Lu2015 T-WGBS, Suzuki2018 X-WGBS and historical manufacturer originals remain deferred at the cap. The downloaded published table and figure PDFs were inspected as selected above; superseded preprint is not active authority. `ref/MANIFEST.md` and the source-review JSON contain document locators, exact scopes, actual failed inventory URLs and open targets. No two-reader missing-information audit or accepted absence conclusion.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Published main104 specifies independent A/MErev and B/MErev anneals, followed by the actual25ulA/25ulB/50ulglycerol preparation and equal-volume Tn5 contribution. The graph now allocates reverse-strand contributions before separate annealing, retains both source-paired duplex references and the protected internal methyl-dC tokens, and selects the actual7ul contribution from the prepared loaded stock. Its copresent catalyst/adaptor/other classes feed tagmentation. The original free Tn5 input is not added again after loading. Exact occupied transposome distributions and free companions remain unassembled; paired reference duplexes do not establish a single universal occupied complex.

SDS lysis buffer and actual100ug proteinaseK are distinct contributions. End repair receives actual5UKlenowexo-minus,0.5mMeach dATP/dGTP/dTTP/5-methyl-dCTP and buffer. Later PfuTurboCx PCR supplies have unreviewed composition and do not inherit protective5mdCTP or the Omni Q5 recipe. Known final DNA-library kind survives cleanup/Qubit allocation; single-end NextSeq75 is structured while index members/cycles remain unassigned.

The saved ten-percent preconversion QC material and postconversion Qubit material remain separate from production. The original pending SourceItem stays required and uncovered. The review status of the delegated sources is recorded below. Whole converted substrates, source end/read geometry and complete diagnostic/QC details remain unresolved. No source coverage is generated and no ready page/builder is manufactured for this incomplete model. Source table wrapping was checked against the original and is not a publication error.

## Protected PCR primer sites

🟡 The inferred A/B representative uses one converted single strand. Table S3
explicitly protects every C in the transferred A anchor. Its opposite B anchor
is a repair-synthesized complement, whose Cs use the source 5-methyl-dCTP.
The original states that this repair and the methylated adapters protect the
primer sites through conversion. The model keeps the intervening converted
sequence symbolic and computes the 15-base i7 landing and the 14-base i5 landing
on its first copy. Both copying events occur within the source 13-cycle PCR.
The paired descendant has the same local PCR footprints. The index portions
and platform handles are 5′ primer tails. Exact experimental index members
and lengths remain unassigned.

Corces 2017 Online Methods confirms the inherited nuclei lysis, wash and
transposition context. Spektor specifies the modified cleanup, methylated
repair and PfuTurbo Cx PCR locally. This model remains a private incomplete
graph. [Original methyl-ATAC-seq article](https://doi.org/10.1101/gr.245399.118)
[Original Omni-ATAC article](https://doi.org/10.1038/nmeth.4396)

## Size-selection handoff to methylated end repair

The published methyl-ATAC-seq Methods adopts the inactivation and size
selection of the article's modified Omni-ATAC-seq route. The model now
tracks the supernatant from the first bead treatment, which removes the
larger fragments, into the final AMPure XP recovery. That recovered DNA
supplies the subsequent methylated end repair. The bead ratios are
reagent conditions. Fragment recovery and the exact boundary of the
selected size range remain open.

### Pre-conversion quality control

The [published Methods and Supplemental Figure S6A](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581052/) reserve ten percent of the end-repaired material for Taq PCR and a 3.5% TAE agarose gel. The rest goes to bisulfite conversion. The private model now follows the analytical aliquot through to the gel. Its exact PCR primer orders and occupied sites remain unassigned.

### Transposase supply and adapter loading

The defining Methods delegates production of Tn5 to Picelli 2014 and
describes adapter loading in solution after enzyme production. Picelli's
Results section on active Tn5 production and Figure 1A–B identify the
purified, tag-cleaved transposase. This defines the enzyme stock entering
the local methylated A/B adapter-loading step. Exact stock occupancy after
loading remains open. The cited Adey–Shendure assembly procedure still
needs review for its stated scope. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581052/)
[Picelli 2014, Results and Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4248319/)


## Local Klenow repair contact

Spektor et al. Figure 1B–C shows discontinuities after tagmentation and
copying during Klenow end repair. The model draws one selected ME-A end
using the printed methylated adapter and a recessed genomic strand
opposite the nine-base Tn5 gap. The next state follows that same strand
through the genomic gap and into the adapter copy. The Methods use
5-methyl-dCTP in this reaction, so any newly incorporated C in the
depicted copy is 5mC. The opposite fragment end and MErev occupancy are
outside this local view.

## Conditional amplified strands through Qubit allocation

The published methyl-ATAC-seq Methods and Supplemental Table S3
support the protected local adapter anchors drawn through the first PCR
copies. The selected duplex view now stays visible through the final
AMPure cleanup and in the retained post-Qubit library. This is the
representative copied molecule and is not an assignment of all product
classes, the actual index combination, or sequencing primer occupancy.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581052/)

### Checkpoint 4040 source follow-up

The selected parental HCT116 methyl-ATAC replicates (GSM3593806 and
GSM3593807) correspond to four NextSeq 500 runs. The SRA
`Statistics/Read` entries for SRR8544484–SRR8544487 each show one
populated read per spot at 76 bases with zero length standard
deviation. The other entry is empty. The article reports single-end
75-base reads. The cause of the one-base difference, exact sequencing
primer positions, and index acquisition remain open. The DKO and
Omni-ATAC comparators are outside this assignment. No reads were
sampled. [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE126215)
[First parental replicate archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR8544484&rettype=full&retmode=xml)
[Second parental replicate archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX5346590&rettype=full&retmode=xml)
The named D5030T kit guide describes column recovery and on-column
desulfonation before elution. The 600410-12 Rev. A.01 manual confirms that
PfuTurbo Cx can copy through template uracil. These sources support the
represented workup and catalyst role. Historical study revisions, precise
primer placement and index cycles remain open.
[Zymo D5030T guide](https://files.zymoresearch.com/protocols/_d5030t_d5030_d5031_ez_dna_methylation-lightning_kit.pdf) ·
[Stratagene PfuTurbo Cx guide](https://www.agilent.com/cs/library/usermanuals/Public/600410-12_PfuTurboCxHotstart_Manual.pdf)

## Protected gap fill and the cited loading precedent

The defining Methods name Klenow fragment (3′→5′ exo−) but print M2012S.
NEB's product specification v1, effective August 2015, gives M0212S for
that named enzyme. The graph uses the enzyme name and labels M0212S as
the likely intended catalogue number. The gap-fill DNA picks up synthetic
5mC at copied C positions before conversion. The open view follows that
material from the size-selected DNA to single-end NextSeq acquisition,
with the earlier tagging and pre-conversion QC in separate disclosures.
[Published methyl-ATAC Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581052/) · [NEB product specification, 2015 revision](https://www.neb.com/en/-/media/catalog/specifications/m/0/m0212s_l_v1.pdf)

Adey and Shendure's Methods use a 16-base duplex interval in their
Tn5mC-seq assembly, followed by oligo replacement. The 2019 study uses its
own methylated A/B stocks and the full MErev contact printed in Table S3.
The predecessor supplies context for the assembly, with native stock
occupancies, exact occupied primer contacts and index acquisition open.
[Adey and Shendure, Methods](https://krishna.gs.washington.edu/documents/adey_genome_research_2012.pdf) · [Defining article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581052/)

## Hold review for publication (2026-12-20)

The remaining source hold covered native assembly, library geometry and acquisition
settings. The procedural sources the Methods delegate to have all been read in earlier
bounded passes and rechecked here: Picelli 2014 (Tn5 production), Adey and Shendure 2012
(Tn5mC-seq assembly context), Corces 2017 (Omni-ATAC lysis and wash), Suzuki 2018
(BS-tagging methyl-dCTP fill-in), the Zymo D5030T guide and Agilent 600410-12 Rev. A.01.
Lu et al. 2015 (Epigenomics 7:47, T-WGBS) is cited only as "similar to" for an end repair
whose enzyme, units, buffer, nucleotides, time and temperature are all printed in the
methyl-ATAC Methods. It supplies no procedural input and is outside the procedural scope.
AMPure XP cleanups are standard bead selections at printed ratios. The i5/i7 primers are
the printed Nextera index families; their standard Illumina handles need no exact manual
revision (user decision, 2026-12-20).

The hold is therefore discharged as modelled at the sequenced library. Open questions
remain open and are stated on the page: study index members and lengths, loaded
transposome populations, exact index cycles, and the primers of the analytical Taq QC
PCR (Figure S6A names only the polymerase). Two published discrepancies are declared on
the page and in the central register: the printed Klenow catalogue number M2012S versus
the NEB M0212S product, and the published 75-base read versus the four 76-base
parental SRA runs.
