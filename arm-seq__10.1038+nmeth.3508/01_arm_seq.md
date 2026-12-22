# ARM-seq: AlkB-sensitive RNA recovery

Cozen et al., *Nature Methods* (2015), [doi:10.1038/nmeth.3508](https://doi.org/10.1038/nmeth.3508).

The graph follows bulk RNA from an independently grown S. cerevisiae BY4741 culture through matched pretreatments, the named NEBNext small-RNA library workflow, size selection, library recovery and MiSeq loading. It shows an inferred E7300-family library, including both adapter-derived read sites and the PCR-derived physical ends.

## Source reading

- [Published version of record](https://link.springer.com/content/pdf/10.1038/nmeth.3508.pdf), archive text `nmeth.3508-springer-vor.pdf.txt`: Online Methods on yeast RNA 1144–1150, matched treatment 1164–1173, library preparation and read processing 1188–1213. These sections confirm the selected yeast preparation and the named kit family from the accepted manuscript.
- Accepted manuscript `nmeth.3508_PMC4553111.pdf.txt`: abstract 28–35; Introduction 85–108; Discussion 272–297; Methods 315–402; read processing 403–426 and differential analysis 458–465.
- Published Springer figure supplement `nmeth.3508_41592_2015_BFnmeth3508_MOESM407_ESM.pdf.txt`: Supplementary Figure 1, lines 1–13, AlkB activity and fresh cofactors; Figures 2–5 captions, lines 15–65, fragment/modification interpretation. The author-manuscript DOC counterpart starts with the same figure captions; it is not an independent chemistry method. Remaining figure panels/captions were not fully inspected.
- Published workbook `nmeth.3508_41592_2015_BFnmeth3508_MOESM408_ESM.xlsx.txt`: first sheet heading and opening rows only; this is an expression/count result table, not an inspected library oligo table. Other sheets and MOESM409/410 workbooks are deferred. Supplementary Table 5, explicitly cited for primer-extension oligos, remains uninspected.

The latest bundle scraper identifies published substrate fragments in the result tables. These sequences describe recovered RNA, with separate evidence needed for library oligos. Supplementary Table 5 is cited for the primer-extension validation assay.

## Chemical distinction

🟢 E. coli AlkB removes several RT-blocking methylations, including m1A, m3C and m1G, before conventional small-RNA sequencing. Differential abundance between treated and untreated samples exposes modification-sensitive recovery. It does not identify every modification chemically or quantify a modification from an invented per-base mismatch signal. The article explicitly distinguishes ARM-seq from methods relying on RT misincorporation (Discussion 292–297).

🟢 Supplementary Figure 1 also shows that stops at modifications outside this treatment's scope can become more visible after dominant blocks are removed. No blanket claim of complete demethylation or restoration of all RNA molecules belongs in the model.

## Source-defined preparation

1. 🟢 The selected route uses bulk RNA from BY4741 budding yeast. The paper processed three independently inoculated cultures separately.
2. 🟢 Treat 50 µg bulk RNA with 50 µg AlkB in 200 µl containing 50 mM HEPES-KOH pH 8, 75 µM ferrous ammonium sulfate pH 5, 1 mM α-ketoglutarate, 2 mM sodium ascorbate and 50 µg/ml BSA, for 100 min at 37 °C. Prepare the reaction buffer fresh. Matched untreated controls receive AlkB storage buffer.
3. 🟢 Stop with EDTA/ammonium acetate, extract with phenol, precipitate with ethanol, wash the retained pellet and resuspend it in water. The Methods do not specify the pellet wash formulation.
4. 🟢 MirVana selects RNA below 200 nt; concentration and DNase I precede column cleanup. The paper gives 1 µg RNA input to NEBNext Small RNA Library Prep Kit for Illumina.
5. 🟢 E-Gel size selection retains libraries corresponding to 18–120 nt RNA inserts, followed by BioAnalyzer QC and Illumina MiSeq paired-end sequencing (Methods 376–402). Reads are adapter/index trimmed and merged before mapping; analyzed merged inserts are at least 15 nt (407–410).

The source-qualified graph retains physically rejected extraction and small-RNA selection material as waste, with separate matched control and treated producer paths through actual DNA-library outputs. Its RNA states describe a variable population, not fabricated tRNA sequences or residue positions. The graph does not assume treatment repairs native RNA ends. It does not import DM-tRNA-seq's mutant enzyme, TGIRT reaction, template-switch starter or circularization.

## Inventory and read layout

The 2015 Methods names NEBNext Small RNA Library Prep for Illumina.
The same group’s [2017 detailed protocol](https://escholarship.org/uc/item/5h07t9bb)
§§2.5 and 3.6 names the NEBNext Multiplex Small RNA Library Prep Set and
delegates library preparation to kit instructions. It also reports a
60 °C RT modification and 15 PCR cycles for that later protocol. Those
settings are scoped to that source.

The [NEB E7300S/L vendor manual v1.2, January 2013](https://www.yumpu.com/en/document/view/11511314/manual-nebnext-multiplex-small-rna-library-prep-set-for-illumina-)
pp. 4–6 gives 3′ ligation, annealing of the SR RT primer to excess 3′
adapter, 5′ ligation, reverse transcription and indexing PCR in that order.
The component entries in that 2013 guide and the oligo table on p. 18 of the
[E7300S/L manual v5.0, May 2018](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)
agree on these orders and common arms. The six variable bases represent
the index-primer family. The 2015 article and the later protocol leave
the study's selected index and exact kit edition open.

| E7300 component | Vendor order, 5′ to 3′ |
|---|---|
| 3′ SR adapter | `rAppAGATCGGAAGAGCACACGTCT-NH₂` |
| 5′ SR adapter | `rGrUrUrCrArGrArGrUrUrCrUrArCrArGrUrCrCrGrArCrGrArUrC` |
| SR RT primer | `AGACGTGTGCTCTTCCGATCT` |
| SR PCR primer | `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG-s-A` |
| Index PCR primer family | `CAAGCAGAAGACGGCATACGAGAT[6-nt index]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-s-T` |

The vendor's `-s-` denotes a phosphorothioate bond. The current
[NEB E7300/E7580/E7560/E7330 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2)
also lists the 3′ adapter and RT-primer bodies for all four product entries. A
[later author-deposited preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4154322)
that cites the 2017 method reports a trimming motif matching the 3′
adapter through its first 20 bases.

🟡 The inferred 5′ adapter copy gives the first-strand cDNA a landing site
for the SR PCR primer. Its extension copies the insert and the RT-primer
interval. The index PCR primer anneals to that daughter, supplying its
index and P7 arm. The subsequent duplex has both flow-cell ends.

🟢 The published Online Methods identify paired-end MiSeq sequencing at
the UC Davis DNA Technologies and Expression Analysis Core. Their mapping
workflow removes barcoding indices and adapter sequence, merges the mates
with SeqPrep, and selects merged reads corresponding to RNA inserts of
at least 15 nt for analysis. 🟡 In the E7300-family model, Read 1 enters
from the 5′ SR adapter-derived interval and Read 2 from the opposite arm.
The contacts are inferred from the library bases. The actual loaded primer
orders, index acquisition and cycle counts remain open. FASTQs are deposited
under SRP056032. No reads were sampled during this pass.

## Ancestry candidates and follow-up

No direct ancestry relation to DM-tRNA-seq is asserted: shared AlkB use and related publication dates are insufficient, and their downstream chemistries differ.

Candidate `arm-seq__10.1038+nmeth.3508` → `pandora-seq__10.1038+s41556-021-00652-7` is plausible only for demethylation-enabled small-RNA recovery. Existing PANDORA notes support the comparison but the defining PANDORA original's citation and inheritance statement were not re-read here, so this is an inferred candidate awaiting original-source review, with no exact buffer/enzyme/kit inheritance established.

Open source checks include the specific 2015 kit edition and selected index, validation-only Table 5, and actual sequencing primers. Nature's version-of-record PDF requires subscription access. The accepted manuscript supplies the Methods used here. [Publisher PDF](https://www.nature.com/articles/nmeth.3508.pdf)

## Bounded source-qualified public preparation

The implementation uses the same closed associated author manuscript
(Methods 340–402) and selected publisher Figure 1 caption. The earlier preparation pass did not establish whole final-version/manuscript equivalence. The source's separate radiolabeled primer-extension
assay remains excluded from the NGS recipe.

Actual matched 50 µg RNA allocations precede AlkB treatment or storage-buffer
control. Fresh iron, alpha-ketoglutarate, ascorbate and molecular BSA contributions
remain physical inputs. Stop-buffer, extraction, precipitation and selection
fates are explicit. The source describes a 25 µg concentrated RNA stock, a
10 µg DNase allocation and a 1 µg kit input. Nominal untransferred stocks are
retained without inventing cleanup yields, mass normalization or disposal.

The named historical NEBNext kit is expanded through the documented
ligation, primer annealing, RT and PCR stages, with the sequence scope
described above. Both actual DNA
library paths then undergo source 2% E-Gel selection, column cleanup, analytical
BioAnalyzer dilution and separate sequencing-loading/stock allocations.

### Gel recovery and analytical dilution

The Methods specify 2% SizeSelect E-Gels with a 50 bp ladder.
The contemporary Life Technologies reference describes collecting
the selected band from the lower recovery well. Both workflows
now follow that DNA into column cleanup and concentration, with
the ladder kept in its marker lane. A withdrawn aliquot is then
diluted for BioAnalyzer. The concentrated stock supplies the
separate sequencing allocation. The Methods leave the diluent
and analytical volumes unspecified.
[Published ARM-seq Methods](https://link.springer.com/content/pdf/10.1038/nmeth.3508.pdf)
· [Life Technologies MAN0006812, 2012](https://assets.fishersci.com/TFS-Assets/LSG/manuals/egel_sizeselect_qrc.pdf)

### BioAnalyzer chip inputs and outputs

The library Methods specify the Agilent High Sensitivity DNA kit.
Agilent's G2938-90321 Rev. B guide (2013, pp. 14–19 and 21–23)
identifies the gel-dye chip, the marker, a ladder in its own well and
electropherograms from the run. The graph follows each diluted aliquot
to the analytical chip, distinguishes the traces from the spent
physical chip and preserves the concentrated stock for sequencing.
Study-specific dilution and loading quantities remain open.
[Agilent High Sensitivity DNA Kit Guide](https://www.agilent.com/library/usermanuals/Public/G2938-90321_SensitivityDNA_KG_EN.pdf#page=14)

### Reverse-transcription mixture entering PCR

The 2015 ARM-seq Methods name the NEBNext Small RNA Library Prep Kit.
The January 2013 E7300S/L manual v1.2, steps 14–15, allows immediate
PCR or heat inactivation at a stopping point. Both routes use the same
RT mixture for PCR. The diagram follows the retained cDNA and co-present
RNA. The study's choice of handoff and hybrid occupancy remain open.
[NEBNext E7300S/L manual v1.2, pp. 5–6](https://www.yumpu.com/en/document/view/11511314/manual-nebnext-multiplex-small-rna-library-prep-set-for-illumina-)
