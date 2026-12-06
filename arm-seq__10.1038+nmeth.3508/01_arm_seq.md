# ARM-seq: AlkB-sensitive RNA recovery

Cozen et al., *Nature Methods* (2015), [doi:10.1038/nmeth.3508](https://doi.org/10.1038/nmeth.3508).

The graph traces matched pretreatments through the named NEBNext small-RNA library workflow, size selection, analytical QC and MiSeq loading. The vendor-family 3′ adapter and RT-primer bodies are inferred study assignments.

## Source reading

- Published author-manuscript article `nmeth.3508_PMC4553111.pdf.txt`: abstract 28–35; Introduction 85–108; Discussion 272–297; Methods 315–402 (AlkB purification, biological RNA preparation, AlkB treatment, separate primer-extension assay, library preparation); read processing 403–426 and differential analysis 458–465.
- Published Springer figure supplement `nmeth.3508_41592_2015_BFnmeth3508_MOESM407_ESM.pdf.txt`: Supplementary Figure 1, lines 1–13, AlkB activity and fresh cofactors; Figures 2–5 captions, lines 15–65, fragment/modification interpretation. The author-manuscript DOC counterpart starts with the same figure captions; it is not an independent chemistry method. Remaining figure panels/captions were not fully inspected.
- Published workbook `nmeth.3508_41592_2015_BFnmeth3508_MOESM408_ESM.xlsx.txt`: first sheet heading and opening rows only; this is an expression/count result table, not an inspected library oligo table. Other sheets and MOESM409/410 workbooks are deferred. Supplementary Table 5, explicitly cited for primer-extension oligos, remains uninspected.

The latest bundle scraper identifies published substrate fragments in the result tables. These sequences describe recovered RNA, with separate evidence needed for library oligos. Supplementary Table 5 is cited for the primer-extension validation assay.

## Chemical distinction

🟢 E. coli AlkB removes several RT-blocking methylations, including m1A, m3C and m1G, before conventional small-RNA sequencing. Differential abundance between treated and untreated samples exposes modification-sensitive recovery. It does not identify every modification chemically or quantify a modification from an invented per-base mismatch signal. The article explicitly distinguishes ARM-seq from methods relying on RT misincorporation (Discussion 292–297).

🟢 Supplementary Figure 1 also shows that stops at modifications outside this treatment's scope can become more visible after dominant blocks are removed. No blanket claim of complete demethylation or restoration of all RNA molecules belongs in the model.

## Source-defined preparation

1. 🟢 The paper prepares bulk yeast or human RNA. Independent cultures or technical replicates remain distinct biological designs; neither creates a different protocol chemistry.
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
adapter, 5′ ligation, reverse transcription and indexing PCR, in that order.
The [E7300S/L manual v5.0, May 2018](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)
oligo table gives the 5′-adenylated and 3′-amine-blocked 3′ adapter and its
SR RT primer. The current [NEB E7300/E7580/E7560/E7330 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2)
lists both bodies for all four product entries. A
[later author-deposited preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4154322)
that cites the 2017 method reports a trimming motif matching the 3′
adapter through its first 20 bases.

🟡 The schematic uses 5′-rApp{{= arm_seq.ADAPTER_3.top }}-NH₂-3′
and 5′-{{= arm_seq.RT_PRIMER.top }}-3′ as inferred 2015 assignments
from those sources. The primer anneals to both ligated and excess
free adapter. Its retained copy primes RT. The historical 5′ adapter
body, kit catalogue choice and revision, exact PCR primers, and
first-copy PCR geometry remain open. No reads were sampled.

🟢 MiSeq paired-end reads are reported. 🟡 Their analyzed content is overlapping RNA-insert sequence after adapter and barcode removal. Exact cycle counts, index read(s), barcode width, native end requirements and run-primer identities are deferred. No exact molecular library or cut-and-paste sample-sheet index is exposed by this partial model.

## Ancestry candidates and follow-up

No direct ancestry relation to DM-tRNA-seq is asserted: shared AlkB use and related publication dates are insufficient, and their downstream chemistries differ.

Candidate `arm-seq__10.1038+nmeth.3508` → `pandora-seq__10.1038+s41556-021-00652-7` is plausible only for demethylation-enabled small-RNA recovery. Existing PANDORA notes support the comparison but the defining PANDORA original's citation and inheritance statement were not re-read here, so this is an inferred candidate awaiting original-source review, with no exact buffer/enzyme/kit inheritance established.

Deferred: identify the specific 2015 kit edition and selected index primers, inspect remaining linked materials and validation-only Table 5, and assign actual sequencing priming when justified. No confirmed-absence claim follows from this capped pass.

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

The normal publication gate passes. Full workflows and unresolved kit/analytical
chemistry warnings remain visible on the public page. MiSeq paired-end is
source-positive; exact cycles, index meaning/width and whole read landing stay
unassigned. No universal demethylation yield, site-specific mutation signature
or native-end repair is implied.

### Gel recovery and analytical dilution

The Methods specify 2% SizeSelect E-Gels with a 50 bp ladder.
The contemporary Life Technologies reference describes collecting
the selected band from the lower recovery well. Both workflows
now follow that DNA into column cleanup and concentration, with
the ladder kept in its marker lane. A withdrawn aliquot is then
diluted for BioAnalyzer. The concentrated stock supplies the
separate sequencing allocation. The Methods leave the diluent
and analytical volumes unspecified.
[ARM-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4553111/)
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
The January 2013 E7300S/L manual v1.2, steps 14–15, heat-inactivates
reverse transcriptase and adds the PCR reagents to the same reaction
mixture. The reference workflow now shows the first-strand cDNA paired
at the inferred SR RT-primer interval, then follows that cDNA into PCR
through the heat-inactivation step. The preparation retains the RNA
and other RT constituents. Their post-heating occupancy, the exact
2015 kit edition and the PCR primer contacts remain unresolved.
[NEBNext E7300S/L manual v1.2, pp. 5–6](https://www.yumpu.com/en/document/view/11511314/manual-nebnext-multiplex-small-rna-library-prep-set-for-illumina-)

The E7300 guide takes the heat-inactivated reverse-transcription mixture
directly into PCR. The diagram shows the retained cDNA and RNA in that
mixture. The post-heating RNA–cDNA occupancy remains unassigned.
