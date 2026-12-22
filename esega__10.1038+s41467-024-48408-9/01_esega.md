# ESEGA — selected single-stranded ZP1 preparation

Defining publication: [Enzyme-assisted high throughput sequencing of an expanded genetic alphabet at single base resolution](https://doi.org/10.1038/s41467-024-48408-9), 2024.

This private partial model uses the published main article, especially 129–145, 233–251 and 277–295, and published Supplementary Information Table 1 (original p5; sequence and red barcode annotations inspected) and Table 2 identity/p6. Two originals were counted before opening; the source investigation is closed. The mandatory scraper's hits were checked against those originals. No preprint, peer-review file, reporting summary or Source Data workbook supplies chemistry here. This is not a complete linked-source or missing-information review.

🟢 ESEGA sequences synthetic DNA containing Z and P using differential APOBEC treatment and a nonstandard PCR nucleotide pool. The selected source route is single-stranded ZP1, deaminated, with the five-triphosphate readout discussed in Results/Fig3. Untreated controls, four-triphosphate readout, double-strand separation and upstream six-triphosphate synthesis remain distinct source branches. The model does not infer that every molecule takes the intended path.

🟢 Table 1 gives this ZP1 ordering verbatim:

```
TAAGATGAGAGTTGAGGAGAGTTACGTGZACGCPTPGTCAZCACAGTATAGTAGTGTAAGTAGATAGTGGA
```

Z/P remain literal synthetic-base identities in a chemical-state declaration. They are not Ns or ordinary C/G in the input. The shared ACGTU Scene/topology alphabet cannot presently describe these bases as fully typed paired segments, so full synthetic-template geometry is unassembled locally rather than silently normalized.

🟢 Main247 denatures 20µl 1µM DNA with 4µl formamide at85°C10min, then ice; adds100µl premix containing APOBEC and incubates37°C3h. Bead cleanup, column cleanup and direct heat inactivation90°C60s are alternative continuations. The model selects direct heat, then the source dilution and1µl transfer. It does not insert an extra cleanup or assume complete conversion/complete template removal.

🟢 Main251 gives four-triphosphate PCR as0.2mM each A/C/G/T, and the five-triphosphate pool as those four plus0.05mM dZTP, without dPTP. The upstream six-triphosphate synthesis pool is a separate experiment. P supports first-round Z incorporation; subsequent copying can yield G. Expected synthetic Z:P readout is C:G, while deaminated ordinary C:G can be read T:A. Chemical U and PCR-reported T are distinct. Source measurements do not establish a deterministic complete transformation of every molecule.

🟢 Main279 describes a50µl length-extension PCR:5µl each A1-100 and B1-100 (500nM),1µl template,25µl2×TaKaRa Taq master mix atpH8.9 and14µl water. Programme:95°C1min, then10cycles95°C15s/60°C10s/72°C30s. Results identifies the five-triphosphate route; this general preparation paragraph describes a standard master mix without an explicit dZTP supplementation volume. The selected model records the five-nucleotide chemistry and leaves that premix/addition bookkeeping unassigned; it does not silently identify the general master mix with a complete disclosed five-triphosphate formulation.

🟢 Whole A1-100 and B1-100 source orderings, including every fixed internal base, are local fixtures checked against the same SI:

```
ATGATGAAGCCTGAAGTTCCAGATTCCCATCAGTGATTCTGCGCTGATCATGCTGTATGCCATGTGCATCCTCACCTAAGATGAGAGTTGAGGAGAGTTA
GGTGTTAGTCTTGCTGTTGCTGTGACCTCCGAGAAGTGGGTGGCTTATCCAATCGGTAGTAGCGGTGACCTTCTGCTCCACTATCTACTTACACTACTAT
```

🟢 Five µl of the50µl product enters a new tube with0.5µM barcoded primers and fresh TaKaRa master mix. The untransferred45µl is explicit. Barcoding PCR:95°C1min,12–20cycles95°C15s/58°C10s/72°C30s, with EvaGreen monitoring. The second-PCR nucleotide formulation is unassigned rather than inherited automatically from the first reaction.

🟢 Main279 points to Supplementary Table2, while actual A1/B1 single-strand barcoded orderings are in Table1 p5; Table2 p6 lists the distinct double-strand C/D/FAM/Cy5 components. The selected model uses the actual Table1 A1/B1 orderings. Whole representative members are:

```
ACACTCTTTCCCTACACGACGCTCTTCCGATCTGAGTCCATATGATGAAGCCTGAAGTTCCA
GACTGGAGTTCAGACGTGTGCTCTTCCGATCTCTTCACGAGGTGTTAGTCTTGCTGTTGCT
```

The red eight-base sample identifiers are A:GAGTCCAT/TAGTCGAG/CCGATACG/TTGCACTG/GAAGATTC and B:CTTCACGA/TGAAGCTC/GAGATGCT/GCAGTATC/AACTCGTC. Each complete family member is checked as a whole source ordering; the code imports the canonical Illumina handles and retains the full source binding tails, including their terminal base beyond the shorter A1-primer/B1-primer rows. These are sample indexes, not random UMIs. The selected sample's family member and any A/B pairing are unassigned; the graph does not add all five members to one experiment.

🟢 A15%PAGE-urea/TBE aliquot is analytical; the production library undergoes2%agarose and QIA gel extraction. These are separate physical allocations. GENEWIZ Amplicon-EZ supplies the reported NGS. Historical service finishing, full P5/P7 geometry, actual index-acquisition/read layout and run length are unassembled. Current vendor documentation is not substituted for the historical service.

🟡 Source order and intended conversion classes are modeled. Whole Z/P-containing molecular products, exact copying/primer landing and population yields are not validated. No missing-information or source-absence claim is made. Shared handles do not establish ancestry; linked historical service and component-method reading remains deferred.

## Sequencing service handoff

The published Methods identify gel-purified amplicons as the material
submitted to GENEWIZ Amplicon-EZ. The model records the submission before
acquisition and leaves internal service preparation and loading unassigned.
The analysis merges reads before filtering by the internal amplicon
barcode. That filtering step does not establish a separate index read.
Instrument, cycle counts and acquired index roles remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11094070/)

## Figure 3D archive and readout

The selected ZP-1 analytical library is SRX24354113 / SRR28789876.
SRA lists HiSeq 2000 and one variable-length archived read field with a
mean of 248.33 bases. The Methods describe merging reads and then checking
the internal sample barcode. The archive leaves the relationship between
its single field and the instrument mates unresolved. Figure 3D Source Data
list the bases called at each position for the separate preparations.
Native adapter ends, mate cycles and index acquisition remain open.
No reads were sampled.
[Article and Figure 3D Source Data](https://doi.org/10.1038/s41467-024-48408-9) · [Selected archive](https://www.ncbi.nlm.nih.gov/sra/SRR28789876)

### Scope of the Figure 3D archive

The selected enzyme-treated sample, SRR28789876, is distinct from the
two Figure 3D comparison libraries, SRR28789887 and SRR28789888.
All three are listed under synthetic sample SAMN41071046 on HiSeq 2000.
Their individual records each describe one variable-length read field
and use R1 in the filename. The project experiment titles reviewed
give no matching R2 for the selected preparation. The Methods describe
using merged reads for the analysis. The records leave the relationship
between the stored fields and the merged analysis input unassigned.
[Project](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1104196) ·
[Selected run](https://www.ncbi.nlm.nih.gov/sra/SRR28789876)

## Library finishing review (2026-12-21)

🟢 Methods (PMC11094070 lines 279–295): the barcoding PCR adds "barcode and NGS adapter"; the gel-purified products are submitted to GENEWIZ for sequencing, and the reads are merged with USEARCH.

🟡 The A1-Bod primers carry the TruSeq Read 1 sequence and the B1-Bod primers carry the Read 2 sequence ({{= chem.B_HANDLE }}), so the submitted amplicons have partial Illumina adapters.

🔴 Still held. The article does not say how the service completed the P5/P7 ends or whether it added i5/i7 indexes, and that choice changes the final library drawn. The GENEWIZ/Azenta Amplicon-EZ partial-adapter service specification for the study period is needed. The page also still lacks a visible workflow and final library.

## Connected workflow and readout (2026-12-22, drawing round)

This section supersedes the 2026-12-21 hold above, which stays as history.

🟢 The Methods say the deamination follows the NEB Enzymatic Methyl-seq kit manual. The current E8015 v2 manual (sections 1.7A and 1.8) was read for the chemistry. It uses formamide denaturation at 85 °C, chilling, then APOBEC deamination of C to U on the single strand. The study's own volumes (20 µL DNA, 4 µL formamide, 100 µL premix, 37 °C 3 h) are used. Under the 2026-12-20 rule, standard vendor chemistry does not need the study-era manual revision.

🟢 A1-100 ends with the first 24 bases of ZP-1. The last 24 bases of B1-100 are the reverse complement of the last 24 bases of ZP-1. Neither overlap contains C, so deamination does not change the primer contacts. B1-100 primes on the treated strand. A1-100 primes on that copy. The length-extended amplicon is 223 bp: A1-100, the 23-base ZP-1 core and the B1-100 complement.

🟡 The drawn core is the expected class reported in Results Fig. 3 and Supplementary Fig. 9A, with deaminated C read as T, Z as C and P as G: {{= chem.transliterated_core() }}. The amplicon population also holds incompletely converted copies. Figure 3D reports the base fractions at each position.

🟢 A1-Bod and B1-Bod end in the first 21 bases of A1-100 and B1-100. Each adds an eight-base barcode and an Illumina read site. A1-Bod adds the complete TruSeq Read 1 site. B1-Bod adds the 3′ 32 bases of the TruSeq Read 2 site, so the TruSeq Read 2 primer would pair over 32 of its 34 bases. This is the partial-adapter format that GENEWIZ Amplicon-EZ accepts. The barcode members used for ZP-1 are not reported and are drawn as N.

🟡 GENEWIZ adds the flow-cell ends with its own service procedure. The study does not modify that procedure and no reviewed source discloses it. The page draws the submitted amplicon as the library. TruSeq Read 1 and Read 2 are shown as candidate primers. Read cycles and any service index reads are not reported. SRR28789876 stores one variable-length field with a mean of 248.33 bases, consistent with merged mates.

Published discrepancy: the Methods (NSG of AEGIS DNA) cite Supplementary Table 2 for the barcoded primers. The A1-Bod/B1-Bod families are in Supplementary Table 1. Table 2 lists the C-bod/D-bod primers of the C-100/D-100 templates. The model uses Table 1, the only primers whose 3′ ends match A1-100 and B1-100. The discrepancy is declared in the graph and shown on the page.
