# NJU-seq: selected HeLa MgR/no-MgR preparation

Tang et al., **An integrative platform for detection of RNA 2′-O-methylation reveals its broad distribution on mRNA**, DOI10.1016/j.crmeth.2024.100721.

## Sources and selected boundary

🟢 Published PMC10985248, Fig1 and Methods504–508 were inspected; one original, investigation closed. The source-bundle scraper was run (351candidates/10files; a16MB result table was skipped by its normal size limit). Scraper hits from uninspected data tables are not source evidence. Source analytical substrates, qPCR/RTL-P and Nm-VAQ chimera-probe assays are distinct from the production sequencing route. Supplementary FigS1 and TableS5 were identified but not read as production-oligo authorities. This is not a full linked-source or missing-information audit.

🟢 NJU-seq uses Mycoplasma genitalium RNaseR (MgR) to generate3′ endpoints enriched at Nm+1. Its important preparation boundary is ligation of an RNA tail before MgR digestion, followed by post-digestion5′ phosphorylation and NGS library preparation. The no-MgR NC is a matched preparation, not another protocol; a source-described pause does not establish perfect specificity, quantitative recovery or an exact molecular product for every RNA.

## Literal reagent and end limits

🟢 Methods508 prints the poly(A)-ssRNA adaptor as **`pAGCUAAAAAAAAAAAAp`**, added at3µl25µM per1µgRNA and ligated16°Covernight. The inventory retains the RNA letters, twelve-A tract and both terminal p marks as printed; it does not silently replace the reagent with an unblocked oligo(A) or an Illumina adapter.

The complete fragmentation-end state, tail-ligation catalyst/conditions, terminal-phosphate handling and MgR entry/product topology remain unassembled. Both printed tail phosphate marks are displayed in the partial end inventory, while the ligation geometry is explicitly unavailable. The source T4PNK is **3′-phosphatase minus** and is used after MgR/control workup for5′ phosphorylation; a preceding or following3′-end-healing reaction is not invented. No claim that an end-processing detail was unpublished is accepted.

## Order and physical fates

🟢 Selected HeLa route uses15µgRNA; the source's other samples use10µg. Methods504 describes H/M/R rRNA-probe hybridization95°C2min→22°C0.1°C/s/5min, RNaseH37°C30min and repetition “5/3 times.” The assignment of those two repeat counts and total fresh-stock additions is left unassembled, rather than guessed. DNaseI2U37°C30min follows, then VAHTS RNA Clean Beads. Cleavage products remain until physical workup; successful depletion is not asserted complete.

🟢 Methods508: fragment95°C10min →literal NaOAc/glycogen/ethanol workup →select1µg for each TR/NC preparation →ligate poly(A)-ssRNA tail →MgR30µg/60µl37°C30min or the same procedure without MgR →RNA Clean&Concentrator5 →5′PNK →historical NEBNext SmallRNA LibraryPrep Set for Illumina →6%PAGE →X-Ten sequencing. Untransferred fragment stock and actual workup/gel fractions remain explicit; no downstream count filter is presented as physical removal of RNA.

🟢 PNK mixture is39µlRNA,5µl10×buffer,5µl10mMATP and1µl3′-phosphatase-minusT4PNK. The Key Resources Table identifies the kit as NEBNext Multiplex Small RNA Library Prep Set for Illumina (E7580). The 2018 NEB protocol for the named kit supplies the reference reaction order described below. The study-specific revision and adapter or primer assignments remain open.

## Endpoint and open scope

🟢 The literal source phrase is “Fragments smaller than50nt” extracted from6%PAGE after the kit boundary. The graph sends the PAGE-recovered fraction of each arm to sequencing and leaves insert-versus-whole-library sizing unassigned; it does not silently correct the threshold or claim a sequencing-ready complete molecule below50nt. Source names Illumina X-Ten but not an assigned run/index mask here. Complete end geometry and study-specific library assignments remain open.

## Source-qualified public preparation page

Source-qualified public page adds literal shared-preparation/TR/NC inventories with original selected SourceItem retained and covered. Both source terminal p marks on the whole polyA-ssRNA tail remain. Actual precipitation reagents and PNK ATP/buffer are explicit; PNK3primephosphataseminus is not used to invent RNA3primehealing. Untransferred fragmentedRNA has unresolved fate, not an invented storage instruction. Actual separate TR/NC producers continue through the source historical kit interface; full kit chemistry/read masks remain unassembled. Source5/3 repeat assignment and less50nt PAGE interpretation are publicly qualified. No broad source obligation waived.

The public page includes a preparation overview, known molecular components, read scope and a collapsed complete workflow with unresolved-chemistry warnings. Full occupied molecules are not supplied as invented biological sequences. This page is a capped source-supported preparation declaration, not a full linked-original or missing-information audit.

## Visible treated/control molecular preparation — 17 November 2026

Re-read the published defining original PMC10985248 Results128/Fig1A–C and
Methods504/508. Mandatory bundle scraping was rerun; the large result workbook
mmc5 exceeded the ordinary scan size and is not treated as an inspected library
oligo table. No sequence-absence conclusion follows. The literal poly(A)-RNA
tail was checked directly in Methods508; both terminalpmarks remain represented.

The page now shows connected molecular classes for rRNA depletion/DNase cleanup,
RNA fragmentation/physical precipitation, actual matched1µg allocations, incoming
RNA-tail ligation, treated versus no-MgR processing, cleanup, post-digestion5′PNK,
historical kit construction and source PAGE/sequencing boundary. The source MgR
stop class is explicitly **Nm+1**, one residue3′of Nm; the methylated residue itself
is not silently equated with the accumulated RNA endpoint. The direction is
3′to5′degradation, not a polymerase-extension arrow or an invented base conversion.

Native fragmentation end chemistry, tail-ligation/sealed ends and MgR entry from
the literalp-ended reagent remain unresolved. The diagram therefore does not
silently remove the terminalp, manufacture a3′OH substrate, infer a missing
phosphatase or claim that every molecule stops perfectly. Post-digestionPNK is
3′phosphatase-minus and cannot be used to repair an earlier unassembled3′end.
The source's5/3depletion repetition notation, literal precipitation amounts and
PAGE“smaller than50nt” wording remain visible and unnormalized. Neither a
complete historical kit/read map nor a complete source/absence review is asserted.


## The E7580 library reactions

The 2018 manufacturer protocol for the named E7580 kit ligates the 3′ SR
adaptor first. The SR RT primer then anneals to excess free 3′ adaptor,
masking it before 5′ adaptor ligation. The primer already present in the
reaction supplies reverse transcription with ProtoScript II. LongAmp Taq
PCR adds the library index. The schematic follows those operations
independently for treated and control RNA before the reported PAGE
selection. The guide requires compatible 5′ phosphate and 3′ hydroxyl
ends for ligation and specifies ATP-free input. The paper adds ATP during
PNK and leaves any removal before library preparation unassigned. The
study's exact RNA end classes, occupied products
and selected primers remain open.
[NEB E7580 protocol, version 1](https://doi.org/10.17504/protocols.io.t7qermw)

The E7580 kit-family oligo table supplies a checkable 20-base terminal
contact between the common SR PCR primer and the complement of the 5′ SR
adapter. The public page shows that reference contact. The study's
occupied sites, exact lot and indexed primer remain open.
[NEB small-RNA kit-family manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=b5bb668e4a334d62afc95086500dfe5e)


The library construction section describes recovery from 6% PAGE followed by submission to Illumina X-Ten. The diagram shows recovery and submission separately for the TR and NC library classes. It preserves the reported size-threshold ambiguity and leaves loaded primers and run layout open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10985248/)

🟡 The E7580 manual prints the common SR primer with two T bases directly after
its adaptor-side G. The local 20-base contact uses that order. The PCR view
retains the first cDNA and shows the conditional SR-primer daughter alongside
it. The exact study lot and reciprocal indexed-primer contact remain open.
