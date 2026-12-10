# Proximity-CLIP

Benhalevy et al.(2018), *Proximity-CLIP provides a snapshot of protein-occupied RNA elements in subcellular compartments*. DOI https://doi.org/10.1038/s41592-018-0220-y .

🟢 Three-original capped pass: associated accepted-manuscript PMC6289640 (provenance22; Results32–48 and Methods/analysis184), preliminary associated-manuscript protocol `NIHMS1508063-supplement-2.docx`, then the actual published publisher protocol MOESM3 PDF. Active operational authority is the published protocol, steps33–109/source499–880 plus labeling steps; earlier manuscript reading remains history, not a claim of complete version equivalence. Main VOR Methods and published oligo Table1 are not independently reconciled/read in this cap. Mandatory bundle scraper run; the31MB manuscript supplement was skipped by the default scan. No absence claim.

## Source-owned chemistry and routes

4SU metabolic labeling in APEX2-expressing cells precedes local protein biotinylation; UV312–365nm crosslinking occurs during quencher handling. This differs from APEX-RIP formaldehyde capture. A4SU–protein adduct is not a physical U-to-C mutation of RNA: diagnostic T-to-C is an RNA-oriented sequencing signature of selected copying events. The local relation preserves full RNA and distinguishes complementary firstDNA from reference-oriented report; it predicts no universal stall, mutation frequency or protein specificity.

Published protocol preparative RIPA lysate is clarified; streptavidin capture flowthrough is saved for analysis, not declared disposed. Washed beads split into MS, intact-RNAseq and footprint aliquots. Proteomics stays outside NGS scope. Intact RNA avoids RNaseT1, while footprints receive RNaseT1(1U/µl15min22°C), washes, CIP10min37°C, washes, T4PNK/γ32PATP30min37°C and coldATP100µM5min37°C, then washes. Published MOESM3 step46/source533–534 saves50µl from the first radioactive bead wash as a marker for subsequent Urea-PAGEs. The graph preserves this QC aliquot separately from discarded remaining washes; its exact composition and later disposal are unassembled. Radioactivity is a tracer, not a sequence barcode.

Both RNA branches undergo three sequential ProteinaseK additions/incubations50°C30min each, then source magnetic bead removal. Digestion alone neither physically removes peptides nor transfers protein biotin onto every RNA. Source phenol/chloroform, chloroform and ethanol recovery follow. Intact-RNAseq uses historical NEBNextUltraRNA kit with10min fragmentation; source rRNA depletion applies only to total-cell RNA controls, not automatically to captured RNA.

Footprints are gel-selected into source20–40/41–~80nt classes, extracted, ligated to an adenylated3′adapter by Rnl2(1–249)K227Q overnight on ice, gel-recovered, ligated to5′adapter using Rnl1/ATP1h37°C, and gel-recovered again. Exact oligo bodies/3′blocks/identifier geometry remain unassembled from the unreviewed Table1, not assumed absent. SSIII1h50°C precedes diagnostic cycle selection and preparative PlatinumTaqPCR, Zymo concentration and Pippin size selection. The diagnostic aliquot is a separate physical preparation; it is not reused as the preparative PCR template. Actual acquired read cycles/primer geometry remain unassembled; AM main reports HiSeq2500/3000 without assigning a library-specific run plan here.

## Lineage and open questions

Published protocol explicitly cites PAR-CLIP and its streamlined small-RNA cDNA predecessor plus APEX2 proteomic labeling protocol. This is component-strategy evidence; no complete predecessor recipe is imported. Exact historical NEBNext/primer/library geometry, published main applicability and directly cited detailed predecessors remain pending. No finished schematic or two-reader absence audit.


## Bounded publication follow-up (2026-10-30)

Bounded private correction: gamma-32P ATP and fresh cold ATP are molecular substrates, with the same retained PNK. RNA, adapter and actual ligation mixture pass through heating before fresh ligase. Source ATP-free 3′ versus ATP-containing 5′ supplies remain separate. GlycoBlue and RT dNTP contributions are explicit. Diagnostic PCR is six actual 10µl tubes (9/11/13/15/17/19 cycles), consumed analytically; preparative PCR is three actual 100µl tubes using a separately allocated cDNA contribution. Each tube has copresent primer/enzyme/nucleotide components from its actual aggregate supplies, without asserting commercial premixing. The downstream three-product workup is compound: pooling versus cleanup scheduling remains unassembled. Actual30 of70µl Pippin selection leaves a separate library remainder. Published main, original Table1 and historical kit/read geometry remain genuinely required/unreviewed; no public promotion or absence finding.


## Footprint adapter follow-up

🟢 Published Supplementary Table 1 in MOESM1 lists item 28 as the 5′ RNA adapter `GUUCAGAGUUCUACAGUCCGACGAUC`. The published protocol in MOESM3 steps 92–94 uses that adapter during ATP-dependent Rnl1 ligation. The private footprint workflow shows the source body and its 3′ ligating end.

🟢 Table 1 items 30–31 list the 29.49 and 29.50 3′ adapter bodies. MOESM3 step 85 uses a sample-specific adenylated 29b adapter. The named variant, exact 3′ modification, and assignment to an individual depicted sample remain open. Table 1 also lists a 5′ amplification primer and indexed RPI candidates. Those do not establish which indexed primer or run configuration applies to the selected library. The published article and the footprint library predecessor, as well as the historical NEBNext intact-RNA kit and run sources, require follow-up. This pass did not analyze public reads.

## RT and PCR handoff follow-up

🟢 Published MOESM3 steps 94–98 ligate the Table 1 item 28 adapter and select the ligated RNA by denaturing PAGE. The selected footprint drawing retains the 5′ RNA adapter through RNA recovery and the separate RT denaturation in step 99. The RNA footprint and the sample-specific 3′ adapter contribution are variable regions in this view. The sample assignment and adapter terminal block remain open.

🟢 MOESM3 steps 100–103 distinguish primer addition and reverse transcription from the subsequent water dilution to 100 µl and allocation of diluted cDNA to PCR. The 5′ primer is MOESM1 Table 1 item 29. Table 1 also lists indexed reverse primer candidates, but matching a candidate to a sample and establishing its contact on the actual first-strand input still require review. The GEO series is [GSE110380](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110380). Read sampling stays pending review of the cited library procedures, including [Benhalevy et al.](https://doi.org/10.1016/j.ymeth.2016.11.009) and [Hafner et al.](https://doi.org/10.1016/j.ymeth.2012.07.030), and the version-of-record Methods applicability check.

🟡 The Table 1 item 29 forward primer has a 3′ arm that pairs with the complement of the 5′ RNA adapter prefix. The private page shows that contact on a first-strand reference that copied the whole adapter. It preserves the first-strand cDNA contribution through the diagnostic and preparative allocations while leaving actual template boundaries, reverse-primer occupancy and dsDNA product geometry open.

## Shared reverse-transcription contact

The associated manuscript's Supplementary Table 1 (NIHMS1508063-supplement-1,
items 30–39) agrees with the published MOESM1 table for the two listed 3′
adapter bodies and eight RPI orders. Both adapter candidates share the same
21-base terminal body, and all eight reverse primers share its complementary
3′ priming arm. Published MOESM3 steps 99–101 add a reverse PCR primer to the
adapter-ligated RNA for reverse transcription. The preview now shows the
computed local adapter–primer contact as a conditional reference. The
sample-specific adapter variant, terminal block, RPI identity and full
occupancy remain unassigned. The associated table does not resolve the
historical intact-RNA kit or demonstrate equivalence of the full versions.

## Diagnostic gel and preparative DNA workup

The published Supplementary Protocol (steps 104–109) assays each whole
diagnostic PCR tube on an agarose gel to determine the cycle count for the
separate preparative reactions. The private model assigns those diagnostic
products to analytical gel lanes and carries the three independent
preparative products into a separate Zymo purification and concentration.
The 70 µL recovered preparation supplies the Pippin allocation. The source
sequence leaves the timing of tube combination versus column purification
unresolved.

### Footprint library size selection

Published Supplementary Protocol step 109 gives expected lengths of
126 bp for linker-linker, 146–166 bp for the shorter footprint library,
and 166–196 bp for the longer footprint library. The graph records these
as expected DNA product sizes. The exact instrument program and complete
product population remain open. No reads were sampled.
[Published Supplementary Protocol, step 109](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-018-0220-y/MediaObjects/41592_2018_220_MOESM3_ESM.pdf)

## Intact-RNA kit handoff

The published Supplementary Protocol names E7530 and specifies 10-minute
fragmentation for RNA-seq library preparation. It applies rRNA depletion to
total-RNA controls. The recovered intact capture proceeds to fragmentation.
The later E7530 manual supports the inferred order of random-primed first-strand
synthesis, second-strand synthesis, cDNA recovery, end repair and dA-tailing,
and adapter ligation. The exact study revision, separately supplied adapter
and primers, any adapter opening, and the indexing and read geometry remain
unresolved.
[NEB E7530 manual v10.1, §§3.1A–3.5 and revision history](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf?hash=ADE32B2F124ADC2587869B2DAAF1094F&rev=071d46347b5c4d1aa116f27abd8f1d22)

For the footprint route, Table 1 items 32–39 share a P7 interval and a 33-base 3′ interval around the six-base sample index. Steps 99–103 use the reverse PCR primer to initiate reverse transcription, so the representative first strand retains these primer-derived intervals through dilution and allocation. If the opposite copy traverses that interval, the reverse PCR primer can bind the verified shared complement. The selected index member and actual complete copy remain open. [Published Supplementary Table 1 and protocol](https://doi.org/10.1038/s41592-018-0220-y).

The same later E7530 comparator, §§3.6–3.8, supports an inferred
ligation cleanup, enrichment PCR and final cleanup on the intact branch.
The study adapter stock, any adapter-specific USER treatment, historical
primer orders and occupied contacts remain unresolved.

### Intact-RNA comparator adapter opening

The published intact-RNA procedure delegates to E7530 with stated local modifications. The later E7530 manual opens its ligated reference adapter with USER before post-ligation bead recovery. This conditional operation now connects adapter ligation to cleanup on the intact-RNA route. The study's exact adapter stock, USER applicability and native contact are still open. [NEB E7530 reference manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf#page=15).

### Conditional footprint amplicon through DNA recovery

The published Supplementary Table 1 RPI components and forward primer support a conditional product reached by copying the full 5′ adapter and then the reciprocal shared RPI tract. The selected duplex now follows that PCR product class through column recovery and Pippin selection. The drawing leaves the actual RPI index, insert and footprint-specific 3′ adapter variant open. [Published Supplementary Table 1 and protocol](https://www.nature.com/articles/s41592-018-0220-y).

## Footprint size selection and extraction

Published Supplementary Protocol steps 80–83 identify the gel bands by autoradiography, then excise the selected band for salt extraction, filtration, ethanol precipitation and resuspension. The graph distinguishes the gel material from the subsequently recovered RNA used for adapter ligation. The published protocol gives 20–40 and 41–~80 nt, whereas the associated manuscript Methods gives 20–40 and 41–70 nt. The graph leaves the larger numerical cutoff unassigned and shows one selected fraction at a time.
[Supplementary Protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-018-0220-y/MediaObjects/41592_2018_220_MOESM3_ESM.pdf)

## Gel selection after 3′ adapter ligation

In published Supplementary Protocol steps 88–91, the ligated size marker guides excision before RNA extraction. The selected gel band now feeds a separate recovery step. The marker is a sizing reference and the graph makes no claim about how much survives in the recovered RNA.
[Published protocol, steps 88–91](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-018-0220-y/MediaObjects/41592_2018_220_MOESM3_ESM.pdf)

## Size-selected library recovery

The published protocol lists the same CSD3010 cassette as the historic Sage Science cassette quick guide. Size selection now has the actual cassette as a selection input and produces a recovered elution fraction separately from material outside that fraction. The source's expected library sizes do not establish the exact programmed windows.
[Published Supplementary Protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-018-0220-y/MediaObjects/41592_2018_220_MOESM3_ESM.pdf) · [CSD3010 Quick Guide](https://n-genetics.com/files/co/Documents/manual/sage_13311.pdf)

### Footprint library predecessor limits

The published Supplementary Protocol names Hafner et al. (2012) as a
predecessor for barcoded small-RNA library preparation. In that original,
the initial diagnostic PCR selects an amplification cycle count and
the preparative PCR uses separate tubes. The local Proximity-CLIP
Supplementary Protocol specifies the actual diagnostic six-tube series
and the downstream size selection. The predecessor's marker and
cleanup details apply only to its own route unless the local Methods
identify their use.
[Hafner et al., PCR amplification](https://pmc.ncbi.nlm.nih.gov/articles/PMC3508525/)

### The two printed footprint adapter orders

Supplementary Table 1 entries 30 and 31 give the 29.49 and 29.50
adapter bodies. Both begin with two N bases followed by a six-base
variant interval and the shared 21-base body. Supplementary Protocol
steps 84–87 identify the separately supplied, sample-specific
preadenylated adapter. The graph now shows the shared body on the free
adapter and the first ligation product. The two full candidates appear
in a disclosure. The selected candidate, N-base function and distal
modification remain open. The visible path follows the recovered
footprint through both ligations and library preparation. Earlier
footprint recovery and the independent intact-RNA library are folded.
[Supplementary Table 1, items 30–31](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-018-0220-y/MediaObjects/41592_2018_220_MOESM1_ESM.pdf) · [Published Supplementary Protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-018-0220-y/MediaObjects/41592_2018_220_MOESM3_ESM.pdf)

## Stored footprint and intact-RNA lengths

The GSE110380 series identifies separate APEX2-NES footprint and intact
bound-RNA libraries. Footprint GSM2989391 links to SRX3675319. Its two
HiSeq 3000 runs store variable reads with mean 26.91 bases (SRR6701090)
and 40.05 bases (SRR6701091). Intact bound RNA GSM2989387 links to
SRX3675315. Its two HiSeq 3000 runs each store one populated fixed 50-base
field (SRR6701083 and SRR6701084). The repository says the files were
already demultiplexed. These are stored lengths. The physical acquisition
mask, exact study barcode allocation and native occupied primer sites
remain open. [GEO GSE110380](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110380)
