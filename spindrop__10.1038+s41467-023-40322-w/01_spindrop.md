# spinDrop

**Defining source:** doi:10.1038/s41467-023-40322-w.

## Native library readout and boundaries

The open diagram shows endogenous mammalian transcript capture with the SuperScript III workflow. The defining Methods report NextSeq acquisition of 61 cycles for Read 1, eight each for Index 1 and Index 2, and 14 for Read 2. The cited Briggs methods point to the author-maintained inDrops decoder. Its v3 mode identifies the following four physical read slots in acquisition order. [SpinDrop Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10409775/) · [Briggs supplement, p. 4](https://web.archive.org/web/20220419014509id_/https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6038144/bin/NIHMS967693-supplement-supplemental_materials.pdf) · [Pinned inDrops v3 decoder](https://github.com/indrops/indrops/tree/2ad4669b72ea6ba794f962ed95b778560bdfde4a)

| Physical read slot | Cycles | Inferred spinDrop contents |
|---|---:|---|
| Read 1 | 61 | Transcript sequence from the captured RNA’s 3′ region. |
| Index 1 (i7) | 8 | Cell barcode half BC1. |
| Index 2 (i5) | 8 | Barcode read. The related v3 decoder assigns it to the sample, and the SpinDrop configuration processes it as barcode sequence. Its exact physical junctions are open. |
| Read 2 | 14 | Eight bases of cell barcode half BC2 followed by the six-base UMI. |

The inDrops decoder names these four files R1–R4. Its R4 code checks for a residual poly(A) read after base 14. The reported spinDrop read stops at base 14. The spinDrop authors’ zUMIs configuration independently uses R1 bases 1–61 for cDNA, R2 bases 1–8 for `BC`, and R4 bases 1–8 for `BC` and 9–14 for `UMI`. It also treats R3 bases 1–8 as `BC`. A sample index can contribute to a composite processing barcode, so the software label leaves the molecular origin of the third slot open. [Author zUMIs configuration, pinned 2023 commit](https://github.com/droplet-lab/spinDrop/blob/cc83de35613cfd8c208487d23d30b91dc27f43cc/scRNA-seq%20pre-processing/zUMIs.yaml)

The model follows a tag-bearing subpopulation through transcription, fragmentation, and random-primed library cDNA synthesis. The inherited poly(U) interval in amplified RNA becomes poly(dA) in the depicted sense library strand. Other RNA fragments can lack the full tag region.

## Related P5 and P7 finishing primers

Briggs’s supplemental Methods directly cite the Klein 2015 preparation. Klein’s Table S5 orders carry P5 on the bead PE1 side and P7 on the ligation and second-RT side. The matching inDrop recovery sections support removing excess primers with Exonuclease I and HinfI, followed by SPRI purification of the retained RNA–cDNA hybrids before second-strand synthesis. Klein also describes a cleanup after second-strand synthesis, while Zilionis steps 139–141 proceed from the second-strand reaction into IVT. The open diagram follows the latter handoff. Klein’s ligation-based finishing details belong to the older design. [Klein Supplemental Information, pp. 7 and 12](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415005000-mmc1.pdf)

Tattikota’s independent inDrops v3 preparation uses the same 61/8/8/14 sequencing mask as spinDrop. Its printed orders place P7 on the bead-side contact `GGGTGTCGGGTGCAG` and P5 on the indexed random-RT side. The P5 and P7 outer tails are the same in both implementations. The allocation of tails to retained intermediates and the primer contacts differ. The Tattikota printed indexed order contains eight Xs, whereas the accompanying prose lists six Xs for the multiplex index. No study-specific evidence connects those complete primers to the selected spinDrop library. Since 2026-12-20 the page draws the outer termini as the standard Illumina flow-cell sequences P5 and P7, marked inferred under the vendor-chemistry rule (NextSeq 500 High Output, 75 cycles). The read slots fix their orientation: Read 1 and Index 2 are primed from the P5 side, Index 1 and Read 2 from the P7 side, so P7 lies beyond BC1 as in the Tattikota orders and opposite to Klein v1. Since the 2026-12-20 unresolved-primer round the page also draws the inner arms and both PCR contacts from the inDrops v3 orders 🟡. Tattikota prints the v3 bead primer (`CGATTGATCAACGTAATACGACTCACTATAGGGTGTCGGGTGCAG`-bc1-`GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`-bc2-N6-T19V), the R1-N6 primer (`TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNN`) and the PCR primers (`AATGATACGGCGACCACCGAGATCTACAC`-index-`TCGTCGGCAGCGTC`, `CAAGCAGAAGACGGCATACGAGATGGGTGTCGGGTGCAG`). The CARLIN supplement (Bowling et al. Cell 2020, Table S1, "InDrop v3") prints the same R1-N6 and PCR primers. On the resulting construct the standard Nextera Read 1, Index 1, Index 2 and Read 2 primers give exactly spinDrop's reported 61/8/8/14 slots: Read 1 starts at the random hexamer, Index 1 reads BC1, Read 2 reads BC2 then the UMI, and Index 2 reads the P5-primer library index. Tattikota states that with these orders custom sequencing primers are no longer needed. spinDrop cites only the v3 scheme (Briggs 2018) and does not print its own orders, so the drawing is an inference from the scheme as printed by these two Klein-lab-associated studies. spinDrop's i5 library indices are not printed. No reads were sampled in this bounded source pass. [Tattikota et al. version of record, p. 24](https://pmc-oa-opendata.s3.amazonaws.com/PMC7237219.1/PMC7237219.1.pdf)

## Molecular boundary

🟢 Cells or nuclei are co-encapsulated with inDrop-v3 microgels, fluorescence-sorted, heat-treated and sent through a second device that picoinjects RT mix.

## Evidence boundary

🟢 Sorting and picoinjection are explicit physical steps; the final identifiers follow the inDrop-v3 molecular scheme.

## Oligo source review

🟢 The published article (PMC10409775 Methods lines281–293) specifies
inDrop-v3 bead preparation, UV primer release, and RT after picoinjection.
It states61/8/8/14 acquisition. The superseded preprint is retained as history
and is not an active source for this migration.

🟢 The published spinDrop methods distinguish bead preparation, delegated to [Zilionis et al.](https://doi.org/10.1038/nprot.2016.154) (ref. 28), from v3 barcoding, delegated to [Briggs et al.](https://doi.org/10.1126/science.aar5780) (ref. 29). Zilionis’ Reagent Setup prints BA19 as `5′-BAAAAAAAAAAAAAAAAAAA-3′`. Figure 3 and the bead synthesis procedure describe hybridization and extension to install the poly(dT) tract. The linked P2 workbook includes the same BA19 5′ segment.

🟡 The shown oligo(dT) tract is the DNA reverse complement of the 19-A stretch. The adjacent V represents the complementary base class of B. The workflow retains that inferred 3′ end from the bead primer through UV release and into first-strand cDNA. Whole v3 bead order, cell-barcode structure and sequencing-primer geometry remain open. The recovered Briggs methods supplement and linked decoder support the read assignments above. No public reads were analyzed.

## Bounded curation round 3 (2026-10-16)

Inspected: Published PMC10409775 JATS265–294, microfluidic encapsulation and RT picoinjection; article author heading.

Corrected citation to DeJonghe etal. Added25-minute23°C lysis/7-minuteUV primer release before70°C10-minute treatment; clarified bead primers precede picoinjected RT reagent. Recorded61/8/8/14 acquisition.

Deferred: Detailed inherited inDrop-v3 IVT/library construction and recovery, selected bead oligos and RT-variant conditions; quantitative barcode-like workbook hits not treated as molecular oligos. This capped pass does not establish a complete source review or publication-wide absence.

## Local chemistry ownership migration — 2026-10-18

The local graph now declares the source's physical picoinjection step, followed
by SuperScript III RT, separately from the inherited library route. The bead
primer was already released by UV before picoinjection; it is not newly added
by the RT solution. Published Methods line293 gives the selected 50 °C,2 h
RT followed by70 °C,15 min and the 61/8/8/14 acquisition, now carried by the
graph read plan. The Maxima H− and PEG options remain separate alternatives.

After the conditional droplet recovery, a source-qualified boundary covers
second-strand synthesis, IVT, later transformations, adapters, and PCR in
the v3 implementation. A shared default no longer
adds a terminal PCR beyond that boundary. The local cell/UMI/index roles retain
unassigned sequence lengths; eight acquired index cycles do not establish
eight-base index regions. This is an implementation/source-review limit, not
a claim that inherited protocol chemistry was unpublished.

Re-read one original: published PMC10409775 Methods lines265–293. The source
bundle scraper returned no sequence hits; two large extracted tables were
explicitly skipped by its size limit. This result supplies no absence evidence.
The source-defined v3/predecessor methods remain deferred.

The published droplet collection Methods place the 23 °C incubation
before UV exposure. The schematic now shows the lysed droplet with its
barcode primer still bound to the microgel, then shows the separate UV
release before heat treatment and RT-mix injection. Exact primer
architecture and the inherited post-RT preparation remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10409775/)

The published spinDrop picoinjection methods delegate library preparation
after RT to inDrop. Zilionis et al. (2017), Introduction and droplet
breaking, describe pooling the still separately barcoded cDNA by breaking
droplets. The graph shows this as a conditional recovery step before
the remaining v3 construction boundary.


The cited inDrop protocol, steps 138–140, separates cDNA recovery from second-strand synthesis. The graph shows the local copied oligo(dT) window as an inferred comparator. Occupied primer contacts and the precise spinDrop v3 chemistry are unresolved.

The published spinDrop Methods, “Picoinjection of RT mix,” refer the
library preparation to inDrop. Steps 160–163 of the cited
[Zilionis et al. protocol](https://doi.org/10.1038/nprot.2016.154) specify
PCR with a primer pair and separate post-PCR bead recovery. The finishing
view uses that order as an inferred route. Primer identities, indexing
choices and PCR settings for the v3 reaction remain unassigned.

## Jaitin 2014 supplement (2026-12-20)

Recovered original: Jaitin et al., *Science* 343:776–779 (2014), complete 35-page
Supplementary Material (`Jaitin-SM.pdf`, publisher URL
`https://www.science.org/doi/suppl/10.1126/science.1247651/suppl_file/jaitin-sm.pdf`,
MD5 060ceeff47924ff7e59ab1b982c9122d) and Tables S1–S6 (`.xls`). It enters the chain
spinDrop → Briggs 2018 ("Libraries were prepared as described previously", citing
Klein 2015) → Klein 2015, which names Jaitin as the basis of its adapted recipe.
`scrape_primers.py` was run on the source directory; the Jaitin hits are Table S7–S9
rows, verified below.

Sections read: Methods "MARS-Seq: 384-well plates automation setup and library
construction" steps 1–5 (pp. 2–6), Figure S2 (steps 1–10), Tables S7–S9. Tables S1–S6
contain sequencing statistics and gene-expression results, with no chemistry.

What applies 🟢: the background recipe for the inherited route — NEB second-strand
synthesis, overnight T7 High Yield (NEB) IVT on SPRI beads, Turbo DNase I and SPRI aRNA
recovery, and Zn²⁺ fragmentation of aRNA (median ~200 nt). These match the step order
already drawn from Zilionis; Jaitin adds no molecular change.

What does not apply: Jaitin's library finishing is MARS-seq ligation chemistry (5′-phosphorylated,
3′-C3-blocked partial Read 1 ligation adapter, second RT, nested P5_Rd1/P7_Rd2 PCR) with
barcodes read in Read 2 from a TruSeq arm. Klein replaced these arms with its own printed v1
orders, and the spinDrop v3 read slots (BC1 in Index 1, BC2 + UMI in Read 2) are
incompatible with either. Verbatim Table S7 orders, for reference only 🟢:

- barcoded RT primer `CGATTGAGGCCGGTAATACGACTCACTATAGGGGCGACGTGTGCTCTTCCGATCTXXXXXXNNNNTTTTTTTTTTTTTTTTTTTTN`
- ligation adapter `AGATCGGAAGAGCGTCGTGTAG` (5′ phosphate, 3′ C3 spacer)
- second RT primer `TCTAGCCTTCTCGCAGCACATC`
- P5_Rd1 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`
- P7_Rd2 `CAAGCAGAAGACGGCATACGAGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`

🟡 *(computed)* The outer 29 and 24 bases of P5_Rd1 and P7_Rd2 equal `illumina.P5` and
`illumina.P7`, the termini now drawn on the spinDrop library. The printed second RT
primer is the ligation-adapter reverse complement written 3′→5′; this affects MARS-seq
pages only.

Open after this read: the spinDrop v3 inner arms (Index 2 window and Read 1 site on the P5
side, the BC1-to-P7 contact), the random-RT primer and the finishing PCR pair. Jaitin
cannot resolve them; a spinDrop-specific primer order or public spinDrop reads could.
