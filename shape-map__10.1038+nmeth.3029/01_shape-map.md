# SHAPE-MaP

## 1. What it is

SHAPE-MaP measures RNA structural flexibility by chemically modifying flexible nucleotides and encoding those adducts as mutations during reverse transcription.

## 2. Sources and evidence

- 🟢 Siegfried NA et al. *RNA motif discovery by SHAPE and mutational profiling (SHAPE-MaP).* Nature Methods (2014). [doi:10.1038/nmeth.3029](https://doi.org/10.1038/nmeth.3029).
- 🟢 The defining paper's Online Methods (PMC4259394), sections “SHAPE-MaP using targeted gene-specific primers” and “Sequencing library preparation,” give the exact fixed portions of both targeted PCR rounds and the example small-RNA RT primer.
- 🟢 Busan S & Weeks KM. *Accurate detection of chemical modifications in RNA by mutational profiling (MaP) with ShapeMapper 2.* RNA (2018), open full text at https://pmc.ncbi.nlm.nih.gov/articles/PMC5769742/.
- 🟢 SHAPE electrophiles acylate RNA 2′-hydroxyls in a structure-dependent manner; MaP RT reads through adducts while introducing sequence changes.
- 🟢 Modified, untreated and denatured controls separate reagent reactivity from background and sequence-dependent RT error.
- 🟡 Library adapters depend on the chosen targeted or transcriptome implementation; the schematic follows the fragmented 16S route with an inferred full TruSeq fork and candidate primer contacts.

## 3. Oligos recovered from the defining paper

- 🟢 The small-RNA 3′-structure-cassette RT primer is `GAACCGGACCGAAGCCCG`. HIV-1 targeted reactions use a different gene-specific RT primer; the paper does not give one universal HIV-1 sequence.
- 🟢 Targeted PCR round 1 forward: `GACTGGAGTTCAGACGTGTGCTCTTCCGATC NNNNN [gene-specific primer]`.
- 🟢 Targeted PCR round 1 reverse: `CCCTACACGACGCTCTTCCGATCT NNNNN [gene-specific primer]`.
- 🟢 Targeted PCR round 2 forward: `CAAGCAGAAGACGGCATACGAGAT [Barcode] GTGACTGGAGTTCAGAC`.
- 🟢 Targeted PCR round 2 reverse: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCG`.
- 🟢 The paper also describes a separate fragmented-cDNA route: second-strand synthesis, end repair, dA tailing, ligation of Illumina-compatible forked TruSeq adapters and emulsion PCR. It names the adapter family, but does not print an ordered adapter pair or all sample barcode identities. The schematic represents this native route and therefore must not imply that the targeted PCR primers are its reagents.

## 4. Why SHAPE-MaP

This is the foundational general-purpose mutational-profiling workflow with a defining method paper and an authoritative complete protocol. DMS-MaPseq is chemically narrower and should be a separate future page, not folded into this one.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC4259394 JATS103–113, fragmented-sample and targeted-primer SHAPE-MaP library routes.

Corrected graph/endpoint mismatch by choosing fragmented RNA with random nonamers and adding second-strand synthesis, end repair, dA tailing and TruSeq-compatible adapter ligation before30-cycle Q5 emulsion PCR. Targeted two-round PCR is no longer implied by this graph.

Deferred: Full neutral-RNA construct geometry, selected forked adapters, cleanup intermediates and run acquisition; targeted and viral-target-specific branches are outside this pass. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch 12)

Inspected one original: published author-manuscript PDF `nmeth.3029_PMC4259394.pdf.txt`, Online Methods pp. 8–10, lines 420–512 (modification and fragmented-sample preparation), 513–542 (targeted route boundary and source-verified scraper hits), and 550–575 (ShapeMapper and quality trimming). The bundle oligo scraper was run and its source pointers reviewed; this does not establish source completeness.

The selected branch is fragmented ribosome/group II intron/HCV IRES RNA with random nonamer DNA primers. Original RNA 2′-O-adducts remain chemical substituents on RNA; independent primer-extended DNA encodes mutations without copying those chemical groups. Second-strand DNA, possible residual original RNA/oligos, and forked-adapter strands are independent molecular populations. Source-named G-50, PureLink and AMPure physical cleanup fractions are explicit; no class-specific recovery or purity is assumed.

Removed the queued shared TruSeq endpoint and its canonical sequencing/index defaults. The actual ligated mixture now supplies PCRGeometry, while ordered adapter strands, PCR primer sites, strand assembly and run cycles remain unassigned. PCR daughters and possible carried original templates, adapters and primers stay distinct. Quality trimming and demultiplexing are computational fates, not physical removal. Source Qubit/Bioanalyzer QC and pooling are recorded as a terminal limitation because actual aliquots, allocation volumes and companion libraries have not been reconstructed; no invented split or pool is drawn.

The fragmented-library Methods (PMC4259394, PDF text lines 495–504) establish a double-stranded cDNA substrate, end repair and dA tailing. The ligation view shows a representative duplex with reciprocal 3′ dA overhangs and the separately declared forked adapter stock.

Deferred: historical ordered TruSeq adapter/primer originals; detailed NEB module internals and adapter ligation ends; exact physical QC/pool allocations and run acquisition; HIV LNA and targeted-PCR alternatives; comprehensive source/linked-material absence review. This bounded migration changes no existing absence disposition.

## Fragmented 16S rRNA sequence (2026-12-03)

The schematic follows the fragmented *E. coli* DH5α 16S rRNA preparation. The defining paper’s Online Methods describe RNA isolation and the fragmented RNA route (PMC4259394 JATS lines 94, 106 and 108). The model-RNA supplement gives `UGGCUCAGAUUGAACGCUGG` at 16S rRNA positions 20–39 in the fourth column of `model_RNAs_DATA/16S.1m7.map`. The schematic shows this reference window on the incoming RNA, modified RNA and a representative fragment covering the interval. Individual fragment ends, adduct sites and observed cDNA changes vary. [Publisher model-RNA archive](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.3029/MediaObjects/41592_2014_BFnmeth3029_MOESM235_ESM.zip).

Williams et al. is cited for emulsion PCR. Their published protocol describes water-in-oil compartmentalization and illustrates a same-linker library. The SHAPE-MaP paper specifies forked TruSeq adapters and a Q5 reaction. The study's own adapter orders and read/index layout are not printed. [Williams et al., Nature Methods (2006)](https://doi.org/10.1038/nmeth896).

🟡 Library PCR primers (2026-12-20): the paper does not print its emulsion-PCR primers. The ligated TruSeq forks already carry complete P5 and P7 ends, and the TruSeq v2 guide (15026486 Rev. A p. 89) states that enrichment primers anneal to the adapter ends. The model therefore draws the standard Illumina P5 (`{{= illumina.P5 }}`) and P7 (`{{= illumina.P7 }}`) terminal sequences as inferred primers with exact sites on the finished library. Any study-specific 5′ extension beyond P5/P7 is unpublished.

## Compatible full TruSeq finish for the fragmented 16S library

The 2014 Online Methods specify fragmented bacterial RNA, random nonamers,
dA-tailed cDNA and forked Illumina-compatible TruSeq adapters. Illumina’s
period TruSeq v2 datasheet Fig. 4D shows the fork at both ends of a
dA-tailed fragment. The full forks already carry P5, P7, the two
sequencing-primer regions and the single index. Fig. 4E shows completion
after amplification. The August 2011 guide’s “Enrich DNA Fragments”
section explains that the cocktail anneals at the adapter ends and
enriches fragments with adapters at both ends. The 2014 16S preparation
uses Q5 and emulsion PCR, so this guide supplies the matching family’s
molecular logic while the paper supplies the local amplification method.
[2014 SHAPE-MaP Methods](https://doi.org/10.1038/nmeth.3029) ·
[TruSeq v2 datasheet, Fig. 4](https://www.illumina.com/Documents/products/datasheets/datasheet_truseq_sample_prep_kits.pdf#page=3) ·
[2011 guide, printed p. 89](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/TruSeq_DNA_SamplePrep_v2_Guide_15026486_A.pdf#page=97)

The [Illumina TruSeq Single Indexes reference](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf#page=84), printed p. 80,
gives the universal and indexed strands used for the illustrated fork.
The universal strand ends in the ligating dT. The leading A in
parentheses on the indexed side of the schematic is added to the insert
during dA-tailing. Index 1 is the vendor’s example of a six-base
index member. Both forks attach to the same representative cDNA
duplex. The amplified daughter preserves these terminal arms and
the reference interval through the reported pooled-library handoff.
The [NEB M2200 guide](https://www.neb.com/en-us/protocols/quick-ligation-protocol)
supports single-base overhang compatibility.

The open readout displays three candidate primer contacts on the
completed reference duplex. Read 1 and Read 2 enter opposing cDNA
ends, and Index 1 enters the six-base sample identifier. The native
adapter lot and index member, both ordered PCR primers, executed
primer and cycle assignments, 16S fragment endpoints and exact
individual mutations remain open. No reads were sampled.

The distinct 2015 companion protocol uses Nextera in its randomer
workflow. Its SRP052065 example reads cannot by themselves assign the
2014 ligated TruSeq library. [2015 companion protocol, Randomer
Workflow](https://doi.org/10.1038/nprot.2015.103)
