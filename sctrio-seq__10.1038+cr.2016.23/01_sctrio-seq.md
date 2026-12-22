# scTrio-seq — research notes

## Sources read

- 🟢 Hou et al. 2016, DOI `10.1038/cr.2016.23`, PMC article and supplementary methods.
- 🟢 Tang et al. 2009, DOI `10.1038/nmeth.1315`, supplementary oligo table `nmeth.1315_41592_2009_BFnmeth1315_MOESM306_ESM.xls.txt` lines 3–6, for the inherited RNA-amplification chemistry. Declared in `catalogue/extra_sources.tsv` so the fetch is reproducible.
- 🟢 Guo et al. 2013, DOI `10.1101/gr.161679.113`, for the inherited scRRBS branch. Also declared in `catalogue/extra_sources.tsv`.
- 🟢 Tang et al. 2010, DOI `10.1038/nprot.2009.236`, same-author detailed protocol, PMC3847604, for Exonuclease I, TdT, UP2 second-strand synthesis and amine-blocked re-amplification (JATS lines 281–316, 338–436, 487–531). The original 2009 oligo table supplies the exact primer bases.
- 🟢 NEB, *NEBNext Ultra DNA Library Prep Protocol for Illumina with Size Selection*, v1, February 10, 2015, DOI 10.17504/protocols.io.cg5ty5, steps 1–39. Period manufacturer reference for E7370 end preparation, ligation, USER opening, adapter-bearing recovery and PCR. The vendor lists E7335 and E7500 as separate multiplex choices. [2015 original](https://www.protocols.io/view/NEBNext-Ultra-DNA-Library-Prep-Protocol-for-Illumi-imsty5.pdf)
- 🟢 NEBNext Ultra DNA Library Prep E7370 [official manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7370.pdf), version 9.1 (2023), ligation and PCR sections: adapter and index oligos are supplied in separate NEBNext oligo kits. This later revision cannot establish the exact 2016 kit configuration; the scTrio article does not identify its chosen oligo kit.

## Protocol boundary

🟢 Cytoplasm and nucleus are separated. Cytoplasmic RNA supplies the transcriptome library. Nuclear DNA undergoes MspI reduced-representation digestion, methylated-adapter ligation and bisulfite conversion. The same DNA reads provide both CpG methylation and coarse copy number; there is no third molecular library.

## RNA branch

🟢 The scTrio methods say that the cytoplasmic supernatant is reverse-transcribed with poly(T) primers and amplified as in Tang et al. The inherited supplementary table prints, in spaced triplets, UP1 (`5’-ATA TGG ATC CGG CGC GCC GTC GAC TTT TTT TTT TTT TTT TTT TTT TTT-3’`, i.e. `ATATGGATCCGGCGCGCCGTCGAC` + T24), UP2 (`5’-ATA TCT CGA GGG CGC GCC GGA TCC TTT TTT TTT TTT TTT TTT TTT TTT-3’`, i.e. `ATATCTCGAGGGCGCGCCGGATCC` + T24), and `NH2-UP1`/`NH2-UP2` — the *same* 48 bases carrying a 5′-NH<sub>2</sub>, which is why the model's AUP1/AUP2 are the UP1/UP2 bases rather than distinct oligos. Both poly(T) tails are exactly 24 T (eight printed triplets), counted from the extracted table rather than eyeballed. The protocol now owns these exact component references; native first-cycle/end geometry remains unassigned.

🟢 scTrio then gel-selects 500–3,000-bp amplified cDNA, shears it to 150–250 bp, and prepares barcoded libraries with NEBNext Ultra DNA Prep for Illumina (E7370). 🔴 The scTrio paper does not identify a matching NEBNext oligo kit or selected index, and the E7370 manual offers multiple separately purchased oligo-kit options. The selected mouse RNA archive and matching E7500 orders support an inferred Index 23 library, as detailed below. Tang’s older SOLiD product has different source scope.

## DNA branch

🟢 The nuclear fraction follows scRRBS: MspI digestion, recessed-end fill/dA-tailing, premethylated indexed Illumina adapter ligation, bisulfite conversion, and PCR. 🟡 The matched scTrio mESC RRBS-read archive supports an inferred TruSeq library with both fixed termini and an `ACAGTG` index interval for this sample. Actual stock adapter orders, PCR primer orders and acquired index cycles remain open.

🟢 scTrio Methods ("Single-cell segregation…", PMC JATS line 154): the bottom 3 µl nuclear fraction receives protease and 60 fg unmethylated lambda DNA before scRRBS digestion and bisulfite conversion; the 4 µl supernatant goes into a tube pre-loaded with ERCC spike-in RNA and reverse transcriptase. 🟢 Guo et al. 2013 Methods ("Construction of single-cell RRBS sequencing libraries", JATS line 105): Klenow exo– fill-in/dA-tailing, "Illumina standard premethylated indexed adaptors" with T4 DNA ligase, MethylCode bisulfite conversion with on-column desulfonation and tRNA carrier, then two PCR rounds (PfuTurbo Cx, 25 cycles; Phusion, 22 cycles) and 200–500-bp native PAGE size selection. The graph shows the protease and lambda release step and both PCR rounds. Both original PCR primer orders remain open.

## Cleanup and read layout

🟢 scTrio Methods ("Sample quality control and library construction", JATS line 158): amplified cDNA is purified with DNA Clean & Concentrator 5 and gel-selected at 500–3,000 bp, which the paper says removes the amplification primers; the graph shows this selection and its discarded gel waste before Covaris S2 shearing. 🟢 The paper reports 100-bp paired-end sequencing on HiSeq 2000 or HiSeq 2500. The evidence below establishes 101-base archived reads for the selected RRBS sample. For RNA, the displayed cycle counts follow the article. 🔴 Index-read cycle counts are not stated in the inspected passages.

## Bounded pass 2026-10-17 (round 17)

Inspected: Hou et al. 2016 PMC4783472 JATS Methods lines 152–168 and Supplementary Tables S1/S2 captions (lines 525–531); Guo et al. 2013 PMC3847781 JATS Methods lines 103–107; scraper run over the bundle (only hits outside Tang/Guo tables are the four bisulfite-qPCR QC primers, lines 160–166, which do not enter the library). Deferred: Guo 2013 supplementary zip (round-1/round-2 primer identities, QP1/QP2), Tang 2009/2010 re-read, NEBNext E7370 revision contemporary with 2016, and index-read cycles.


## Native graph migration, 2026-10-18 batch06

Fresh scope is capped at three originals: defining Hou2016 PMC4783472
Methods152–166; Guo2013 PMC3847781 “Construction of single-cellRRBS sequencing
libraries”, text103–105; Tang2009 original supplementary oligo workbookMOESM306,
Sheet1 UP1/UP2/NH2 rows3–6 and its SOLiD-specific end-block note. The whole
bundle scraper was run and relevant primer/modification hits verified. Detailed
Tang2010 order is retained from the existing inherited scope, explicitly not
freshly reread in this cap. Its exact2016 first-cycle/amine-end retention remains
unresolved. A2023 E7370 guide does not establish the historical2016 kit.

The graph owns softlysis/centrifugation4µl cytoplasm versus3µl nucleus,
independent ERCC and lambda controls, native ssUP1 RT→ExoI→variable TdT tail→
UP2 copy→UP1/UP2PCR→inherited amine-primer stage, column recovery, source
500–3000bp gel selection and Covaris150–250bp shearing. NativeE7370 preparation
before the source-named terminal amplification remains a genuine unread-source
boundary; no SOLiD or generic TruSeq endpoint is substituted. The PCR precursor
is the actual native/copied mixture, not an expected complete library.

Fresh Guo Methods establish MspI5′CG ends, Klenowexo− fill/dA mixture,
premethylated indexed-adapter ligation, physical convertedU-bearing strands,
on-column desulfonation/Zymo recovery with independent10ng tRNA carrier,25cycle
PfuTurboCx then22cyclePhusion and physical200–500bp PAGE. Native adapter/PCR
primer members and inter-round handling remain unassigned. Hydrolysis, RNA/carrier
persistence and non-amplification do not constitute physical discard. The same
sourcePE100 DNA library reports CNV and methylation; no third molecular branch
is created. Native index acquisition and physical widths remain unassigned.

## Independent implementation correction (2026-10-18)

Confirmed independent cytoplasmic/ERCC RNA and nuclear/lambda DNA, actual ss/native/converted PCR inputs, parent-retained original U-bearing DNA classes, carrier/source recovery scope and historical E7370 boundary. Found/fixed amine-primer PCR silently replacing unmodified UP1/UP2 originals with NH2-derived copies: now explicit original unmodified precursor material has unresolved physical carryover. This conceptual product-class distinction does not assert separation. Source-known operation order, no invented interround cleanup and one joint CNV/methylome library retained.

## Representative UP1 and UP2 preamplification sites

The published scTrio-seq Methods (PMC4783472, JATS 155–158) delegates
cytoplasmic cDNA synthesis to the Tang workflow. Tang 2009 Supplementary
Table 1 prints the UP1 and UP2 component oligos. The inferred model
checks UP2 on a selected 24-base window of a variable terminal dA tract,
then UP1 on the opposite copy. Both complete primers face inward on the
derived duplex. The tail window sets no native tail length or species
frequency. Tang 2010 step 36 specifies AUP1 and AUP2 for a second
PCR on the first PCR products. Their base sequences match UP1 and UP2
with added 5′ amines in Tang 2009 Supplementary Table 1. The model
checks both sites on the selected first-PCR duplex. The scTrio-specific
settings, end retention and historical E7370 library contacts remain open.
[Cited Tang 2010 protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC3847604/)

## Transcriptome library PCR reference

Hou et al. name E7370 for barcoding and amplification after Covaris shearing. The original 2015 manufacturer workflow lists E7350 for singleplex and E7335/E7500 for multiplex. Its illustrated path repairs and dA-tails fragment ends, ligates the separately supplied hairpin, opens the hairpin with USER, recovers adapter-bearing cDNA and amplifies it with the universal and index primers. The study does not identify its chosen adapter, primer set, index, USER processing conditions or size-selection option. [2015 NEB protocol](https://www.protocols.io/view/NEBNext-Ultra-DNA-Library-Prep-Protocol-for-Illumi-imsty5.pdf)

The reference model uses the hairpin and common primer regions printed in the E7335/E7500 oligo manual. The 3′ dT at the hairpin tip can pair with a fragment 3′ dA. USER opens the hairpin at its dU. The indexed primer has a 32-base footprint spanning the cDNA fragment’s dA and opened adapter arm. Its first copy supplies the universal primer's 33-base binding footprint. Both finished references carry P5 and P7. The E7335 Set 1 orders place six index bases between P7 and the common recognition arm. All twelve E7500 Set 2 orders include two extra, member-dependent bases between P7 and the six index bases in the ordered primer. Both sets report a six-base Index Read. The published RNA-derived library remains open at both physical termini. [NEB oligo orders, pp. 4–6](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5)

The February 2013 E7370 manual, EPO citation XP055156837, remains unrecovered (download request 193). The older vendor URL redirects to an error page and the EPO file-history request returned HTTP 403. The study gives the kit catalog number and leaves the revision open. This pass did not sample public RNA reads.

## Nuclear DNA ligation boundary

The nuclear workflow now carries the local retained genomic MspI site bases
through fill-in and dA-tailing. The
[Illumina WGBS guide 15021861 Rev. B, pp. 2 and 11–12](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/WGBS_for_Methylation_Analysis_Guide_15021861_B.pdf#page=2)
documents a methylated adapter with a single-base T overhang compatible with
3′ dA-tailed DNA. The conditional view shows that contact and its two local
sealed junctions. Guo et al. identify standard premethylated indexed
Illumina adapters and leave the historical stock orders open. Matched read-through
and the known kit-compatible reference support the inferred final arrangement.


## scRRBS conversion and column recovery

Hou et al. delegate nuclear DNA conversion to Guo et al. The cited
scRRBS methods place on-column desulfonation after the thermal bisulfite
treatment. They specify 10 ng tRNA as a recovery carrier and 30 µL
elution buffer. The schematic now shows the sulfonated intermediate,
desulfonated DNA on the column, and the recovered eluate that feeds the
first PCR. The carrier is an independent supply within this workup.

The methylome branch uses the cited scRRBS Klenow reaction with dATP, dGTP and dCTP as nucleotide substrates. The four primer orders printed in the scTrio-seq methods belong to the two-locus library QC assay. The graph assigns them to the analytical aliquot and keeps the retained sequencing stock separate. [Guo et al., Single-cell RRBS](https://pmc.ncbi.nlm.nih.gov/articles/PMC3847781/) and [Hou et al., Sample quality control](https://pmc.ncbi.nlm.nih.gov/articles/PMC4783472/).

## Selected scTrio_mESC_1_RRBS library and its reads

Hou's *Single-cell segregation* and *Sample quality control and library
construction* Methods, and sample GSM1900052, assign this nuclear library to
Guo's **2013 single-cell RRBS** procedure. Guo's *Construction of single-cell
RRBS sequencing libraries* gives MspI and dA preparation, premethylated
indexed ligation, bisulfite conversion, PfuTurbo Cx amplification for 25 cycles,
Phusion amplification for 22 cycles, and PAGE recovery. Gu et al. 2011 supplies
the separately stated bulk-cell preparation. Guo's Supplemental Table 5 is
linked from the nested-PCR validation assay and Table 6 from alignment.
[Hou et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4783472/) · [Guo et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3847781/)

Guo's conversion follows the [Invitrogen MethylCode MECOV-50 Version A
manual](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/methylcode_bisulfite_man.pdf)
(pp. 6–7). The manual supplies the general reagent treatment and conversion.
Guo supplies the carrier, on-column recovery and 30 µL eluate.
The same authors' 2015 reference prints compatible TruSeq arms and the
index 5 order in Table 1. Its different bead cleanups and 25-cycle second
PCR concern that recipe. The selected archive supplies the evidence for
the reconstructed 2013-derived scTrio library.
[Guo et al. 2015, Table 1 and Steps 24–31](https://www.researchgate.net/publication/274395574_Profiling_DNA_methylome_landscapes_of_mammalian_cells_with_single-cell_reduced-representation_bisulfite_sequencing)

The ENA paired FASTQs for SRR2544637 correspond to GSM1900052 and
SRX1298619. I retrieved compressed byte offsets 0–2,097,151 in each mate and
checked the first 26,469 complete pairs, matched by read ID. Both mates
were 101 bases. Adapter read-through was called at zero-based offsets of
at least 25 when the mate prefixes of that length agreed as reverse
complements with at most two differences. Read 1 carried the complete
opposite primer-binding region in 606 pairs, and Read 2 in 607. There were
171 exact full P5-side and 118 exact full P7-side observations across
162 and 110 distinct insert prefixes, respectively. Both full arms were
exact in 115 matched pairs across 107 distinct inserts. The region next
to the Read 2 primer-binding site in Read 1 was `ACAGTG` in 479 of
485 index-spanning records that matched the full primer-site criterion.
This matches index 5 in Guo's printed standard series.
[Matched ENA archive](https://www.ebi.ac.uk/ena/browser/view/SRR2544637)

The modeled productive strand carries the compatible premethylated arms
into conversion. A representative unmethylated MspI flank contains U
after conversion. It appears as T in the copied strand, and the same
duplex follows both PCRs, PAGE, and the two-locus acceptance check.
The matched reads identify the final arms, with the original PCR primer
orders and index-read acquisition still open. The corresponding RNA
designation GSM1900051 points to SRX1298618 and runs SRR2544635 and
SRR2544636. Both archive summaries average 202 bases per paired spot.
At this earlier pass the RNA reads were left unsampled. The earlier E7370 manual is independently tracked in download request 193.


## Selected scTrio_mESC_1_RNA library and its reads

The archived August 2015 E7370S/L Ver 3.0 covers the product named in the paper. Its library route repairs and dA-tails the sheared cDNA, ligates separately sold adapter stocks, opens each adapter with USER, and uses the associated primer family to finish the library. It lists both single- and dual-index choices. The selected mouse RNA deposit supports the E7500 single-index option. The February 2013 manual remains a separate version check. [NEB E7370 Ver 3.0](https://web.archive.org/web/20151001044847id_/https://www.neb.com/~/media/Catalog/All-Products/23EF8BC783C749D9B664D90C8C72FA73/Datacards%20or%20Manuals/manualE7370.pdf).

ENA identifies the mouse transcriptome run SRR2544636 as paired HiSeq 2500. The archive has 101 bases per mate in the sampled records. The defining Methods give 100 bases per mate. In the first 4 MiB of each compressed mate file, 45,491 pairs matched by identifier. Of those, 93 had identical offsets for the opposing adapter motifs with at least 24 bases of exact reverse-complement insert before the motifs. Ten mates continued through the six-base index `GAGTGG`, its two flanking bases `AT`, and the start of the P7 complement. One reached 23 consecutive P7 bases. Three opposite mates reached the end of the intact P5 complement after their Read 1 footprint. [Matched RNA archive](https://www.ebi.ac.uk/ena/browser/view/SRR2544636).

E7500 Index 23 prints `ATCCACTC` between P7 and the primer recognition arm and reports `GAGTGG` as the six-base sample index. The reconstructed RNA path shows the compatible dT/dA joins, USER-opened adapter footprints, the first indexed copy, its reciprocal universal PCR product and final recovery. The printed oligo order supports the terminal P7 base beyond the observed prefix. The exact ordered study lot, indexing cycles and small-fragment abundance in the unsampled remainder remain open. [NEB companion oligo manual, pp. 4–6](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5).

## scRRBS PCR primers (2026-12-20)

🔴 Guo et al. (2013) amplify the ligated DNA twice (PfuTurbo Cx, then Phusion) without naming the primers. 🟡 The adapters are full-length premethylated indexed Illumina adapters, and the matched reads support both P5/P7 termini. Both rounds are therefore drawn with inferred Illumina P5 (`AATGATACGGCGACCACCGAGATCTACAC`) and P7 (`CAAGCAGAAGACGGCATACGAGAT`) terminal primers. In round 1 the P7 primer pairs with the protected P7 complement on the converted strand. In round 2 both primers land on the copied product. The 2015 Nature Protocols QP1/QP2 orders could not be read (publisher full text paywalled) and are not used.
