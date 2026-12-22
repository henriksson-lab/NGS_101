# POINT: polymerase-associated intact nascent transcripts

Sousa-Luís et al., *Molecular Cell* (2021), [doi:10.1016/j.molcel.2021.02.034](https://doi.org/10.1016/j.molcel.2021.02.034).

The selected POINT-seq graph follows the published preparation from chromatin to a directional PCR library. The historical E7760S manual explicitly supports the compatible E7335 single-index route drawn here. The study-selected oligo stock, index and loaded primer orders remain open. POINT-5 and POINT-nano retain distinct partial models.

## Sources and actual inspection

- `j.molcel.2021.02.034_PMC8122139.xml.txt`: published version of record (manifest: CC BY, author-manuscript false). Inspected limitations 323–325; key resources 405–409; STAR Methods 487–503; read processing/orientation 515–521. Reference `bib37` identifies the cited 2016 mNET-seq protocol.
- Published `j.molcel.2021.02.034_supp_mmc1.pdf.txt`: title/identity; Fig. S1 caption 346–373 (Empigen/DNase/Pol-II isolation validation); Fig. S5 caption 1303–1312 (polyadenylated RNA and pre-library >500 nt selection). Original panels were not systematically inspected.
- `mmc2.pdf` opens as the published article and combines article/supplement contents; only its identity and the repeated orientation-primer hit were inspected. It is not evidence for a separate chemistry version. The whole-bundle scraper returned 14 hits across these three files; its principal library-associated hit was checked at JATS 521.

The automatically listed 2020 preprint is superseded and excluded from current chemical evidence. Its failed retrieval is not a needed-source blocker while the published original is available. No source-absence conclusion is made.

## Isolation and molecular scope

🟢 The method begins from the mNET-seq preparation with source-specific changes. Modified NUN/Empigen treatment prepares chromatin; DNase digestion solubilizes chromatin; clarification retains supernatant. Anti-Pol-II antibody beads recover intact polymerase-associated nascent RNA, followed by six washes and two Direct-zol purifications with intervening DNase treatment. The source uses 10⁷ cells for POINT-seq/POINT-5 and 4×10⁷ for POINT-nano.

The graphs retain DNase reaction products as molecular material until clarification/extraction. Their physical pellet, IP flow-through and cleanup rejects are explicit. They do not call DNA digestion products automatic waste, infer nucleotide-resolution RNA ends, or replace the source's modified extraction with an imported mNET-seq constructor.

The published POINT-seq schematic stages the early workup as NUN1
resuspension, modified NUN2/Empigen treatment on ice, 400 × g chromatin
collection, and a single PBS wash. The spin supernatant and PBS wash liquid
are separate from the collected chromatin. The washed pellet feeds the
initial Turbo DNase digestion. STAR Methods line 489, also printed in
`mmc2.pdf` Methods lines 1652–1658, establishes the order. The compositions
of the separated fractions and recovery yields remain unassigned.

## Three source branches

| Branch | Published preparation | Acquisition | Local model boundary |
|---|---|---|---|
| POINT-seq | Fragment RNA at 90 °C for 10 min, targeting 150–200 nt; NEBNext Ultra II Directional RNA kit E7760S | NovaSeq 6000 | The compatible E7335 route supplies both finished library ends. RNA below ~150 nt is reported lost during library preparation |
| POINT-5 | Random-N6/template-switch approach; SMARTer Stranded RNA-seq kit 634836; no initial RNA fragmentation; amplified library selected to 150–800 bp | NovaSeq 6000 | Stops at purified RNA before exact kit oligos/RT/template-switch/PCR states; does not inherit POINT-seq fragmentation |
| POINT-nano | E. coli PAP polyadenylation; SPRISelect 0.6× removes RNA below 500 nt; ONT direct-cDNA kit SQK-DCS109 | PromethION | Artificial poly(A) remains an RNA tail of unassigned length before the unreviewed direct-cDNA kit; no PCR amplification is assigned |

🟢 POINT-nano sequencing is of cDNA. This differs from native-RNA sequencing even though both begin with nascent RNA. The local `NascentRNA` class describes the **pre-kit RNA**, not an asserted RNA sequencing terminal. ATP as the polyadenylation substrate is an explicit biochemical inference; its concentration and exact kit conditions are not invented.

The orientation-analysis sequence `GAAGATAGAGCGACAGGCAAGT` is printed at JATS 521. It is a sequence searched in reads, not authority for filling the remainder of an ONT primer. Source processing also names NBD104/NBD114 barcodes; actual selected barcode members, sequence structures and acquisition cycles remain unassigned.

## Lineage, metadata and deferrals

Explicit component predecessor: Nojima 2016 mNET-seq, [doi:10.1038/nprot.2016.012](https://doi.org/10.1038/nprot.2016.012), cited in Methods 489 and `bib37`. Scope: initial chromatin/nascent-RNA purification strategy **with stated alterations**. This does not establish whole-recipe inheritance from a differently versioned mNET-seq catalogue entry or equal end chemistry.

Proposed metadata: RNA; bulk cells; polymerase affinity capture; one fragmented directional short-read branch, one unfragmented template-switch short-read branch, one tailed long-read **cDNA** branch; published instance. The public schematic selects POINT-seq; alternative branch prefixes remain unassembled. Exact historical guides, variant-specific molecular adapter/RT/PCR states, read cycles, index assignments and remaining source panels are deferred. No confirmed missing-information claim follows from this capped pass.

## Source-qualified POINT-seq completion, 30 October 2026

Published non-manuscript main Methods487–503 and original resource rows405–409 were re-read; mandatory bundle oligo scraping was repeated. A second reader independently checked the same source scope, selected nuclear/chromatin input boundary and kit-to-DNA statement. This is positive preparation evidence, not a full linked-source or absence review. Main493 explicitly calls the E7760S output a PCR library; kit internal enzymes, ligation/RT/PCR sequence orders, index identities and acquired read roles/cycles remain unassigned rather than filled from current vendor material.

The graph starts with the source-prepared nuclear/chromatin pellet, preserving the original model boundary. Initial crude-nuclear isolation delegates to the cited mNET-seq original and is outside the schematic. Actual NUN1/modifiedNUN2 treatment, pellet/PBS recovery, DNase/clarification, tenfold NET2E dilution, antiPolII capture/six washes, firstDirect-zol, fresh intervening DNase and secondDirect-zol are now explicit source-local stages. DNA-digestion products remain molecular material until physical workup.

Actual4150TapeStation RNA size analysis is an analytical allocation distinct from production stock. Source RNA contributes to90°C10min fragmentation, then the explicitly opaque historical E7760S library handoff. Its product is a source-reported PCR DNA-library class, not RNA relabelled as directly sequenced. SmallRNA loss is placed in the kit's physical workup, not automatically at the fragmentation reaction. RNA/library stock classes have unassigned quantities and presence; no nonzero leftover or full-stock transfer is asserted. A selected DNA contribution proceeds to sourceNovaSeq6000 with no invented run cycles or primer geometry.

The constructor's literal source inventory was checked against the actual Methods, rather than generated from graph-node enumeration. No existing required source item was removed, excluded or renamed. POINT-5's random-N6/template-switch kit and POINT-nano's poly(A)/SPRI/direct-cDNA kit remain separate RNA-prefix models; completion of this selected POINT-seq preparation is not completion of those alternatives or of the historical kit's inner molecular relations. No missing sequence or reaction detail is declared absent.

## Earlier historical manual comparison

The defining STAR Methods POINT-seq paragraph (PMC8122139 text line 493)
identifies a fragmented RNA input and PCR library output under the
NEBNext Ultra II Directional RNA workflow. The publicly retrieved
[NEB E7760/E7765 manual, version 7.0_4/25](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7760_e7765.pdf?rev=7b7833e3bb9548a5ac1086cba557ba1b)
postdates the study and distinguishes multiple input and adapter options.
The next source target is the applicable E7760S edition and adapter/index
set used for this study. The visible handoff brackets that evidence
boundary with the study's RNA input and DNA library output.

## Period vendor manual and adapter interval

The E7760S manual v1.0, printed April 2017, was located in ENCODE's
original vendor PDF archive. Its cDNA synthesis, end preparation,
ligation, USER and PCR sections and FAQ document the preparation that
the POINT-seq Methods delegate, with oligos supplied separately. The
vendor's E7335 oligo table supplies the standard hairpin sequence.
The inferred Read 1 arm is shown in a regional opened cDNA strand and
retained in the PCR product. The exact study oligo set, full geometry
and sequencing cycle counts remain open. The defining Methods explicitly
report paired-end trimming of the short reads. No public sequencing
reads were sampled for this pass.
[Period NEB E7760S manual](https://www.encodeproject.org/documents/01a7807d-0d18-4a4a-ac90-f4056a25a681/@@download/attachment/manualE7760_Directional_RNA_library_kit_October30_2018.pdf)
[NEBNext Multiplex Oligos manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf)

Nojima et al. (2016), Procedure steps 8–16, was checked for the
delegated preparation of nuclei. Steps 8–12 cover nuclear fractionation. Step 12 supplies the crude nuclear pellet to the POINT-specific NUN1 resuspension. The graph preserves the nuclear chromatin and nascent-RNA molecular class through resuspension and detergent treatment with occupancy unassigned.
The POINT-seq article specifies its own downstream NUN/Empigen treatment,
DNase solubilization and directional library. The mNET-seq adapter and
PCR choices from steps 69–95 do not apply to POINT-seq.
[Nojima et al. mNET-seq protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5152764/)

## Earlier local primer contacts on the vendor reference

The separately sold NEBNext E7335 oligo manual, pages 4–5 and the supplied-oligo tables, provides the hairpin, example Index 1 and universal PCR primer sequences. The reference checks the initial index-primer contact across the USER-opened arm and ligation-derived dA, then the universal primer contact on a complementary copy. Both panels describe a conditional vendor-compatible route. The POINT-seq study's adapter set, sample index, occupied first-cycle sites and complete physical product remain unresolved.

## Post-PCR purification before sequencing, 2026-12-04

The April 2017 E7760S manual v1.0 specifies the same post-PCR bead recovery in §§1.10, 2.13, 3.13, 4.9 and 5.9. The common workflow uses 0.9× SPRIselect or NEBNext sample purification beads, ethanol washes and transfer of the recovered TE eluate. The POINT-seq reference route now separates those physical rejects from the retained PCR library, which supplies the distinct NovaSeq loading allocation. The manual’s 23 µL elution and 20 µL transfer are vendor reference volumes. The study bead choice, quantities, optional follow-up QC workflow and occupied PCR/index geometry remain open. No reads were sampled. [Period NEB E7760S manual](https://www.encodeproject.org/documents/01a7807d-0d18-4a4a-ac90-f4056a25a681/@@download/attachment/manualE7760_Directional_RNA_library_kit_October30_2018.pdf)

## Directional cDNA synthesis before end preparation

The April 2017 E7760S manual, §§4.1–4.4 and FAQ, traces primed RNA to
the first cDNA strand, marks the second strand with a dUTP-containing
reaction mixture and recovers double-stranded cDNA by bead cleanup.
The POINT-seq schematic now connects these steps to the pre-PCR
adapter handoff. The strand mark applies to the vendor reference.
The actual positions and occupancy, adapter and exact USER product
remain unresolved. STAR Methods assign paired-end NovaSeq acquisition
to POINT-seq. The run cycles and index acquisition remain open.
[Period NEB E7760S manual](https://www.encodeproject.org/documents/01a7807d-0d18-4a4a-ac90-f4056a25a681/@@download/attachment/manualE7760_Directional_RNA_library_kit_October30_2018.pdf)
[POINT-seq published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8122139/)

The E7335 oligo manual identifies the E7337A hairpin and its terminal
dT. A conditional panel checks that dT against one cDNA 3′ dA end
before ligation. The study's actual adapter member and sealed
junction remain open.
[NEBNext Multiplex Oligos manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf)

The original chromatin digest contains Turbo DNase, RiboLock and the stated digestion buffer. The centrifuged soluble fraction continues to NET-2E dilution, while the insoluble residue leaves the preparation. Figure S1 compares RNA sizing of digested chromatin, IgG and Pol II immunoprecipitates. The selected routine POINT-seq aliquot is 50 ng as reported in the source comparison with POINT-nano. [Published STAR Methods, Results and Supplementary Figure S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8122139/).

### End preparation and adapter handoff

The historical E7760S guide, April 2017 v1.0 §§4.5–4.6, supplies both the End Prep Reaction Buffer and enzyme mix for the recovered cDNA duplex. The adapter comes from a separate oligo kit and is diluted before addition to the end-prepared DNA. USER is added directly to the ligation mixture before cleanup. The study names E7760S and its RNA fragmentation conditions. Its adapter set, applied dilution and index assignment remain unresolved.

The conditional E7760S synthesis views now carry the same representative
first cDNA strand from an RNA–DNA hybrid into the DNA duplex. The guide
supplies dUTP for the complementary DNA strand. The model leaves random
primer occupancy and individual dU positions unassigned.

After acquisition, the STAR Methods section on short-read analysis reports
paired-end Trim Galore processing, with adapter trimming, Phred 20 end
trimming and removal of reads shorter than 10 nt. These filters operate
on sequenced reads. The bead cleanup and small-RNA loss occur earlier
during physical library preparation.

## Recovered vendor revision and both sequencing boundaries

The ENCODE attachment prints **NEB E7760S/L and E7765S/L, version 1.0,
April 2017** on its cover. §4.1 adds the kit random primers during
fragmentation and priming. The illustrated route uses the POINT-seq
temperature and time. §4.2 adds the Strand Specificity Reagent and
first-strand enzyme mixture to the primed RNA. §4.3 supplies the dUTP
second-strand mix. §4.6 adds USER after ligation, and the FAQ explains
that it excises dU from the marked second strand. The retained first
cDNA strand is antisense to the original RNA. Second-strand species and
cleavage fates remain variable.
[Historical NEB E7760S manual](https://www.encodeproject.org/documents/01a7807d-0d18-4a4a-ac90-f4056a25a681/@@download/attachment/manualE7760_Directional_RNA_library_kit_October30_2018.pdf).

§§4.6.1 and 4.8.1A explicitly permit E7335. The E7335 Set 1 manual
gives the adapter and the reference single-index PCR pair below. The
terminal `*` marks a phosphorothioate bond.

- Hairpin `5′-/5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTC[dU]ACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′`
- Universal PCR primer `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′`
- Index 1 PCR primer `5′-CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T-3′`

Each terminal adapter dT pairs with a repaired fragment dA and
ligation seals the local junctions. USER opens both hairpin loops.
The indexing primer pairs across the opened 3′ arm and the adjacent
dA, adding the index and P7 during PCR. Its daughter provides the
universal primer contact, which supplies the P5 side. The recovered
example duplex therefore carries both sequencing ends. In the retained
first-strand model, Read 1 enters antisense cDNA and Read 2 enters the
opposite, RNA-sense mate. The E7335 Index 1 example would read `ATCACG`.
The original paper reports paired-end sequencing on NovaSeq 6000.
Its exact oligo set, index and acquisition cycles remain open.
[NEB E7335 Set 1 manual v8.0_6/24](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5)
· [Published POINT-seq STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8122139/).

The paper identifies GSE159326. A later source pass can match an
untreated POINT-seq library, check the deposit's trimming and layout,
and determine whether it contains evidence distinguishing the
study-specific oligo family. No reads were sampled in this pass.

## Adapter identity wording (2026-12-20)

🟡 The page no longer calls the study adapter unresolved. Every NEBNext Multiplex
Oligos for Illumina set supplies the same NEBNext Adaptor hairpin
(`lib/illumina.py` `NEBNEXT_HAIRPIN`, NEB E7335 manual), so the drawn hairpin applies to
whichever set the study used. The local contact view shows its 3′ stem and dT; the full
hairpin with loop and dU is drawn with the adapter input. The article does not name its
index-primer set, sample indexes or run cycles. E7335 Index 1 remains the labelled example.
