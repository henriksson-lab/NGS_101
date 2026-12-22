# KAS-seq: enrich DNA carrying a reversible guanine adduct

Wu et al. (2020), [Kethoxal-assisted single-stranded DNA sequencing captures global transcription dynamics and enhancer activity in situ](https://doi.org/10.1038/s41592-020-0797-9).

## Sources and identity

The recovered final paper confirms the Swift 30024 bulk library and the
single-end 80-base NextSeq 500 setting. It describes low-input indexed-pair
PCR separately and leaves that preparation's read cycles unspecified. Its
analysis removes adapters and low-quality or short reads before alignment.
That analysis does not explain the 83-base average in the matched bulk
archive. [Publisher PDF](https://link.springer.com/content/pdf/10.1038/s41592-020-0797-9.pdf)

First capped pass, one reader, 28 October 2026, three originals: the article-associated accepted manuscript PMC7205578 (Results chemical principle; Methods bulk and low-input preparations, sequencing and references17/43); **published publisher Supplementary Information MOESM1**, complete Supplementary Protocol sections1–3; [Author Correction](https://doi.org/10.1038/s41592-020-0881-1), published31May2020, complete notice read on the primary publisher record. The publisher article identity/abstract was checked; its complete version-of-record Methods was not obtained in this pass. The PMC manifest explicitly says author manuscript and its text retains the corrected error. It is not silently treated as the corrected published PDF.

The mandatory oligo scraper was run on the complete bundle. Its only hit, `CHRNA10` in a gene table, is a false positive. That observation establishes no sequence-absence claim. The published Supplementary Protocol has complete extracted prose; it does not present an image-only oligo table requiring reconstruction. Publisher MOESM2 reporting summary and MOESM4 source-data figures remain outside this three-original chemistry pass.

## Correction and version-qualified differences

🟢 The correction replaces **100mM with100µM** for the synthetic DNA oligo in the *in vitro* characterization Methods. The archived manuscript line106 retains100mM. This is a source correction to a validation assay, not a change to the5mM live-cell N3-kethoxal labeling condition. The model uses the latter and never propagates the incorrect synthetic-oligo concentration.

The schematic follows the **published Supplementary Protocol**, whose conditions differ from the accepted-manuscript main Methods in several places. These are version-qualified alternatives, not assertions of additional publication errors:

| Component | Publisher Supplementary Protocol | Accepted-manuscript main Methods |
|---|---|---|
| Bulk click input | 2µg total DNA;10µL10×PBS | 1µg genomic DNA |
| Bulk RNaseA treatment | 15min | 5min |
| Low-input extraction | Quick-DNA Microprep Plus,D4074 | Quick gDNA mini plus,D4068 |
| Low-input Tn5 identifier | 15027865; buffer15027866 | 10527865 |
| Low-input input fraction | 5µL of55µL;50µL captured | No separate volume assignment in main paragraph |

## Molecular meaning

🟢 Article Results: N3-kethoxal reacts with guanine N1/N2 positions exposed in single-stranded nucleic acid. Watson–Crick pairing protects these positions. The installed azide supports DBCO-PEG4-biotin click coupling. RNaseA removes RNA contamination before DNA recovery; biotin-tagged DNA is enriched on streptavidin. Heating95°C removes the reversible kethoxal label and permits DNA recovery/amplification.

🟡 The model shows a **representative accessible guanine**, not a known genomic coordinate, a claim that every genomic G is accessible, or complete conversion of every accessible molecule. Adduct identity and genomic-site assignment are separate fields of the local state. No covalent atom mapping, reaction kinetics, capture efficiency or polymerase-bypass mechanism is claimed checked by drawing the tag.

A captured fragment can contain duplex and single-stranded intervals. Sequencing reads its genomic DNA sequence, not a chemically encoded per-base KAS signal. A peak is fragment-level enrichment and is not proof of an individual labeled base or PolII-specific origin: other sources of exposed DNA can contribute.

## Published bulk route

1. Label1–5million cells with5mM N3-kethoxal for10min37°C. Isolate DNA with PureLink; borate buffer preserves the adduct. The mouse-liver front end homogenizes tissue, removes large pieces and collects cells before the same labeling/preparation; no additional library chemistry is assumed.
2. Click2µg DNA with DBCO-PEG4-biotin at37°C90min; add RNaseA15min37°C. DNA Clean & Concentrator purification follows.
3. Sonicate1µg biotinylated DNA to150–350bp. Reserve5µL of100µL as input; enrich95µL on10µL streptavidinC1 beads15min at room temperature. Wash five times.
4. Heat beads95°C10min to elute. Heat the input in parallel and immediately ice both. Both fractions proceed to **Swift Accel-NGS Methyl-seq30024** library preparation. The kit name does not imply bisulfite conversion of KAS samples. The matched Swift v2.0 guide supplies the reference Adaptase steps below. Exact introduced tail bases and historical primer assignments remain open.
5. Supplement:7–8PCR cycles for input,12–14for enriched DNA; library200–500bp; single-end Illumina sequencing. Associated manuscript specifies NextSeq500 single-end80bp, with30million reads per library. The exact run mask/index assignments and run-primer molecules remain open.

## Published low-input route

1. Label1000/5000/10000cells as above; extract using the supplement-specific D4074 kit. Click biotin in half-volume; RNaseA treatment is5min, then cleanup.
2. Tagment biotinylated DNA with source-named Tagmentation DNA Enzyme15027865 and Buffer15027866 at37°C30min. Enzyme volumes1.5/2/5µL correspond to1000/5000/10000cells. Recover55µL after DNA cleanup.
3. Reserve5µL input; enrich50µL using5µL streptavidinC1 beads and five washes. This is **not a5% split**. The source carries bead-bound enriched DNA directly to PCR; do not insert the bulk heat-elution step here.
4. Prepare20µL input or bead suspension,2.5µL each i5/i7 primer from Illumina20027213,25µL UltraIIQ5 mix.72°C5min precedes95°C10min and15cycles98°C10s/60°C30s/72°C1min. Beads are removed after PCR; MinElute purifies200–600bp libraries; sequencing is single-end. Do not infer exact index/loaded-adapter oligos from catalogue numbers or impose bulk Swift chemistry.

## Open source and model boundaries

Exact bulk kit architecture, low-input loaded adapters and selected i5/i7 members are unassembled in this pass. The source-named kits and PCR operations are retained with explicit limitations rather than arbitrary canonical substitutions. No oligo/reaction detail is asserted absent. Historical vendor originals, the complete corrected article, linked [Protocol Exchange version1](https://doi.org/10.21203/rs.2.24141/v1) and an independent second reader are deferred.

Article reference17 explicitly supplies **N3-kethoxal synthesis** from Weng et al., *Keth-seq for transcriptome-wide RNA structure mapping*, DOI10.1038/s41589-019-0459-3. This supports reagent-synthesis ancestry, not inheritance of Keth-seq RNA library chemistry. The KAS source establishes its own DNA capture route; ChIP-seq, ATAC-seq and GRO-seq comparisons do not make those assay libraries its parents.

## Public preparation and inventory wiring

The public page retains the published-protocol/accepted-manuscript differences and correction above. N3-kethoxal and DBCO-biotin are molecular contributors, with conditions declared separately. Actual selected DNA contributions preserve stock remainders. C1 bead prewashing and bulk residual beads are explicit. Low-input PCR components derive from each actual25µlQ5 master-mix allocation; bulk Swift operations follow the conditional kit reference described below. Input and enriched library loading portions leave separate prepared stocks. No historical kit sequence or whole polymer architecture is supplied by default.

## Connected molecular presentation — 17 November 2026

Re-read the published Supplementary Protocol MOESM1 sections1 and3 (text30–79,
97–154); the full-bundle oligo scraper was rerun. Only the inspected published
protocol controls these two presentations. Source-version differences and the
existing correction notice remain visible; no current Swift/Nextera kit manual
or guessed adapter sequence is substituted for an unreviewed historical stock.

Separate connected bulk and low-input molecular walkthroughs now expose the
source-owned accessible-G → azido adduct → clicked biotin → enriched DNA states,
DNA extraction/RNase cleanup, fragmentation choices, actual control allocations,
and the different library-finishing routes. The same representative G is a site
class with explicit inference, not an assigned biological site or literal complete
fragment. Its adduct is a chemical annotation, not a base mutation. Bulk heating
removes the reversible tag before the Swift boundary; low-input material remains
on beads through the source's initial extension/heating/PCR schedule. The low-input
route does not inherit bulk heat elution or bulk single-end80-cycle context.

Known source quantities and PCR programmes are attached to their reaction changes.
Native genomic ends, full historical kit/Tn5/primer polymers, capture yields and
study-specific index allocations remain unassigned. Source-already-declared i5/i7
roles are retained; they are not fabricated fixed indexes. This is a bounded
positive-source presentation pass, not a complete source or absence audit.

## Bulk human KAS-seq library arm

Re-read the published MOESM1 Supplementary Protocol, bulk steps 1–3
(local lines 30–79), and the associated manuscript bulk library paragraph
(PMC7205578, PDF p. 10). Both name Swift 30024 for the heat-recovered
human DNA and its matched input. The [Swift Accel-NGS Methyl-Seq v2.0
guide](https://www.genetargetsolutions.com.au/wp-content/uploads/2019/07/Accel-NGS-Methyl-Seq-DNA-Library-Kit-Manual.pdf)
identifies that catalog number and documents Adaptase, extension, opposite-strand
ligation and indexing PCR (workflow, p. 2; protocol, pp. 10–12).
Appendix D, pp. 18–19, prints the same fixed insert-facing P5-side arm
for the LT and HT indexing options. Appendix E describes the Adaptase
tail at the original 3′ end. The conditional bulk library view carries this same
tail interval from the adapted parent to the PCR product, with bases and length
left open.

The indexing-PCR diagram displays that shared arm as an inference for
the published bulk human preparation. The substrate remains
heat-deprotected genomic DNA. The exact study revision, outer index
configuration, Adaptase-tail sequence and PCR sites remain open.
The separate low-input route retains its original model.
The cited [Protocol Exchange revision 1](https://doi.org/10.21203/rs.2.24141/v1)
did not resolve in this pass. A later KAS-seq protocol also names Swift
30024 for the bulk library, with other options for later experiments.
[Later protocol, step 14](https://pmc.ncbi.nlm.nih.gov/articles/PMC8923001/)

No public reads were sampled.

## Low-input PCR handoff follow-up

🟢 Published Supplementary Protocol MOESM1 low-input steps 6–16 describe
tagmentation before enrichment, separate water dilution of the saved 5 µl
input and resuspension of the washed beads, and one 72 °C extension followed
by a 95 °C preheat before indexed PCR cycling. The graph supplies the actual
preheated material state to both PCR views. The 95 °C treatment occurs in the
PCR reaction itself. The enriched arm remains with the beads until the
post-PCR magnetic separation.

🟡 The representative guanine and the role of the two Tn5-derived ends are
retained in the drawing. The exact extended termini, strand populations,
adduct status after preheating, and primer contacts remain unresolved. The
associated manuscript's low-input Methods independently describes the same
temperature order, with the reagent identifier disagreement recorded above.

The low-input workflow now gives the initial extension and PCR cycling the
same i5 and i7 reagent inputs. The published protocol adds both before the
72 °C hold. Illumina identifies catalog 20027213 as the IDT Set A
tagmentation index family. The graph follows the article's listed primer
contributions and leaves the study's selected pair and historical stock
configuration open. [Illumina catalog mapping](https://support-docs.illumina.com/LP/IlluminaDNAPrep/Content/LP/Illumina_DNA/DNA-Prep/ProductContents_IDP.htm)


## Bulk Swift library construction

The published human-cell protocol names Swift 30024 for both heat-recovered
DNA fractions. The version 2.0 guide describes Adaptase tailing and first
adaptor attachment, complementary strand extension, a separate bead cleanup,
second adaptor ligation and cleanup, then indexing PCR and final cleanup.
The schematic follows that order independently for input and enriched DNA.
The PCR cycle ranges come from the KAS-seq protocol. Exact occupied
adaptor ends, index members, primer footprints and the historical lot remain
open. Neither bulk preparation has a bisulfite conversion step.
[Published KAS-seq Protocol](https://doi.org/10.1038/s41592-020-0797-9) · [Swift 30024 user guide, v2.0](https://www.genetargetsolutions.com.au/wp-content/uploads/2019/07/Accel-NGS-Methyl-Seq-DNA-Library-Kit-Manual.pdf)

GEO GSM4141407–GSM4141410 identify the DMSO-control HEK293 bulk
inputs and IP libraries. Their four linked runs SRR10349532–SRR10349535
are single-end NextSeq 500 deposits averaging 83 bases per spot.
The associated Methods report 80 bases per acquired read. The exact
instrument cycle mask remains open. GEO confirms the bulk Swift 30024
kit and separately describes trimming, alignment and alignment
extension. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139420)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX7059308%2CSRX7059309%2CSRX7059310%2CSRX7059311)


The bulk supplementary procedure directs both the heated control and the transferred heat eluate to ice before library preparation. The graph shows that cooling for each preparation and carries each DNA population into its own reference Swift route. [Published article and Supplementary Protocol](https://doi.org/10.1038/s41592-020-0797-9)

### Shared Swift indexing arms

Swift 30024 v2.0 Appendix D prints the same insert-facing interval at the
opposite end for the LT and HT configurations. The bulk indexing views retain
this interval alongside the previously shown P5-side arm. The truncated
adapter strands, exact primer contacts, selected configuration and index
members remain open.
[Swift 30024 v2.0, pp. 18–19](https://www.genetargetsolutions.com.au/wp-content/uploads/2019/07/Accel-NGS-Methyl-Seq-DNA-Library-Kit-Manual.pdf#page=18)

## Bulk and low-input library boundaries

The Swift 30024 guide, v2.0 Appendix D, prints the same outer
25 P5 bases and TruSeq Read 1 arm for LT and HT. The HT option has
ACAC and eight i5 bases between those shared regions. Opposite the genomic
fragment and the Adaptase-added tail, the printed configurations
share the same 33-base insert-facing arm and the last 22 bases of
the P7-side terminus. Some LT members have two additional bases
immediately before this shared terminal interval. HT has an
eight-base i5 interval on the P5 side. The LT examples offer a
six-base index with two additional bases available in an eight-base
read. The diagrams preserve the common physical ends and show the
variable parts without assigning the selected members.
[Swift 30024 v2.0, pp. 18–19](https://www.genetargetsolutions.com.au/wp-content/uploads/2019/07/Accel-NGS-Methyl-Seq-DNA-Library-Kit-Manual.pdf#page=18)

The bulk library retains DNA through Adaptase tailing and the first
truncated adapter, complementary extension, bead cleanup, second
adapter ligation, and the indexing PCR that supplies the shared
distal ends. The exact sequences of the truncated intermediates
and their occupied PCR sites remain open. The associated Methods
report 80 genomic bases on NextSeq 500. The four matched
single-end bulk deposits average 83 bases per spot. The index
members and cycle masks remain unassigned.

For low input, the published supplementary protocol identifies
Tagmentation DNA Enzyme 15027865 and the Illumina 20027213
tagmentation index set. Illumina prints the compatible Nextera
Read 1N and Read 2N transfer sequences and S5 and S7 contacts in
its 10-base tagmentation UD index family. The inferred mixed-end
fragment follows the initial extension and the subsequent Q5
PCR, which installs the indexed P5 and P7 ends on the separate
input and enriched preparations. The selected enriched template
stays with streptavidin beads through PCR. The source removes
beads before MinElute purification. The actual loaded transposome
complex and index pair remain unassigned. The supplement specifies
a single-end read without a cycle count.
[Illumina Adapter Sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm)
[Published article and supplement](https://doi.org/10.1038/s41592-020-0797-9)

The original Protocol Exchange v1 attachment reproduces the two
kit choices and the corresponding amplification sequence in the
published supplement. Both legacy citation 10.21203/rs.2.24141/v1
and canonical 10.21203/rs.3.pex-835/v1 resolve to the migrated
April 8, 2020 revision.
[Original Protocol Exchange v1](https://content.protocols.io/files/sz7ycicn7.pdf)
